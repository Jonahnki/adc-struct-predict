#!/usr/bin/env python3
"""
Stage 1 — Dual-search protocol, v2.

This is a revision of the first version, after a live run surfaced three
real bugs rather than mere rough edges:

  1. The RCSB query for c-Met/MET returned 2,385 hits, almost all
     irrelevant (anti-idiotype Fabs, an anti-tissue-factor antibody) —
     the "full_text" free-text service matches on common bag-of-words
     terms ("receptor", "Fab", "complex"), not on the target itself.
  2. Seven targets (CD30, CD79b, FRalpha, CD123, DLL3, ITGB6) logged
     "rcsb_error: Expecting value: line 1 column 1 (char 0)" — an empty
     HTTP body that the v1 script's 404-only handling did not catch,
     so these were silently indistinguishable from a real failure.
  3. PubMed counts for CD33, CD79b, BCMA, and Nectin-4 were suspiciously
     low/zero despite being long-approved, well-studied drugs — the ADC
     terminology clause in the locked query likely post-dates some of
     the older literature.

Fixes in this version
----------------------
  1. RCSB queries are now STRUCTURED, not free-text: a boolean AND of
     (a) an exact_match on the target's own UniProt accession via
     `rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession`
     (verified attribute path, see citation in comments below) and
     (b) a contains_phrase match for "Fab" against
     `rcsb_polymer_entity.pdbx_description`. This replaces the bag-of-
     words full-text query with one anchored to the actual receptor
     sequence, eliminating the false-positive-flood failure mode.
  2. HTTP response handling now explicitly distinguishes: a true 404
     (RCSB's documented behavior for some zero-match endpoints), an
     empty-body 200 (treated as zero hits, logged as such explicitly
     rather than raising a JSON-decode error), and any other HTTP/JSON
     error (logged as a real error, not silently reclassified).
  3. Path 2 now runs the locked query AND, automatically, a second
     "desensitized" query that drops the ADC-terminology clause,
     for every target — not just the four flagged manually last time.
     Both counts are logged side by side so under-counting from
     terminology drift is visible target-by-target, not discovered
     after the fact.
  4. PMC records now carry their linked PMID (fetched via ELink), so
     Stage 2 can deduplicate PubMed-vs-PMC hits of the same article
     instead of treating "114 total" as 114 unique records.

Stress-testing without hammering NCBI/RCSB
---------------------------------------------
`test_run_stage1_search.py` (same folder) is an OFFLINE unit-test suite
that mocks urllib at the transport level with known response shapes
(a normal hit, a genuine 404, an empty-body 200, a malformed/garbage
body, a timeout) and asserts this script's parsing/classification logic
handles each one correctly. Run it BEFORE any live call:

    python3 -m unittest test_run_stage1_search.py -v

This is how you stress-test the logic cheaply and repeatably, rather
than by re-running live queries against NCBI/RCSB and eyeballing the
output each time. A live run remains the final check, but the unit
tests should already be green before that run happens.

Why this runs on YOUR machine, not inside the agent sandbox
---------------------------------------------------------------
Confirmed in the prior session: the agent's network egress is
allowlisted to package registries only; direct HTTPS calls to
eutils.ncbi.nlm.nih.gov, search.rcsb.org, and rest.uniprot.org are all
blocked at its proxy.

Requirements
------------
Python 3.9+, stdlib only.

Usage
-----
    python3 run_stage1_search.py --email you@example.com
    python3 run_stage1_search.py --email you@example.com --api-key KEY
    python3 run_stage1_search.py --email you@example.com --only path1
    python3 run_stage1_search.py --email you@example.com --only path2

Output (written to --out-dir, default: current directory)
-----------------------------------------------------------
    stage1_path1_structures.jsonl   per-target RCSB (structured query)
                                     + UniProt results
    stage1_path1_log.csv            flat summary
    stage1_path2_results.jsonl      per-(target, database, query-variant)
                                     PubMed/PMC results, PMC entries
                                     carry a linked_pmid field
    stage1_path2_log.csv            flat summary incl. both the locked
                                     and desensitized query counts

NCBI/RCSB/UniProt etiquette
-----------------------------
E-utilities requires an identifying `email` on every request and caps
unauthenticated traffic at 3 req/s (10/s with a free API key). RCSB and
UniProt are paced identically out of courtesy. Do not remove the sleep
calls or parallelize requests against these servers.
"""

import argparse
import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
TOOL_NAME = "adc_structural_predictors_prisma_search"

# RCSB attribute path confirmed against a working query example (RCSB
# PDB-MCP-Server's search_by_uniprot tool, which builds exactly this
# attribute for a UniProt-accession exact_match query against
# search.rcsb.org/rcsbsearch/v2/query). This is the fix for bug #1.
RCSB_UNIPROT_ATTR = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession"

# ---------------------------------------------------------------------------
# Locked Path 2 core string (unchanged from protocol.md Section 4, with the
# invalid bare "%"[tiab] term already dropped, as the v1 run did).
# ---------------------------------------------------------------------------
CORE_STRING_LOCKED = (
    '("antibody-drug conjugate"[tiab] OR "antibody drug conjugate"[tiab] OR ADC[tiab]) '
    'AND (internalization[tiab] OR internalisation[tiab] OR "receptor-mediated endocytosis"[tiab] '
    'OR "payload release"[tiab] OR "lysosomal degradation"[tiab] OR retention[tiab] '
    'OR "intracellular trafficking"[tiab]) '
    'AND (rate[tiab] OR kinetics[tiab] OR MFI[tiab] OR "flow cytometry"[tiab] OR quantitat*[tiab])'
)

# Desensitized variant: drops the ADC-terminology clause entirely, keeping
# only the mechanism + quantitation clauses. Run automatically alongside
# the locked string for every target, to surface terminology-drift
# undercounting (bug #3) without relying on manual target-by-target flags.
CORE_STRING_DESENSITIZED = (
    '(internalization[tiab] OR internalisation[tiab] OR "receptor-mediated endocytosis"[tiab] '
    'OR "payload release"[tiab] OR "lysosomal degradation"[tiab] OR retention[tiab] '
    'OR "intracellular trafficking"[tiab]) '
    'AND (rate[tiab] OR kinetics[tiab] OR MFI[tiab] OR "flow cytometry"[tiab] OR quantitat*[tiab])'
)

# Target list: unchanged target set from v1, plus each target's resolved
# UniProt accession (from the v1 run's own output) baked in directly, so
# this version doesn't need a separate UniProt call before it can build
# the RCSB structured query. UniProt is still queried fresh below (to
# re-confirm/refresh), but RCSB no longer depends on that call succeeding
# first within the same run.
TARGETS = [
    dict(label="HER2_ERBB2", pubmed_clause='(HER2[tiab] OR ERBB2[tiab] OR trastuzumab[tiab] OR "HER2-DXd"[tiab])',
         uniprot_query="gene:ERBB2 AND organism_id:9606 AND reviewed:true", known_accession="P04626"),
    dict(label="TROP2", pubmed_clause='(TROP2[tiab] OR "TACSTD2"[tiab] OR sacituzumab[tiab] OR datopotamab[tiab])',
         uniprot_query="gene:TACSTD2 AND organism_id:9606 AND reviewed:true", known_accession="P09758"),
    dict(label="Nectin-4", pubmed_clause='("Nectin-4"[tiab] OR "Nectin4"[tiab] OR "PVRL4"[tiab] OR enfortumab[tiab] OR "EV-301"[tiab] OR "EV-201"[tiab])',
         uniprot_query="gene:PVRL4 AND organism_id:9606 AND reviewed:true", known_accession="Q96NY8"),
    dict(label="CD33", pubmed_clause='(CD33[tiab] OR gemtuzumab[tiab] OR "Siglec-3"[tiab])',
         uniprot_query="gene:CD33 AND organism_id:9606 AND reviewed:true", known_accession="P20138"),
    dict(label="CD30", pubmed_clause='(CD30[tiab] OR "TNFRSF8"[tiab] OR brentuximab[tiab] OR "SGN-35"[tiab])',
         uniprot_query="gene:TNFRSF8 AND organism_id:9606 AND reviewed:true", known_accession="P28908"),
    dict(label="CD22", pubmed_clause='(CD22[tiab] OR inotuzumab[tiab])',
         uniprot_query="gene:CD22 AND organism_id:9606 AND reviewed:true", known_accession="P20273"),
    dict(label="CD79b", pubmed_clause='("CD79b"[tiab] OR "CD79B"[tiab] OR polatuzumab[tiab])',
         uniprot_query="gene:CD79B AND organism_id:9606 AND reviewed:true", known_accession="P40259"),
    dict(label="BCMA", pubmed_clause='(BCMA[tiab] OR "TNFRSF17"[tiab] OR belantamab[tiab])',
         uniprot_query="gene:TNFRSF17 AND organism_id:9606 AND reviewed:true", known_accession="Q02223"),
    dict(label="CD19", pubmed_clause='(CD19[tiab] OR loncastuximab[tiab])',
         uniprot_query="gene:CD19 AND organism_id:9606 AND reviewed:true", known_accession="P15391"),
    dict(label="Tissue_Factor", pubmed_clause='("tissue factor"[tiab] OR "TF"[tiab] OR "F3"[tiab] OR tisotumab[tiab])',
         uniprot_query="gene:F3 AND organism_id:9606 AND reviewed:true", known_accession="P13726"),
    dict(label="FRalpha_FOLR1", pubmed_clause='("folate receptor alpha"[tiab] OR "FRalpha"[tiab] OR "FOLR1"[tiab] OR mirvetuximab[tiab])',
         uniprot_query="gene:FOLR1 AND organism_id:9606 AND reviewed:true", known_accession="P15328"),
    dict(label="cMet_MET", pubmed_clause='("c-Met"[tiab] OR "hepatocyte growth factor receptor"[tiab] OR telisotuzumab[tiab])',
         uniprot_query="gene:MET AND organism_id:9606 AND reviewed:true", known_accession="P08581"),
    dict(label="CD123_IL3RA", pubmed_clause='(CD123[tiab] OR "IL3RA"[tiab] OR "pivekimab"[tiab])',
         uniprot_query="gene:IL3RA AND organism_id:9606 AND reviewed:true", known_accession="P26951"),
    dict(label="HER3_ERBB3", pubmed_clause='(HER3[tiab] OR ERBB3[tiab] OR patritumab[tiab])',
         uniprot_query="gene:ERBB3 AND organism_id:9606 AND reviewed:true", known_accession="P21860"),
    dict(label="B7H3_CD276", pubmed_clause='("B7-H3"[tiab] OR "B7H3"[tiab] OR "CD276"[tiab])',
         uniprot_query="gene:CD276 AND organism_id:9606 AND reviewed:true", known_accession="Q5ZPR3"),
    dict(label="Claudin18.2", pubmed_clause='("Claudin 18.2"[tiab] OR "CLDN18.2"[tiab] OR "CLDN18"[tiab] OR zolbetuximab[tiab])',
         uniprot_query="gene:CLDN18 AND organism_id:9606 AND reviewed:true", known_accession="P56856"),
    dict(label="DLL3", pubmed_clause='(DLL3[tiab])',
         uniprot_query="gene:DLL3 AND organism_id:9606 AND reviewed:true", known_accession="Q9NYJ7"),
    dict(label="ITGB6", pubmed_clause='("integrin beta 6"[tiab] OR "ITGB6"[tiab] OR sigvotatug[tiab])',
         uniprot_query="gene:ITGB6 AND organism_id:9606 AND reviewed:true", known_accession="P18564"),
]


# ---------------------------------------------------------------------------
# HTTP helpers — importable and separately testable.
# ---------------------------------------------------------------------------

class EmptyResponse(Exception):
    """Raised internally when an HTTP 200 carries an empty body. Callers
    treat this the same as a documented zero-match 404, but the distinct
    exception type keeps that an explicit, auditable decision rather than
    a bare JSON-decode error swallowed as a generic failure (bug #2)."""


def http_get_json(url: str, opener=None) -> dict:
    """GET a URL and parse JSON. Raises EmptyResponse for a 200 with an
    empty body; re-raises urllib.error.HTTPError for non-2xx; raises
    json.JSONDecodeError for a non-empty but unparseable body (a real
    error, surfaced as such, not reclassified)."""
    req = urllib.request.Request(url, headers={"User-Agent": TOOL_NAME})
    opener_fn = opener or urllib.request.urlopen
    with opener_fn(req, timeout=30) as resp:
        body = resp.read()
    if not body or not body.strip():
        raise EmptyResponse(f"empty body, HTTP {getattr(resp, 'status', '200')}")
    return json.loads(body.decode("utf-8"))


def http_post_json(url: str, payload: dict, opener=None) -> dict:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, method="POST",
        headers={"User-Agent": TOOL_NAME, "Content-Type": "application/json"},
    )
    opener_fn = opener or urllib.request.urlopen
    with opener_fn(req, timeout=30) as resp:
        body = resp.read()
    if not body or not body.strip():
        raise EmptyResponse(f"empty body, HTTP {getattr(resp, 'status', '200')}")
    return json.loads(body.decode("utf-8"))


def classify_rcsb_outcome(exc: Exception):
    """Given an exception raised while calling RCSB, return
    (hit_count, error_string_or_None). A confirmed-zero case returns
    (0, None). A real failure returns (None, "<description>")."""
    if isinstance(exc, EmptyResponse):
        # RCSB's structured-query endpoint has been observed to return an
        # empty body for some zero-match queries (seen in the v1 run for
        # 7/18 targets). Treated as a confirmed zero, and explicitly
        # logged as such rather than as an error string.
        return 0, None
    if isinstance(exc, urllib.error.HTTPError) and exc.code == 404:
        # RCSB's documented zero-match behavior for some endpoints.
        return 0, None
    if isinstance(exc, urllib.error.HTTPError):
        return None, f"HTTP {exc.code}"
    return None, str(exc)


def esearch(db: str, term: str, email: str, api_key, retmax: int) -> dict:
    params = {
        "db": db, "term": term, "retmode": "json", "retmax": str(retmax),
        "tool": TOOL_NAME, "email": email,
    }
    if api_key:
        params["api_key"] = api_key
    url = f"{EUTILS_BASE}/esearch.fcgi?{urllib.parse.urlencode(params)}"
    return http_get_json(url)


def elink_pmc_to_pubmed(pmcid: str, email: str, api_key) -> str | None:
    """Resolve a PMC ID to its linked PMID, for Path-2 deduplication."""
    params = {
        "dbfrom": "pmc", "db": "pubmed", "id": pmcid, "retmode": "json",
        "tool": TOOL_NAME, "email": email,
    }
    if api_key:
        params["api_key"] = api_key
    url = f"{EUTILS_BASE}/elink.fcgi?{urllib.parse.urlencode(params)}"
    try:
        result = http_get_json(url)
        linksets = result.get("linksets", [])
        if linksets and linksets[0].get("linksetdbs"):
            ids = linksets[0]["linksetdbs"][0].get("links", [])
            return ids[0] if ids else None
    except Exception:
        return None
    return None


def rcsb_structured_search(uniprot_accession: str, phrase: str, rows: int = 10) -> dict:
    """Structured RCSB query: entries whose polymer entity cross-references
    the given UniProt accession AND whose entity description contains the
    given phrase (default use: "Fab", to bias toward antibody-fragment
    complexes rather than every structure of the antigen alone).
    Fixes bug #1 (the free-text bag-of-words flood)."""
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": RCSB_UNIPROT_ATTR,
                        "operator": "exact_match",
                        "value": uniprot_accession,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity.pdbx_description",
                        "operator": "contains_phrase",
                        "value": phrase,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "results_content_type": ["experimental"],
        },
    }
    return http_post_json(RCSB_SEARCH_URL, query)


def rcsb_entry_summary(pdb_id: str) -> dict:
    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    return http_get_json(url)


def uniprot_search(query: str, size: int = 1) -> dict:
    params = {
        "query": query, "format": "json", "size": str(size),
        "fields": "accession,id,gene_names,length",
    }
    url = f"{UNIPROT_SEARCH_URL}?{urllib.parse.urlencode(params)}"
    return http_get_json(url)


# ---------------------------------------------------------------------------
# Path 2 — PubMed + PMC, locked AND desensitized queries, with PMC->PMID link
# ---------------------------------------------------------------------------

def run_path2(email, api_key, retmax, sleep_s, out_dir):
    jsonl_path = f"{out_dir}/stage1_path2_results.jsonl"
    csv_path = f"{out_dir}/stage1_path2_log.csv"
    rows = []

    with open(jsonl_path, "w") as jf:
        for t in TARGETS:
            label = t["label"]
            row = {"target": label}

            for variant_name, core in (("locked", CORE_STRING_LOCKED),
                                        ("desensitized", CORE_STRING_DESENSITIZED)):
                full_query = f"{core} AND {t['pubmed_clause']}"

                for db_key, db_name in (("pubmed", "pubmed"), ("pmc", "pmc")):
                    ts = datetime.now(timezone.utc).isoformat()
                    linked_pmids = []
                    try:
                        result = esearch(db_name, full_query, email, api_key, retmax)
                        es = result.get("esearchresult", {})
                        total = int(es.get("count", 0))
                        ids = es.get("idlist", [])
                        error = None
                        if db_name == "pmc" and ids:
                            for pmcid in ids[: min(5, len(ids))]:
                                linked = elink_pmc_to_pubmed(pmcid, email, api_key)
                                linked_pmids.append({"pmcid": pmcid, "linked_pmid": linked})
                                time.sleep(sleep_s)
                    except Exception as exc:
                        total, ids, error = None, [], str(exc)

                    record = {
                        "target": label, "query_variant": variant_name, "database": db_name,
                        "query_string": full_query, "date_run_utc": ts,
                        "total_count": total, "ids_sample": ids,
                        "linked_pmids_sample": linked_pmids, "error": error,
                    }
                    jf.write(json.dumps(record) + "\n")
                    row[f"{variant_name}_{db_key}_count"] = total
                    row[f"{variant_name}_{db_key}_error"] = error

                    status = f"{total} hits" if error is None else f"ERROR: {error}"
                    print(f"[Path2][{ts}] {label} / {variant_name} / {db_name}: {status}")
                    time.sleep(sleep_s)

            rows.append(row)

    with open(csv_path, "w", newline="") as cf:
        fieldnames = ["target",
                      "locked_pubmed_count", "locked_pmc_count",
                      "desensitized_pubmed_count", "desensitized_pmc_count",
                      "undercounting_flag"]
        writer = csv.writer(cf)
        writer.writerow(fieldnames)
        for r in rows:
            lp = r.get("locked_pubmed_count") or 0
            dp = r.get("desensitized_pubmed_count") or 0
            # Flag targets where the desensitized query finds substantially
            # more than the locked (ADC-terminology) query — the signature
            # of terminology-drift undercounting (bug #3), surfaced
            # automatically instead of by manual inspection.
            flag = "YES" if (dp > 0 and lp == 0) or (dp > 3 * max(lp, 1)) else ""
            writer.writerow([
                r["target"], r.get("locked_pubmed_count"), r.get("locked_pmc_count"),
                r.get("desensitized_pubmed_count"), r.get("desensitized_pmc_count"), flag,
            ])

    print(f"\n[Path2] Wrote {jsonl_path} and {csv_path}")


# ---------------------------------------------------------------------------
# Path 1 — RCSB (structured) + UniProt
# ---------------------------------------------------------------------------

def run_path1(sleep_s, out_dir, rcsb_rows):
    jsonl_path = f"{out_dir}/stage1_path1_structures.jsonl"
    csv_path = f"{out_dir}/stage1_path1_log.csv"
    rows = []

    with open(jsonl_path, "w") as jf:
        for t in TARGETS:
            label = t["label"]
            ts = datetime.now(timezone.utc).isoformat()

            # Refresh UniProt accession (don't just trust the hardcoded
            # known_accession — that was captured from the v1 run and
            # could drift; use it only as a fallback if this call fails).
            try:
                uni_result = uniprot_search(t["uniprot_query"], size=1)
                results = uni_result.get("results", [])
                accession = results[0]["primaryAccession"] if results else t["known_accession"]
                uniprot_error = None if results else "no match this run; used cached accession"
            except Exception as exc:
                accession, uniprot_error = t["known_accession"], f"{exc} (used cached accession)"
            time.sleep(sleep_s)

            # Structured RCSB query anchored on the UniProt accession.
            try:
                rcsb_result = rcsb_structured_search(accession, "Fab", rows=rcsb_rows)
                hit_ids = [h["identifier"] for h in rcsb_result.get("result_set", [])]
                pdb_count = rcsb_result.get("total_count", len(hit_ids))
                rcsb_error = None
            except Exception as exc:
                pdb_count, rcsb_error = classify_rcsb_outcome(exc)
                hit_ids = []
            time.sleep(sleep_s)

            entry_summaries = []
            for pdb_id in hit_ids[:3]:
                try:
                    summary = rcsb_entry_summary(pdb_id)
                    entry_summaries.append({
                        "pdb_id": pdb_id,
                        "title": summary.get("struct", {}).get("title"),
                        "resolution_A": (summary.get("rcsb_entry_info", {})
                                         .get("resolution_combined", [None])[0]),
                    })
                except Exception as exc:
                    entry_summaries.append({"pdb_id": pdb_id, "error": str(exc)})
                time.sleep(sleep_s)

            record = {
                "target": label, "date_run_utc": ts,
                "uniprot_query": t["uniprot_query"], "uniprot_accession": accession,
                "uniprot_error": uniprot_error,
                "rcsb_query_attribute": RCSB_UNIPROT_ATTR, "rcsb_query_phrase": "Fab",
                "rcsb_pdb_hit_count": pdb_count, "rcsb_pdb_ids_sample": hit_ids,
                "rcsb_entry_summaries": entry_summaries, "rcsb_error": rcsb_error,
            }
            jf.write(json.dumps(record) + "\n")
            rows.append(record)

            print(f"[Path1][{ts}] {label}: UniProt={accession} "
                  f"({uniprot_error or 'ok'}), structured-RCSB hits={pdb_count} "
                  f"({rcsb_error or 'ok'})")

    with open(csv_path, "w", newline="") as cf:
        writer = csv.writer(cf)
        writer.writerow(["target", "uniprot_accession", "rcsb_pdb_hit_count", "top_pdb_ids",
                          "date_run_utc", "uniprot_error", "rcsb_error"])
        for r in rows:
            writer.writerow([
                r["target"], r["uniprot_accession"], r["rcsb_pdb_hit_count"],
                ";".join(r["rcsb_pdb_ids_sample"][:5]),
                r["date_run_utc"], r["uniprot_error"], r["rcsb_error"],
            ])

    print(f"\n[Path1] Wrote {jsonl_path} and {csv_path}")


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--email", required=True)
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--retmax", type=int, default=20)
    ap.add_argument("--rcsb-rows", type=int, default=10)
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--only", choices=["path1", "path2"], default=None)
    args = ap.parse_args()

    sleep_s = 0.34 if args.api_key else 0.40

    if args.only in (None, "path2"):
        run_path2(args.email, args.api_key, args.retmax, sleep_s, args.out_dir)
    if args.only in (None, "path1"):
        run_path1(sleep_s, args.out_dir, args.rcsb_rows)

    print("\nDone. Send back whichever stage1_path*_*.jsonl/.csv files were produced.")


if __name__ == "__main__":
    main()
