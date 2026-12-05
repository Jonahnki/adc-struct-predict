#!/usr/bin/env python3
"""
Stage 4 — Structure acquisition (AF3/OpenFold3-predicted).

Generates one OpenFold3 query JSON per pending ADC (the 20 flagged
INCLUDE-PENDING in Stage 2), ready to hand to `run_openfold predict`
on a provisioned GPU instance, PLUS a manifest documenting exactly
which sequences went in and where each one came from.

What this script does NOT do, and why
----------------------------------------
It does NOT fetch each antibody's own VH/VL sequence automatically.
There is no API for that the way PubMed/RCSB/UniProt had one — these
sequences live in patent filings (USPTO/WIPO/Google Patents), company
disclosures, or occasionally a deposited PDB/IMGT entry, and finding
each one is a per-antibody literature task, not a scriptable query.
This script is the back half of the pipeline: given a FASTA file of
antibody sequences you (or a prior web-search pass) have collected, it
builds the correctly-formatted OpenFold3 query JSON. It will clearly
report which ADCs have NO sequence yet, rather than silently skipping
them or fabricating a placeholder sequence.

Input
-----
    sequences.fasta   You supply this. One entry per antibody chain,
                       headers matching the pattern:
                           >ADC_NAME|CHAIN_TYPE
                       where CHAIN_TYPE is one of: VH, VL (heavy/light
                       variable region; constant domains optional but
                       recommended for Fab-level realism). ADC_NAME
                       must exactly match the adc_name field in
                       stage2_merged_candidates.csv.
                       Example:
                           >Mirvetuximab soravtansine (Elahere)|VH
                           EVQLVESGG...
                           >Mirvetuximab soravtansine (Elahere)|VL
                           DIQMTQSPS...

    stage2_merged_candidates.csv, stage1_path1_structures.jsonl
                       Same Stage 1/2 output used throughout.

Target sequences
-----------------
Receptor (target) sequences are fetched fresh from UniProt by
accession (same accessions Stage 1 already resolved), via UniProt's
plain-text FASTA endpoint, which this script CAN query directly
(no account/API-key friction, unlike the antibody sequences).

Output
------
    stage4_queries/<adc_slug>.json   one OpenFold3 query file per ADC
                                       that has both VH and VL supplied
    stage4_manifest.csv               adc_name, target, chains used,
                                       sequence source, status
    stage4_missing_sequences.md       list of ADCs with NO antibody
                                       sequence yet, for follow-up
                                       patent/literature searching

Usage
-----
    python3 build_openfold3_queries.py --fasta sequences.fasta
    python3 build_openfold3_queries.py --fasta sequences.fasta --in-dir /path --out-dir /path
"""

import argparse
import csv
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"
TOOL_NAME = "adc_structural_predictors_stage4_openfold3"

REQUIRED_FILES = ["stage2_merged_candidates.csv", "stage1_path1_structures.jsonl"]


def find_input_dir(explicit_dir):
    candidates = []
    if explicit_dir:
        candidates.append(Path(explicit_dir))
    candidates.append(Path.cwd())
    candidates.append(Path(__file__).parent)
    for d in candidates:
        if all((d / f).exists() for f in REQUIRED_FILES):
            return d
    print("ERROR: could not find Stage 1/Stage 2 output files.\n", file=sys.stderr)
    print("Required:", REQUIRED_FILES, file=sys.stderr)
    print("Checked:", [str(d) for d in candidates], file=sys.stderr)
    sys.exit(1)


def slugify(name):
    return re.sub(r"[^a-zA-Z0-9]+", "_", name).strip("_").lower()


def parse_fasta(path):
    """Returns {(adc_name, chain_type): sequence}."""
    entries = {}
    if not path or not Path(path).exists():
        return entries
    header = None
    seq_lines = []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if header:
                    entries[header] = "".join(seq_lines)
                raw = line[1:].strip()
                if "|" not in raw:
                    print(f"WARNING: skipping malformed FASTA header (expected 'ADC_NAME|CHAIN_TYPE'): {raw}",
                          file=sys.stderr)
                    header = None
                    seq_lines = []
                    continue
                adc_name, chain_type = raw.rsplit("|", 1)
                header = (adc_name.strip(), chain_type.strip().upper())
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        if header:
            entries[header] = "".join(seq_lines)
    return entries


def fetch_uniprot_fasta(accession, sleep_s=0.4):
    req = urllib.request.Request(
        UNIPROT_FASTA_URL.format(accession=accession),
        headers={"User-Agent": TOOL_NAME},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        text = resp.read().decode("utf-8")
    time.sleep(sleep_s)
    lines = text.strip().splitlines()
    seq = "".join(l for l in lines if not l.startswith(">"))
    return seq


def build_query_json(adc_name, antibody_chains, target_seq, target_label):
    """antibody_chains: dict with 'VH' and/or 'VL' keys -> sequence.

    Schema corrected against the actually-installed OpenFold3's real
    Pydantic model (openfold3/projects/of3_all_atom/config/
    inference_query_format.py) and its own example
    (examples/example_inference_inputs/query_multimer.json), discovered
    ONLY after a live --query-json dry run on the GPU instance rejected
    the original schema with 9 pydantic "extra_forbidden" errors (same
    bug, found first in Stage 5's build_stage5_benchmark.py -- ported
    the fix here too since both scripts shared the same wrong schema).
    Two real bugs: (1) chain_ids must be a LIST (e.g. ["H"]), not a bare
    string; (2) use_msas/use_main_msas/use_paired_msas do not exist on
    the per-chain Chain model AT ALL -- they are Query-level fields that
    already default to True, so they're dropped here rather than moved.
    """
    chains = []
    if "VH" in antibody_chains:
        chains.append({
            "molecule_type": "protein", "chain_ids": ["H"],
            "sequence": antibody_chains["VH"],
            "description": f"{adc_name} - heavy chain variable region (VH)",
        })
    if "VL" in antibody_chains:
        chains.append({
            "molecule_type": "protein", "chain_ids": ["L"],
            "sequence": antibody_chains["VL"],
            "description": f"{adc_name} - light chain variable region (VL)",
        })
    chains.append({
        "molecule_type": "protein", "chain_ids": ["T"],
        "sequence": target_seq,
        "description": f"{target_label} - target receptor (full UniProt sequence; "
                        f"trim to extracellular domain before running if full-length "
                        f"includes transmembrane/intracellular regions)",
    })
    query_name = slugify(adc_name)
    return query_name, {"queries": {query_name: {"chains": chains}}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", default=None,
                     help="FASTA file of antibody VH/VL sequences you've collected "
                          "(see docstring for header format). If omitted, every ADC "
                          "is reported as missing-sequence.")
    ap.add_argument("--in-dir", default=None)
    ap.add_argument("--out-dir", default=None)
    args = ap.parse_args()

    in_dir = find_input_dir(args.in_dir)
    out_dir = Path(args.out_dir) if args.out_dir else in_dir
    queries_dir = out_dir / "stage4_queries"
    queries_dir.mkdir(exist_ok=True, parents=True)

    if args.fasta and not Path(args.fasta).exists():
        print(f"ERROR: --fasta file not found: {args.fasta}", file=sys.stderr)
        sys.exit(1)

    antibody_seqs = parse_fasta(args.fasta)
    if not args.fasta:
        print("NOTE: no --fasta given. Every ADC will be listed as missing-sequence; "
              "this run will only report what's needed, not generate any query files.\n")

    with open(in_dir / "stage2_merged_candidates.csv") as f:
        candidates = list(csv.DictReader(f))
    with open(in_dir / "stage1_path1_structures.jsonl") as f:
        path1 = {json.loads(l)["target"]: json.loads(l) for l in f if l.strip()}

    pending = [r for r in candidates if r["decision"].startswith("INCLUDE — PENDING")]

    manifest_rows = []
    missing = []
    uniprot_cache = {}

    for row in pending:
        adc_name = row["adc_name"]
        target = row["target"]
        vh = antibody_seqs.get((adc_name, "VH"))
        vl = antibody_seqs.get((adc_name, "VL"))

        if not vh and not vl:
            missing.append(adc_name)
            manifest_rows.append({
                "adc_name": adc_name, "target": target, "chains_found": "none",
                "status": "MISSING — no VH/VL sequence supplied in --fasta",
            })
            continue

        chains_found = "+".join(c for c in ("VH", "VL") if (adc_name, c) in antibody_seqs)
        if not (vh and vl):
            manifest_rows.append({
                "adc_name": adc_name, "target": target, "chains_found": chains_found,
                "status": f"PARTIAL — only {chains_found} supplied; OpenFold3 query "
                           f"NOT generated (need both VH and VL for a realistic Fab:antigen complex)",
            })
            continue

        target_rec = path1.get(target, {})
        accession = target_rec.get("uniprot_accession")
        if accession not in uniprot_cache:
            try:
                uniprot_cache[accession] = fetch_uniprot_fasta(accession)
            except Exception as exc:
                uniprot_cache[accession] = None
                print(f"WARNING: could not fetch UniProt sequence for {accession} ({target}): {exc}",
                      file=sys.stderr)
        target_seq = uniprot_cache.get(accession)

        if not target_seq:
            manifest_rows.append({
                "adc_name": adc_name, "target": target, "chains_found": chains_found,
                "status": f"BLOCKED — antibody sequence present but target UniProt "
                           f"fetch failed for {accession}",
            })
            continue

        query_name, query_json = build_query_json(adc_name, {"VH": vh, "VL": vl}, target_seq, target)
        out_path = queries_dir / f"{query_name}.json"
        out_path.write_text(json.dumps(query_json, indent=2))
        manifest_rows.append({
            "adc_name": adc_name, "target": target, "chains_found": "VH+VL+target",
            "status": f"READY — wrote {out_path.name}",
        })
        print(f"[{adc_name}] -> {out_path}")

    csv_path = out_dir / "stage4_manifest.csv"
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["adc_name", "target", "chains_found", "status"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    md_path = out_dir / "stage4_missing_sequences.md"
    md_lines = [
        "# Stage 4 — ADCs still needing an antibody VH/VL sequence",
        "",
        f"{len(missing)} of {len(pending)} pending ADCs have no sequence supplied yet.",
        "These require a patent-literature search (USPTO full-text, Google Patents, "
        "WIPO PatentScope) for the antibody's variable-region sequence before an "
        "OpenFold3 query can be built for them.",
        "",
    ]
    for name in missing:
        md_lines.append(f"- {name}")
    md_path.write_text("\n".join(md_lines) + "\n")

    n_ready = sum(1 for r in manifest_rows if r["status"].startswith("READY"))
    print(f"\nWrote {csv_path}")
    print(f"Wrote {md_path}")
    print(f"Query files in: {queries_dir}")
    print(f"\nSummary: {n_ready} ready, {len(missing)} missing sequence, "
          f"{len(manifest_rows) - n_ready - len(missing)} partial/blocked (of {len(pending)} pending ADCs)")


if __name__ == "__main__":
    main()
