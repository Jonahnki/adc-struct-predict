#!/usr/bin/env python3
"""
Stage 4 (sequence acquisition) — fetch real antibody VH/VL sequences
from ADCdb detail pages, by RAW HTTP + regex parsing of the actual
HTML — NOT by asking an LLM to transcribe/retype text it read off the
page.

Why this script exists
-----------------------
I (the assistant) cannot reliably extract long (300-500 character)
amino-acid sequences through the WebFetch tool: it enforces a ~125
character limit on verbatim quotes from fetched content, and even
chunked, under-limit requests route the text through a small helper
model that RE-TYPES what it read rather than copying bytes. For a
sequence feeding a structure prediction, a single silently dropped or
transposed residue is a real, undetectable risk. There is no API for
this data, so a scripted HTTP fetch + deterministic regex parse (no
LLM in the loop at all) is the only way to get byte-exact sequences
with a logged, reproducible provenance trail.

Run this on YOUR machine (not in the sandboxed assistant environment,
which is network-blocked to adcdb.idrblab.net). It fetches each
antibody's ADCdb detail page, extracts the Heavy/Light Chain Sequence
fields, and writes:

    sequences.fasta                 ready for build_openfold3_queries.py
    stage4_sequence_manifest.csv    adc_name, adcdb_id, chain, length,
                                     url, retrieved_at (UTC), status
    stage4_sequence_raw/<id>.html   the raw HTML saved verbatim, so the
                                     exact source document is archived
                                     and citable/re-checkable later —
                                     this IS your reproducibility record

Input
-----
A small lookup table below, ADCDB_IDS: {adc_name: adcdb_antibody_id}.
Only entries with a confirmed, unambiguous ADCdb ID are included.
Ambiguous/missing ones are listed in NEEDS_MANUAL_ID and reported, not
guessed.

Usage
-----
    python3 stage4_fetch_sequences.py
    python3 stage4_fetch_sequences.py --out-dir /path --sleep 1.0

Parsing strategy (robust to markup I have not been able to inspect
directly, since WebFetch only returns a markdown-converted view, not
raw HTML)
--------------------------------------------------------------------
Three strategies are tried in order for each chain label
("Heavy Chain Sequence", "Light Chain Sequence"); the first that
yields a plausible amino-acid string (>= MIN_SEQ_LEN, only valid
one-letter AA codes after whitespace stripping) wins:

  1. Drupal field pattern: a container whose visible label text
     matches the field name, followed (within a bounded window) by
     an element containing the sequence.
  2. HTML table row: <tr> containing a <td>/<th> with the label text,
     followed by a sibling <td> with the sequence.
  3. Loose fallback: the label text followed, within WINDOW_CHARS
     characters, by the longest contiguous run of valid amino-acid
     letters (and whitespace/newlines, which are stripped) at least
     MIN_SEQ_LEN long.

If none of the three finds a plausible sequence, the antibody/chain
is logged as FAILED_PARSE with the raw HTML still saved, so a human
can inspect it directly rather than the pipeline guessing.
"""

import argparse
import csv
import datetime as dt
import re
import sys
import time
import urllib.request
from pathlib import Path

ADCDB_DETAIL_URL = "https://adcdb.idrblab.net/data/antibody/details/{adcdb_id}"
TOOL_NAME = "adc_structural_predictors_stage4_sequence_fetch/1.0"

MIN_SEQ_LEN = 80
WINDOW_CHARS = 4000
VALID_AA = set("ACDEFGHIKLMNPQRSTVWYX")  # X = unknown residue, kept rare

# IMGT-documented mature-chain N-terminal motifs (immunoglobulin
# framework-1 germline starts), one list per germline family so the
# detector covers the real diversity of human/humanized V-gene usage
# rather than a few antibodies I happened to see first. This is a
# detection aid, not a guaranteed-exhaustive germline list -- a
# sequence that matches on the FIRST try (no leader) is left
# untouched, and every strip is flagged "VERIFY BY EYE" in the
# manifest rather than treated as silently final.
#
# VH (heavy chain framework 1): human IGHV1-7 family germline starts,
# PLUS common murine/chimeric starts -- Stage 5's benchmark work on
# this same pipeline's own structures (RCSB 7URX) found a real murine
# Fab starting "EVKL...", which a human-only list missed entirely.
# Ported here for the same reason: these 17 antibodies span both
# fully-human and earlier-generation murine/chimeric constructs, and
# there's no reason to assume ADCdb only contains human germlines.
VH_MOTIFS = ["EVQL", "QVQL", "QVTL", "QITL", "QMQL", "QLQL", "EVTL", "EVML", "QAQL", "QEQL",
             "EVKL", "DVQL", "QIQL", "EVLL"]  # murine/chimeric FR1 starts
# VK (kappa light chain framework 1): full documented human IGKV1-7
# subgroup starts. Stage 5 found real data needing DVQ and DIE, which
# an earlier, narrower list (DIQ/DIVM/DIVL only) missed -- same risk
# applies here with a fresh batch of 17 antibodies not yet inspected.
VK_MOTIFS = ["DIQ", "DIE", "DIV", "DVV", "DVQ", "DVL", "EIV", "ETT", "AIQ", "AIR"]
# VL (lambda light chain framework 1): human IGLV1-11 subgroup starts.
VL_MOTIFS = ["QSVLTQ", "QSALTQ", "QAVVTQ", "QPVLTQ", "SYELTQ", "QTVVTQ",
             "NFMLTQ", "SSELTQ", "QAGLTQ", "SYVLTQ", "QLTQPP"]
MATURE_CHAIN_MOTIFS = VH_MOTIFS + VK_MOTIFS + VL_MOTIFS
MAX_SIGNAL_LEN = 30  # typical Ig signal peptides are ~18-25 aa; 30 is a safe upper bound

# Epitope-tag-aware leader stripping, ported from Stage 5's
# build_stage5_benchmark.py (classify_chain / _strip_known_tag_prefix),
# where it was built to fix RCSB 7XQ8's light chain: a COMPOUND
# construct -- signal peptide (22aa) + FLAG tag (8aa, DYKDDDDK) +
# GS-linker (10aa), 40 residues total before the real motif, beyond
# what the plain signal-peptide window (MAX_SIGNAL_LEN=30) can safely
# cover without weakening its false-positive guard for everyone else.
# A fixed tag sequence is unambiguous regardless of how deep it sits,
# so it gets its own high-confidence pre-pass instead of stretching
# the generic heuristic. Ported here because SGN-B6A's heavy chain
# came back UNRECOGNIZED_N_TERMINUS on the first full run -- this was
# the disclosed, anticipated gap, not a new problem.
KNOWN_EPITOPE_TAGS = {
    "DYKDDDDK": "FLAG",
    "YPYDVPDYA": "HA",
    "EQKLISEEDL": "Myc",
}
POST_TAG_LINKER_MAX_LEN = 15


def _strip_known_tag_prefix(seq):
    """If a known epitope tag is found within a plausible leading
    region (allowing room for a signal peptide before it), return
    (seq_with_tag_removed, 'TAG_NAME tag at offset N (+len aa)').
    Otherwise (seq, None) unchanged. See KNOWN_EPITOPE_TAGS comment
    above for why this needs no hydrophobicity/length gate of its own."""
    search_region = seq[:MAX_SIGNAL_LEN + 15]
    for tag_seq, tag_name in KNOWN_EPITOPE_TAGS.items():
        idx = search_region.find(tag_seq)
        if idx == -1:
            continue
        after_tag = idx + len(tag_seq)
        return seq[after_tag:], f"{tag_name} tag at offset {idx} (+{len(tag_seq)} aa)"
    return seq, None

# -----------------------------------------------------------------
# Confirmed, unambiguous ADCdb antibody-detail IDs.
# Fill in / correct against your own ADCdb lookups before running —
# these are the ones identified so far in this pipeline run.
# -----------------------------------------------------------------
ADCDB_IDS = {
    "Gemtuzumab ozogamicin (Mylotarg)": "ANI0AZCDK",
    "Inotuzumab ozogamicin (Besponsa)": "ANI0RLBTI",
    "Belantamab mafodotin (Blenrep)": "ANI0MSWWH",
    # Below: the 17 found by following each ADC's own ADCdb page to
    # its linked antibody-detail page (not guessed from search
    # snippets) -- this resolved every prior ambiguous/ID-not-found
    # case, including two genuine traps:
    #  - CMG901 is NOT osemitamab/TST001 -- it's a distinct, unrelated
    #    anti-Claudin18.2 ADC called Sonesitatug vedotin (synonyms:
    #    CMG901, AZD0901, KYM901). The earlier assumption that CMG901
    #    and osemitamab/IBI343 shared an antibody was wrong; they only
    #    happened to share a Stage 3 PDB structure by target, not identity.
    #  - SGN-B6A's antibody is Sigvotatug (ANTI0LULWQ), confirmed via
    #    its own ADC page; a same-named-sounding candidate (ANI0XVENZ)
    #    found via plain search was a DIFFERENT, unrelated antibody.
    "Brentuximab vedotin (Adcetris)": "ANI0HIDZC",
    "Polatuzumab vedotin (Polivy)": "ANI0WTRRK",
    "Enfortumab vedotin (Padcev)": "ANI0LTVSQ",
    "Loncastuximab tesirine (Zynlonta)": "ANI0AWZRF",
    "Tisotumab vedotin (Tivdak)": "ANI0CBQNQ",
    "Sacituzumab govitecan (Trodelvy)": "ANI0INHAA",
    "Mirvetuximab soravtansine (Elahere)": "ANI0VPFFS",
    "Datopotamab deruxtecan (Datroway)": "ANI0WKJOW",
    "Telisotuzumab vedotin (Emrelis)": "ANI0WHSDZ",
    "Pivekimab sunirine-pvzy (Decnupaz)": "ANI0VBGKZ",
    "A166": "ANI0FIZAK",
    "Patritumab deruxtecan (HER3-DXd)": "ANI0GBIAA",
    "DB-1305": "ANTI0SFTSA",
    "Mirzotamab clezutoclax (ABBV-155)": "ANI0APTHX",
    "SGN-B6A (sigvotatug vedotin)": "ANTI0LULWQ",
    "CMG901": "ANI0QYT006",  # antibody name: Sonesitatug (see note above)
}

# All prior NEEDS_MANUAL_ID entries have now been resolved above.
# Kept as an empty list (not deleted) so main()'s loop structure
# doesn't need changing, and so a future antibody that DOES come back
# ambiguous has an obvious place to go.
NEEDS_MANUAL_ID = []

# -----------------------------------------------------------------
# CONFIRMED DATA-AVAILABILITY EXCLUSION (not a parser bug) -- same
# category as Stage 5's 9CZD exclusion.
#
# MHB088C (ANTI0YZPYM, Anti-B7H3 antibody) and IBI343 (ANI0BXEGD,
# Anti-CLDN18.2 humanized IgG1) both have a real, correctly-identified
# ADCdb antibody-detail page -- confirmed by page title, antibody
# name, antigen name, and surrounding clinical-trial content all
# resolving correctly -- but the page's own
# "Click to Show/Hide the Sequence Information of This Antibody"
# section is EMPTY: that toggle row is immediately followed by the
# next, unrelated section with no sequence rows in between, in both
# files. Verified directly against the raw HTML (grep for "chain"/
# "sequence" near that toggle returns nothing), not inferred. This
# means the failure was a genuine upstream data gap, not a markup
# difference a smarter regex could have caught -- there is nothing on
# the page to parse.
#
# Decision (mirrors 9CZD in Stage 5): exclude rather than chase the
# sequence through a second, differently-verified source (UniProt,
# patent sequence listing) for just these two of twenty antibodies,
# which would mix two different provenance/verification standards
# into one manifest. Document the exclusion in the manuscript's
# methods/PRISMA notes alongside 9CZD's.
#
# The page is still fetched once (below) so the empty-sequence-section
# HTML itself is archived as the evidence for this exclusion, exactly
# like every other antibody's raw HTML is archived -- this is a
# logged, re-checkable finding, not a silent drop.
EXCLUDED_NO_SEQUENCE_DATA = {
    "MHB088C": ("ANTI0YZPYM", "Anti-B7H3 antibody — ADCdb sequence section present but empty"),
    "IBI343": ("ANI0BXEGD", "Anti-CLDN18.2 humanized IgG1 — ADCdb sequence section present but empty"),
}

CHAIN_LABELS = {
    "VH": "Heavy Chain Sequence",
    "VL": "Light Chain Sequence",
}


def fetch_raw_html(url, timeout=30, retries=3, backoff=2.0):
    """Fetch a URL's raw HTML, retrying on transient network errors.

    A166 (ANI0FIZAK) failed with a plain socket read timeout on the
    first full run of all 20 antibodies -- nothing wrong with the
    page or the parser, just a slow/dropped response somewhere on the
    path. A single 30s timeout with no retry turns one flaky request
    into a permanent FETCH_FAILED, so retry with exponential backoff
    before giving up. Still raises on the last attempt so a genuinely
    broken URL (bad ID, site down) is reported, not silently retried
    forever.
    """
    last_exc = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": TOOL_NAME})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
            # Try common encodings; fall back to latin-1 which never raises.
            for enc in ("utf-8", "latin-1"):
                try:
                    return raw.decode(enc)
                except UnicodeDecodeError:
                    continue
            return raw.decode("latin-1", errors="replace")
        except Exception as exc:
            last_exc = exc
            if attempt < retries:
                wait = backoff * attempt
                print(f"  fetch attempt {attempt}/{retries} failed ({exc}); retrying in {wait:.0f}s",
                      file=sys.stderr)
                time.sleep(wait)
    raise last_exc


def _clean_candidate(text):
    """Strip whitespace/newlines and HTML tags; return None if not a
    plausible amino-acid sequence."""
    # Drop any HTML tags that leaked into the candidate window.
    no_tags = re.sub(r"<[^>]+>", "", text)
    # Collapse all whitespace (sequences are often line-wrapped).
    compact = re.sub(r"\s+", "", no_tags).upper()
    if len(compact) < MIN_SEQ_LEN:
        return None
    if not all(c in VALID_AA for c in compact):
        return None
    # 'X' (unknown residue) is valid but should be rare in a real
    # sequence. A long run that is mostly/entirely 'X' is HTML filler
    # or unrelated noise that happens to pass the character-set
    # check, not a real antibody sequence — reject it.
    if compact.count("X") / len(compact) > 0.05:
        return None
    return compact


def strip_signal_peptide(seq):
    """Detect and strip a likely N-terminal signal (leader) peptide.

    ADCdb is inconsistent about whether it reports the full
    prepro-protein (signal peptide + mature chain) or just the mature
    chain — confirmed empirically: Inotuzumab's VH/VL came back with
    leaders (MDFGFSLVFLALILKGVQC..., MKLPVRLLVLLLFWIPASRG...) while
    Gemtuzumab/Belantamab's did not, for the same database, same
    extraction logic. A signal peptide left in place would get folded
    by OpenFold3 as if it were part of the real Fab, corrupting the
    prediction and everything downstream in descriptor extraction.

    Detection: if the sequence does NOT already start with a known
    mature-chain motif (see MATURE_CHAIN_MOTIFS), search for the
    first occurrence of one of those motifs within the first
    MAX_SIGNAL_LEN residues and, if found, treat everything before it
    as the signal peptide and strip it. If no motif is found that
    early, the sequence is returned unchanged and flagged
    "UNRECOGNIZED_N_TERMINUS" — never silently guessed — since at that
    point a human should look at it directly (it could be a genuinely
    unusual mature start, a parsing error, or a non-antibody
    contaminant field).

    Returns (possibly-stripped sequence, note) where note is "" if
    untouched, else a short description of what happened.
    """
    for motif in MATURE_CHAIN_MOTIFS:
        if seq.startswith(motif):
            return seq, ""

    # Pre-pass: a known epitope tag (FLAG/HA/Myc) is a fixed,
    # unambiguous sequence -- if found, strip it (and anything before
    # it) first, so a compound signal-peptide+tag+linker construct
    # doesn't need to fit inside the plain signal-peptide window below.
    after_tag_seq, tag_desc = _strip_known_tag_prefix(seq)
    search_base = after_tag_seq if tag_desc else seq
    search_window = search_base[:MAX_SIGNAL_LEN + 10]

    if tag_desc:
        # Residues between the tag and the real motif are a LINKER,
        # not a signal peptide -- accept on length alone
        # (POST_TAG_LINKER_MAX_LEN), same logic as Stage 5's Pass 0.
        for motif in MATURE_CHAIN_MOTIFS:
            idx = search_window.find(motif)
            if idx != -1 and idx <= POST_TAG_LINKER_MAX_LEN:
                leader_len = (len(seq) - len(search_base)) + idx
                stripped = search_base[idx:]
                note = (f"STRIPPED_SIGNAL_PEPTIDE: removed {leader_len} aa leader "
                        f"before mature-chain motif '{motif}' (stripped {tag_desc}"
                        + (f" + {idx} aa linker" if idx else "") + ") — VERIFY BY EYE")
                return stripped, note
        # Tag matched but no motif found shortly after it -- fall
        # through to the ordinary window search below rather than
        # giving up, in case the linker is just longer than expected.

    best_idx = None
    best_motif = None
    for motif in MATURE_CHAIN_MOTIFS:
        idx = search_window.find(motif)
        if idx != -1 and idx <= MAX_SIGNAL_LEN and (best_idx is None or idx < best_idx):
            best_idx = idx
            best_motif = motif

    if best_idx is not None and best_idx > 0:
        leader = search_base[:best_idx]
        stripped = search_base[best_idx:]
        total_leader_len = (len(seq) - len(search_base)) + best_idx
        tag_note = f" (stripped {tag_desc})" if tag_desc else ""
        return stripped, (f"STRIPPED_SIGNAL_PEPTIDE: removed {total_leader_len} aa leader "
                           f"('{leader}'{tag_note}) before mature-chain motif '{best_motif}' — VERIFY BY EYE")

    return seq, "UNRECOGNIZED_N_TERMINUS: does not start with a known mature-chain motif " \
                "and no such motif found in the first residues — INSPECT BY HAND before using"


def extract_sequence(html, label):
    """Try three strategies in order; return (sequence, strategy_name)
    or (None, None)."""
    label_re = re.escape(label)

    # Strategy 1: Drupal field pattern — label inside a "field-label"
    # style element, sequence inside a nearby "field-item"/"field-content".
    m = re.search(
        rf"{label_re}.*?field[-_]?(?:item|content)[^>]*>(.*?)</div>",
        html, re.IGNORECASE | re.DOTALL,
    )
    if m:
        seq = _clean_candidate(m.group(1))
        if seq:
            return seq, "drupal_field"

    # Strategy 2: HTML table row — <td>Label</td> ... <td>SEQUENCE</td>
    m = re.search(
        rf"<t[dh][^>]*>\s*{label_re}\s*</t[dh]>\s*<td[^>]*>(.*?)</td>",
        html, re.IGNORECASE | re.DOTALL,
    )
    if m:
        seq = _clean_candidate(m.group(1))
        if seq:
            return seq, "html_table_row"

    # Strategy 3: loose fallback — longest amino-acid-only run within
    # WINDOW_CHARS characters after the label text.
    idx = html.find(label)
    label_len = len(label)
    if idx == -1:
        # try case-insensitive
        m_label = re.search(label_re, html, re.IGNORECASE)
        idx = m_label.start() if m_label else -1
        label_len = (m_label.end() - m_label.start()) if m_label else 0
    if idx != -1:
        # Start the window AFTER the label text itself, so the label's
        # own letters (e.g. "Heavy" contains valid-AA-looking letters
        # H,E,A,V,Y) can never be swept into the candidate sequence.
        window = html[idx + label_len: idx + label_len + WINDOW_CHARS]
        window_no_tags = re.sub(r"<[^>]+>", " ", window)
        best = None
        for run in re.finditer(r"[A-Za-z\s]{%d,}" % MIN_SEQ_LEN, window_no_tags):
            seq = _clean_candidate(run.group(0))
            if seq and (best is None or len(seq) > len(best)):
                best = seq
        if best:
            return best, "loose_fallback"

    return None, None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--sleep", type=float, default=0.75, help="seconds between HTTP requests (politeness delay)")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(exist_ok=True, parents=True)
    raw_dir = out_dir / "stage4_sequence_raw"
    raw_dir.mkdir(exist_ok=True, parents=True)

    manifest_rows = []
    fasta_entries = []

    for adc_name, adcdb_id in ADCDB_IDS.items():
        url = ADCDB_DETAIL_URL.format(adcdb_id=adcdb_id)
        print(f"[{adc_name}] fetching {url}")
        try:
            html = fetch_raw_html(url)
        except Exception as exc:
            print(f"  ERROR fetching page: {exc}", file=sys.stderr)
            for chain in ("VH", "VL"):
                manifest_rows.append({
                    "adc_name": adc_name, "adcdb_id": adcdb_id, "chain": chain,
                    "length": "", "url": url, "retrieved_at_utc": "",
                    "status": f"FETCH_FAILED: {exc}",
                })
            continue

        raw_path = raw_dir / f"{adcdb_id}.html"
        raw_path.write_text(html, encoding="utf-8", errors="replace")
        retrieved_at = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")

        for chain, label in CHAIN_LABELS.items():
            seq, strategy = extract_sequence(html, label)
            if seq:
                raw_len = len(seq)
                seq, signal_note = strip_signal_peptide(seq)
                fasta_entries.append((adc_name, chain, seq))
                status = f"OK ({strategy}); raw HTML saved to {raw_path.name}"
                if signal_note:
                    status += f" | {signal_note}"
                manifest_rows.append({
                    "adc_name": adc_name, "adcdb_id": adcdb_id, "chain": chain,
                    "length": len(seq), "url": url, "retrieved_at_utc": retrieved_at,
                    "status": status,
                })
                if signal_note.startswith("STRIPPED"):
                    print(f"  {chain}: {raw_len} aa fetched -> {len(seq)} aa after stripping "
                          f"signal peptide via {strategy} — VERIFY: {signal_note}")
                elif signal_note.startswith("UNRECOGNIZED"):
                    print(f"  {chain}: {len(seq)} aa via {strategy} — WARNING: {signal_note}")
                else:
                    print(f"  {chain}: {len(seq)} aa via {strategy}")
            else:
                manifest_rows.append({
                    "adc_name": adc_name, "adcdb_id": adcdb_id, "chain": chain,
                    "length": "", "url": url, "retrieved_at_utc": retrieved_at,
                    "status": f"FAILED_PARSE — inspect {raw_path.name} by hand",
                })
                print(f"  {chain}: PARSE FAILED — see {raw_path}", file=sys.stderr)

        time.sleep(args.sleep)

    # Confirmed data-availability exclusions (see EXCLUDED_NO_SEQUENCE_DATA
    # comment above): still fetch and archive the page -- the empty
    # sequence section IS the evidence for the exclusion -- but log it
    # distinctly from FAILED_PARSE, which would wrongly imply a fixable
    # parser bug rather than a genuine upstream data gap.
    for adc_name, (adcdb_id, reason) in EXCLUDED_NO_SEQUENCE_DATA.items():
        url = ADCDB_DETAIL_URL.format(adcdb_id=adcdb_id)
        print(f"[{adc_name}] EXCLUDED (confirmed no sequence data) — fetching {url} for the record")
        try:
            html = fetch_raw_html(url)
            raw_path = raw_dir / f"{adcdb_id}.html"
            raw_path.write_text(html, encoding="utf-8", errors="replace")
            retrieved_at = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
            archive_note = f"; raw HTML (empty sequence section) saved to {raw_path.name}"
        except Exception as exc:
            print(f"  (could not re-fetch for archival: {exc})", file=sys.stderr)
            retrieved_at = ""
            archive_note = ""
        for chain in ("VH", "VL"):
            manifest_rows.append({
                "adc_name": adc_name, "adcdb_id": adcdb_id, "chain": chain,
                "length": "", "url": url, "retrieved_at_utc": retrieved_at,
                "status": f"EXCLUDED_NO_SEQUENCE_DATA: {reason}{archive_note} — "
                          f"ADCdb's own sequence section is empty for this entry, "
                          f"confirmed by inspecting the raw HTML directly (not a parser "
                          f"failure); excluded from this analysis, same as Stage 5's 9CZD",
            })
            print(f"  {chain}: EXCLUDED — {reason}")
        time.sleep(args.sleep)

    for adc_name in NEEDS_MANUAL_ID:
        for chain in ("VH", "VL"):
            manifest_rows.append({
                "adc_name": adc_name, "adcdb_id": "", "chain": chain,
                "length": "", "url": "", "retrieved_at_utc": "",
                "status": "NEEDS_MANUAL_ID — ambiguous or missing ADCdb entry; "
                          "resolve by hand (check IMGT mAb-DB or patent sequence listing)",
            })

    fasta_path = out_dir / "sequences.fasta"
    with open(fasta_path, "w") as f:
        for adc_name, chain, seq in fasta_entries:
            f.write(f">{adc_name}|{chain}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")

    manifest_path = out_dir / "stage4_sequence_manifest.csv"
    with open(manifest_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["adc_name", "adcdb_id", "chain", "length", "url", "retrieved_at_utc", "status"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    n_ok = sum(1 for r in manifest_rows if r["status"].startswith("OK"))
    n_excluded = sum(1 for r in manifest_rows if r["status"].startswith("EXCLUDED_NO_SEQUENCE_DATA"))
    n_failed = len(manifest_rows) - n_ok - n_excluded
    total_antibodies = len(ADCDB_IDS) + len(EXCLUDED_NO_SEQUENCE_DATA) + len(NEEDS_MANUAL_ID)
    print(f"\nWrote {fasta_path} ({len(fasta_entries)} sequences)")
    print(f"Wrote {manifest_path}")
    print(f"Raw HTML archived in {raw_dir}/")
    print(f"\nSummary: {n_ok} chains OK, {n_excluded} excluded (confirmed no sequence data), "
          f"{n_failed} failed/needs-manual-id "
          f"(of {len(manifest_rows)} chain-slots across {total_antibodies} antibodies)")


if __name__ == "__main__":
    main()
