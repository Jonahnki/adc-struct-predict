#!/usr/bin/env python3
"""
Stage 2 — Merge and dataset assembly.

Reads the two Stage 1 outputs (structure-first Path 1, outcome-first
Path 2) and applies the LOCKED merge rule from protocol.md Section 2:
an entry survives only if it has BOTH a feasible structure path and
real outcome literature.

Key design decision, made explicit rather than silently assumed
-------------------------------------------------------------------
The unit of analysis is the ADC (a specific antibody + target pair),
not the target antigen. Several targets in this study are shared by
multiple ADCs (HER2: Kadcyla/Enhertu/A166; TROP2: Trodelvy/Datroway/
DB-1305; Nectin-4: Padcev/9MW2821; B7-H3: MHB088C/ABBV-155; Claudin18.2:
CMG901/IBI343). Stage 1's RCSB search found a solved structure for
*some* antibody against the target UniProt accession, but that is not
automatically a hit for a GIVEN ADC's own antibody. This script keeps
that distinction instead of collapsing it, by cross-referencing each
PDB entry's title against each ADC's own antibody/mAb name.

Input
-----
Reads the Stage 1 script's OWN output filenames directly — no renaming
needed. It looks for them, in order, in: (1) the directory passed via
--in-dir, (2) the current working directory, (3) the same directory as
this script. Required files:
    stage1_path1_structures.jsonl, stage1_path1_log.csv
    stage1_path2_results.jsonl, stage1_path2_log.csv

Run it from the same folder where you ran run_stage1_search.py (the
default), or pass --in-dir pointing at that folder:
    python3 build_stage2_merge.py
    python3 build_stage2_merge.py --in-dir /path/to/your/search/output

Output (written next to the input, or to --out-dir if given):
    stage2_merged_candidates.csv   one row per ADC, with structure
                                    status, outcome status, and the
                                    final include/exclude decision
                                    against the locked criteria
    stage2_merge_report.md         narrative summary + PRISMA counts

IMPORTANT: run this with `python3 build_stage2_merge.py`, not
`bash build_stage2_merge.py` — it is a Python script, and running it
with bash will try to execute this docstring as shell commands.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

REQUIRED_FILES = [
    "stage1_path1_structures.jsonl",
    "stage1_path1_log.csv",
    "stage1_path2_results.jsonl",
    "stage1_path2_log.csv",
]


def find_input_dir(explicit_dir: str | None) -> Path:
    """Search --in-dir (if given), then cwd, then this script's own
    directory, for all four required Stage 1 output files. Fails loudly
    and specifically rather than a bare FileNotFoundError, since a path
    mismatch between where Stage 1 wrote its output and where Stage 2
    looks for it is the single most likely failure mode here."""
    candidates = []
    if explicit_dir:
        candidates.append(Path(explicit_dir))
    candidates.append(Path.cwd())
    candidates.append(Path(__file__).parent)

    for d in candidates:
        if all((d / fname).exists() for fname in REQUIRED_FILES):
            return d

    # Nothing worked — report exactly what's missing where, so the next
    # step is obvious instead of a bare traceback.
    print("ERROR: could not find all four required Stage 1 output files.\n", file=sys.stderr)
    print("Required files:", file=sys.stderr)
    for fname in REQUIRED_FILES:
        print(f"  - {fname}", file=sys.stderr)
    print("\nChecked these directories:", file=sys.stderr)
    for d in candidates:
        present = [f for f in REQUIRED_FILES if (d / f).exists()]
        missing = [f for f in REQUIRED_FILES if not (d / f).exists()]
        print(f"  {d}", file=sys.stderr)
        print(f"    present: {present or '(none)'}", file=sys.stderr)
        print(f"    missing: {missing or '(none)'}", file=sys.stderr)
    print(
        "\nFix: run this script from the same folder where "
        "run_stage1_search.py wrote its output, or pass "
        "--in-dir /path/to/that/folder.",
        file=sys.stderr,
    )
    sys.exit(1)

# ---------------------------------------------------------------------------
# ADC-level enumeration, from protocol.md Section 3.1 (A: approved, B:
# clinical-stage). Each ADC maps to one of the 18 Stage-1 target labels,
# plus the antibody name(s)/synonyms to match against PDB entry titles.
# ---------------------------------------------------------------------------
ADCS = [
    dict(name="Gemtuzumab ozogamicin (Mylotarg)", target="CD33", status="approved",
         ab_synonyms=["gemtuzumab"]),
    dict(name="Brentuximab vedotin (Adcetris)", target="CD30", status="approved",
         ab_synonyms=["brentuximab", "sgn-35", "cac10"]),
    dict(name="Trastuzumab emtansine (Kadcyla)", target="HER2_ERBB2", status="approved",
         ab_synonyms=["trastuzumab"]),
    dict(name="Inotuzumab ozogamicin (Besponsa)", target="CD22", status="approved",
         ab_synonyms=["inotuzumab"]),
    dict(name="Polatuzumab vedotin (Polivy)", target="CD79b", status="approved",
         ab_synonyms=["polatuzumab"]),
    dict(name="Enfortumab vedotin (Padcev)", target="Nectin-4", status="approved",
         ab_synonyms=["enfortumab"]),
    dict(name="Trastuzumab deruxtecan (Enhertu)", target="HER2_ERBB2", status="approved",
         ab_synonyms=["trastuzumab"]),
    dict(name="Belantamab mafodotin (Blenrep)", target="BCMA", status="approved",
         ab_synonyms=["belantamab"]),
    dict(name="Loncastuximab tesirine (Zynlonta)", target="CD19", status="approved",
         ab_synonyms=["loncastuximab"]),
    dict(name="Tisotumab vedotin (Tivdak)", target="Tissue_Factor", status="approved",
         ab_synonyms=["tisotumab"]),
    dict(name="Sacituzumab govitecan (Trodelvy)", target="TROP2", status="approved",
         ab_synonyms=["sacituzumab"]),
    dict(name="Mirvetuximab soravtansine (Elahere)", target="FRalpha_FOLR1", status="approved",
         ab_synonyms=["mirvetuximab"]),
    dict(name="Datopotamab deruxtecan (Datroway)", target="TROP2", status="approved",
         ab_synonyms=["datopotamab"]),
    dict(name="Telisotuzumab vedotin (Emrelis)", target="cMet_MET", status="approved",
         ab_synonyms=["telisotuzumab"]),
    dict(name="Pivekimab sunirine-pvzy (Decnupaz)", target="CD123_IL3RA", status="approved",
         ab_synonyms=["pivekimab"]),
    dict(name="A166", target="HER2_ERBB2", status="clinical",
         ab_synonyms=["a166"]),
    dict(name="Patritumab deruxtecan (HER3-DXd)", target="HER3_ERBB3", status="clinical",
         ab_synonyms=["patritumab"]),
    dict(name="DB-1305", target="TROP2", status="clinical",
         ab_synonyms=["db-1305", "db1305"]),
    dict(name="9MW2821", target="Nectin-4", status="clinical",
         ab_synonyms=["9mw2821"]),
    dict(name="Mirzotamab clezutoclax (ABBV-155)", target="B7H3_CD276", status="clinical",
         ab_synonyms=["mirzotamab", "abbv-155"]),
    dict(name="SGN-B6A (sigvotatug vedotin)", target="ITGB6", status="clinical",
         ab_synonyms=["sigvotatug", "sgn-b6a"]),
    dict(name="MHB088C", target="B7H3_CD276", status="clinical",
         ab_synonyms=["mhb088c"]),
    dict(name="IBI343", target="Claudin18.2", status="clinical",
         ab_synonyms=["ibi343"]),
    dict(name="CMG901", target="Claudin18.2", status="clinical",
         ab_synonyms=["cmg901", "osemitamab"]),
    dict(name="Zocilurtatug pelitecan", target="DLL3", status="clinical",
         ab_synonyms=["zocilurtatug"]),
]

# Inclusion thresholds (locked, protocol.md Section 2): require at least
# one outcome-literature hit (locked OR desensitized PubMed/PMC query) and
# a feasible structure path. A target with zero combined outcome hits
# across BOTH query variants fails criterion 3 (Path 2 eligibility).
MIN_OUTCOME_HITS = 1


def load_path1(path):
    by_target = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            by_target[rec["target"]] = rec
    return by_target


def load_path2_log(path):
    by_target = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            by_target[row["target"]] = row
    return by_target


def antibody_matches_pdb_titles(ab_synonyms, entry_summaries):
    """Check whether any PDB entry title/summary names this ADC's own
    antibody (not just some other antibody against the same target)."""
    hits = []
    for entry in entry_summaries:
        title = (entry.get("title") or "").lower()
        for syn in ab_synonyms:
            if syn.lower() in title:
                hits.append(entry.get("pdb_id"))
                break
    return hits


def classify_structure_status(target_rec, ab_synonyms):
    """Returns (status_label, detail_string)."""
    if target_rec is None:
        return "NO_DATA", "target not found in Path 1 output"
    if target_rec.get("rcsb_error"):
        return "RCSB_ERROR", target_rec["rcsb_error"]

    hit_count = target_rec.get("rcsb_pdb_hit_count") or 0
    if hit_count == 0:
        return "AF3_REQUIRED", "0 solved complexes for this target at all"

    own_ab_hits = antibody_matches_pdb_titles(ab_synonyms, target_rec.get("rcsb_entry_summaries", []))
    if own_ab_hits:
        return "SOLVED_OWN_ANTIBODY", f"PDB {','.join(own_ab_hits)} matches this ADC's own antibody"

    sampled_ids = target_rec.get("rcsb_pdb_ids_sample", [])
    return "SOLVED_OFF_TARGET_ANTIBODY", (
        f"{hit_count} solved complex(es) exist for this target "
        f"(e.g. {','.join(sampled_ids[:3])}) but none matched this ADC's own antibody by name "
        f"in the top-3 summarized entries — AF3 still required for the ADC's own Fab, "
        f"though the off-target structure is a useful prior/validation case"
    )


def classify_outcome_status(path2_row):
    if path2_row is None:
        return "NO_DATA", "target not found in Path 2 output"
    locked = int(path2_row["locked_pubmed_count"] or 0) + int(path2_row["locked_pmc_count"] or 0)
    desens = int(path2_row["desensitized_pubmed_count"] or 0) + int(path2_row["desensitized_pmc_count"] or 0)
    flagged = path2_row.get("undercounting_flag") == "YES"

    if locked >= MIN_OUTCOME_HITS:
        return "LITERATURE_FOUND_LOCKED", f"{locked} combined locked-query hits"
    if desens >= MIN_OUTCOME_HITS:
        tag = "LITERATURE_FOUND_DESENSITIZED_ONLY"
        detail = f"0 locked hits, {desens} desensitized-query hits"
        if flagged:
            detail += " (undercounting flag raised — locked query likely too narrow for this target)"
        return tag, detail
    return "NO_LITERATURE_FOUND", "0 hits in both locked and desensitized queries"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", default=None,
                     help="Directory containing the stage1_path*.jsonl/.csv files "
                          "(default: search cwd, then this script's own directory).")
    ap.add_argument("--out-dir", default=None,
                     help="Directory to write stage2_*.csv/.md into (default: same as --in-dir).")
    args = ap.parse_args()

    in_dir = find_input_dir(args.in_dir)
    out_dir = Path(args.out_dir) if args.out_dir else in_dir
    print(f"Reading Stage 1 output from: {in_dir}")

    path1 = load_path1(in_dir / "stage1_path1_structures.jsonl")
    path2 = load_path2_log(in_dir / "stage1_path2_log.csv")

    rows = []
    for adc in ADCS:
        target = adc["target"]
        struct_status, struct_detail = classify_structure_status(path1.get(target), adc["ab_synonyms"])
        outcome_status, outcome_detail = classify_outcome_status(path2.get(target))

        # BUG FIX (caught on first run of this script): only a structure
        # solved for the ADC's OWN antibody is "ready now." A solved
        # complex for a DIFFERENT antibody against the same target
        # (SOLVED_OFF_TARGET_ANTIBODY) is NOT a usable structure for this
        # ADC's own descriptor extraction — it is a validation prior at
        # best. The first run of this script wrongly routed
        # SOLVED_OFF_TARGET_ANTIBODY straight to "ready," which would have
        # incorrectly marked 10 ADCs (including brentuximab/CD30, where
        # the only solved CD30 structure is an unrelated Fab_C1 complex)
        # as ready for descriptor extraction with no usable structure at
        # all. Fixed below: only SOLVED_OWN_ANTIBODY is ready; everything
        # else needing AF3 (whether because no solved structure exists at
        # all, or a solved structure exists only for a different
        # antibody) is PENDING, not ready — and still requires confirming
        # that ADC's own antibody sequence is public before AF3 is even
        # possible, which this script does not check.
        structure_ready_now = struct_status == "SOLVED_OWN_ANTIBODY"
        structure_pending = struct_status in ("AF3_REQUIRED", "SOLVED_OFF_TARGET_ANTIBODY", "RCSB_ERROR")
        outcome_ok = outcome_status in ("LITERATURE_FOUND_LOCKED", "LITERATURE_FOUND_DESENSITIZED_ONLY")

        if structure_ready_now and outcome_status == "LITERATURE_FOUND_LOCKED":
            decision = "INCLUDE — ready for descriptor extraction (Stage 3+)"
        elif (structure_ready_now or structure_pending) and outcome_ok:
            decision = "INCLUDE — PENDING (needs AF3 structure for this ADC's own antibody, and/or desensitized-query literature review, before descriptor extraction)"
        elif outcome_status == "NO_LITERATURE_FOUND":
            decision = "EXCLUDE — fails Path 2 criterion (no outcome literature found, locked or desensitized)"
        else:
            decision = "REVIEW MANUALLY — ambiguous combination"

        rows.append({
            "adc_name": adc["name"],
            "target": target,
            "clinical_status": adc["status"],
            "structure_status": struct_status,
            "structure_detail": struct_detail,
            "outcome_status": outcome_status,
            "outcome_detail": outcome_detail,
            "decision": decision,
        })

    out_csv = out_dir / "stage2_merged_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # Summary counts for the PRISMA-style report
    n_total = len(rows)
    n_include_ready = sum(1 for r in rows if r["decision"].startswith("INCLUDE — ready"))
    n_include_pending = sum(1 for r in rows if r["decision"].startswith("INCLUDE — PENDING"))
    n_exclude = sum(1 for r in rows if r["decision"].startswith("EXCLUDE"))
    n_review = sum(1 for r in rows if r["decision"].startswith("REVIEW"))

    report_lines = [
        "# Stage 2 — Merge report (generated from live Stage 1 output)",
        "",
        f"Total ADC candidates evaluated: **{n_total}** (15 approved + 10 clinical-stage, "
        f"mapped onto 18 unique targets per protocol.md §3.1)",
        "",
        f"- **Ready for Stage 3+ now:** {n_include_ready}",
        f"- **Include, pending one more check (AF3 own-antibody structure availability and/or desensitized-query literature review):** {n_include_pending}",
        f"- **Exclude (fails locked Path 1/Path 2 criteria as currently evidenced):** {n_exclude}",
        f"- **Needs manual review (ambiguous automatic classification):** {n_review}",
        "",
        "## Per-ADC decisions",
        "",
        "| ADC | Target | Structure status | Outcome status | Decision |",
        "|---|---|---|---|---|",
    ]
    for r in rows:
        report_lines.append(
            f"| {r['adc_name']} | {r['target']} | {r['structure_status']} | "
            f"{r['outcome_status']} | {r['decision']} |"
        )

    out_md = out_dir / "stage2_merge_report.md"
    out_md.write_text("\n".join(report_lines) + "\n")

    print(f"Wrote {out_csv}")
    print(f"Wrote {out_md}")
    print(f"\nSummary: {n_include_ready} ready, {n_include_pending} pending, "
          f"{n_exclude} excluded, {n_review} need manual review (of {n_total} ADCs)")


if __name__ == "__main__":
    main()
