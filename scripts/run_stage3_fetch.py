#!/usr/bin/env python3
"""
Stage 3 — Structure acquisition (solved).

Downloads solved antibody:antigen complex structures from RCSB PDB for
ADCs flagged in the Stage 2 merge, and logs each one with its PDB ID
and resolution — the actual Stage 3 deliverable per protocol.md's
pipeline table ("PDB files for solved-complex entries, logged with PDB
ID and resolution").

Two categories fetched, kept clearly separate (per discussion — this
is a deliberate scope decision, not scope creep):

  1. CONFIRMED (own-antibody) — the 3 ADCs Stage 2 marked
     SOLVED_OWN_ANTIBODY (Kadcyla, Enhertu, 9MW2821). For each, this
     script re-checks ALL of that target's RCSB hits (not just the
     top-3 Stage 1 summarized) and picks the BEST-RESOLUTION structure
     that still matches the ADC's own antibody by name — Stage 2 had
     only looked at the top-3 pre-summarized entries, so for HER2 this
     is expected to upgrade the pick from 6OGE (4.36 A) to a sharper
     trastuzumab-containing structure if one exists among all 14 hits.

  2. VALIDATION_PRIOR (off-target-antibody) — solved structures for a
     DIFFERENT antibody against the same target, for the 20 "pending"
     ADCs. These are NOT usable as that ADC's own structure (AF3 is
     still required for that), but are fetched now because Stage 5
     (AF3 validation benchmark) needs exactly this kind of structure
     as ground truth, and the RCSB round-trip is cheap to do once.
     Clearly labeled so Stage 4/5 never mistakes one for the ADC's own
     complex.

Requirements
------------
Python 3.9+, stdlib only.

Usage
-----
    python3 run_stage3_fetch.py --in-dir /path/to/stage2/output
    python3 run_stage3_fetch.py   # searches cwd, then this script's dir

Input (same discovery logic as build_stage2_merge.py)
--------------------------------------------------------
    stage2_merged_candidates.csv   (Stage 2 output)
    stage1_path1_structures.jsonl  (Stage 1 output — for full hit lists
                                     and PDB ID samples per target)

Output
------
    stage3_structures/<PDB_ID>.pdb     downloaded coordinate files
    stage3_acquisition_log.csv         PDB ID, resolution, category,
                                        ADC, target, title, download
                                        status, for every fetched entry
    stage3_acquisition_log.md          narrative summary
"""

import argparse
import csv
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

RCSB_DATA_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
RCSB_DOWNLOAD = "https://files.rcsb.org/download/{pdb_id}.pdb"
TOOL_NAME = "adc_structural_predictors_stage3_fetch"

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
    print("\nFix: run this from the folder containing those files, or pass --in-dir.", file=sys.stderr)
    sys.exit(1)


def http_get_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": TOOL_NAME})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))


def http_get_text(url):
    req = urllib.request.Request(url, headers={"User-Agent": TOOL_NAME})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8")


def load_path1_structures(path):
    by_target = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                rec = json.loads(line)
                by_target[rec["target"]] = rec
    return by_target


def load_stage2_candidates(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def get_full_hit_list_with_resolution(target_rec, sleep_s):
    """Stage 1 only summarized the top-3 hits per target. This re-fetches
    entry-level title/resolution for EVERY hit ID logged, not just the
    top 3, so the best-resolution own-antibody match can be found even
    if it wasn't in Stage 1's top-3 slice."""
    all_ids = target_rec.get("rcsb_pdb_ids_sample", [])
    results = []
    # Start from whatever Stage 1 already summarized (saves a re-fetch).
    already = {e["pdb_id"]: e for e in target_rec.get("rcsb_entry_summaries", []) if "title" in e}
    for pdb_id in all_ids:
        if pdb_id in already:
            results.append(already[pdb_id])
            continue
        try:
            data = http_get_json(RCSB_DATA_ENTRY.format(pdb_id=pdb_id))
            results.append({
                "pdb_id": pdb_id,
                "title": data.get("struct", {}).get("title"),
                "resolution_A": (data.get("rcsb_entry_info", {})
                                 .get("resolution_combined", [None])[0]),
            })
        except Exception as exc:
            results.append({"pdb_id": pdb_id, "title": None, "resolution_A": None, "error": str(exc)})
        time.sleep(sleep_s)
    return results


def pick_best_resolution_match(entries, ab_synonyms_lower):
    """Among entries, return the one matching an ADC's own antibody name
    with the lowest (best) numeric resolution; None if no name match."""
    matches = []
    for e in entries:
        title = (e.get("title") or "").lower()
        if any(syn in title for syn in ab_synonyms_lower):
            matches.append(e)
    if not matches:
        return None
    with_res = [m for m in matches if m.get("resolution_A") is not None]
    if with_res:
        return min(with_res, key=lambda m: m["resolution_A"])
    return matches[0]


def download_pdb_file(pdb_id, out_dir):
    out_path = out_dir / f"{pdb_id}.pdb"
    if out_path.exists():
        return str(out_path), None
    try:
        text = http_get_text(RCSB_DOWNLOAD.format(pdb_id=pdb_id))
        out_path.write_text(text)
        return str(out_path), None
    except urllib.error.HTTPError as exc:
        return None, f"HTTP {exc.code}"
    except Exception as exc:
        return None, str(exc)


# ADC antibody synonyms, same mapping used in build_stage2_merge.py —
# kept in sync intentionally; if that list changes there, change it here.
ADC_AB_SYNONYMS = {
    "Gemtuzumab ozogamicin (Mylotarg)": ["gemtuzumab"],
    "Brentuximab vedotin (Adcetris)": ["brentuximab", "sgn-35", "cac10"],
    "Trastuzumab emtansine (Kadcyla)": ["trastuzumab"],
    "Inotuzumab ozogamicin (Besponsa)": ["inotuzumab"],
    "Polatuzumab vedotin (Polivy)": ["polatuzumab"],
    "Enfortumab vedotin (Padcev)": ["enfortumab"],
    "Trastuzumab deruxtecan (Enhertu)": ["trastuzumab"],
    "Belantamab mafodotin (Blenrep)": ["belantamab"],
    "Loncastuximab tesirine (Zynlonta)": ["loncastuximab"],
    "Tisotumab vedotin (Tivdak)": ["tisotumab"],
    "Sacituzumab govitecan (Trodelvy)": ["sacituzumab"],
    "Mirvetuximab soravtansine (Elahere)": ["mirvetuximab"],
    "Datopotamab deruxtecan (Datroway)": ["datopotamab"],
    "Telisotuzumab vedotin (Emrelis)": ["telisotuzumab"],
    "Pivekimab sunirine-pvzy (Decnupaz)": ["pivekimab"],
    "A166": ["a166"],
    "Patritumab deruxtecan (HER3-DXd)": ["patritumab"],
    "DB-1305": ["db-1305", "db1305"],
    "9MW2821": ["9mw2821"],
    "Mirzotamab clezutoclax (ABBV-155)": ["mirzotamab", "abbv-155"],
    "SGN-B6A (sigvotatug vedotin)": ["sigvotatug", "sgn-b6a"],
    "MHB088C": ["mhb088c"],
    "IBI343": ["ibi343"],
    "CMG901": ["cmg901", "osemitamab"],
    "Zocilurtatug pelitecan": ["zocilurtatug"],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--sleep", type=float, default=0.4)
    args = ap.parse_args()

    in_dir = find_input_dir(args.in_dir)
    out_dir = Path(args.out_dir) if args.out_dir else in_dir
    structures_dir = out_dir / "stage3_structures"
    structures_dir.mkdir(exist_ok=True, parents=True)
    print(f"Reading Stage 1/2 output from: {in_dir}")
    print(f"Writing structures to: {structures_dir}")

    path1 = load_path1_structures(in_dir / "stage1_path1_structures.jsonl")
    candidates = load_stage2_candidates(in_dir / "stage2_merged_candidates.csv")

    log_rows = []
    fetched_pdb_ids = set()

    for row in candidates:
        adc_name = row["adc_name"]
        target = row["target"]
        struct_status = row["structure_status"]
        target_rec = path1.get(target)
        if target_rec is None:
            continue

        ab_synonyms = [s.lower() for s in ADC_AB_SYNONYMS.get(adc_name, [])]
        full_entries = get_full_hit_list_with_resolution(target_rec, args.sleep)

        if struct_status == "SOLVED_OWN_ANTIBODY":
            category = "CONFIRMED"
            best = pick_best_resolution_match(full_entries, ab_synonyms)
        elif struct_status == "SOLVED_OFF_TARGET_ANTIBODY":
            category = "VALIDATION_PRIOR"
            # Best-resolution entry overall for this target (NOT matched
            # to this ADC's antibody — that's the point of this category).
            with_res = [e for e in full_entries if e.get("resolution_A") is not None]
            best = min(with_res, key=lambda e: e["resolution_A"]) if with_res else (full_entries[0] if full_entries else None)
        else:
            continue  # AF3_REQUIRED with zero hits at all — nothing to fetch

        if best is None or not best.get("pdb_id"):
            log_rows.append({
                "adc_name": adc_name, "target": target, "category": category,
                "pdb_id": None, "resolution_A": None, "title": None,
                "download_path": None, "download_error": "no matching entry found",
            })
            continue

        pdb_id = best["pdb_id"]
        if pdb_id not in fetched_pdb_ids:
            path, err = download_pdb_file(pdb_id, structures_dir)
            fetched_pdb_ids.add(pdb_id)
            time.sleep(args.sleep)
        else:
            path, err = str(structures_dir / f"{pdb_id}.pdb"), None

        log_rows.append({
            "adc_name": adc_name, "target": target, "category": category,
            "pdb_id": pdb_id, "resolution_A": best.get("resolution_A"),
            "title": best.get("title"), "download_path": path, "download_error": err,
        })
        status = "ok" if err is None else f"ERROR: {err}"
        print(f"[{category}] {adc_name} ({target}) -> {pdb_id} "
              f"({best.get('resolution_A')} A): {status}")

    csv_path = out_dir / "stage3_acquisition_log.csv"
    with open(csv_path, "w", newline="") as f:
        fieldnames = ["adc_name", "target", "category", "pdb_id", "resolution_A",
                      "title", "download_path", "download_error"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(log_rows)

    n_confirmed = sum(1 for r in log_rows if r["category"] == "CONFIRMED" and r["download_error"] is None)
    n_prior = sum(1 for r in log_rows if r["category"] == "VALIDATION_PRIOR" and r["download_error"] is None)
    n_failed = sum(1 for r in log_rows if r["download_error"] is not None)

    md_path = out_dir / "stage3_acquisition_log.md"
    md_lines = [
        "# Stage 3 — Structure acquisition (solved)",
        "",
        f"- **CONFIRMED (own-antibody) structures downloaded:** {n_confirmed}",
        f"- **VALIDATION_PRIOR (off-target-antibody) structures downloaded:** {n_prior}",
        f"- **Failed/missing:** {n_failed}",
        "",
        "| ADC | Target | Category | PDB ID | Resolution (A) | Title |",
        "|---|---|---|---|---|---|",
    ]
    for r in log_rows:
        md_lines.append(
            f"| {r['adc_name']} | {r['target']} | {r['category']} | "
            f"{r['pdb_id'] or '-'} | {r['resolution_A'] or '-'} | {(r['title'] or '-')[:60]} |"
        )
    md_path.write_text("\n".join(md_lines) + "\n")

    print(f"\nWrote {csv_path}")
    print(f"Wrote {md_path}")
    print(f"PDB files in: {structures_dir}")
    print(f"\nSummary: {n_confirmed} confirmed, {n_prior} validation-prior, {n_failed} failed")


if __name__ == "__main__":
    main()
