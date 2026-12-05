#!/usr/bin/env python3
"""
Stage 8 — Outcome data linkage.

Merges the structural descriptors from Stage 7 with clinical/efficacy
outcome data extracted from literature (Stage 1/2 search results).

The outcome data needed for the regression analyses:
  - Internalization rate/efficiency (primary endpoint, Stage 9)
  - DAR retention / payload stability (secondary endpoint, Stage 10)

This script links descriptors to outcomes by ADC name, producing the
final analysis-ready dataset.

Requirements:
    pip install pandas

Usage:
    python3 run_stage8_outcome_linkage.py \
        --descriptors stage7_descriptors.csv \
        --merged-candidates stage2_merged_candidates.csv \
        --outcome-data outcome_data.csv

    If --outcome-data is not provided, the script will generate a
    template CSV for manual literature extraction.

Output:
    stage8_analysis_dataset.csv    — merged descriptor + outcome data
    stage8_outcome_template.csv    — (if no outcome file) template to fill
"""

import argparse
import csv
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: requires pandas. Install with: pip install pandas")


def normalize_adc_name(name):
    """Normalize ADC names for matching across different sources."""
    name = name.lower().strip()
    # Remove parenthetical trade names
    import re
    name = re.sub(r'\s*\([^)]*\)\s*', ' ', name)
    # Remove extra whitespace
    name = re.sub(r'\s+', ' ', name).strip()
    # Convert underscores/hyphens
    name = name.replace("_", " ").replace("-", " ")
    return name


def build_name_lookup(names):
    """Build a dict mapping normalized names to original names."""
    lookup = {}
    for name in names:
        norm = normalize_adc_name(name)
        lookup[norm] = name
        # Also index individual words for fuzzy matching
        words = norm.split()
        if words:
            lookup[words[0]] = name  # first word (usually the antibody name)
    return lookup


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--descriptors", default="stage7_descriptors.csv")
    ap.add_argument("--merged-candidates", default="stage2_merged_candidates.csv")
    ap.add_argument("--outcome-data", default=None,
                    help="CSV with outcome data (internalization rate, DAR retention)")
    ap.add_argument("--out", default="stage8_analysis_dataset.csv")
    args = ap.parse_args()

    print("=" * 60)
    print("STAGE 8 — Outcome Data Linkage")
    print("=" * 60)

    # ── Load descriptors ──────────────────────────────────────────
    print("\n[1/3] Loading structural descriptors...")
    desc_df = pd.read_csv(args.descriptors)
    print(f"  {len(desc_df)} rows from {args.descriptors}")
    print(f"  Sources: {desc_df['source'].value_counts().to_dict()}")

    # Focus on predicted ADC structures (not benchmark deposited/predicted)
    adc_desc = desc_df[desc_df["source"] == "predicted_OF3"].copy()
    bench_desc = desc_df[desc_df["source"] != "predicted_OF3"].copy()
    print(f"  ADC predictions: {len(adc_desc)}")
    print(f"  Benchmark structures: {len(bench_desc)}")

    # ── Load merged candidates (for target + clinical status) ─────
    print("\n[2/3] Loading merged candidates for metadata...")
    merged_df = pd.read_csv(args.merged_candidates)
    print(f"  {len(merged_df)} candidates from {args.merged_candidates}")

    # Build lookup from normalized ADC name in descriptors to merged data
    # The descriptor adc_names are like "brentuximab_vedotin_adcetris"
    # The merged names are like "Brentuximab vedotin (Adcetris)"
    merged_lookup = {}
    for _, row in merged_df.iterrows():
        norm = normalize_adc_name(row["adc_name"])
        merged_lookup[norm] = row

    # Match and merge metadata
    metadata_cols = ["target", "clinical_status", "outcome_status", "outcome_detail"]
    for col in metadata_cols:
        adc_desc[col] = ""

    matched = 0
    for idx, row in adc_desc.iterrows():
        adc_norm = normalize_adc_name(row["adc_name"])
        # Try exact match first
        best_match = None
        for merged_norm, merged_row in merged_lookup.items():
            if adc_norm == merged_norm:
                best_match = merged_row
                break
            # Fuzzy: check if all words in adc_norm appear in merged_norm or vice versa
            adc_words = set(adc_norm.split())
            merged_words = set(merged_norm.split())
            if adc_words & merged_words and len(adc_words & merged_words) >= 2:
                best_match = merged_row
                break

        if best_match is not None:
            for col in metadata_cols:
                adc_desc.at[idx, col] = best_match.get(col, "")
            matched += 1

    print(f"  Matched {matched}/{len(adc_desc)} ADCs to merged candidates")

    # ── Outcome data ──────────────────────────────────────────────
    print("\n[3/3] Linking outcome data...")

    if args.outcome_data and Path(args.outcome_data).exists():
        outcome_df = pd.read_csv(args.outcome_data)
        print(f"  Loaded {len(outcome_df)} outcome entries from {args.outcome_data}")

        # Merge by ADC name
        outcome_df["adc_name_norm"] = outcome_df["adc_name"].apply(normalize_adc_name)
        adc_desc["adc_name_norm"] = adc_desc["adc_name"].apply(normalize_adc_name)

        analysis_df = adc_desc.merge(outcome_df, on="adc_name_norm", how="left",
                                      suffixes=("", "_outcome"))
        analysis_df.drop(columns=["adc_name_norm"], inplace=True)
        if "adc_name_outcome" in analysis_df.columns:
            analysis_df.drop(columns=["adc_name_outcome"], inplace=True)

    else:
        print("  No outcome data file provided — generating template...")
        analysis_df = adc_desc.copy()

        # Generate outcome template for manual filling
        template_path = Path(args.out).parent / "stage8_outcome_template.csv"
        template_rows = []
        for _, row in adc_desc.iterrows():
            template_rows.append({
                "adc_name": row["adc_name"],
                "target": row.get("target", ""),
                "clinical_status": row.get("clinical_status", ""),
                "internalization_rate_pct": "",
                "internalization_assay": "",
                "internalization_cell_line": "",
                "internalization_reference": "",
                "dar_retention_pct": "",
                "dar_retention_timepoint_h": "",
                "dar_retention_reference": "",
                "ic50_nM": "",
                "ic50_cell_line": "",
                "ic50_reference": "",
            })
        template_df = pd.DataFrame(template_rows)
        template_df.to_csv(template_path, index=False)
        print(f"\n  *** TEMPLATE GENERATED: {template_path} ***")
        print(f"  Fill in the outcome columns from literature, then re-run with:")
        print(f"    python3 run_stage8_outcome_linkage.py --outcome-data {template_path}")

    # ── Write analysis dataset ────────────────────────────────────
    out_path = Path(args.out)
    analysis_df.to_csv(out_path, index=False)

    # Also write benchmark descriptors separately
    bench_path = out_path.parent / "stage8_benchmark_descriptors.csv"
    bench_desc.to_csv(bench_path, index=False)

    print(f"\n{'=' * 60}")
    print(f"STAGE 8 SUMMARY")
    print(f"{'=' * 60}")
    print(f"  ADCs in analysis dataset:    {len(analysis_df)}")
    print(f"  Benchmark structures saved:  {len(bench_desc)}")
    has_outcome = False
    if "internalization_rate_pct" in analysis_df.columns:
        filled = analysis_df["internalization_rate_pct"].notna().sum()
        print(f"  With internalization data:   {filled}/{len(analysis_df)}")
        has_outcome = filled > 0
    if not has_outcome:
        print(f"\n  ⚠ No outcome data linked yet — fill the template and re-run")
    print(f"\n  Outputs:")
    print(f"    {out_path}")
    print(f"    {bench_path}")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
