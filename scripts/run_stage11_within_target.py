#!/usr/bin/env python3
"""
Stage 11 — Within-target subgroup comparison.

For targets with ≥ 2 ADCs (e.g. HER2, Trop-2, Nectin-4), compares
structural descriptors between high-performing and low-performing ADCs
targeting the same antigen.  This controls for target biology and
isolates the structural contribution.

Analyses:
  1. Paired descriptive statistics by target subgroup
  2. Wilcoxon signed-rank / Mann-Whitney U tests per descriptor
  3. Within-target effect sizes (Cohen's d or rank-biserial)

Requirements:
    pip install pandas numpy scipy

Usage:
    python3 run_stage11_within_target.py \
        --dataset stage8_analysis_dataset.csv

Output:
    stage11_within_target_stats.csv
    stage11_within_target_report.txt
"""

import argparse
import sys
from pathlib import Path

import numpy as np

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: requires pandas")

try:
    from scipy import stats as sp_stats
except ImportError:
    sys.exit("ERROR: requires scipy")


DESCRIPTOR_COLS = [
    "bsa_A2",
    "epitope_sasa_A2",
    "paratope_sasa_A2",
    "interface_residues_target",
    "interface_residues_antibody",
    "interface_contacts",
    "vh_vl_packing_angle_deg",
    "cdr_h3_length",
    "cdr_total_length",
    "polar_fraction",
    "gap_volume_index",
    "avg_plddt",
    "iptm",
    "ranking_score",
]


def cohens_d(a, b):
    """Cohen's d for two groups."""
    na, nb = len(a), len(b)
    if na + nb < 3:
        return np.nan
    pooled_std = np.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1))
                         / (na + nb - 2))
    if pooled_std == 0:
        return 0.0
    return (np.mean(a) - np.mean(b)) / pooled_std


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="stage8_analysis_dataset.csv")
    ap.add_argument("--outcome", default="internalization_rate_pct",
                    help="Outcome column for high/low split")
    args = ap.parse_args()

    out_dir = Path(".")
    print("=" * 60)
    print("STAGE 11 — Within-Target Subgroup Comparison")
    print("=" * 60)

    df = pd.read_csv(args.dataset)

    if "target" not in df.columns:
        sys.exit("ERROR: 'target' column not found")

    available = [c for c in DESCRIPTOR_COLS if c in df.columns]
    has_outcome = args.outcome in df.columns and df[args.outcome].notna().sum() > 0

    # Count ADCs per target
    target_counts = df.groupby("target")["adc_name"].nunique()
    multi_target = target_counts[target_counts >= 2].index.tolist()

    print(f"\n  Targets with ≥ 2 ADCs: {len(multi_target)}")
    for t in multi_target:
        n = target_counts[t]
        adcs = df[df["target"] == t]["adc_name"].unique()
        print(f"    {t}: {n} ADCs — {', '.join(adcs[:5])}")

    if not multi_target:
        print("\n  ⚠ No targets have ≥ 2 ADCs. Within-target comparison not possible.")
        print("    Writing empty report.")
        (out_dir / "stage11_within_target_report.txt").write_text(
            "No targets with ≥ 2 ADCs — within-target analysis not applicable.\n"
        )
        pd.DataFrame().to_csv(out_dir / "stage11_within_target_stats.csv", index=False)
        return

    # ── Descriptive statistics by target ──────────────────────────
    print("\n── Descriptive statistics by target ──")
    all_rows = []
    report_lines = []
    report_lines.append("=" * 60)
    report_lines.append("STAGE 11 — Within-Target Subgroup Comparison")
    report_lines.append("=" * 60)

    for target in multi_target:
        sub = df[df["target"] == target].copy()
        report_lines.append(f"\n── Target: {target} ({len(sub)} ADCs) ──")

        for desc in available:
            vals = sub[desc].dropna()
            if len(vals) < 2:
                continue

            row = {
                "target": target,
                "descriptor": desc,
                "n": len(vals),
                "mean": vals.mean(),
                "std": vals.std(),
                "min": vals.min(),
                "max": vals.max(),
                "range": vals.max() - vals.min(),
                "cv_pct": (vals.std() / vals.mean() * 100) if vals.mean() != 0 else np.nan,
            }

            # If outcome available, do high vs low split within target
            if has_outcome:
                sub_with_out = sub.dropna(subset=[args.outcome, desc])
                if len(sub_with_out) >= 2:
                    median_out = sub_with_out[args.outcome].median()
                    high = sub_with_out[sub_with_out[args.outcome] >= median_out][desc].values
                    low = sub_with_out[sub_with_out[args.outcome] < median_out][desc].values

                    if len(high) > 0 and len(low) > 0:
                        row["mean_high"] = np.mean(high)
                        row["mean_low"] = np.mean(low)
                        row["cohens_d"] = cohens_d(high, low)

                        if len(high) >= 2 and len(low) >= 2:
                            u_stat, u_p = sp_stats.mannwhitneyu(high, low,
                                                                 alternative="two-sided")
                            row["mannwhitney_U"] = u_stat
                            row["mannwhitney_p"] = u_p

            all_rows.append(row)

        # Report top discriminating descriptors for this target
        target_rows = [r for r in all_rows if r["target"] == target and "cohens_d" in r]
        if target_rows:
            target_rows.sort(key=lambda r: abs(r.get("cohens_d", 0)), reverse=True)
            report_lines.append(f"  Top discriminating descriptors (|Cohen's d|):")
            for r in target_rows[:5]:
                d_val = r.get("cohens_d", np.nan)
                p_val = r.get("mannwhitney_p", np.nan)
                report_lines.append(
                    f"    {r['descriptor']:<35s}  d = {d_val:>7.3f}  "
                    f"{'p = ' + f'{p_val:.4f}' if not np.isnan(p_val) else ''}"
                )

    # ── Cross-target consistent effects ───────────────────────────
    if has_outcome and len(multi_target) > 1:
        report_lines.append(f"\n── Cross-target consistency ──")
        result_df = pd.DataFrame(all_rows)
        for desc in available:
            desc_data = result_df[(result_df["descriptor"] == desc) &
                                  result_df["cohens_d"].notna()]
            if len(desc_data) >= 2:
                d_vals = desc_data["cohens_d"].values
                same_sign = all(d > 0 for d in d_vals) or all(d < 0 for d in d_vals)
                mean_d = np.mean(d_vals)
                if same_sign and abs(mean_d) > 0.3:
                    direction = "higher in high-performers" if mean_d > 0 else "lower in high-performers"
                    report_lines.append(
                        f"  {desc}: consistent across {len(desc_data)} targets "
                        f"(mean d = {mean_d:.3f}, {direction})"
                    )

    # ── Save outputs ──────────────────────────────────────────────
    stats_df = pd.DataFrame(all_rows)
    stats_df.to_csv(out_dir / "stage11_within_target_stats.csv", index=False)

    report_text = "\n".join(report_lines)
    (out_dir / "stage11_within_target_report.txt").write_text(report_text)

    print(f"\n{'=' * 60}")
    print(f"STAGE 11 COMPLETE")
    print(f"  Outputs: stage11_within_target_stats.csv,")
    print(f"           stage11_within_target_report.txt")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
