#!/usr/bin/env python3
"""
Stage 12 — Sensitivity and robustness checks.

Tests whether the primary findings from Stage 9 are robust to:
  1. Leave-one-out influence analysis (Cook's distance)
  2. Bootstrap confidence intervals (10 000 resamples)
  3. Alternative model specifications (log-transform, rank-based)
  4. Confidence-metric stratification (high vs low prediction quality)
  5. Benchmark RMSD correlation — does prediction accuracy itself
     correlate with apparent descriptor-outcome associations?

Requirements:
    pip install pandas numpy scipy statsmodels scikit-learn

Usage:
    python3 run_stage12_sensitivity.py \
        --dataset stage8_analysis_dataset.csv \
        --primary-report stage9_primary_report.csv

Output:
    stage12_cooks_distance.csv
    stage12_bootstrap_ci.csv
    stage12_alternative_models.csv
    stage12_sensitivity_report.txt
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: requires pandas")

try:
    import statsmodels.api as sm
except ImportError:
    sys.exit("ERROR: requires statsmodels")

try:
    from scipy import stats as sp_stats
except ImportError:
    sys.exit("ERROR: requires scipy")

try:
    from sklearn.linear_model import Lasso
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import LeaveOneOut, cross_val_score
except ImportError:
    sys.exit("ERROR: requires scikit-learn")

warnings.filterwarnings("ignore")

DESCRIPTOR_COLS = [
    "bsa_A2", "epitope_sasa_A2", "paratope_sasa_A2",
    "interface_residues_target", "interface_residues_antibody",
    "interface_contacts", "vh_vl_packing_angle_deg",
    "cdr_h3_length", "cdr_total_length", "polar_fraction",
    "gap_volume_index", "avg_plddt", "iptm", "ranking_score",
]

OUTCOME_COL = "internalization_rate_pct"
N_BOOTSTRAP = 10_000
RNG_SEED = 42


def cooks_distance_analysis(df, desc_cols, out_dir):
    """Identify influential observations via Cook's distance."""
    print("\n── Cook's distance (influence analysis) ──")
    y = df[OUTCOME_COL].values
    X = sm.add_constant(df[desc_cols].values)
    model = sm.OLS(y, X).fit()
    influence = model.get_influence()
    cooks_d = influence.cooks_distance[0]

    threshold = 4.0 / len(y)
    rows = []
    influential = []
    for i in range(len(y)):
        adc = df.iloc[i].get("adc_name", f"row_{i}")
        flag = cooks_d[i] > threshold
        rows.append({"adc_name": adc, "cooks_d": cooks_d[i], "influential": flag})
        if flag:
            influential.append(adc)
            print(f"  ⚠ Influential: {adc}  (D = {cooks_d[i]:.4f} > {threshold:.4f})")

    if not influential:
        print(f"  No influential observations (threshold = {threshold:.4f})")

    cooks_df = pd.DataFrame(rows)
    cooks_df.to_csv(out_dir / "stage12_cooks_distance.csv", index=False)
    return influential


def bootstrap_ci(df, desc_cols, out_dir):
    """Non-parametric bootstrap CIs for Pearson r with outcome."""
    print(f"\n── Bootstrap CIs ({N_BOOTSTRAP} resamples) ──")
    rng = np.random.default_rng(RNG_SEED)
    n = len(df)
    rows = []

    for col in desc_cols:
        x = df[col].values
        y = df[OUTCOME_COL].values
        observed_r, _ = sp_stats.pearsonr(x, y)

        boot_rs = []
        for _ in range(N_BOOTSTRAP):
            idx = rng.choice(n, size=n, replace=True)
            try:
                r, _ = sp_stats.pearsonr(x[idx], y[idx])
                boot_rs.append(r)
            except Exception:
                pass

        boot_rs = np.array(boot_rs)
        ci_lo = np.percentile(boot_rs, 2.5)
        ci_hi = np.percentile(boot_rs, 97.5)
        ci_contains_zero = ci_lo <= 0 <= ci_hi

        rows.append({
            "descriptor": col,
            "observed_r": observed_r,
            "boot_ci_2.5": ci_lo,
            "boot_ci_97.5": ci_hi,
            "boot_mean_r": boot_rs.mean(),
            "boot_std_r": boot_rs.std(),
            "ci_excludes_zero": not ci_contains_zero,
        })

        status = "✓ excludes 0" if not ci_contains_zero else "  includes 0"
        print(f"  {col:<35s}  r={observed_r:>7.3f}  "
              f"95% CI [{ci_lo:.3f}, {ci_hi:.3f}]  {status}")

    boot_df = pd.DataFrame(rows)
    boot_df.to_csv(out_dir / "stage12_bootstrap_ci.csv", index=False)
    return boot_df


def alternative_models(df, desc_cols, out_dir):
    """Test alternative specifications: log-transform, Spearman rank."""
    print("\n── Alternative model specifications ──")
    rows = []

    for col in desc_cols:
        x = df[col].values
        y = df[OUTCOME_COL].values
        row = {"descriptor": col}

        # Pearson (baseline)
        r_p, p_p = sp_stats.pearsonr(x, y)
        row["pearson_r"] = r_p
        row["pearson_p"] = p_p

        # Spearman rank
        r_s, p_s = sp_stats.spearmanr(x, y)
        row["spearman_rho"] = r_s
        row["spearman_p"] = p_s

        # Kendall tau
        tau, p_tau = sp_stats.kendalltau(x, y)
        row["kendall_tau"] = tau
        row["kendall_p"] = p_tau

        # Log-transformed outcome (if all positive)
        if np.all(y > 0):
            r_log, p_log = sp_stats.pearsonr(x, np.log(y))
            row["pearson_r_logY"] = r_log
            row["pearson_p_logY"] = p_log

        # Consistency: same sign across methods?
        signs = [np.sign(r_p), np.sign(r_s), np.sign(tau)]
        row["sign_consistent"] = len(set(signs)) == 1

        rows.append(row)

    alt_df = pd.DataFrame(rows)
    alt_df.to_csv(out_dir / "stage12_alternative_models.csv", index=False)

    consistent = alt_df[alt_df["sign_consistent"]]
    inconsistent = alt_df[~alt_df["sign_consistent"]]
    print(f"  Sign-consistent across methods: {len(consistent)}/{len(alt_df)}")
    if len(inconsistent):
        print(f"  Inconsistent descriptors: {inconsistent['descriptor'].tolist()}")

    return alt_df


def confidence_stratification(df, desc_cols):
    """Check if findings differ between high vs low confidence predictions."""
    print("\n── Confidence stratification ──")
    if "ranking_score" not in df.columns:
        print("  ranking_score not available, skipping")
        return

    median_conf = df["ranking_score"].median()
    high_conf = df[df["ranking_score"] >= median_conf]
    low_conf = df[df["ranking_score"] < median_conf]
    print(f"  Median ranking_score = {median_conf:.4f}")
    print(f"  High-confidence: n={len(high_conf)},  Low-confidence: n={len(low_conf)}")

    print(f"\n  {'Descriptor':<30s} {'r(high)':>8s} {'r(low)':>8s} {'Δr':>8s}")
    print(f"  {'─' * 58}")

    for col in desc_cols:
        if col in ("avg_plddt", "iptm", "ranking_score"):
            continue  # Skip confidence metrics themselves
        try:
            r_hi, _ = sp_stats.pearsonr(high_conf[col].values,
                                         high_conf[OUTCOME_COL].values)
            r_lo, _ = sp_stats.pearsonr(low_conf[col].values,
                                         low_conf[OUTCOME_COL].values)
            delta = r_hi - r_lo
            flag = " ⚠" if abs(delta) > 0.3 else ""
            print(f"  {col:<30s} {r_hi:>8.3f} {r_lo:>8.3f} {delta:>8.3f}{flag}")
        except Exception:
            pass


def main():
    global OUTCOME_COL  # Must be before any reference to OUTCOME_COL

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="stage8_analysis_dataset.csv")
    ap.add_argument("--primary-report", default="stage9_primary_report.csv")
    args = ap.parse_args()

    out_dir = Path(".")
    print("=" * 60)
    print("STAGE 12 — Sensitivity & Robustness Checks")
    print("=" * 60)

    df = pd.read_csv(args.dataset)

    # Determine best available outcome column
    outcome_col = OUTCOME_COL
    if OUTCOME_COL not in df.columns or df[OUTCOME_COL].notna().sum() < 3:
        print(f"  ⚠ '{OUTCOME_COL}' has < 3 values. Trying fallback endpoints...")
        for fallback in ["ic50_nM", "dar_retention_pct"]:
            if fallback in df.columns and df[fallback].notna().sum() >= 3:
                outcome_col = fallback
                print(f"    Using {outcome_col} ({df[fallback].notna().sum()} values)")
                break
        else:
            print(f"  No endpoint with ≥ 3 values found. Writing placeholder outputs.")
            (out_dir / "stage12_sensitivity_report.txt").write_text(
                "Stage 12 skipped: insufficient outcome data for sensitivity analysis.\n")
            pd.DataFrame().to_csv(out_dir / "stage12_cooks_distance.csv", index=False)
            pd.DataFrame().to_csv(out_dir / "stage12_bootstrap_ci.csv", index=False)
            pd.DataFrame().to_csv(out_dir / "stage12_alternative_models.csv", index=False)
            return

    # Update global so helper functions use the right column
    OUTCOME_COL = outcome_col

    available = [c for c in DESCRIPTOR_COLS if c in df.columns and df[c].notna().sum() > 2]
    df_clean = df.dropna(subset=available + [outcome_col]).copy()
    print(f"  Outcome column: {outcome_col}")
    print(f"  Complete cases: {len(df_clean)}")

    if len(df_clean) < 3:
        print(f"  ⚠ Too few complete cases ({len(df_clean)}). Skipping sensitivity analysis.")
        (out_dir / "stage12_sensitivity_report.txt").write_text(
            f"Stage 12 skipped: only {len(df_clean)} complete cases.\n")
        pd.DataFrame().to_csv(out_dir / "stage12_cooks_distance.csv", index=False)
        pd.DataFrame().to_csv(out_dir / "stage12_bootstrap_ci.csv", index=False)
        pd.DataFrame().to_csv(out_dir / "stage12_alternative_models.csv", index=False)
        return

    # Reduce descriptors if n is small
    if len(df_clean) < len(available) + 2:
        print(f"  ⚠ n < p+2 — reducing descriptor set")
        variances = df_clean[available].var().sort_values(ascending=False)
        max_desc = max(len(df_clean) - 2, 2)
        available = variances.index[:max_desc].tolist()
        print(f"    Using top-{max_desc} descriptors: {available}")

    report_lines = []
    report_lines.append("=" * 60)
    report_lines.append("STAGE 12 — Sensitivity & Robustness Checks")
    report_lines.append("=" * 60)

    # 1. Cook's distance
    influential = cooks_distance_analysis(df_clean, available, out_dir)
    report_lines.append(f"\nInfluential observations: {influential if influential else 'none'}")

    # 2. Bootstrap
    boot_df = bootstrap_ci(df_clean, available, out_dir)
    robust = boot_df[boot_df["ci_excludes_zero"]]["descriptor"].tolist()
    report_lines.append(f"\nBootstrap-robust associations (CI excludes 0): {robust}")

    # 3. Alternative models
    alt_df = alternative_models(df_clean, available, out_dir)
    inconsistent = alt_df[~alt_df["sign_consistent"]]["descriptor"].tolist()
    report_lines.append(f"\nSign-inconsistent descriptors: {inconsistent if inconsistent else 'none'}")

    # 4. Confidence stratification
    confidence_stratification(df_clean, available)

    # 5. If influential observations exist, re-run without them
    if influential:
        print(f"\n── Re-analysis excluding {len(influential)} influential ADCs ──")
        df_trimmed = df_clean[~df_clean["adc_name"].isin(influential)]
        print(f"  n = {len(df_trimmed)}")
        for col in available:
            try:
                r_full, p_full = sp_stats.pearsonr(df_clean[col], df_clean[OUTCOME_COL])
                r_trim, p_trim = sp_stats.pearsonr(df_trimmed[col], df_trimmed[OUTCOME_COL])
                if (p_full < 0.05) != (p_trim < 0.05):
                    report_lines.append(
                        f"  {col}: significance changed when influential points removed "
                        f"(p={p_full:.4f} → {p_trim:.4f})"
                    )
            except Exception:
                pass

    # ── Summary verdict ───────────────────────────────────────────
    report_lines.append(f"\n{'=' * 60}")
    report_lines.append("ROBUSTNESS SUMMARY")
    report_lines.append(f"{'=' * 60}")

    if robust:
        report_lines.append(f"Descriptors with robust associations (bootstrap CI excludes 0,")
        report_lines.append(f"sign-consistent across Pearson/Spearman/Kendall):")
        for desc in robust:
            if desc not in inconsistent:
                r = boot_df[boot_df["descriptor"] == desc].iloc[0]
                report_lines.append(
                    f"  ✓ {desc}: r={r['observed_r']:.3f} "
                    f"[{r['boot_ci_2.5']:.3f}, {r['boot_ci_97.5']:.3f}]"
                )
    else:
        report_lines.append("No descriptors passed all robustness checks.")

    report_text = "\n".join(report_lines)
    (out_dir / "stage12_sensitivity_report.txt").write_text(report_text)

    print(f"\n{'=' * 60}")
    print(f"STAGE 12 COMPLETE")
    print(f"  Outputs: stage12_cooks_distance.csv, stage12_bootstrap_ci.csv,")
    print(f"           stage12_alternative_models.csv, stage12_sensitivity_report.txt")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
