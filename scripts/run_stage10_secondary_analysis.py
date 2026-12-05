#!/usr/bin/env python3
"""
Stage 10 — Secondary analysis: structural predictors of DAR retention.

Same modelling framework as Stage 9 but for the secondary endpoint:
DAR (drug-to-antibody ratio) retention / payload stability.

Requirements:
    pip install pandas numpy scipy statsmodels scikit-learn

Usage:
    python3 run_stage10_secondary_analysis.py \
        --dataset stage8_analysis_dataset.csv

Output:
    stage10_ols_summary.txt
    stage10_regularised_coefs.csv
    stage10_correlation_matrix.csv
    stage10_secondary_report.csv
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
    from statsmodels.stats.outliers_influence import variance_inflation_factor
except ImportError:
    sys.exit("ERROR: requires statsmodels")

try:
    from scipy import stats as sp_stats
except ImportError:
    sys.exit("ERROR: requires scipy")

try:
    from sklearn.linear_model import Ridge, Lasso
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import LeaveOneOut, cross_val_score
except ImportError:
    sys.exit("ERROR: requires scikit-learn")

warnings.filterwarnings("ignore", category=FutureWarning)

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

OUTCOME_COL = "dar_retention_pct"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="stage8_analysis_dataset.csv")
    args = ap.parse_args()

    out_dir = Path(".")
    print("=" * 60)
    print("STAGE 10 — Secondary Analysis: DAR Retention Predictors")
    print("=" * 60)

    df = pd.read_csv(args.dataset)

    # Check if DAR retention has actual data
    has_dar = (OUTCOME_COL in df.columns and df[OUTCOME_COL].notna().sum() > 2)
    if not has_dar:
        if OUTCOME_COL not in df.columns:
            print(f"\n  ⚠ Column '{OUTCOME_COL}' not found in dataset.")
        else:
            print(f"\n  ⚠ Column '{OUTCOME_COL}' present but only "
                  f"{df[OUTCOME_COL].notna().sum()} non-null values.")
        print(f"  Attempting fallback: ic50_nM as alternative endpoint...")
        alt = "ic50_nM"
        if alt in df.columns and df[alt].notna().sum() > 2:
            OUTCOME_ALT = alt
            print(f"    Using {OUTCOME_ALT} instead ({df[alt].notna().sum()} values).")
        else:
            print(f"  No usable secondary endpoint found.")
            report = pd.DataFrame([{
                "analysis": "Stage 10 — Secondary",
                "status": "SKIPPED — no usable endpoint",
            }])
            report.to_csv(out_dir / "stage10_secondary_report.csv", index=False)
            (out_dir / "stage10_ols_summary.txt").write_text("Stage 10 skipped: no data")
            pd.DataFrame().to_csv(out_dir / "stage10_correlation_matrix.csv")
            pd.DataFrame(columns=["descriptor", "ridge_coef_std",
                                   "lasso_coef_std"]).to_csv(
                out_dir / "stage10_regularised_coefs.csv", index=False)
            return
    else:
        OUTCOME_ALT = OUTCOME_COL

    before = len(df)
    df = df.dropna(subset=[OUTCOME_ALT])
    print(f"  Rows with outcome: {len(df)} / {before}")

    available = [c for c in DESCRIPTOR_COLS if c in df.columns and df[c].notna().sum() > 2]
    print(f"  Usable descriptors: {len(available)}")

    df_clean = df.dropna(subset=available + [OUTCOME_ALT]).copy()
    print(f"  Complete cases: {len(df_clean)}")

    if len(df_clean) < 3:
        print(f"\n  ⚠ INSUFFICIENT DATA: n={len(df_clean)} < 3")
        print(f"    Cannot perform regression. Writing placeholder outputs.")
        report = pd.DataFrame([{
            "analysis": f"Stage 10 — Secondary ({OUTCOME_ALT})",
            "status": "SKIPPED — insufficient data",
            "n_observations": len(df_clean),
        }])
        report.to_csv(out_dir / "stage10_secondary_report.csv", index=False)
        (out_dir / "stage10_ols_summary.txt").write_text(
            f"Stage 10 skipped: insufficient data (n={len(df_clean)})")
        pd.DataFrame().to_csv(out_dir / "stage10_correlation_matrix.csv")
        pd.DataFrame(columns=["descriptor", "ridge_coef_std",
                               "lasso_coef_std"]).to_csv(
            out_dir / "stage10_regularised_coefs.csv", index=False)
        return

    # Reduce descriptors if n is small
    if len(df_clean) < len(available) + 2:
        print(f"\n  ⚠ WARNING: n={len(df_clean)} < p+2={len(available) + 2}")
        print(f"    Reducing descriptor set to avoid singular matrix.")
        variances = df_clean[available].var().sort_values(ascending=False)
        max_desc = max(len(df_clean) - 2, 2)
        available = variances.index[:max_desc].tolist()
        print(f"    Using top-{max_desc} descriptors by variance: {available}")

    # ── Correlations ──────────────────────────────────────────────
    print(f"\n── Correlations with {OUTCOME_ALT} ──")
    corr_rows = []
    print(f"  {'Descriptor':<35s} {'r':>8s} {'p':>10s}")
    print(f"  {'─' * 55}")
    for c in available:
        r, p = sp_stats.pearsonr(df_clean[c].values, df_clean[OUTCOME_ALT].values)
        star = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
        print(f"  {c:<35s} {r:>8.3f} {p:>10.4f} {star}")
        corr_rows.append({"descriptor": c, "pearson_r": r, "p_value": p})
    corr_df = pd.DataFrame(corr_rows)

    cols = available + [OUTCOME_ALT]
    df_clean[cols].corr().to_csv(out_dir / "stage10_correlation_matrix.csv")

    # ── OLS ───────────────────────────────────────────────────────
    print(f"\n── OLS regression ──")
    y = df_clean[OUTCOME_ALT].values
    X = sm.add_constant(df_clean[available].values)
    model = sm.OLS(y, X).fit()

    summary_text = model.summary().as_text()
    for i, col in enumerate(available):
        summary_text = summary_text.replace(f"x{i + 1}", col)
    (out_dir / "stage10_ols_summary.txt").write_text(summary_text)
    print(f"  R² = {model.rsquared:.4f},  adj-R² = {model.rsquared_adj:.4f}")

    ols_rows = []
    for i, col in enumerate(available):
        ols_rows.append({
            "descriptor": col,
            "ols_coef": model.params[i + 1],
            "ols_p": model.pvalues[i + 1],
        })
    ols_df = pd.DataFrame(ols_rows)

    # ── Regularised ───────────────────────────────────────────────
    print(f"\n── Regularised regression (Ridge + Lasso) ──")
    scaler = StandardScaler()
    X_sc = scaler.fit_transform(df_clean[available].values)
    loo = LeaveOneOut()

    best_alpha = 1.0
    best_score = -np.inf
    for alpha in [0.01, 0.1, 1.0, 10.0, 100.0]:
        sc = cross_val_score(Lasso(alpha=alpha, max_iter=10000), X_sc, y,
                             cv=loo, scoring="r2").mean()
        if sc > best_score:
            best_alpha = alpha
            best_score = sc

    lasso = Lasso(alpha=best_alpha, max_iter=10000).fit(X_sc, y)
    ridge = Ridge(alpha=best_alpha).fit(X_sc, y)
    print(f"  Lasso best α = {best_alpha}, LOO-CV R² = {best_score:.4f}")

    reg_rows = []
    for i, col in enumerate(available):
        reg_rows.append({
            "descriptor": col,
            "ridge_coef_std": ridge.coef_[i],
            "lasso_coef_std": lasso.coef_[i],
            "lasso_selected": abs(lasso.coef_[i]) > 1e-6,
        })
    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(out_dir / "stage10_regularised_coefs.csv", index=False)

    # ── Compile report ────────────────────────────────────────────
    report = corr_df.merge(ols_df, on="descriptor", how="outer")
    report = report.merge(reg_df[["descriptor", "lasso_coef_std", "lasso_selected"]],
                          on="descriptor", how="outer")
    report.to_csv(out_dir / "stage10_secondary_report.csv", index=False)

    print(f"\n{'=' * 60}")
    print(f"STAGE 10 COMPLETE")
    print(f"  Outputs: stage10_ols_summary.txt, stage10_regularised_coefs.csv,")
    print(f"           stage10_correlation_matrix.csv, stage10_secondary_report.csv")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
