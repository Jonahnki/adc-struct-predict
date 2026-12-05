#!/usr/bin/env python3
"""
Stage 9 — Primary analysis: structural predictors of internalization.

Fits multivariate regression models linking Stage 7 structural
descriptors to internalization rate (the primary endpoint).

Models fitted:
  1. OLS regression (continuous internalization rate)
  2. Logistic regression (high vs low internalizer, median split)
  3. Regularised (Ridge/Lasso) regression for variable selection
  4. Correlation matrix + VIF for collinearity diagnostics

Requirements:
    pip install pandas numpy scipy statsmodels scikit-learn

Usage:
    python3 run_stage9_primary_analysis.py \
        --dataset stage8_analysis_dataset.csv

Output:
    stage9_ols_summary.txt
    stage9_logistic_summary.txt
    stage9_regularised_coefs.csv
    stage9_correlation_matrix.csv
    stage9_vif.csv
    stage9_primary_report.csv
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
    sys.exit("ERROR: requires statsmodels.  pip install statsmodels")

try:
    from scipy import stats as sp_stats
except ImportError:
    sys.exit("ERROR: requires scipy")

try:
    from sklearn.linear_model import Ridge, Lasso, LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import LeaveOneOut, cross_val_score
except ImportError:
    sys.exit("ERROR: requires scikit-learn")

warnings.filterwarnings("ignore", category=FutureWarning)

# ── Descriptor columns expected from Stage 7 ────────────────────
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
    # Confidence metrics that survived filtering
    "avg_plddt",
    "iptm",
    "ranking_score",
]

OUTCOME_COL = "internalization_rate_pct"


def load_and_validate(path):
    df = pd.read_csv(path)
    # Keep only rows with the outcome
    if OUTCOME_COL not in df.columns:
        sys.exit(f"ERROR: column '{OUTCOME_COL}' not found in {path}.\n"
                 f"  Run Stage 8 with outcome data first.")
    before = len(df)
    df = df.dropna(subset=[OUTCOME_COL])
    print(f"  Rows with outcome data: {len(df)} / {before}")

    # Identify available descriptor columns
    available = [c for c in DESCRIPTOR_COLS if c in df.columns and df[c].notna().sum() > 2]
    missing = [c for c in DESCRIPTOR_COLS if c not in df.columns]
    if missing:
        print(f"  Descriptor columns missing (skipped): {missing}")
    print(f"  Usable descriptors: {len(available)}")

    if len(available) < 2:
        sys.exit("ERROR: need at least 2 descriptor columns with data")

    return df, available


def correlation_analysis(df, desc_cols, out_dir):
    """Pairwise Pearson correlations + outcome correlations."""
    print("\n── Correlation matrix ──")
    cols = desc_cols + [OUTCOME_COL]
    corr = df[cols].corr(method="pearson")
    corr.to_csv(out_dir / "stage9_correlation_matrix.csv")

    # Outcome correlations
    print(f"  {'Descriptor':<35s} {'r':>8s} {'p':>10s}")
    print(f"  {'─' * 55}")
    rows = []
    for c in desc_cols:
        r, p = sp_stats.pearsonr(df[c].values, df[OUTCOME_COL].values)
        star = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
        print(f"  {c:<35s} {r:>8.3f} {p:>10.4f} {star}")
        rows.append({"descriptor": c, "pearson_r": r, "p_value": p})
    return pd.DataFrame(rows)


def vif_analysis(df, desc_cols, out_dir):
    """Variance Inflation Factor for collinearity."""
    print("\n── VIF collinearity diagnostics ──")
    X = df[desc_cols].dropna()
    X = sm.add_constant(X)
    vif_data = []
    for i, col in enumerate(X.columns):
        if col == "const":
            continue
        vif_val = variance_inflation_factor(X.values, i)
        vif_data.append({"descriptor": col, "VIF": vif_val})
        flag = " ⚠ HIGH" if vif_val > 10 else ""
        print(f"  {col:<35s} VIF = {vif_val:.2f}{flag}")
    vif_df = pd.DataFrame(vif_data)
    vif_df.to_csv(out_dir / "stage9_vif.csv", index=False)
    return vif_df


def ols_regression(df, desc_cols, out_dir):
    """Ordinary least squares: internalization ~ descriptors."""
    print("\n── OLS regression ──")
    y = df[OUTCOME_COL].values
    X = df[desc_cols].values
    X = sm.add_constant(X)
    model = sm.OLS(y, X).fit()

    summary_text = model.summary().as_text()
    # Replace generic x labels with descriptor names
    for i, col in enumerate(desc_cols):
        summary_text = summary_text.replace(f"x{i + 1}", col)

    (out_dir / "stage9_ols_summary.txt").write_text(summary_text)
    print(f"  R² = {model.rsquared:.4f},  adj-R² = {model.rsquared_adj:.4f}")
    print(f"  F = {model.fvalue:.2f},  p(F) = {model.f_pvalue:.4e}")

    coef_rows = []
    for i, col in enumerate(desc_cols):
        coef_rows.append({
            "descriptor": col,
            "ols_coef": model.params[i + 1],
            "ols_se": model.bse[i + 1],
            "ols_t": model.tvalues[i + 1],
            "ols_p": model.pvalues[i + 1],
        })
    return model, pd.DataFrame(coef_rows)


def logistic_regression(df, desc_cols, out_dir):
    """Logistic regression: high vs low internalizer (median split)."""
    print("\n── Logistic regression (median-split) ──")
    median_val = df[OUTCOME_COL].median()
    y = (df[OUTCOME_COL] >= median_val).astype(int).values
    print(f"  Median split at {median_val:.1f}%: "
          f"{y.sum()} high, {len(y) - y.sum()} low")

    X = df[desc_cols].values
    X = sm.add_constant(X)
    try:
        model = sm.Logit(y, X).fit(disp=0, maxiter=200)
        summary_text = model.summary().as_text()
        for i, col in enumerate(desc_cols):
            summary_text = summary_text.replace(f"x{i + 1}", col)
        (out_dir / "stage9_logistic_summary.txt").write_text(summary_text)
        print(f"  Pseudo-R² = {model.prsquared:.4f}")
    except Exception as e:
        print(f"  Logistic model failed to converge: {e}")
        summary_text = f"Model failed: {e}"
        (out_dir / "stage9_logistic_summary.txt").write_text(summary_text)


def regularised_regression(df, desc_cols, out_dir):
    """Ridge + Lasso with LOO-CV for variable selection."""
    print("\n── Regularised regression (Ridge + Lasso, LOO-CV) ──")
    y = df[OUTCOME_COL].values
    X = df[desc_cols].values

    scaler = StandardScaler()
    X_sc = scaler.fit_transform(X)

    loo = LeaveOneOut()
    best_alpha_ridge = None
    best_score_ridge = -np.inf

    for alpha in [0.01, 0.1, 1.0, 10.0, 100.0]:
        scores = cross_val_score(Ridge(alpha=alpha), X_sc, y,
                                 cv=loo, scoring="r2")
        mean_score = scores.mean()
        if mean_score > best_score_ridge:
            best_alpha_ridge = alpha
            best_score_ridge = mean_score

    ridge = Ridge(alpha=best_alpha_ridge).fit(X_sc, y)
    print(f"  Ridge best α = {best_alpha_ridge}, LOO-CV R² = {best_score_ridge:.4f}")

    best_alpha_lasso = None
    best_score_lasso = -np.inf
    for alpha in [0.01, 0.1, 1.0, 10.0, 100.0]:
        scores = cross_val_score(Lasso(alpha=alpha, max_iter=10000), X_sc, y,
                                 cv=loo, scoring="r2")
        mean_score = scores.mean()
        if mean_score > best_score_lasso:
            best_alpha_lasso = alpha
            best_score_lasso = mean_score

    lasso = Lasso(alpha=best_alpha_lasso, max_iter=10000).fit(X_sc, y)
    print(f"  Lasso best α = {best_alpha_lasso}, LOO-CV R² = {best_score_lasso:.4f}")

    rows = []
    for i, col in enumerate(desc_cols):
        rows.append({
            "descriptor": col,
            "ridge_coef_std": ridge.coef_[i],
            "lasso_coef_std": lasso.coef_[i],
            "lasso_selected": abs(lasso.coef_[i]) > 1e-6,
        })
    reg_df = pd.DataFrame(rows)
    reg_df.to_csv(out_dir / "stage9_regularised_coefs.csv", index=False)

    selected = reg_df[reg_df["lasso_selected"]]
    print(f"  Lasso selected {len(selected)} descriptors:")
    for _, r in selected.iterrows():
        print(f"    {r['descriptor']:<35s}  β = {r['lasso_coef_std']:.4f}")

    return reg_df


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="stage8_analysis_dataset.csv")
    args = ap.parse_args()

    out_dir = Path(".")
    print("=" * 60)
    print("STAGE 9 — Primary Analysis: Internalization Predictors")
    print("=" * 60)

    df, desc_cols = load_and_validate(args.dataset)

    # Drop rows with any NaN in descriptors
    df_clean = df.dropna(subset=desc_cols + [OUTCOME_COL]).copy()
    print(f"  Complete cases (no missing descriptors): {len(df_clean)}")

    if len(df_clean) < 3:
        print(f"\n  ⚠ INSUFFICIENT DATA: n={len(df_clean)} < 3")
        print(f"    Cannot perform regression with fewer than 3 observations.")
        print(f"    internalization_rate_pct has too few values in the dataset.")
        print(f"    Stage 10 (ic50_nM fallback) will likely have better coverage.")
        # Write minimal report
        report = pd.DataFrame([{
            "analysis": "Stage 9 — Primary (internalization_rate_pct)",
            "status": "SKIPPED — insufficient data",
            "n_observations": len(df_clean),
            "note": "Only 1 ADC has quantitative internalization data; "
                    "IC50 analysis in Stage 10 has 7/10 coverage",
        }])
        report.to_csv(out_dir / "stage9_primary_report.csv", index=False)
        (out_dir / "stage9_ols_summary.txt").write_text(
            "Stage 9 skipped: insufficient internalization_rate_pct data "
            f"(n={len(df_clean)})")
        (out_dir / "stage9_logistic_summary.txt").write_text(
            "Stage 9 skipped: insufficient data")
        pd.DataFrame(columns=["descriptor", "ridge_coef_std",
                               "lasso_coef_std", "lasso_selected"]).to_csv(
            out_dir / "stage9_regularised_coefs.csv", index=False)
        pd.DataFrame().to_csv(out_dir / "stage9_correlation_matrix.csv")
        pd.DataFrame(columns=["descriptor", "VIF"]).to_csv(
            out_dir / "stage9_vif.csv", index=False)
        print(f"\n  Wrote placeholder output files for downstream stages.")
        return

    if len(df_clean) < len(desc_cols) + 2:
        print(f"\n  ⚠ WARNING: n={len(df_clean)} < p+2={len(desc_cols) + 2}")
        print(f"    OLS will be underpowered. Regularised models preferred.")
        # Reduce descriptor set to avoid singular matrix
        # Keep only descriptors with highest variance
        variances = df_clean[desc_cols].var().sort_values(ascending=False)
        max_desc = max(len(df_clean) - 2, 2)
        desc_cols = variances.index[:max_desc].tolist()
        print(f"    Reduced to top-{max_desc} descriptors by variance: {desc_cols}")

    # Analyses
    corr_df = correlation_analysis(df_clean, desc_cols, out_dir)
    vif_df = vif_analysis(df_clean, desc_cols, out_dir)
    ols_model, ols_df = ols_regression(df_clean, desc_cols, out_dir)
    logistic_regression(df_clean, desc_cols, out_dir)
    reg_df = regularised_regression(df_clean, desc_cols, out_dir)

    # Compile primary report
    report = corr_df.merge(ols_df, on="descriptor", how="outer")
    report = report.merge(reg_df[["descriptor", "ridge_coef_std",
                                   "lasso_coef_std", "lasso_selected"]],
                          on="descriptor", how="outer")
    report.to_csv(out_dir / "stage9_primary_report.csv", index=False)

    print(f"\n{'=' * 60}")
    print(f"STAGE 9 COMPLETE")
    print(f"{'=' * 60}")
    print(f"  Outputs:")
    print(f"    stage9_ols_summary.txt")
    print(f"    stage9_logistic_summary.txt")
    print(f"    stage9_regularised_coefs.csv")
    print(f"    stage9_correlation_matrix.csv")
    print(f"    stage9_vif.csv")
    print(f"    stage9_primary_report.csv")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
