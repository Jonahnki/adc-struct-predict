#!/usr/bin/env python3
"""
Stage 13 — Scored evidence checklist.

Reads all Stage 6-12 outputs and scores the manuscript's evidence
base on 10 criteria, producing a go/no-go assessment and identifying
which claims can be supported at what confidence level.

This is a decision gate: if the checklist score is below threshold,
the manuscript framing should be adjusted before proceeding to
Stage 14 (drafting).

Usage:
    python3 run_stage13_checklist.py

Output:
    stage13_evidence_checklist.csv
    stage13_evidence_report.txt
"""

import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: requires pandas")


def check_file(path, description):
    """Check if a file exists and has content."""
    p = Path(path)
    if p.exists() and p.stat().st_size > 0:
        return True, f"✓ {description}: {path}"
    return False, f"✗ {description}: {path} (missing)"


def count_csv_rows(path):
    """Count data rows in a CSV."""
    try:
        return len(pd.read_csv(path))
    except Exception:
        return 0


def main():
    print("=" * 60)
    print("STAGE 13 — Scored Evidence Checklist")
    print("=" * 60)

    checks = []
    report_lines = []
    report_lines.append("=" * 60)
    report_lines.append("STAGE 13 — Evidence Checklist for Manuscript")
    report_lines.append("Design-Stage Structural Predictors of Productive")
    report_lines.append("Payload Delivery in Antibody-Drug Conjugates")
    report_lines.append("=" * 60)

    # ── 1. Prediction quality (Stage 6) ───────────────────────────
    score = 0
    max_score = 0

    # Check 1: Benchmark RMSD established
    max_score += 2
    exists, msg = check_file("stage6_benchmark_rmsd.csv", "Benchmark RMSD data")
    report_lines.append(f"\n{msg}")
    if exists:
        rmsd_df = pd.read_csv("stage6_benchmark_rmsd.csv")
        n_bench = len(rmsd_df)
        if n_bench >= 10:
            score += 2
            report_lines.append(f"  {n_bench} benchmark structures compared — STRONG")
        elif n_bench >= 5:
            score += 1
            report_lines.append(f"  {n_bench} benchmark structures compared — ADEQUATE")
        else:
            report_lines.append(f"  Only {n_bench} benchmark structures — WEAK")
    checks.append({"criterion": "Benchmark RMSD validation", "score": min(score, 2),
                    "max": 2})

    # Check 2: Quality filtering applied
    prev = score
    max_score += 2
    exists, msg = check_file("stage6_quality_report.csv", "Quality filtering report")
    report_lines.append(f"\n{msg}")
    if exists:
        qr = pd.read_csv("stage6_quality_report.csv")
        retained = qr[qr.get("quality_pass", qr.columns[-1]) == True] if "quality_pass" in qr.columns else qr
        n_retained = len(retained) if "quality_pass" in qr.columns else count_csv_rows("stage6_retained_predictions.csv")
        score += 2
        report_lines.append(f"  Quality filtering applied, {n_retained} predictions retained")
    checks.append({"criterion": "Quality filtering", "score": score - prev, "max": 2})

    # Check 3: Structural descriptors extracted
    prev = score
    max_score += 2
    exists, msg = check_file("stage7_descriptors.csv", "Structural descriptors")
    report_lines.append(f"\n{msg}")
    if exists:
        desc_df = pd.read_csv("stage7_descriptors.csv")
        n_desc = len([c for c in desc_df.columns if c not in
                      ("adc_name", "source", "pdb_id", "structure_path")])
        if n_desc >= 8:
            score += 2
            report_lines.append(f"  {n_desc} descriptors extracted — COMPREHENSIVE")
        elif n_desc >= 4:
            score += 1
            report_lines.append(f"  {n_desc} descriptors extracted — ADEQUATE")
    checks.append({"criterion": "Descriptor coverage", "score": score - prev, "max": 2})

    # Check 4: Outcome data linked
    prev = score
    max_score += 2
    exists, msg = check_file("stage8_analysis_dataset.csv", "Analysis dataset")
    report_lines.append(f"\n{msg}")
    has_outcome = False
    if exists:
        ds = pd.read_csv("stage8_analysis_dataset.csv")
        for outcome_col in ["internalization_rate_pct", "dar_retention_pct", "ic50_nM"]:
            if outcome_col in ds.columns:
                n_filled = ds[outcome_col].notna().sum()
                if n_filled > 0:
                    has_outcome = True
                    report_lines.append(f"  {outcome_col}: {n_filled}/{len(ds)} ADCs have data")
        if has_outcome:
            score += 2
        else:
            report_lines.append("  ⚠ No outcome data filled — TEMPLATE ONLY")
            report_lines.append("    Fill stage8_outcome_template.csv from literature")
    checks.append({"criterion": "Outcome data linkage", "score": score - prev, "max": 2})

    # Check 5: Primary regression
    prev = score
    max_score += 3
    exists, msg = check_file("stage9_primary_report.csv", "Primary regression results")
    report_lines.append(f"\n{msg}")
    if exists:
        pr = pd.read_csv("stage9_primary_report.csv")
        sig = pr[pr["ols_p"] < 0.05] if "ols_p" in pr.columns else pd.DataFrame()
        lasso_sel = pr[pr.get("lasso_selected", False) == True] if "lasso_selected" in pr.columns else pd.DataFrame()
        if len(sig) >= 2 and len(lasso_sel) >= 1:
            score += 3
            report_lines.append(f"  {len(sig)} significant predictors, {len(lasso_sel)} Lasso-selected — STRONG")
        elif len(sig) >= 1 or len(lasso_sel) >= 1:
            score += 2
            report_lines.append(f"  {len(sig)} significant, {len(lasso_sel)} Lasso-selected — MODERATE")
        elif len(pr) > 0:
            score += 1
            report_lines.append(f"  Regression run but no significant predictors — WEAK/DESCRIPTIVE")
    checks.append({"criterion": "Primary regression (internalization)", "score": score - prev, "max": 3})

    # Check 6: Secondary analysis
    prev = score
    max_score += 2
    exists, msg = check_file("stage10_secondary_report.csv", "Secondary analysis")
    report_lines.append(f"\n{msg}")
    if exists:
        score += 2
        report_lines.append(f"  Secondary endpoint analysis completed")
    checks.append({"criterion": "Secondary analysis (DAR retention)", "score": score - prev, "max": 2})

    # Check 7: Within-target comparison
    prev = score
    max_score += 2
    exists, msg = check_file("stage11_within_target_stats.csv", "Within-target comparison")
    report_lines.append(f"\n{msg}")
    if exists:
        wt = pd.read_csv("stage11_within_target_stats.csv")
        if len(wt) > 0:
            score += 2
            report_lines.append(f"  Within-target analysis completed ({len(wt)} comparisons)")
        else:
            score += 1
            report_lines.append(f"  Within-target analysis ran but no multi-ADC targets")
    checks.append({"criterion": "Within-target subgroup analysis", "score": score - prev, "max": 2})

    # Check 8: Sensitivity checks
    prev = score
    max_score += 2
    exists, msg = check_file("stage12_sensitivity_report.txt", "Sensitivity analysis")
    report_lines.append(f"\n{msg}")
    if exists:
        report_text = Path("stage12_sensitivity_report.txt").read_text()
        if "bootstrap" in report_text.lower():
            score += 2
            report_lines.append(f"  Sensitivity checks (bootstrap, Cook's d, alternatives) completed")
        else:
            score += 1
    checks.append({"criterion": "Sensitivity / robustness checks", "score": score - prev, "max": 2})

    # Check 9: Sample size adequacy
    prev = score
    max_score += 1
    n_adcs = count_csv_rows("stage6_retained_predictions.csv")
    if n_adcs >= 15:
        score += 1
        report_lines.append(f"\n  Sample size: {n_adcs} ADCs — ADEQUATE for exploratory analysis")
    elif n_adcs >= 8:
        score += 0.5
        report_lines.append(f"\n  Sample size: {n_adcs} ADCs — MARGINAL")
    else:
        report_lines.append(f"\n  Sample size: {n_adcs} ADCs — UNDERPOWERED")
    checks.append({"criterion": "Sample size adequacy", "score": score - prev, "max": 1})

    # Check 10: Benchmark vs predicted concordance
    prev = score
    max_score += 2
    exists, msg = check_file("stage8_benchmark_descriptors.csv", "Benchmark descriptors")
    if exists:
        bench = pd.read_csv("stage8_benchmark_descriptors.csv")
        deposited = bench[bench["source"] == "deposited"]
        predicted = bench[bench["source"].str.contains("predicted", na=False)]
        if len(deposited) > 0 and len(predicted) > 0:
            score += 2
            report_lines.append(f"\n  Benchmark concordance: {len(deposited)} deposited vs "
                               f"{len(predicted)} predicted structures compared")
        else:
            score += 1
    checks.append({"criterion": "Deposited vs predicted concordance", "score": score - prev, "max": 2})

    # ── Overall assessment ────────────────────────────────────────
    pct = (score / max_score * 100) if max_score > 0 else 0

    report_lines.append(f"\n{'=' * 60}")
    report_lines.append(f"OVERALL EVIDENCE SCORE: {score:.1f} / {max_score} ({pct:.0f}%)")
    report_lines.append(f"{'=' * 60}")

    if pct >= 75:
        verdict = "GO — Strong evidence base for manuscript"
        report_lines.append(f"\n  ✓ {verdict}")
        report_lines.append(f"    Proceed to Stage 14 (manuscript drafting)")
    elif pct >= 50:
        verdict = "CONDITIONAL GO — Adequate for descriptive/exploratory framing"
        report_lines.append(f"\n  ~ {verdict}")
        report_lines.append(f"    Frame as exploratory/hypothesis-generating")
        report_lines.append(f"    Acknowledge limitations prominently")
    else:
        verdict = "CAUTION — Evidence base needs strengthening"
        report_lines.append(f"\n  ⚠ {verdict}")
        if not has_outcome:
            report_lines.append(f"    Priority: fill outcome template from literature")

    # Manuscript framing guidance
    report_lines.append(f"\n── Manuscript Framing Guidance ──")
    if has_outcome and score >= max_score * 0.5:
        report_lines.append("  • Title: keep 'predictors' framing")
        report_lines.append("  • Frame: cross-target retrospective analysis")
        report_lines.append("  • Claims: qualified by sample size and prediction quality")
    else:
        report_lines.append("  • Consider reframing as: 'Structural Landscape of ADC-Target")
        report_lines.append("    Complexes from Structure Prediction: A Computational Survey'")
        report_lines.append("  • Emphasise descriptor extraction methodology over prediction")
        report_lines.append("  • Position outcome associations as hypothesis-generating")

    # ── Write outputs ─────────────────────────────────────────────
    checks_df = pd.DataFrame(checks)
    checks_df.to_csv("stage13_evidence_checklist.csv", index=False)

    report_text = "\n".join(report_lines)
    Path("stage13_evidence_report.txt").write_text(report_text)
    print(report_text)

    print(f"\n  Outputs:")
    print(f"    stage13_evidence_checklist.csv")
    print(f"    stage13_evidence_report.txt")


if __name__ == "__main__":
    main()
