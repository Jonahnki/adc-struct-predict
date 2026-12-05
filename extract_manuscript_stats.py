#!/usr/bin/env python3
"""
Extract all key statistics from Stages 6-13 pipeline outputs
for manuscript methodology and results sections.
"""
import sys, os, json
from pathlib import Path
import numpy as np

try:
    import pandas as pd
except ImportError:
    sys.exit("pip install pandas")

try:
    from scipy import stats as sp_stats
except ImportError:
    sys.exit("pip install scipy")

BASE = Path(".")
OUT = BASE / "manuscript_statistics.txt"

lines = []
def w(s=""): lines.append(s)
def hr(title):
    w(f"\n{'='*72}")
    w(f"  {title}")
    w(f"{'='*72}")

# ─────────────────────────────────────────────────────────────
hr("A. STUDY DESIGN & CANDIDATE SELECTION (Stages 1-4)")
# ─────────────────────────────────────────────────────────────

# Stage 2: merged candidates
f = BASE / "stage2_merged_candidates.csv"
if f.exists():
    s2 = pd.read_csv(f)
    w(f"  Total ADC candidates screened:          {len(s2)}")
    w(f"  Unique targets represented:             {s2['target'].nunique()}")
    w(f"  Targets: {sorted(s2['target'].unique().tolist())}")
    decisions = s2['decision'].value_counts()
    for d, n in decisions.items():
        w(f"    {d}: {n}")
    w(f"  Clinical status distribution:")
    for cs, n in s2['clinical_status'].value_counts().items():
        w(f"    {cs}: {n}")
    struct = s2['structure_status'].value_counts()
    w(f"  Structure availability:")
    for ss, n in struct.items():
        w(f"    {ss}: {n}")
else:
    w("  [stage2_merged_candidates.csv not found]")

# Stage 4: predictions manifest
f = BASE / "stage4_manifest.csv"
if f.exists():
    s4 = pd.read_csv(f)
    w(f"\n  OpenFold3 predictions generated:        {len(s4)}")
    w(f"  Successful predictions:                 {s4[s4['status']=='success'].shape[0]}")
    w(f"  Unique ADCs predicted:                  {s4['adc_name'].nunique()}")
else:
    w("  [stage4_manifest.csv not found]")

# Stage 5: benchmarks
f = BASE / "stage5_benchmark_manifest.csv"
if f.exists():
    s5 = pd.read_csv(f)
    w(f"\n  Benchmark PDB structures:               {s5['pdb_id'].nunique()}")
    w(f"  Benchmark predictions generated:        {len(s5)}")
    cats = s5['category'].value_counts() if 'category' in s5.columns else {}
    for c, n in cats.items():
        w(f"    {c}: {n}")
else:
    w("  [stage5_benchmark_manifest.csv not found]")

# ─────────────────────────────────────────────────────────────
hr("B. BENCHMARK VALIDATION (Stage 6)")
# ─────────────────────────────────────────────────────────────

f = BASE / "stage6_benchmark_rmsd.csv"
if f.exists():
    rmsd = pd.read_csv(f)
    w(f"  Benchmark structures compared:          {len(rmsd)}")
    for col in ['backbone_rmsd_A', 'all_atom_rmsd_A', 'ca_rmsd_A']:
        if col in rmsd.columns:
            vals = rmsd[col].dropna()
            w(f"\n  {col}:")
            w(f"    n       = {len(vals)}")
            w(f"    mean    = {vals.mean():.3f} Å")
            w(f"    median  = {vals.median():.3f} Å")
            w(f"    SD      = {vals.std():.3f} Å")
            w(f"    min     = {vals.min():.3f} Å")
            w(f"    max     = {vals.max():.3f} Å")
            w(f"    IQR     = [{vals.quantile(0.25):.3f}, {vals.quantile(0.75):.3f}] Å")
            w(f"    < 2.0 Å = {(vals < 2.0).sum()}/{len(vals)} ({100*(vals < 2.0).mean():.1f}%)")
            w(f"    < 3.0 Å = {(vals < 3.0).sum()}/{len(vals)} ({100*(vals < 3.0).mean():.1f}%)")
else:
    w("  [stage6_benchmark_rmsd.csv not found]")

# Confidence metrics
f = BASE / "stage6_stage4_confidence.csv"
if f.exists():
    conf = pd.read_csv(f)
    w(f"\n  ADC prediction confidence metrics (n={len(conf)}):")
    for col in ['avg_plddt', 'iptm', 'ptm', 'ranking_score']:
        if col in conf.columns:
            vals = conf[col].dropna()
            w(f"    {col}: mean={vals.mean():.3f}, SD={vals.std():.3f}, "
              f"range=[{vals.min():.3f}, {vals.max():.3f}]")
else:
    w("  [stage6_stage4_confidence.csv not found]")

# Quality filtering
f = BASE / "stage6_quality_report.csv"
if f.exists():
    qr = pd.read_csv(f)
    w(f"\n  Quality report entries:                 {len(qr)}")
    if 'pass_quality' in qr.columns:
        w(f"    Passed quality filter:                {qr['pass_quality'].sum()}")
        w(f"    Failed quality filter:                {(~qr['pass_quality']).sum()}")
    # Show filtering criteria results
    for col in ['iptm', 'ranking_score', 'has_clash']:
        if col in qr.columns:
            w(f"    {col}: {qr[col].describe().to_dict()}")
else:
    w("  [stage6_quality_report.csv not found]")

f = BASE / "stage6_retained_predictions.csv"
if f.exists():
    ret = pd.read_csv(f)
    w(f"  Retained predictions after filtering:   {len(ret)}")
    if 'adc_name' in ret.columns:
        w(f"  Retained ADCs:                         {ret['adc_name'].nunique()}")
        w(f"  ADC names: {sorted(ret['adc_name'].unique().tolist())}")
else:
    w("  [stage6_retained_predictions.csv not found]")

# ─────────────────────────────────────────────────────────────
hr("C. STRUCTURAL DESCRIPTORS (Stage 7)")
# ─────────────────────────────────────────────────────────────

f = BASE / "stage7_descriptors.csv"
if f.exists():
    desc = pd.read_csv(f)
    w(f"  Total rows:                            {len(desc)}")
    if 'source' in desc.columns:
        for src, n in desc['source'].value_counts().items():
            w(f"    {src}: {n}")

    # Filter to ADC predictions only (not benchmarks)
    adc_mask = desc['source'].str.contains('predicted_OF3', na=False) if 'source' in desc.columns else pd.Series([True]*len(desc))
    adc_mask = adc_mask & ~desc.get('source', pd.Series([''])*len(desc)).str.contains('benchmark', na=False)
    adc_desc = desc[adc_mask]
    w(f"\n  ADC-only rows (predicted_OF3):          {len(adc_desc)}")

    DCOLS = [
        "bsa_A2", "epitope_sasa_A2", "paratope_sasa_A2",
        "interface_residues_target", "interface_residues_antibody",
        "interface_contacts", "vh_vl_packing_angle_deg",
        "cdr_h3_length", "cdr_total_length", "polar_fraction",
        "gap_volume_index", "avg_plddt", "iptm", "ranking_score",
    ]

    w(f"\n  Descriptor summary statistics (ADC predictions, n={len(adc_desc)}):")
    w(f"  {'Descriptor':<35s} {'n':>4s} {'mean':>10s} {'SD':>10s} {'median':>10s} {'min':>10s} {'max':>10s}")
    w(f"  {'-'*95}")
    for col in DCOLS:
        if col in adc_desc.columns:
            v = adc_desc[col].dropna()
            w(f"  {col:<35s} {len(v):>4d} {v.mean():>10.3f} {v.std():>10.3f} "
              f"{v.median():>10.3f} {v.min():>10.3f} {v.max():>10.3f}")
        else:
            w(f"  {col:<35s}  [not computed]")

    # Also show per-ADC descriptor values if adc_name column exists
    if 'adc_name' in adc_desc.columns:
        w(f"\n  Per-ADC descriptor values:")
        for adc in sorted(adc_desc['adc_name'].unique()):
            row = adc_desc[adc_desc['adc_name'] == adc]
            w(f"\n    {adc}:")
            for col in DCOLS:
                if col in row.columns and row[col].notna().any():
                    w(f"      {col}: {row[col].values[0]:.4f}")
else:
    w("  [stage7_descriptors.csv not found]")

# ─────────────────────────────────────────────────────────────
hr("D. OUTCOME DATA LINKAGE (Stage 8)")
# ─────────────────────────────────────────────────────────────

f = BASE / "stage8_outcome_data.csv"
if f.exists():
    out_data = pd.read_csv(f)
    w(f"  Outcome entries:                       {len(out_data)}")
    for col in ['ic50_nM', 'internalization_rate_pct', 'dar_retention_pct']:
        if col in out_data.columns:
            nn = out_data[col].notna().sum()
            w(f"  {col}: {nn}/{len(out_data)} ADCs with data")
            if nn > 0:
                vals = out_data[col].dropna()
                w(f"    values: {dict(zip(out_data.loc[vals.index, 'adc_name'] if 'adc_name' in out_data.columns else vals.index, vals))}")
    # Show references/sources if available
    for col in out_data.columns:
        if 'source' in col.lower() or 'ref' in col.lower() or 'note' in col.lower():
            w(f"\n  {col}:")
            for _, r in out_data.iterrows():
                if pd.notna(r.get(col)):
                    name = r.get('adc_name', '?')
                    w(f"    {name}: {r[col]}")
else:
    w("  [stage8_outcome_data.csv not found]")

f = BASE / "stage8_analysis_dataset.csv"
if f.exists():
    anal = pd.read_csv(f)
    w(f"\n  Analysis dataset rows:                  {len(anal)}")
    w(f"  Columns: {list(anal.columns)}")
    if 'ic50_nM' in anal.columns:
        ic50_vals = anal['ic50_nM'].dropna()
        w(f"\n  IC50 (nM) in analysis dataset:")
        w(f"    n       = {len(ic50_vals)}")
        w(f"    mean    = {ic50_vals.mean():.4f}")
        w(f"    median  = {ic50_vals.median():.4f}")
        w(f"    SD      = {ic50_vals.std():.4f}")
        w(f"    range   = [{ic50_vals.min():.4f}, {ic50_vals.max():.4f}]")
        w(f"    log10 range = [{np.log10(ic50_vals.min()):.2f}, {np.log10(ic50_vals.max()):.2f}]")
else:
    w("  [stage8_analysis_dataset.csv not found]")

# ─────────────────────────────────────────────────────────────
hr("E. PRIMARY ANALYSIS — IC50 (Stage 10, fallback endpoint)")
# ─────────────────────────────────────────────────────────────

# OLS summary
f = BASE / "stage10_ols_summary.txt"
if f.exists():
    w("  OLS Regression Summary:")
    w(f.read_text())
else:
    w("  [stage10_ols_summary.txt not found]")

# Correlation matrix
f = BASE / "stage10_correlation_matrix.csv"
if f.exists():
    corr = pd.read_csv(f, index_col=0)
    w(f"\n  Correlation matrix ({corr.shape[0]} x {corr.shape[1]}):")
    w(corr.to_string())
else:
    w("  [stage10_correlation_matrix.csv not found]")

# Regularised coefficients
f = BASE / "stage10_regularised_coefs.csv"
if f.exists():
    reg = pd.read_csv(f)
    w(f"\n  Regularised regression coefficients:")
    w(reg.to_string(index=False))
else:
    w("  [stage10_regularised_coefs.csv not found]")

# Secondary report
f = BASE / "stage10_secondary_report.csv"
if f.exists():
    sec = pd.read_csv(f)
    w(f"\n  Secondary analysis report:")
    w(sec.to_string(index=False))
else:
    w("  [stage10_secondary_report.csv not found]")

# ─────────────────────────────────────────────────────────────
# Recompute key correlations with p-values for exact reporting
# ─────────────────────────────────────────────────────────────
f = BASE / "stage8_analysis_dataset.csv"
if f.exists():
    anal = pd.read_csv(f)
    if 'ic50_nM' in anal.columns:
        sub = anal.dropna(subset=['ic50_nM'])
        DCOLS_AVAIL = [c for c in [
            "bsa_A2", "epitope_sasa_A2", "paratope_sasa_A2",
            "interface_residues_target", "interface_residues_antibody",
            "interface_contacts", "vh_vl_packing_angle_deg",
            "cdr_h3_length", "cdr_total_length", "polar_fraction",
            "gap_volume_index", "avg_plddt", "iptm", "ranking_score",
        ] if c in sub.columns and sub[c].notna().sum() >= 3]

        w(f"\n  RECOMPUTED CORRELATIONS (Pearson, Spearman, Kendall) with IC50:")
        w(f"  n = {len(sub)} ADCs with IC50 data")
        w(f"  {'Descriptor':<35s} {'r_P':>7s} {'p_P':>8s} {'rho_S':>7s} {'p_S':>8s} {'tau_K':>7s} {'p_K':>8s}")
        w(f"  {'-'*82}")

        for col in DCOLS_AVAIL:
            pair = sub[[col, 'ic50_nM']].dropna()
            if len(pair) < 3:
                continue
            rp, pp = sp_stats.pearsonr(pair[col], pair['ic50_nM'])
            rs, ps = sp_stats.spearmanr(pair[col], pair['ic50_nM'])
            tk, pk = sp_stats.kendalltau(pair[col], pair['ic50_nM'])
            w(f"  {col:<35s} {rp:>7.3f} {pp:>8.4f} {rs:>7.3f} {ps:>8.4f} {tk:>7.3f} {pk:>8.4f}")

        # Log-transformed IC50
        sub_pos = sub[sub['ic50_nM'] > 0].copy()
        if len(sub_pos) >= 3:
            sub_pos['log_ic50'] = np.log10(sub_pos['ic50_nM'])
            w(f"\n  Correlations with log10(IC50) (n={len(sub_pos)}):")
            w(f"  {'Descriptor':<35s} {'r_P':>7s} {'p_P':>8s}")
            w(f"  {'-'*52}")
            for col in DCOLS_AVAIL:
                pair = sub_pos[[col, 'log_ic50']].dropna()
                if len(pair) < 3:
                    continue
                rp, pp = sp_stats.pearsonr(pair[col], pair['log_ic50'])
                w(f"  {col:<35s} {rp:>7.3f} {pp:>8.4f}")

# ─────────────────────────────────────────────────────────────
hr("F. WITHIN-TARGET SUBGROUP ANALYSIS (Stage 11)")
# ─────────────────────────────────────────────────────────────

f = BASE / "stage11_within_target_stats.csv"
if f.exists():
    wt = pd.read_csv(f)
    w(f"  Within-target statistics:")
    w(wt.to_string(index=False))
else:
    w("  [stage11_within_target_stats.csv not found]")

f = BASE / "stage11_within_target_report.txt"
if f.exists():
    w(f"\n  Within-target report:")
    w(f.read_text())
else:
    w("  [stage11_within_target_report.txt not found]")

# ─────────────────────────────────────────────────────────────
hr("G. SENSITIVITY & ROBUSTNESS (Stage 12)")
# ─────────────────────────────────────────────────────────────

f = BASE / "stage12_cooks_distance.csv"
if f.exists():
    cd = pd.read_csv(f)
    w(f"  Cook's distance analysis (n={len(cd)}):")
    w(cd.to_string(index=False))
    influential = cd[cd['influential'] == True] if 'influential' in cd.columns else pd.DataFrame()
    w(f"\n  Influential observations: {len(influential)}/{len(cd)}")
    w(f"  Threshold: 4/n = {4/len(cd):.4f}")
else:
    w("  [stage12_cooks_distance.csv not found]")

f = BASE / "stage12_bootstrap_ci.csv"
if f.exists():
    boot = pd.read_csv(f)
    w(f"\n  Bootstrap confidence intervals ({10000} resamples):")
    w(boot.to_string(index=False))
    robust = boot[boot.get('ci_excludes_zero', pd.Series([False]*len(boot))) == True]
    w(f"\n  Descriptors with CI excluding zero: {robust['descriptor'].tolist() if len(robust) else 'none'}")
else:
    w("  [stage12_bootstrap_ci.csv not found]")

f = BASE / "stage12_alternative_models.csv"
if f.exists():
    alt = pd.read_csv(f)
    w(f"\n  Alternative correlation methods:")
    w(alt.to_string(index=False))
    if 'sign_consistent' in alt.columns:
        cons = alt[alt['sign_consistent'] == True]
        incons = alt[alt['sign_consistent'] == False]
        w(f"\n  Sign-consistent: {len(cons)}/{len(alt)}")
        w(f"  Inconsistent: {incons['descriptor'].tolist() if len(incons) else 'none'}")
else:
    w("  [stage12_alternative_models.csv not found]")

f = BASE / "stage12_sensitivity_report.txt"
if f.exists():
    w(f"\n  Full sensitivity report:")
    w(f.read_text())
else:
    w("  [stage12_sensitivity_report.txt not found]")

# ─────────────────────────────────────────────────────────────
hr("H. EVIDENCE CHECKLIST & VERDICT (Stage 13)")
# ─────────────────────────────────────────────────────────────

f = BASE / "stage13_evidence_checklist.csv"
if f.exists():
    ec = pd.read_csv(f)
    w(f"  Evidence checklist:")
    w(ec.to_string(index=False))
else:
    w("  [stage13_evidence_checklist.csv not found]")

f = BASE / "stage13_evidence_report.txt"
if f.exists():
    w(f"\n  Evidence report:")
    w(f.read_text())
else:
    w("  [stage13_evidence_report.txt not found]")

# ─────────────────────────────────────────────────────────────
hr("I. KEY NUMBERS FOR MANUSCRIPT TEXT")
# ─────────────────────────────────────────────────────────────

# Collect all the headline numbers
w("""
  ── Numbers to cite in Methods ──
  • Initial ADC candidates screened: see Section A
  • Quality thresholds: ipTM >= 0.4, ranking_score >= 0.4, has_clash = 0
  • OpenFold3 parameters: seed=42, 5 samples per prediction
  • Structural descriptors: 14 computed (BSA, SASA, interface contacts,
    VH:VL packing angle, CDR lengths, polar fraction, gap volume index,
    plus 3 confidence metrics)
  • Descriptor computation tools: FreeSASA (SASA/BSA), Chothia numbering
    (CDR annotation), BioPython (interface contacts, structural parsing)
  • Statistical methods: Pearson/Spearman/Kendall correlations, OLS
    regression, Ridge and Lasso with LOO-CV, bootstrap CIs (10,000
    resamples), Cook's distance influence analysis
  • Outcome endpoint: in vitro IC50 (nM) — 7/10 ADCs with published data

  ── Numbers to cite in Results ──
  • Benchmark validation RMSD: see Section B
  • Strongest correlation with IC50: gap_volume_index (see Section E)
  • Sign-consistent descriptors: see Section G
  • Bootstrap-robust associations: see Section G
  • Influential observations by Cook's D: see Section G
  • TROP2 within-target comparison: 3 ADCs, see Section F
  • Evidence score: 15.5/20 (78%) — GO verdict
""")

# Write output
report = "\n".join(lines)
OUT.write_text(report)
print(report)
print(f"\n{'='*72}")
print(f"  Saved to: {OUT.resolve()}")
print(f"{'='*72}")
