#!/usr/bin/env bash
set -euo pipefail

REPO_NAME="adc-struct-predict"
cd "$HOME/mdpi"

echo "══ [1/6] Writing .gitignore ══"
cat > .gitignore << 'GITIGNORE'
# ── Large / regenerable prediction artefacts ──
# CIF model files under seed_42 dirs (large, regenerable with OpenFold3)
results_stage4/*/*/seed_42/
results_stage5/*/*/seed_42/

# MSA alignments (large, regenerable)
results_stage4/*/msas/
results_stage5/*/msas/

# OpenFold3 intermediate tensors (large, regenerable)
results_stage4/*/openfold3_intermediates/
results_stage5/*/openfold3_intermediates/

# Raw HTML sequence scrapes
stage4_sequence_raw/

# ── Superseded / old versions ──
*_old*.py
*_old*.csv

# ── Deposited PDB files (re-downloadable from RCSB) ──
# Uncomment the next line to exclude them; they are small (~15 files)
# stage3_structures/*.pdb

# ── Python ──
__pycache__/
*.pyc
*.pyo
*.egg-info/
venv/
.venv/

# ── OS ──
.DS_Store
Thumbs.db
*~
*.swp

# ── IDE ──
.vscode/
.idea/
GITIGNORE

echo "══ [2/6] Writing requirements.txt ══"
cat > requirements.txt << 'REQS'
pandas>=2.0
numpy>=1.24
scipy>=1.14
statsmodels>=0.14
scikit-learn>=1.5
biopython>=1.83
freesasa>=2.2
python-docx>=1.1
requests>=2.31
REQS

echo "══ [3/6] Writing CITATION.cff ══"
cat > CITATION.cff << 'CFF'
cff-version: 1.2.0
message: "If you use this pipeline or its results, please cite the manuscript."
title: >-
  Design-Stage Structural Predictors of Productive Payload Delivery
  in Antibody-Drug Conjugates: A Cross-Target Retrospective Analysis
authors:
  - family-names: Adedeji
    given-names: John Adeyemo
    affiliation: "Osun State University Teaching Hospital, Osogbo, Nigeria"
  - family-names: Awe
    given-names: Olaitan
    affiliation: "African Society for Bioinformatics and Computational Biology (ASBCB)"
type: software
license: MIT
date-released: "2026-12-05"
keywords:
  - antibody-drug conjugates
  - structural biology
  - computational oncology
  - OpenFold3
  - drug design
  - structure prediction
CFF

echo "══ [4/6] Writing LICENSE ══"
cat > LICENSE << 'LIC'
MIT License

Copyright (c) 2026 John Adeyemo Adedeji

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
LIC

echo "══ [5/6] Writing README.md ══"
cat > README.md << 'README'
# adc-struct-predict

**Design-Stage Structural Predictors of Productive Payload Delivery in Antibody-Drug Conjugates: A Cross-Target Retrospective Analysis**

John Adeyemo Adedeji¹, Olaitan Awe²

¹ Osun State University Teaching Hospital, Osogbo, Nigeria
² African Society for Bioinformatics and Computational Biology (ASBCB)

---

## Overview

A 13-stage computational pipeline that tests whether structural descriptors extractable at the antibody-drug conjugate (ADC) design stage, before any wet-lab conjugation or cell-based assay, correlate with in vitro cytotoxic potency (IC50). The pipeline screens 25 approved and clinical-stage ADCs across 18 molecular targets, predicts antibody-antigen complex structures using OpenFold3, extracts six interface descriptors, and runs a full statistical analysis against published IC50 values.

## Key Findings

| Finding | Value |
|---------|-------|
| Strongest raw correlation with IC50 | Gap volume index: *r* = −0.657 (*p* = 0.109) |
| Only nominally significant result | ipTM vs log₁₀(IC50): *r* = −0.761 (*p* = 0.047) |
| Lasso-selected predictor | Gap volume index only (coef = −0.127) |
| Ridge top coefficients | Gap volume index (−0.764), ipTM (−0.671) |
| Bootstrap CIs excluding zero | Gap volume index [−0.991, −0.268]; ipTM [−0.902, −0.163] |
| Evidence score | 15.5 / 20 (78%), exploratory GO |

The study is exploratory (n = 7 for correlation analyses) and frames its results as hypothesis-generating.

## Pipeline Stages

| Stage | Script | Description | Key Output |
|-------|--------|-------------|------------|
| 1 | `run_stage1_search.py` | Literature and database search | `stage1_path1_log.csv`, `stage1_path2_log.csv` |
| 2 | `build_stage2_merge.py` | Candidate identification and merge | `stage2_merged_candidates.csv` (25 ADCs, 18 targets) |
| 3 | `run_stage3_fetch.py` | Structure acquisition from PDB | `stage3_structures/` (15 PDB files) |
| 4 | `build_openfold3_queries.py` | OpenFold3 query generation | `stage4_queries/` (18 JSON files) |
| 4b | *(GPU, Vast.ai)* | OpenFold3 inference | `results_stage4/` (18 predictions) |
| 5 | `build_stage5_benchmark.py` | Benchmark query generation | `stage5_queries/` (15 JSON files) |
| 5b | *(GPU, Vast.ai)* | OpenFold3 benchmark inference | `results_stage5/` (15 predictions) |
| 6 | `run_stage6_quality_filter.py` | Benchmark RMSD and quality filtering | `stage6_benchmark_rmsd.csv`, `stage6_retained_predictions.csv` (10 ADCs) |
| 7 | `run_stage7_descriptors.py` | Structural descriptor extraction | `stage7_descriptors.csv` (6 descriptors × 40 structures) |
| 8 | `run_stage8_outcome_linkage.py` | IC50 linkage from literature | `stage8_analysis_dataset.csv`, `stage8_outcome_data.csv` |
| 9 | `run_stage9_primary_analysis.py` | Exploratory analysis | Descriptor distributions |
| 10 | `run_stage10_secondary_analysis.py` | Correlation and regression | `stage10_correlation_matrix.csv`, `stage10_ols_summary.txt`, `stage10_regularised_coefs.csv` |
| 11 | `run_stage11_within_target.py` | Within-target comparison (TROP2) | `stage11_within_target_stats.csv` |
| 12 | `run_stage12_sensitivity.py` | Cook's D, bootstrap, sign consistency | `stage12_bootstrap_ci.csv`, `stage12_cooks_distance.csv` |
| 13 | `run_stage13_checklist.py` | Evidence synthesis | `stage13_evidence_checklist.csv` (15.5/20) |

## Repository Structure

```
adc-struct-predict/
│
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── .gitignore
├── sequences.fasta                       # Antibody/antigen sequences used for predictions
│
├── # ── Pipeline scripts ──
├── run_stage1_search.py                  # Stage 1: literature + database search
├── build_stage2_merge.py                 # Stage 2: dual-path merge
├── run_stage3_fetch.py                   # Stage 3: PDB structure download
├── build_openfold3_queries.py            # Stage 4: build OF3 query JSONs
├── stage4_fetch_sequences.py             # Stage 4: fetch antibody sequences
├── build_stage5_benchmark.py             # Stage 5: benchmark query generation
├── compare_stage5_predictions.py         # Stage 5→6: compare predictions to crystal
├── run_stage6_quality_filter.py          # Stage 6: RMSD benchmark + quality filter
├── run_stage7_descriptors.py             # Stage 7: FreeSASA, polar fraction, gap vol
├── run_stage8_outcome_linkage.py         # Stage 8: IC50 linkage
├── run_stage9_primary_analysis.py        # Stage 9: exploratory plots
├── run_stage10_secondary_analysis.py     # Stage 10: correlation + regression
├── run_stage11_within_target.py          # Stage 11: TROP2 within-target
├── run_stage12_sensitivity.py            # Stage 12: bootstrap, Cook's D, sign check
├── run_stage13_checklist.py              # Stage 13: evidence scoring
├── extract_manuscript_stats.py           # Extracts all stats for manuscript drafting
├── estimate_cost.py                      # Vast.ai GPU cost estimator
├── run_all_remaining.sh                  # Master runner: stages 8→13
├── rerun_stage12_13.sh                   # Re-run stages 12-13 only
│
├── # ── Tests ──
├── test_build_openfold3_queries.py
├── test_build_stage5_benchmark.py
├── test_compare_stage5_predictions.py
├── test_run_stage1_search.py
├── test_stage4_fetch_sequences.py
├── test_cpu_single_query.sh
│
├── # ── Stage 1-2 outputs ──
├── stage1_path1_log.csv                  # Thera-SAbDab / PDB search log
├── stage1_path1_structures.jsonl         # Structure-first hits
├── stage1_path2_log.csv                  # PubMed/PMC outcome search log
├── stage1_path2_results.jsonl            # Outcome-first hits
├── stage2_merged_candidates.csv          # 25 ADCs, 18 targets
├── stage2_merge_report.md                # Merge narrative
│
├── # ── Stage 3: deposited structures ──
├── stage3_structures/                    # 15 PDB files (benchmark set)
│   ├── 13HA.pdb ... 9VL2.pdb
├── stage3_acquisition_log.csv
├── stage3_acquisition_log.md
│
├── # ── Stage 4: OpenFold3 ADC predictions ──
├── stage4_queries/                       # 18 OF3 input JSONs
│   ├── a166.json ... tisotumab_vedotin_tivdak.json
├── stage4_manifest.csv
├── stage4_sequence_manifest.csv
├── stage4_missing_sequences.md
├── results_stage4/                       # 18 prediction directories
│   └── <adc_name>/
│       ├── experiment_config.json        # ✓ tracked
│       ├── inference_query_set.json      # ✓ tracked
│       ├── model_config.json             # ✓ tracked
│       ├── summary.txt                   # ✓ tracked
│       ├── msas/                         # ✗ .gitignored (large, regenerable)
│       ├── openfold3_intermediates/      # ✗ .gitignored (large)
│       └── <adc_name>/seed_42/           # ✗ .gitignored (CIF files, large)
│
├── # ── Stage 5: OpenFold3 benchmark predictions ──
├── stage5_queries/                       # 15 OF3 input JSONs
├── stage5_benchmark_manifest.csv
├── stage5_chain_extraction_log/          # 15 extraction logs
├── results_stage5/                       # 15 prediction directories (same structure as stage4)
│
├── # ── Stage 6-8 outputs ──
├── stage6_benchmark_rmsd.csv             # 15 benchmark Cα RMSDs (heavy, light, antigen)
├── stage6_stage4_confidence.csv          # ipTM/pTM/pLDDT for all 18 predictions
├── stage6_quality_report.csv             # Pass/fail for each prediction
├── stage6_retained_predictions.csv       # 10 ADCs that passed quality filter
├── stage7_descriptors.csv                # 6 descriptors × 40 structures
├── stage8_analysis_dataset.csv           # 10 ADCs with descriptors + outcomes
├── stage8_benchmark_descriptors.csv      # Benchmark descriptor reference
├── stage8_outcome_data.csv               # IC50 for 7/10 ADCs
├── stage8_outcome_template.csv           # Template used for manual IC50 entry
│
├── # ── Stage 10-13 outputs ──
├── stage10_correlation_matrix.csv        # Pearson/Spearman/Kendall for all descriptors
├── stage10_ols_summary.txt               # OLS regression output
├── stage10_regularised_coefs.csv         # Ridge + Lasso coefficients
├── stage10_secondary_report.csv          # Combined analysis report
├── stage11_within_target_stats.csv       # TROP2 subgroup (3 ADCs)
├── stage11_within_target_report.txt      # TROP2 narrative
├── stage12_bootstrap_ci.csv              # 10,000-resample bootstrap CIs
├── stage12_cooks_distance.csv            # Cook's D for each observation
├── stage12_alternative_models.csv        # Sign consistency across methods
├── stage12_sensitivity_report.txt        # Sensitivity narrative
├── stage13_evidence_checklist.csv        # 20-item evidence score (15.5/20)
├── stage13_evidence_report.txt           # GO/NO-GO verdict and rationale
│
└── manuscript_statistics.txt             # All stats extracted for manuscript drafting
```

## Descriptors

| Descriptor | Tool | Description |
|------------|------|-------------|
| `bsa_A2` | FreeSASA | Buried surface area at the antibody-antigen interface (Å²) |
| `epitope_sasa_A2` | FreeSASA | Solvent-accessible surface area of the epitope (Å²) |
| `polar_fraction` | BioPython | Ratio of polar to total atoms at the binding interface |
| `gap_volume_index` | Custom | ln(gap volume / interface area), interface shape complementarity |
| `avg_plddt` | OpenFold3 | Mean predicted local distance difference test score |
| `iptm` | OpenFold3 | Interface predicted template modelling score |

Eight additional descriptors (paratope SASA, interface residue/contact counts, VH:VL packing angle, CDR loop lengths) were specified in the pipeline design but could not be computed due to chain annotation limitations in the OpenFold3 mmCIF output format.

## Benchmark Validation

15 experimentally resolved antibody-antigen complexes re-predicted with the same OpenFold3 protocol:

| Chain | Median Cα RMSD (Å) | Mean (Å) | Range (Å) |
|-------|---------------------|----------|-----------|
| Heavy | 7.29 | 8.63 | 1.05 – 44.76 |
| Light | 2.23 | 6.47 | 1.30 – 55.23 |
| Antigen | 34.06 | 39.97 | 5.33 – 75.16 |

One outlier (7XQ8, polatuzumab vedotin) dominated the upper range. Excluding it, median heavy-chain RMSD was 7.18 Å and light-chain 2.18 Å. Antigen placement was consistently poor across all benchmarks, consistent with known limitations of de novo complex prediction for rigid-body docking.

## Quality Filtering

Thresholds applied to ADC predictions:
- ipTM ≥ 0.4
- Ranking score ≥ 0.4
- has_clash = 0

Result: 18 predictions assessed → 10 retained. Retained cohort mean ipTM = 0.527 (SD = 0.099).

## IC50 Cohort

| ADC | Target | IC50 (nM) | Source |
|-----|--------|-----------|--------|
| Pivekimab sunirine | CD123 | 0.00083 | ImmunoGen preclinical |
| Loncastuximab tesirine | CD19 | 0.0041 | Kahl et al. 2022 |
| Belantamab mafodotin | BCMA | 0.12 | Tai et al. 2014 |
| Gemtuzumab ozogamicin | CD33 | 0.16 | Hamann et al. 2002 |
| Mirvetuximab soravtansine | FRα | 0.5 | NCT02606305 |
| Datopotamab deruxtecan | TROP2 | 2.0 | Okajima et al. 2021 |
| Sacituzumab govitecan | TROP2 | 5.0 | Cardillo et al. 2011 |

Range: 0.00083 – 5.0 nM (nearly 4 orders of magnitude). Median: 0.16 nM.

## Statistical Summary

**Correlation analysis (n = 7):**
- Gap volume index vs IC50: *r* = −0.657 (*p* = 0.109), Spearman ρ = −0.643 (*p* = 0.119)
- ipTM vs IC50: *r* = −0.522 (*p* = 0.229), Spearman ρ = −0.750 (*p* = 0.052)
- ipTM vs log₁₀(IC50): *r* = −0.761 (*p* = 0.047) ← only nominally significant result

**Regression:**
- OLS (5 predictors, n = 7): R² = 0.858, adjusted R² = 0.147 (overfitting)
- Condition number: 3.37 × 10⁵ (BSA-epitope SASA collinearity, *r* = 0.993)
- Lasso selected gap volume index only (coef = −0.127)
- Ridge: gap volume index (−0.764), ipTM (−0.671)

**Sensitivity:**
- Cook's distance: 5/7 observations influential (D > 0.571)
- Bootstrap CIs (10,000 resamples) excluding zero: gap volume index [−0.991, −0.268], ipTM [−0.902, −0.163]
- Sign consistency: 4/5 descriptors consistent; epitope SASA unstable

**Within-target (TROP2, n = 3):**
- ipTM CV = 0.68%, avg pLDDT CV = 0.19% (prediction noise negligible)
- BSA CV = 22.2%, epitope SASA CV = 22.4% (genuine structural variation)

## Reproducibility

### Requirements

- Python ≥ 3.11
- Dependencies: `pip install -r requirements.txt`
- OpenFold3 for stages 4–5 only (requires GPU; we used Vast.ai with RTX 5000 Ada)

### Running stages 8–13 (CPU only, all inputs provided)

```bash
cd ~/mdpi
pip install -r requirements.txt
bash run_all_remaining.sh
```

Stages 1–5 involve database queries, literature review, sequence retrieval, and GPU inference. All intermediate outputs are provided so stages 6–13 can be re-run independently.

### Excluded files

Large files excluded via `.gitignore` (regenerable with OpenFold3):
- `results_stage*/*/msas/` — multiple sequence alignments
- `results_stage*/*/openfold3_intermediates/` — model intermediates
- `results_stage*/*/*/seed_42/` — predicted mmCIF structure files

The config JSONs and `summary.txt` for each prediction are tracked.

## Status

- [x] Stages 1–13 complete
- [x] Methods and Results sections drafted
- [ ] Abstract update (align with actual thresholds and endpoints)
- [ ] Introduction, Discussion, Conclusion
- [ ] Figures finalised for publication
- [ ] Submission to MDPI Pharmaceutics (deadline: March 15, 2027)

## License

MIT. See [LICENSE](LICENSE).
README

echo "══ [6/6] Git init, commit, and push ══"

# Initialise repo
git init

# Stage everything (respecting .gitignore)
git add -A

# Show what will be committed
echo ""
echo "── Files staged ──"
git status --short | head -60
STAGED_COUNT=$(git status --short | wc -l)
echo "... ($STAGED_COUNT files total)"
echo ""

# Commit
git commit -m "$(cat <<'COMMITMSG'
Initial commit: 13-stage ADC structural predictor pipeline

Complete pipeline for "Design-Stage Structural Predictors of
Productive Payload Delivery in Antibody-Drug Conjugates."

- 25 ADCs screened across 18 targets, 10 retained after quality filtering
- OpenFold3 predictions benchmarked against 15 crystal structures
- 6 structural descriptors extracted (BSA, epitope SASA, polar fraction,
  gap volume index, avg pLDDT, ipTM)
- IC50 as primary endpoint (7/10 ADCs)
- Key result: gap volume index and ipTM identified as candidate
  design-stage predictors (exploratory, n=7)
- Evidence score: 15.5/20 (78%)
COMMITMSG
)"

# Create private repo and push
if ! command -v gh &> /dev/null; then
    echo ""
    echo "⚠  gh CLI not found. Install and authenticate first:"
    echo "   sudo pacman -S github-cli   # Arch"
    echo "   gh auth login"
    echo ""
    echo "Then run:"
    echo "   cd ~/mdpi"
    echo "   gh repo create $REPO_NAME --private --source=. --push"
    exit 1
fi

if ! gh auth status &> /dev/null 2>&1; then
    echo ""
    echo "⚠  gh not authenticated. Run:  gh auth login"
    echo "Then run:"
    echo "   cd ~/mdpi"
    echo "   gh repo create $REPO_NAME --private --source=. --push"
    exit 1
fi

gh repo create "$REPO_NAME" --private --source=. --push --remote=origin

echo ""
echo "════════════════════════════════════════════════════════════"
echo "  ✓ Private repo created and pushed."
echo "  https://github.com/$(gh api user -q .login)/$REPO_NAME"
echo "════════════════════════════════════════════════════════════"
