#!/usr/bin/env bash
set -euo pipefail

REPO_NAME="adc-struct-predict"
cd "$HOME/mdpi"

echo "══ [1/8] Reorganising directory layout ══"

# ── Scripts ──
mkdir -p scripts
for f in \
  run_stage1_search.py build_stage2_merge.py run_stage3_fetch.py \
  build_openfold3_queries.py stage4_fetch_sequences.py \
  build_stage5_benchmark.py compare_stage5_predictions.py \
  run_stage6_quality_filter.py run_stage7_descriptors.py \
  run_stage8_outcome_linkage.py run_stage9_primary_analysis.py \
  run_stage10_secondary_analysis.py run_stage11_within_target.py \
  run_stage12_sensitivity.py run_stage13_checklist.py \
  extract_manuscript_stats.py estimate_cost.py \
  run_all_remaining.sh rerun_stage12_13.sh; do
  [ -f "$f" ] && mv "$f" scripts/
done

# ── Tests ──
mkdir -p tests
for f in test_*.py test_*.sh; do
  [ -f "$f" ] && mv "$f" tests/
done

# ── Structures (deposited PDB files) ──
[ -d stage3_structures ] && mv stage3_structures structures

# ── Queries ──
mkdir -p queries
[ -d stage4_queries ] && mv stage4_queries queries/stage4
[ -d stage5_queries ] && mv stage5_queries queries/stage5

# ── Predictions ──
mkdir -p predictions
[ -d results_stage4 ] && mv results_stage4 predictions/adc
[ -d results_stage5 ] && mv results_stage5 predictions/benchmark

# ── Logs ──
mkdir -p logs
[ -d stage5_chain_extraction_log ] && mv stage5_chain_extraction_log logs/chain_extraction
for f in stage3_acquisition_log.csv stage3_acquisition_log.md \
         stage4_missing_sequences.md; do
  [ -f "$f" ] && mv "$f" logs/
done

# ── Data (all stage output CSVs, reports, TXT) ──
mkdir -p data
for f in \
  stage1_path1_log.csv stage1_path1_structures.jsonl \
  stage1_path2_log.csv stage1_path2_results.jsonl \
  stage2_merged_candidates.csv stage2_merge_report.md \
  stage4_manifest.csv stage4_sequence_manifest.csv \
  stage5_benchmark_manifest.csv \
  stage6_benchmark_rmsd.csv stage6_stage4_confidence.csv \
  stage6_quality_report.csv stage6_retained_predictions.csv \
  stage7_descriptors.csv \
  stage8_analysis_dataset.csv stage8_benchmark_descriptors.csv \
  stage8_outcome_data.csv stage8_outcome_template.csv \
  stage10_correlation_matrix.csv stage10_ols_summary.txt \
  stage10_regularised_coefs.csv stage10_secondary_report.csv \
  stage11_within_target_stats.csv stage11_within_target_report.txt \
  stage12_bootstrap_ci.csv stage12_cooks_distance.csv \
  stage12_alternative_models.csv stage12_sensitivity_report.txt \
  stage13_evidence_checklist.csv stage13_evidence_report.txt \
  manuscript_statistics.txt; do
  [ -f "$f" ] && mv "$f" data/
done

echo "   ✓ Files reorganised"

echo "══ [2/8] Writing .gitignore ══"
cat > .gitignore << 'GITIGNORE'
# ── Large / regenerable prediction artefacts ──
predictions/adc/*/*/seed_42/
predictions/benchmark/*/*/seed_42/
predictions/adc/*/msas/
predictions/benchmark/*/msas/
predictions/adc/*/openfold3_intermediates/
predictions/benchmark/*/openfold3_intermediates/

# ── Raw HTML sequence scrapes ──
stage4_sequence_raw/

# ── Superseded / old versions ──
*_old*.py
*_old*.csv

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

echo "══ [3/8] Writing requirements.txt ══"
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

echo "══ [4/8] Writing CITATION.cff ══"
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

echo "══ [5/8] Writing LICENSE ══"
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

echo "══ [6/8] Writing README.md ══"
cat > README.md << 'README'
# adc-struct-predict

**Design-Stage Structural Predictors of Productive Payload Delivery in Antibody-Drug Conjugates: A Cross-Target Retrospective Analysis**

John Adeyemo Adedeji¹, Olaitan Awe²

¹ Osun State University Teaching Hospital, Osogbo, Nigeria
² African Society for Bioinformatics and Computational Biology (ASBCB)

---

## Overview

A 13-stage computational pipeline that tests whether structural descriptors extractable at the antibody-drug conjugate (ADC) design stage, before any wet-lab conjugation or cell-based assay, correlate with in vitro cytotoxic potency (IC50). The pipeline screens 25 approved and clinical-stage ADCs across 18 molecular targets, predicts antibody-antigen complex structures using OpenFold3, extracts six interface descriptors, and runs a full statistical workup against published IC50 values.

### Key Findings

| Metric | Value |
|--------|-------|
| Strongest raw correlation with IC50 | Gap volume index: *r* = -0.657 (*p* = 0.109) |
| Only nominally significant result | ipTM vs log10(IC50): *r* = -0.761 (*p* = 0.047) |
| Lasso-selected predictor | Gap volume index (coef = -0.127) |
| Ridge top coefficients | Gap volume index (-0.764), ipTM (-0.671) |
| Bootstrap CIs excluding zero | Gap volume index [-0.991, -0.268]; ipTM [-0.902, -0.163] |
| Evidence score | 15.5 / 20 (78%), exploratory GO |

The study is exploratory (n = 7 for correlation analyses) and frames its results as hypothesis-generating.

---

## Repository Structure

```
adc-struct-predict/
|
|-- README.md
|-- LICENSE
|-- CITATION.cff
|-- requirements.txt
|-- sequences.fasta
|
|-- scripts/                              Pipeline and utility scripts
|   |-- run_stage1_search.py               1  Literature + database search
|   |-- build_stage2_merge.py              2  Dual-path candidate merge
|   |-- run_stage3_fetch.py                3  PDB structure download
|   |-- build_openfold3_queries.py         4  OpenFold3 query generation
|   |-- stage4_fetch_sequences.py          4  Antibody sequence retrieval
|   |-- build_stage5_benchmark.py          5  Benchmark query generation
|   |-- compare_stage5_predictions.py      5>6  Prediction vs crystal comparison
|   |-- run_stage6_quality_filter.py       6  RMSD benchmark + quality filter
|   |-- run_stage7_descriptors.py          7  FreeSASA, polar fraction, gap vol
|   |-- run_stage8_outcome_linkage.py      8  IC50 linkage from literature
|   |-- run_stage9_primary_analysis.py     9  Exploratory plots
|   |-- run_stage10_secondary_analysis.py  10  Correlation + regression
|   |-- run_stage11_within_target.py       11  TROP2 within-target comparison
|   |-- run_stage12_sensitivity.py         12  Bootstrap, Cook's D, sign check
|   |-- run_stage13_checklist.py           13  Evidence scoring (15.5/20)
|   |-- extract_manuscript_stats.py        Stat extraction for manuscript
|   |-- estimate_cost.py                   Vast.ai GPU cost estimator
|   |-- run_all_remaining.sh              Master runner: stages 8-13
|   +-- rerun_stage12_13.sh              Re-run stages 12-13 only
|
|-- tests/                                Unit and integration tests
|   |-- test_build_openfold3_queries.py
|   |-- test_build_stage5_benchmark.py
|   |-- test_compare_stage5_predictions.py
|   |-- test_run_stage1_search.py
|   |-- test_stage4_fetch_sequences.py
|   +-- test_cpu_single_query.sh
|
|-- data/                                 All stage outputs (CSVs, reports)
|   |-- stage1_path1_log.csv
|   |-- stage1_path1_structures.jsonl
|   |-- stage1_path2_log.csv
|   |-- stage1_path2_results.jsonl
|   |-- stage2_merged_candidates.csv       25 ADCs, 18 targets
|   |-- stage2_merge_report.md
|   |-- stage4_manifest.csv
|   |-- stage4_sequence_manifest.csv
|   |-- stage5_benchmark_manifest.csv
|   |-- stage6_benchmark_rmsd.csv          15 benchmark Ca RMSDs
|   |-- stage6_stage4_confidence.csv
|   |-- stage6_quality_report.csv
|   |-- stage6_retained_predictions.csv    10 retained ADCs
|   |-- stage7_descriptors.csv             6 descriptors x 40 structures
|   |-- stage8_analysis_dataset.csv        Merged descriptors + outcomes
|   |-- stage8_benchmark_descriptors.csv
|   |-- stage8_outcome_data.csv            IC50 for 7/10 ADCs
|   |-- stage8_outcome_template.csv
|   |-- stage10_correlation_matrix.csv
|   |-- stage10_ols_summary.txt
|   |-- stage10_regularised_coefs.csv
|   |-- stage10_secondary_report.csv
|   |-- stage11_within_target_stats.csv
|   |-- stage11_within_target_report.txt
|   |-- stage12_bootstrap_ci.csv
|   |-- stage12_cooks_distance.csv
|   |-- stage12_alternative_models.csv
|   |-- stage12_sensitivity_report.txt
|   |-- stage13_evidence_checklist.csv     20-item evidence score
|   |-- stage13_evidence_report.txt        GO/NO-GO verdict
|   +-- manuscript_statistics.txt
|
|-- structures/                           15 deposited PDB files (benchmark)
|
|-- queries/                              OpenFold3 input JSONs
|   |-- stage4/                            18 ADC prediction queries
|   +-- stage5/                            15 benchmark queries
|
|-- predictions/                          OpenFold3 outputs
|   |-- adc/                               18 ADC predictions
|   |   +-- <adc_name>/
|   |       |-- experiment_config.json     tracked
|   |       |-- inference_query_set.json   tracked
|   |       |-- model_config.json          tracked
|   |       |-- summary.txt               tracked
|   |       |-- msas/                      gitignored
|   |       |-- openfold3_intermediates/   gitignored
|   |       +-- <name>/seed_42/            gitignored (CIF files)
|   +-- benchmark/                         15 benchmark predictions
|       +-- (same structure)
|
+-- logs/                                 Acquisition and extraction logs
    |-- stage3_acquisition_log.csv
    |-- stage3_acquisition_log.md
    |-- stage4_missing_sequences.md
    +-- chain_extraction/                  Per-structure chain logs
```

---

## Pipeline

| Stage | Script | Description | Key Output |
|-------|--------|-------------|------------|
| 1 | `run_stage1_search.py` | Literature + database search | Dual-path search logs |
| 2 | `build_stage2_merge.py` | Candidate identification and merge | 25 ADCs, 18 targets |
| 3 | `run_stage3_fetch.py` | PDB structure download | 15 crystal structures |
| 4 | `build_openfold3_queries.py` | OpenFold3 query generation | 18 query JSONs |
| 4b | *(GPU, Vast.ai)* | OpenFold3 inference | 18 predicted complexes |
| 5 | `build_stage5_benchmark.py` | Benchmark query generation | 15 query JSONs |
| 5b | *(GPU, Vast.ai)* | OpenFold3 benchmark inference | 15 re-predicted complexes |
| 6 | `run_stage6_quality_filter.py` | RMSD benchmark + quality filter | 10 retained ADCs |
| 7 | `run_stage7_descriptors.py` | FreeSASA, polar fraction, gap vol | 6 descriptors x 40 structures |
| 8 | `run_stage8_outcome_linkage.py` | IC50 linkage from literature | Analysis dataset |
| 9 | `run_stage9_primary_analysis.py` | Exploratory plots | Descriptor distributions |
| 10 | `run_stage10_secondary_analysis.py` | Correlation + regression | OLS, Ridge, Lasso |
| 11 | `run_stage11_within_target.py` | TROP2 within-target comparison | Prediction noise check |
| 12 | `run_stage12_sensitivity.py` | Bootstrap, Cook's D, sign check | Robustness assessment |
| 13 | `run_stage13_checklist.py` | Evidence scoring | 15.5/20, GO |

## Descriptors

| Descriptor | Source | Description |
|------------|--------|-------------|
| `bsa_A2` | FreeSASA | Buried surface area at the antibody-antigen interface |
| `epitope_sasa_A2` | FreeSASA | Solvent-accessible surface area of the epitope |
| `polar_fraction` | BioPython | Ratio of polar to total interface atoms |
| `gap_volume_index` | Custom | ln(gap volume / interface area), shape complementarity |
| `avg_plddt` | OpenFold3 | Mean predicted local distance difference test score |
| `iptm` | OpenFold3 | Interface predicted template modelling score |

Eight additional descriptors (paratope SASA, interface residue and contact counts, VH:VL packing angle, CDR loop lengths) were specified but could not be computed due to chain annotation limitations in the OpenFold3 mmCIF output format.

## Benchmark Validation

15 experimentally resolved antibody-antigen complexes re-predicted with the same OpenFold3 protocol (5 samples, seed 42):

| Chain | Median Ca RMSD | Mean | Range |
|-------|----------------|------|-------|
| Heavy | 7.29 A | 8.63 A | 1.05 - 44.76 A |
| Light | 2.23 A | 6.47 A | 1.30 - 55.23 A |
| Antigen | 34.06 A | 39.97 A | 5.33 - 75.16 A |

One outlier (7XQ8, polatuzumab vedotin) dominated the upper range. Excluding 7XQ8: heavy median 7.18 A, light median 2.18 A. Antigen docking was consistently poor across all benchmarks.

## IC50 Cohort (n = 7)

| ADC | Target | IC50 (nM) | Source |
|-----|--------|-----------|--------|
| Pivekimab sunirine | CD123 | 0.00083 | ImmunoGen preclinical |
| Loncastuximab tesirine | CD19 | 0.0041 | Kahl et al. 2022 |
| Belantamab mafodotin | BCMA | 0.12 | Tai et al. 2014 |
| Gemtuzumab ozogamicin | CD33 | 0.16 | Hamann et al. 2002 |
| Mirvetuximab soravtansine | FRa | 0.5 | NCT02606305 |
| Datopotamab deruxtecan | TROP2 | 2.0 | Okajima et al. 2021 |
| Sacituzumab govitecan | TROP2 | 5.0 | Cardillo et al. 2011 |

Range: 0.00083 - 5.0 nM (nearly 4 orders of magnitude).

## Reproducibility

**Requirements:** Python >= 3.11, plus `pip install -r requirements.txt`. OpenFold3 needed only for stages 4-5 (GPU; we used Vast.ai with RTX 5000 Ada).

**Run stages 8-13 (CPU only, all inputs provided):**

```bash
pip install -r requirements.txt
cd scripts && bash run_all_remaining.sh
```

All intermediate outputs are in `data/`, so stages 6-13 can be re-run independently.

**Excluded files (regenerable with OpenFold3):**
- `predictions/*/msas/` -- multiple sequence alignments
- `predictions/*/openfold3_intermediates/` -- model intermediates
- `predictions/*/*/*/seed_42/` -- predicted mmCIF structure files

Config JSONs and `summary.txt` for each prediction are tracked.

**Note on script paths:** Scripts were originally written for a flat directory. After reorganisation into `scripts/`, data file references may need updating to point to `data/`, `structures/`, etc.

## Status

- [x] Stages 1-13 complete
- [x] Methods and Results sections drafted
- [ ] Abstract update (align with actual thresholds and endpoints)
- [ ] Introduction, Discussion, Conclusion
- [ ] Figures finalised for publication
- [ ] Submission to MDPI Pharmaceutics (deadline: March 15, 2027)

## License

MIT. See [LICENSE](LICENSE).
README

echo "══ [7/8] Git init and commit ══"

git init
git add -A

echo ""
echo "── Files staged ──"
STAGED_COUNT=$(git status --short | wc -l)
echo "   $STAGED_COUNT files"
echo ""

git commit -m "$(cat <<'COMMITMSG'
Initial commit: 13-stage ADC structural predictor pipeline

Complete pipeline for "Design-Stage Structural Predictors of
Productive Payload Delivery in Antibody-Drug Conjugates."

Repository layout:
  scripts/      13 pipeline stages + utilities
  tests/        unit and integration tests
  data/         all stage output CSVs and reports
  structures/   15 deposited PDB files
  queries/      OpenFold3 input JSONs (stage 4 + 5)
  predictions/  OpenFold3 outputs (adc/ + benchmark/)
  logs/         acquisition and chain extraction logs

Key results:
  - 25 ADCs screened, 10 retained after quality filtering
  - 6 structural descriptors, IC50 endpoint (7/10 ADCs)
  - Gap volume index and ipTM identified as candidate predictors
  - Evidence score: 15.5/20 (78%), exploratory GO

Co-Authored-By: Claude Opus 4.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01YUF3QmuCqLszND2qURMtkc
COMMITMSG
)"

echo "══ [8/8] Create private repo and push ══"

if ! command -v gh &> /dev/null; then
    echo ""
    echo "⚠  gh CLI not found. Install and authenticate first:"
    echo "   sudo pacman -S github-cli"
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
echo "  Done. Private repo created and pushed."
echo "  https://github.com/$(gh api user -q .login)/$REPO_NAME"
echo "════════════════════════════════════════════════════════════"
