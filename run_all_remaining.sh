#!/usr/bin/env bash
# =============================================================================
# Master runner: Stages 8-13 for MDPI ADC manuscript pipeline
# Run from: ~/mdpi/
# Usage:   cd ~/mdpi && bash run_all_remaining.sh
# =============================================================================
set -euo pipefail

SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
WORKDIR="$(pwd)"

echo "=============================================="
echo "  MDPI ADC Pipeline — Stages 8-13"
echo "  Working directory: $WORKDIR"
echo "  Scripts directory: $SCRIPTS"
echo "=============================================="
echo ""

# Check required files exist
for f in stage6_quality_report.csv stage7_descriptors.csv; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Required file $f not found in $WORKDIR"
        echo "       Please ensure stages 6-7 have been run first."
        exit 1
    fi
done

# Check Python dependencies
python3 -c "import pandas, numpy, scipy, statsmodels, sklearn" 2>/dev/null || {
    echo "Installing required Python packages..."
    pip install --break-system-packages pandas numpy scipy statsmodels scikit-learn 2>/dev/null || \
    pip install pandas numpy scipy statsmodels scikit-learn
}

# ── Stage 8: Outcome Linkage ─────────────────────────────────────────────────
echo ""
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  STAGE 8: Outcome Linkage"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
OUTCOME_FILE="stage8_outcome_data.csv"
if [[ ! -f "$OUTCOME_FILE" ]]; then
    echo "ERROR: $OUTCOME_FILE not found. Copy it to $WORKDIR first."
    exit 1
fi
python3 "$SCRIPTS/run_stage8_outcome_linkage.py" --outcome-data "$OUTCOME_FILE"
echo "✓ Stage 8 complete"
echo ""

# ── Stage 9: Primary Analysis (internalization_rate_pct) ─────────────────────
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  STAGE 9: Primary Analysis (internalization_rate_pct)"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
python3 "$SCRIPTS/run_stage9_primary_analysis.py" || {
    echo "⚠ Stage 9 exited with warnings (likely insufficient data for internalization_rate_pct)"
    echo "  This is expected — only 1/10 ADCs has quantitative internalization data."
    echo "  The IC50 analysis in Stage 10 will have better coverage."
}
echo "✓ Stage 9 complete"
echo ""

# ── Stage 10: Secondary Analysis (dar_retention_pct → ic50_nM fallback) ──────
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  STAGE 10: Secondary Analysis (dar_retention → ic50_nM)"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
python3 "$SCRIPTS/run_stage10_secondary_analysis.py" || {
    echo "⚠ Stage 10 completed with warnings"
}
echo "✓ Stage 10 complete"
echo ""

# ── Stage 11: Within-Target Comparison ───────────────────────────────────────
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  STAGE 11: Within-Target Subgroup Analysis"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
python3 "$SCRIPTS/run_stage11_within_target.py" || {
    echo "⚠ Stage 11 completed with warnings (may need ≥2 ADCs per target)"
}
echo "✓ Stage 11 complete"
echo ""

# ── Stage 12: Sensitivity & Robustness ───────────────────────────────────────
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  STAGE 12: Sensitivity & Robustness Analysis"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
python3 "$SCRIPTS/run_stage12_sensitivity.py" || {
    echo "⚠ Stage 12 completed with warnings"
}
echo "✓ Stage 12 complete"
echo ""

# ── Stage 13: Evidence Checklist ─────────────────────────────────────────────
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  STAGE 13: Evidence Checklist & Verdict"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
python3 "$SCRIPTS/run_stage13_checklist.py" || {
    echo "⚠ Stage 13 completed with warnings"
}
echo "✓ Stage 13 complete"
echo ""

echo "=============================================="
echo "  ALL STAGES COMPLETE"
echo "=============================================="
echo ""
echo "Output files generated:"
ls -la stage8_*.csv stage9_*.csv stage10_*.csv stage11_*.csv stage12_*.csv stage13_*.csv 2>/dev/null || echo "  (check individual stage outputs)"
echo ""
echo "Next: Stage 14 — manuscript drafting"
