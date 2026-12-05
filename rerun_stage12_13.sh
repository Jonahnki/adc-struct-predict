#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
echo "━━━━ Re-running Stage 12 (fixed) ━━━━"
python3 run_stage12_sensitivity.py --dataset stage8_analysis_dataset.csv || {
  echo "⚠ Stage 12 had issues"; }
echo ""
echo "━━━━ Re-running Stage 13 ━━━━"
python3 run_stage13_checklist.py || {
  echo "⚠ Stage 13 had issues"; }
echo ""
echo "Done. Check stage12_sensitivity_report.txt and stage13_evidence_report.txt"
