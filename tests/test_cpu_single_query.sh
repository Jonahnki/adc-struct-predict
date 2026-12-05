#!/usr/bin/env bash
# ============================================================
# OpenFold3 CPU Single-Query Test — OVHcloud
# ============================================================
# Purpose: Run ONE query on CPU to measure actual wall time
#          and peak memory, so you can decide whether CPU is
#          viable for all 31 queries within the $200 credit.
#
# Instance recommendation: b3-32 (8 vCores, 32GB RAM, $0.24/hr)
#   — cheapest option; enough RAM for CPU inference
#   — test will cost < $2 even if a query takes 8 hours
#
# Usage:
#   1. Launch a b3-32 instance on OVHcloud (Ubuntu 22.04)
#   2. SSH in
#   3. Upload this script + one small Stage 5 query JSON
#   4. chmod +x test_cpu_single_query.sh
#   5. Run inside tmux:
#        tmux new -s cpu_test
#        ./test_cpu_single_query.sh /path/to/query.json 2>&1 | tee cpu_test_log.txt
#
# What it does:
#   - Installs pixi + OpenFold3
#   - Runs ONE query with the openfold3-cpu environment
#   - Tracks wall time and peak RSS memory every 30 seconds
#   - Prints a summary at the end
# ============================================================
set -euo pipefail

# ── Argument ────────────────────────────────────────────────
QUERY="${1:?Usage: $0 /path/to/query.json}"
if [[ ! -f "$QUERY" ]]; then
    echo "ERROR: Query file not found: $QUERY"
    exit 1
fi

QUERY_NAME="$(basename "$QUERY" .json)"
WORKDIR="$HOME/openfold3_cpu_test"
OF3_DIR="$WORKDIR/openfold-3"
OUTPUT_DIR="$WORKDIR/output_${QUERY_NAME}"
MEMLOG="$WORKDIR/memory_log_${QUERY_NAME}.csv"

mkdir -p "$WORKDIR" "$OUTPUT_DIR"

echo "============================================"
echo " OpenFold3 CPU Test"
echo " Query: $QUERY_NAME"
echo " Started: $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
echo "============================================"

# ── Step 1: System packages ────────────────────────────────
echo ""
echo "[1/4] Installing system dependencies..."
sudo apt-get update -qq
sudo apt-get install -y -qq git curl time procps > /dev/null 2>&1
echo "       Done."

# ── Step 2: Install pixi ───────────────────────────────────
echo ""
echo "[2/4] Installing pixi..."
if ! command -v pixi &>/dev/null; then
    curl -fsSL https://pixi.sh/install.sh | bash
    export PATH="$HOME/.pixi/bin:$PATH"
fi
echo "       pixi version: $(pixi --version)"

# ── Step 3: Clone & set up OpenFold3 ───────────────────────
echo ""
echo "[3/4] Setting up OpenFold3 (CPU environment)..."
if [[ ! -d "$OF3_DIR" ]]; then
    cd "$WORKDIR"
    git clone https://github.com/aqlaboratory/openfold-3.git
fi
cd "$OF3_DIR"

# Set up CPU environment (downloads model weights etc.)
echo "       Running setup (this may take 10-20 min on first run)..."
SETUP_START=$(date +%s)
pixi run -e openfold3-cpu setup_openfold
SETUP_END=$(date +%s)
echo "       Setup completed in $(( (SETUP_END - SETUP_START) / 60 )) min."

# ── Step 4: Run the query with memory monitoring ───────────
echo ""
echo "[4/4] Running inference on CPU..."
echo "       Query: $QUERY"
echo "       Output: $OUTPUT_DIR"
echo "       Memory log: $MEMLOG"
echo ""

# Start memory monitor in background
echo "timestamp_utc,elapsed_min,rss_mb,vms_mb" > "$MEMLOG"
INFER_START=$(date +%s)

(
    while true; do
        sleep 30
        NOW=$(date +%s)
        ELAPSED_MIN=$(( (NOW - INFER_START) / 60 ))
        # Find the openfold3 python process and grab its memory
        PINFO=$(ps aux | grep "[p]ython.*openfold3" | head -1 || true)
        if [[ -n "$PINFO" ]]; then
            RSS_KB=$(echo "$PINFO" | awk '{print $6}')
            VSZ_KB=$(echo "$PINFO" | awk '{print $5}')
            RSS_MB=$(( RSS_KB / 1024 ))
            VSZ_MB=$(( VSZ_KB / 1024 ))
            echo "$(date -u '+%Y-%m-%d %H:%M:%S'),$ELAPSED_MIN,$RSS_MB,$VSZ_MB" >> "$MEMLOG"
            echo "  [monitor] ${ELAPSED_MIN}m elapsed | RSS: ${RSS_MB} MB | VMS: ${VSZ_MB} MB"
        fi
    done
) &
MONITOR_PID=$!

# Trap to clean up monitor on exit
trap "kill $MONITOR_PID 2>/dev/null || true" EXIT

# Run inference — 5 diffusion samples (matches your production config)
echo "--- Inference start: $(date -u '+%Y-%m-%d %H:%M:%S UTC') ---"

/usr/bin/time -v pixi run -e openfold3-cpu python -m openfold3.predict \
    --input "$QUERY" \
    --output_dir "$OUTPUT_DIR" \
    --num_diffusion_samples 5 \
    2>&1 | tee "$WORKDIR/inference_time_${QUERY_NAME}.txt"

INFER_END=$(date +%s)

# Stop monitor
kill $MONITOR_PID 2>/dev/null || true
trap - EXIT

# ── Summary ─────────────────────────────────────────────────
WALL_SECONDS=$(( INFER_END - INFER_START ))
WALL_HOURS=$(echo "scale=2; $WALL_SECONDS / 3600" | bc)
WALL_MIN=$(echo "scale=1; $WALL_SECONDS / 60" | bc)

PEAK_RSS=$(awk -F',' 'NR>1 {if($3+0 > max) max=$3+0} END {print max+0}' "$MEMLOG")

echo ""
echo "============================================"
echo " TEST COMPLETE"
echo "============================================"
echo " Query:          $QUERY_NAME"
echo " Wall time:      ${WALL_MIN} min  (${WALL_HOURS} hrs)"
echo " Peak RSS:       ${PEAK_RSS} MB"
echo ""
echo " ── Projections for all 31 queries ──"
echo ""

# Calculate projections
TOTAL_HOURS_SERIAL=$(echo "scale=1; $WALL_HOURS * 31" | bc)
COST_B3_32=$(echo "scale=2; $TOTAL_HOURS_SERIAL * 0.2415" | bc)
COST_B3_64=$(echo "scale=2; $TOTAL_HOURS_SERIAL * 0.4829" | bc)
COST_B3_128=$(echo "scale=2; $TOTAL_HOURS_SERIAL * 0.967" | bc)

echo " Serial (one at a time):"
echo "   Total time:   ${TOTAL_HOURS_SERIAL} hours"
echo "   b3-32 cost:   \$${COST_B3_32}"
echo "   b3-64 cost:   \$${COST_B3_64}"
echo "   b3-128 cost:  \$${COST_B3_128}"
echo ""

if (( PEAK_RSS < 28000 )); then
    echo " Memory is under 28 GB — b3-32 (32GB) should work."
    echo " Recommended instance: b3-32 at \$0.24/hr"
elif (( PEAK_RSS < 56000 )); then
    echo " Memory is 28-56 GB — need b3-64 (64GB)."
    echo " Recommended instance: b3-64 at \$0.48/hr"
else
    echo " Memory exceeds 56 GB — need b3-128 (128GB)."
    echo " Recommended instance: b3-128 at \$0.97/hr"
fi

echo ""
echo " ── Verdict ──"
echo ""
if (( $(echo "$COST_B3_32 < 200" | bc -l) )); then
    echo " ✓ VIABLE: All 31 queries fit within \$200 on b3-32."
elif (( $(echo "$COST_B3_64 < 200" | bc -l) )); then
    echo " ~ MARGINAL: Fits on b3-64 but not b3-32."
else
    echo " ✗ EXCEEDS \$200: GPU.ai is the better option for this step."
fi

echo ""
echo " Compare: GPU.ai A100 at ~25 min/query = ~13 hrs total, ~\$15-17"
echo "============================================"
echo ""
echo " Files saved:"
echo "   $MEMLOG"
echo "   $WORKDIR/inference_time_${QUERY_NAME}.txt"
echo "   $OUTPUT_DIR/"
echo ""
echo " Copy this summary and share with Claude to plan next steps."
