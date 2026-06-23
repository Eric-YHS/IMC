#!/bin/bash
# IMC 2026 one-click submit: compile + test + submit
# Usage: bash submit.sh 186
#
# Requires KATTIS_USER and KATTIS_PASS in the environment.
set -e
cd "$(dirname "$0")"

VER="$1"
if [[ -z "$VER" ]]; then
    echo "Usage: bash submit.sh <version_number>"
    echo "  Example: bash submit.sh 186"
    echo ""
    echo "Actions:"
    echo "  1. Compile qem_v<VERSION>.cpp"
    echo "  2. Local test on data/1.in (cube)"
    echo "  3. Submit to Kattis via submit_one.sh (with token retry)"
    echo ""
    echo "Credentials must be provided via KATTIS_USER and KATTIS_PASS."
    exit 1
fi

FILE="qem_v${VER}.cpp"
EXE="qem_v${VER}.exe"

if [[ ! -f "$FILE" ]]; then
    echo "ERROR: $FILE not found"
    echo "Available:"
    ls qem_v*.cpp 2>/dev/null | sed 's/qem_v//;s/\.cpp//' | sort -n | tr '\n' ' '
    echo ""
    exit 1
fi

echo "=== [1/3] Compiling $FILE ==="
if grep -q '#include "meshoptimizer.h"' "$FILE"; then
    g++ -std=c++11 -O3 -o "$EXE" "$FILE" simplifier.cpp 2>&1
else
    g++ -std=c++11 -O3 -o "$EXE" "$FILE" 2>&1
fi
echo "  OK: $EXE"

echo "=== [2/3] Testing on cube ==="
LOCAL_RESULT="results/v${VER}_local.json"
mkdir -p results
./"$EXE" < ../data/1.in > "results/v${VER}_case1.out" 2>"results/v${VER}_case1.err"
echo "  output: results/v${VER}_case1.out"
tail -n 2 "results/v${VER}_case1.err"

# Run high-fidelity local proxy evaluator and save JSON.
# Use Conda python because MSYS2 python3 lacks numpy/scipy.
PYTHON="${PYTHON:-$(which python 2>/dev/null || which python3)}"
"$PYTHON" -m proxy_evaluator.calibrate run-solver "$FILE" \
    --cases cases_for_local_eval.json \
    --ssim-mode gaussian \
    --keep-outputs results/v${VER}_outputs \
    --json > "$LOCAL_RESULT"
echo "  local result: $LOCAL_RESULT"

# Extract local score and validity from the JSON
LOCAL_VALID=$("$PYTHON" -c "import json,sys; d=json.load(open('$LOCAL_RESULT')); print(d.get('1',{}).get('is_valid',False))")
LOCAL_SSIM=$("$PYTHON" -c "import json,sys; d=json.load(open('$LOCAL_RESULT')); print(d.get('1',{}).get('final_ssim',0.0))")
echo "  local valid=$LOCAL_VALID ssim=$LOCAL_SSIM"

if [[ "$LOCAL_VALID" != "True" ]]; then
    echo "ERROR: local proxy evaluator reports invalid mesh. Aborting submission."
    exit 1
fi

if "$PYTHON" -c "import sys; sys.exit(0 if float('$LOCAL_SSIM') >= 0.9 else 1)"; then
    :
else
    echo "ERROR: local proxy evaluator reports SSIM < 0.9. Aborting submission."
    exit 1
fi

echo "=== [3/3] Submitting to Kattis ==="
bash submit_one.sh "$FILE" "$LOCAL_RESULT"
