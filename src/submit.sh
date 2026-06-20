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
./"$EXE" < ../data/1.in 2>&1 | head -2
echo "  (see stderr above for vertex/face counts)"

echo "=== [3/3] Submitting to Kattis ==="
bash submit_one.sh "$FILE"
