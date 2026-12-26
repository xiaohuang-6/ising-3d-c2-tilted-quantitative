#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

TMPBIN="$(mktemp -d)"
trap 'rm -rf "$TMPBIN"' EXIT

echo "=== [1/5] Compile C++17 contour enumerators ==="
g++ -O3 -std=c++17 -fopenmp -Wall -Wextra -Wpedantic -Werror \
    src/enum_contours_dfs.cpp -o "$TMPBIN/enum_contours_dfs"
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror \
    src/enum_contours_animals.cpp -o "$TMPBIN/enum_contours_animals"
"$TMPBIN/enum_contours_dfs" --selftest
"$TMPBIN/enum_contours_animals" --selftest

echo "=== [2/5] Regenerate Method A (DFS) & Method B (18-nbr cube animals) counts ==="
"$TMPBIN/enum_contours_dfs" 18 "$TMPBIN/contours_dfs_18.json"
"$TMPBIN/enum_contours_animals" 20 "$TMPBIN/contours_animals_20.json"
diff -u data/contours_dfs_18.json "$TMPBIN/contours_dfs_18.json"
diff -u data/contours_animals_20.json "$TMPBIN/contours_animals_20.json"
echo "BYTE_IDENTICAL_CONTOURS=PASS"

echo "=== [3/5] Zero-float exact finite-box & tilted-cylinder verifier ==="
python3 -B src/exact_finite_boxes.py --selftest
python3 -B src/exact_finite_boxes.py "$TMPBIN/exact_finite_boxes.json"
diff -u data/exact_finite_boxes.json "$TMPBIN/exact_finite_boxes.json"
echo "BYTE_IDENTICAL_BOXES=PASS"

echo "=== [4/5] Exact python-flint Arb + Fraction theorem certification ==="
python3 -B src/certify_c2.py \
    --dfs "$TMPBIN/contours_dfs_18.json" \
    --animals "$TMPBIN/contours_animals_20.json" \
    --boxes "$TMPBIN/exact_finite_boxes.json" \
    --out "$TMPBIN/cert_c2.json"
diff -u data/cert_c2.json "$TMPBIN/cert_c2.json"
echo "BYTE_IDENTICAL_CERT=PASS"

echo "=== [5/5] Independent audit & 16-case adversarial tamper suite ==="
python3 -B src/verify_cert.py \
    --dfs "$TMPBIN/contours_dfs_18.json" \
    --animals "$TMPBIN/contours_animals_20.json" \
    --boxes "$TMPBIN/exact_finite_boxes.json" \
    --cert "$TMPBIN/cert_c2.json" \
    --tamper
