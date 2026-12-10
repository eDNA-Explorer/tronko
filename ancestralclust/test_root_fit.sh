#!/usr/bin/env bash
# test_root_fit.sh — a cluster whose tree has a branch at the 2.0 cap still gets a real root sequence
# Run from the repository root: bash ancestralclust/test_root_fit.sh
#
# Fitting the branch lengths of test_data/capped_branch.fasta puts a branch on its
# upper bound. The restart then moved it to -0.1 instead of just inside the bound,
# the fit ended on values it had never set, and the root sequence came out as one
# base repeated (218 As here). Which values it read depended on the compiler, so the
# same input gave different clusters on arm64 and x86-64.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BINARY="$SCRIPT_DIR/ancestralclust"
INPUT="$SCRIPT_DIR/test_data/capped_branch.fasta"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: ancestralclust binary not found. Run 'make' in ancestralclust/ first." >&2
    exit 1
fi

# Every sequence is a seed and -p 200 allows no cut: one cluster, one root.
"$BINARY" -f -i "$INPUT" -b 2 -r 86 -p 200 -l "$(wc -l < "$INPUT")" -c 8 -d "$OUT" -q "$OUT/roots" > "$OUT/log" 2>&1

root="$(grep -v '^>' "$OUT/roots")"
if [[ "$(echo "$root" | fold -w1 | sort -u | wc -l)" -lt 4 ]]; then
    echo "FAIL: the root sequence does not hold all four bases:"
    echo "$root"
    exit 1
fi
echo "PASS: the root sequence holds all four bases"
