#!/usr/bin/env bash
# test_two_groups.sh — two well-separated groups come out as two clusters
# Run from the repository root: bash ancestralclust/test_two_groups.sh
#
# The sequences of test_data/two_groups.fasta are all one length, so no column of a
# cluster's alignment is mostly gaps. AncestralClust then took the length of the
# cluster's root sequence as 0, every sequence measured 1 from that cluster, and most
# of one group was put in the other group's cluster.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BINARY="$SCRIPT_DIR/ancestralclust"
INPUT="$SCRIPT_DIR/test_data/two_groups.fasta"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: ancestralclust binary not found. Run 'make' in ancestralclust/ first." >&2
    exit 1
fi

"$BINARY" -f -i "$INPUT" -b 2 -r 40 -p 5 -l "$(wc -l < "$INPUT")" -c 8 -d "$OUT" > "$OUT/log" 2>&1

# One line per cluster: how many sequences of each group it holds.
found="$(for f in "$OUT"/*.fasta; do
    echo "a=$(grep -c '^>a' "$f" || true) b=$(grep -c '^>b' "$f" || true)"
done | sort)"
expected="a=0 b=150
a=150 b=0"
if [[ "$found" != "$expected" ]]; then
    echo "FAIL: expected one cluster per group, got:"
    echo "$found"
    exit 1
fi
echo "PASS: each group is one cluster"
