#!/usr/bin/env bash
# test_far_sequences.sh — sequences at distance 1 or more from every cluster are still clustered
# Run from the repository root: bash ancestralclust/test_far_sequences.sh
#
# test_data/far_sequences.fasta holds 260 sequences close to one another and 60
# that differ from them at almost every base. With the release build's flags the
# 60 reach a round that has a single cluster, none of them nearer to it than
# distance 1. AncestralClust then read a cluster number it had never set for the
# first such sequences of a thread, and crashed (12S_Chon01-F_Chon01-R: 33,871
# sequences of 42-124 bp, segmentation fault on every attempt).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BINARY="$SCRIPT_DIR/ancestralclust"
INPUT="$SCRIPT_DIR/test_data/far_sequences.fasta"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: ancestralclust binary not found. Run 'make' in ancestralclust/ first." >&2
    exit 1
fi

# The flags build-tronko-db.sh passes: -b 4 -r 120 -p 75 for 30,000 to 40,000 sequences, 32 threads.
status=0
"$BINARY" -f -i "$INPUT" -b 4 -r 120 -p 75 -l "$(wc -l < "$INPUT")" -c 32 -d "$OUT" > "$OUT/log" 2>&1 || status=$?
if [[ "$status" -ne 0 ]]; then
    echo "FAIL: ancestralclust exited with status $status"
    tail -5 "$OUT/log"
    exit 1
fi
if grep -q '^BUG' "$OUT/log"; then
    echo "FAIL: ancestralclust reported an out-of-range cluster number"
    grep '^BUG' "$OUT/log" | head -5
    exit 1
fi
if ! diff <(grep '^>' "$INPUT" | sort) <(cat "$OUT"/*.fasta | grep '^>' | sort) > "$OUT/diff"; then
    echo "FAIL: the clusters do not hold every input sequence exactly once"
    head -10 "$OUT/diff"
    exit 1
fi
echo "PASS: all $(grep -c '^>' "$INPUT") sequences clustered, each exactly once"
