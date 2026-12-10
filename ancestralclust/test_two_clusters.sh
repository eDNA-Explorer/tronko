#!/usr/bin/env bash
# test_two_clusters.sh — a round that makes two clusters has a threshold that is a number
# Run from the repository root: bash ancestralclust/test_two_clusters.sh
#
# The threshold of a round is the average distance between its clusters. The average
# left out the last cluster, so with two clusters it was 0/0, and every sequence was
# then assigned in that round, however far it was from both clusters.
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

# These flags cut the first round's tree into two clusters.
"$BINARY" -f -i "$INPUT" -b 3 -r 120 -p 50 -l "$(wc -l < "$INPUT")" -c 8 -d "$OUT" > "$OUT/log" 2>&1

thresholds="$(grep '^new average' "$OUT/log")"
if [[ -z "$thresholds" ]] || grep -qi 'nan' <<< "$thresholds"; then
    echo "FAIL: a round's threshold is not a number:"
    echo "$thresholds"
    exit 1
fi
echo "PASS: every round's threshold is a number"
