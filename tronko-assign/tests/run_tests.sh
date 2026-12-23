#!/usr/bin/env bash
# The tests of tronko-assign, as `make test` runs them (from tronko-assign/, or
# `make -C tronko-assign/tests test` from the repository root):
#   unit/test_nodestore                       node-store kernels and store against the legacy loop
#   ../../tests/integration/test_assignment_production_parity.sh   repository fixture, three read modes
#   integration/test_multibatch_parity.sh     repository fixture at -L 400 (ten batches)
#   integration/test_multitree_parity.sh      three-tree fixture (reads with several candidate trees)
#   integration/test_gap_fixtures.sh          mate rescue, production's command line, read content, read names
#   integration/test_bwamem3.sh               the BWA-MEM3 run's checks and failures (a stand-in aligner)
#   integration/test_pinned_aligner.sh        BWA-MEM3 gives the stored SAM on four fixture batches
#   integration/test_nodestore_paths.sh       node-store paths on the fixtures: self-check, block shapes, kernels
#   integration/test_path_options.sh          path options against their buffer sizes
#   integration/test_slot_cap.sh              candidate slots at cap 2 under AddressSanitizer (~15 s)
# The golden tests compare tronko-assign's output byte for byte with goldens made at one thread;
# they, test_nodestore_paths.sh and test_path_options.sh need tronko-assign and BWA-MEM3 built (make, make bwa-mem3).
# test_slot_cap.sh builds its own copy and needs -fsanitize=address. A test that finds no fixture
# or tool reports SKIP (exit 77), which is not a failure here. Environment of the golden tests: integration/golden_lib.sh.
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
# test_bwamem3.sh runs alone, first: it checks which indexes are staged in shared memory, which
# the other tests change. The rest run at the same time (each in its own scratch directory),
# and each one's output is printed whole, in the order below, when it ends. Together they stage
# about 180 MB of indexes in /dev/shm, more than a container's default 64 MB (docker run --shm-size=1g).
OUT=$(mktemp -d "${TMPDIR:-/tmp}/tronko-run-tests.XXXXXX")
trap 'rm -rf "$OUT"' EXIT
names=()
run() {
	local n=${#names[@]}
	names+=("$1")
	shift
	{ "$@"; echo $? > "$OUT/$n.rc"; } > "$OUT/$n.log" 2>&1 &
}
run integration/test_bwamem3.sh bash "$HERE/integration/test_bwamem3.sh"
wait
run unit/test_nodestore "$HERE/unit/test_nodestore"
run tests/integration/test_assignment_production_parity.sh bash "$ROOT/tests/integration/test_assignment_production_parity.sh"
run integration/test_multibatch_parity.sh bash "$HERE/integration/test_multibatch_parity.sh"
run integration/test_multitree_parity.sh bash "$HERE/integration/test_multitree_parity.sh"
run integration/test_gap_fixtures.sh bash "$HERE/integration/test_gap_fixtures.sh"
run integration/test_pinned_aligner.sh bash "$HERE/integration/test_pinned_aligner.sh"
run integration/test_nodestore_paths.sh bash "$HERE/integration/test_nodestore_paths.sh"
run integration/test_path_options.sh bash "$HERE/integration/test_path_options.sh"
run integration/test_slot_cap.sh bash "$HERE/integration/test_slot_cap.sh"
wait
fail=0
for i in "${!names[@]}"; do
	cat "$OUT/$i.log"
	rc=$(< "$OUT/$i.rc")
	case $rc in
	0) echo "== ${names[i]}: PASS" ;;
	77) echo "== ${names[i]}: SKIP" ;;
	*) echo "== ${names[i]}: FAIL (exit $rc)"; fail=1 ;;
	esac
done
exit $fail
