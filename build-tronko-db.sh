#!/bin/bash
# Build a tronko reference database replicating the CruxV2 pipeline.
#
# Pipeline steps (based on CALeDNA/crux tronko/build/ scripts):
#   1. AncestralClust pre-clustering (~20K seqs per cluster)
#   2. Per-cluster: FAMSA alignment + tree (--tree-tool) + nw_reroot
#   3. Merge/renumber clusters into tronko-build input directory
#   4. tronko-build -y (recursive partitioning by SP score, or by leaf count)
#   5. BWA and BWA-MEM3 index the reference FASTA
#
# Usage:
#   build-tronko-db.sh -f <input.fasta> -t <taxonomy.txt> -o <output_dir> \
#                      [-p <primer_name>] [-T <threads>] [-s <sp_threshold>] [-F]
#
# Options:
#   -f  Input reference FASTA (unaligned, single-line)
#   -t  Taxonomy file: accession<TAB>lineage, or rCRUX's accession<TAB>taxid<TAB>lineage,
#       which also writes <primer>_taxids.txt and <primer>_lineage_taxids.txt (the NCBI
#       taxid of every lineage path tronko-assign can print) and needs --taxdump
#   --taxdump DIR  NCBI taxdump (nodes.dmp, names.dmp, merged.dmp) the lineages were named from
#   -o  Output directory (will contain reference_tree.txt, FASTA, BWA index)
#   -p  Primer/marker name (default: marker)
#   -T  Threads for FAMSA, the tree tool and tronko-build (default: 8)
#   -s  SP-score threshold for tronko-build partitioning (default: 0.1)
#   -F  Use FastTree instead of RAxML (backward compat; default is now VeryFastTree)
#   --tree-tool <tool>  Set tree tool: raxml, fasttree, veryfasttree (default: veryfasttree)
#   -E  Export subtrees for ablation studies (passes -E to tronko-build)
#   -C  AncestralClust cutoff — max seqs before clustering (default: 25000)
#   -B  AncestralClust bin size — target seqs per cluster (default: 20000)
#   -P  AncestralClust -p, minimum descendants (default: 75)
#   -L  Legacy SP score, as main computes it (default: corrected)
#   --tree-seed N   seed for VeryFastTree/FastTree (default: the tool's own)
#   --cache-dir DIR intermediate files (default: <output_dir>/.cache)
#   -J  At most this many Step 2 clusters at once (default: no limit; the
#       thread shares decide, see Step 2). -J 1 runs one at a time on every thread
#   --tb-jobs N     tronko-build -J in Step 4: input clusters partitioned in
#                   parallel (default: 1, the sequential path)
#   --tb-threads N  tronko-build -c per Step 4 worker (default:
#                   threads / 3 / tb-jobs, at least 1)
#   --min-leaf N    partition by leaf count (tronko-build -v -f N) instead of
#                   by SP score
#   --ancestralclust-args, --famsa-args, --tree-args, --tronko-build-args,
#   --bwa-args "ARGS"
#                   extra arguments appended to that tool's command, split on
#                   spaces. --tree-args goes to the per-cluster tree tool of
#                   Step 2. All are recorded in build_metadata.json.
#   --rcrux-tag  rCRUX marker git tag this build's input came from, recorded
#                verbatim in build_metadata.json for provenance (optional)
#   --rcrux-commit SHA, --rcrux-tier NAME, --rcrux-tier-md5 MD5
#                the tag's commit, the tier the input is and that tier's md5,
#                for an input copied out of its rCRUX checkout, where the path
#                no longer says them (optional)

set -euo pipefail

# Defaults
PRIMER="marker"
THREADS=8
PARALLEL_JOBS=""
SP_THRESHOLD=0.1
TREE_TOOL="${TREE_TOOL:-veryfasttree}"
TREE_SEED="${TREE_SEED:-0}"
EXPORT_SUBTREES=0
LEGACY_SP=0
AC_CUTOFF=25000
AC_BIN_SIZE=20000
AC_DESCENDANTS=75
RCRUX_TAG=""
GIVEN_RCRUX_COMMIT=""; GIVEN_RCRUX_TIER=""; GIVEN_RCRUX_TIER_MD5=""
TAXDUMP=""
TB_JOBS=1
TB_THREADS=""
MIN_LEAF=""
AC_ARGS="" FAMSA_ARGS="" TREE_ARGS="" TB_ARGS="" BWA_ARGS=""
# With -J > 1, one thread for a cluster of fewer sequences (FAMSA, VeryFastTree/FastTree; not
# RAxML, which takes no fewer than 2): on a busy machine a multithreaded run of a small
# alignment mostly waits for its own descheduled threads (a 162-sequence 18S partition: 0.6 s
# on 1 thread, 149 s on 8), and only one-thread runs repeat exactly. Step 2 runs only -J
# clusters at once, so a larger cluster keeps its threads.
ONE_THREAD_BELOW=2000

# Handle long options by shifting them out before getopts
ARGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --tree-tool) TREE_TOOL="$2"; shift 2 ;;
        --tree-tool=*) TREE_TOOL="${1#*=}"; shift ;;
        --tree-seed) TREE_SEED="$2"; shift 2 ;;
        --tree-seed=*) TREE_SEED="${1#*=}"; shift ;;
        --cache-dir) SHARED_CACHE_DIR="$2"; shift 2 ;;
        --cache-dir=*) SHARED_CACHE_DIR="${1#*=}"; shift ;;
        --taxdump) TAXDUMP="$2"; shift 2 ;;
        --rcrux-tag) RCRUX_TAG="$2"; shift 2 ;;
        --rcrux-tag=*) RCRUX_TAG="${1#*=}"; shift ;;
        --rcrux-commit) GIVEN_RCRUX_COMMIT="$2"; shift 2 ;;
        --rcrux-tier) GIVEN_RCRUX_TIER="$2"; shift 2 ;;
        --rcrux-tier-md5) GIVEN_RCRUX_TIER_MD5="$2"; shift 2 ;;
        --tb-jobs) TB_JOBS="$2"; shift 2 ;;
        --tb-jobs=*) TB_JOBS="${1#*=}"; shift ;;
        --tb-threads) TB_THREADS="$2"; shift 2 ;;
        --min-leaf) MIN_LEAF="$2"; shift 2 ;;
        --ancestralclust-args) AC_ARGS="$2"; shift 2 ;;
        --famsa-args) FAMSA_ARGS="$2"; shift 2 ;;
        --tree-args) TREE_ARGS="$2"; shift 2 ;;
        --tronko-build-args) TB_ARGS="$2"; shift 2 ;;
        --bwa-args) BWA_ARGS="$2"; shift 2 ;;
        --tb-threads=*) TB_THREADS="${1#*=}"; shift ;;
        *) ARGS+=("$1"); shift ;;
    esac
done
set -- "${ARGS[@]}"

while getopts "f:t:o:p:T:s:FELC:B:P:J:" opt; do
    case $opt in
        f) INPUT_FASTA="$OPTARG" ;;
        t) INPUT_TAXONOMY="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        p) PRIMER="$OPTARG" ;;
        T) THREADS="$OPTARG" ;;
        s) SP_THRESHOLD="$OPTARG" ;;
        F) TREE_TOOL="fasttree" ;;
        E) EXPORT_SUBTREES=1 ;;
        L) LEGACY_SP=1 ;;
        C) AC_CUTOFF="$OPTARG" ;;
        B) AC_BIN_SIZE="$OPTARG" ;;
        P) AC_DESCENDANTS="$OPTARG" ;;
        J) PARALLEL_JOBS="$OPTARG" ;;
        *) echo "Usage: $0 -f <fasta> -t <taxonomy> -o <outdir> [-p primer] [-T threads] [-s sp_threshold] [-F] [-E] [-C cutoff] [-B binsize] [-P descendants] [-J parallel_jobs]" >&2; exit 1 ;;
    esac
done

# The extra arguments are written into build_metadata.json as JSON strings.
case "$AC_ARGS$FAMSA_ARGS$TREE_ARGS$TB_ARGS$BWA_ARGS" in
    *[\"\\]*) echo "ERROR: extra tool arguments cannot contain quotes or backslashes" >&2; exit 1 ;;
esac
read -r -a AC_ARGV <<< "$AC_ARGS"
read -r -a FAMSA_ARGV <<< "$FAMSA_ARGS"
read -r -a TREE_ARGV <<< "$TREE_ARGS"
read -r -a TB_ARGV <<< "$TB_ARGS"
read -r -a BWA_ARGV <<< "$BWA_ARGS"
PARTITION_FLAGS=(-s -u "$SP_THRESHOLD")
[[ -z "$MIN_LEAF" ]] || PARTITION_FLAGS=(-v -f "$MIN_LEAF")

# These are written into build_metadata.json as JSON numbers, and divide the thread count.
[[ "$SP_THRESHOLD" =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: -s needs a number like 0.1, got '$SP_THRESHOLD'" >&2; exit 1; }
for n in "$THREADS" "${PARALLEL_JOBS:-1}" "$TB_JOBS" "${MIN_LEAF:-1}"; do
    [[ "$n" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: threads, job counts and --min-leaf must be whole numbers of at least 1, got '$n'" >&2; exit 1; }
done

# Validate required args
if [[ -z "${INPUT_FASTA:-}" || -z "${INPUT_TAXONOMY:-}" || -z "${OUTPUT_DIR:-}" ]]; then
    echo "ERROR: -f, -t, and -o are required" >&2
    exit 1
fi

if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "ERROR: Input FASTA not found: $INPUT_FASTA" >&2
    exit 1
fi

if [[ ! -f "$INPUT_TAXONOMY" ]]; then
    echo "ERROR: Taxonomy file not found: $INPUT_TAXONOMY" >&2
    exit 1
fi
# rCRUX's taxonomy carries a taxid per accession; tronko-build reads accession, lineage.
TAXONOMY_COLUMNS="$(awk -F '\t' '{ print NF }' "$INPUT_TAXONOMY" | sort -u)"
case "$TAXONOMY_COLUMNS" in
    2) [[ -z "$TAXDUMP" ]] || { echo "ERROR: --taxdump needs a taxonomy with taxids (accession, taxid, lineage)" >&2; exit 1; } ;;
    3) for f in nodes.dmp names.dmp merged.dmp; do
           [[ -n "$TAXDUMP" && -f "$TAXDUMP/$f" ]] || { echo "ERROR: a taxonomy with taxids needs --taxdump DIR holding nodes.dmp, names.dmp and merged.dmp" >&2; exit 1; }
       done ;;
    *) echo "ERROR: $INPUT_TAXONOMY must have 2 or 3 tab-separated columns on every line" >&2; exit 1 ;;
esac

# Verify tools
for tool in ancestralclust famsa nw_reroot tronko-build tronko-convert bwa bwa-mem3 fasta2phyml.pl python3; do
    if ! command -v "$tool" &>/dev/null; then
        echo "ERROR: $tool not found on PATH" >&2
        exit 1
    fi
done

# Find raxml binary (could be raxmlHPC-PTHREADS, raxmlHPC-PTHREADS-SSE3, etc.)
RAXML_BIN=""
for name in raxmlHPC-PTHREADS-SSE3 raxmlHPC-PTHREADS-AVX2 raxmlHPC-PTHREADS raxmlHPC; do
    if command -v "$name" &>/dev/null; then
        RAXML_BIN="$name"
        break
    fi
done

case "$TREE_TOOL" in
    raxml)
        if [[ -z "$RAXML_BIN" ]]; then
            echo "ERROR: No raxmlHPC variant found on PATH (use -F for FastTree)" >&2
            exit 1
        fi
        echo "Using RAxML: $RAXML_BIN"
        ;;
    veryfasttree)
        if command -v VeryFastTree &>/dev/null; then
            TREE_BIN="VeryFastTree"
            echo "Using VeryFastTree: $(command -v VeryFastTree)"
        else
            echo "ERROR: VeryFastTree not found on PATH" >&2
            exit 1
        fi
        ;;
    fasttree)
        if command -v FastTree &>/dev/null; then
            TREE_BIN="FastTree"
            echo "Using FastTree: $(command -v FastTree)"
        else
            echo "ERROR: FastTree not found on PATH" >&2
            exit 1
        fi
        ;;
    *)
        echo "ERROR: Unknown TREE_TOOL: $TREE_TOOL (options: raxml, fasttree, veryfasttree)" >&2
        exit 1
        ;;
esac

# Setup directories — use shared cache if provided, otherwise per-output cache
CACHE_DIR="${SHARED_CACHE_DIR:-$OUTPUT_DIR/.cache}"
AC_DIR="$CACHE_DIR/ancestralclust"
NEWICK_DIR="$CACHE_DIR/newick"
MERGED_DIR="$CACHE_DIR/merged"
mkdir -p "$AC_DIR" "$NEWICK_DIR" "$MERGED_DIR" "$OUTPUT_DIR"
TAXID_TAXONOMY=""
if [[ "$TAXONOMY_COLUMNS" == 3 ]]; then
    TAXID_TAXONOMY="$INPUT_TAXONOMY"
    INPUT_TAXONOMY="$CACHE_DIR/taxonomy.2col.txt"
    cut -f1,3 "$TAXID_TAXONOMY" > "$INPUT_TAXONOMY"
fi

# No cleanup trap — cache persists for resume on failure
# To force a clean rebuild, delete $OUTPUT_DIR/.cache/ and $OUTPUT_DIR/.step4_done

NUM_SEQS=$(grep -c '^>' "$INPUT_FASTA")
echo "================================================================"
echo "  tronko-build CruxV2 pipeline"
echo "================================================================"
echo "  Input:      $INPUT_FASTA ($NUM_SEQS sequences)"
echo "  Taxonomy:   $INPUT_TAXONOMY"
echo "  Output:     $OUTPUT_DIR"
echo "  Threads:    $THREADS"
echo "  SP thresh:  $SP_THRESHOLD"
echo "  Tree tool:  $TREE_TOOL (${TREE_BIN:-$RAXML_BIN})"
echo "  AC cutoff:  $AC_CUTOFF (cluster if > this many seqs)"
echo "  AC binsize: $AC_BIN_SIZE (target seqs per cluster)"
echo "  AC descend: $AC_DESCENDANTS (ancestralclust -p parameter)"
echo "  Parallel:   ${PARALLEL_JOBS:-no limit on} jobs (Step 2)"
echo "================================================================"

# Helper: unwrap multi-line FASTA to single-line
unwrap_fasta() {
    local infile="$1"
    local outfile="$2"
    awk '/^>/ { if (seq) print seq; print; seq="" ; next } { seq = seq $0 } END { if (seq) print seq }' "$infile" > "$outfile"
}

# =========================================================================
# STEP 0: Sanitize input FASTA (replace IUPAC ambiguity codes with N)
# =========================================================================
# AncestralClust only accepts A/C/G/T/N — replace R/Y/W/S/M/K/H/B/V/D with N
CLEAN_FASTA="$CACHE_DIR/input_clean.fasta"
if [[ -f "$CLEAN_FASTA" ]]; then
    echo "Using cached sanitized FASTA: $CLEAN_FASTA"
else
    echo "Sanitizing input FASTA (replacing IUPAC ambiguity codes with N)..."
    sed '/^>/!s/[RYWSMKHBVDrywsmkhbvd]/N/g' "$INPUT_FASTA" > "$CLEAN_FASTA"
    echo "  Done."
fi
# Use sanitized FASTA for clustering (original kept for other steps)
CLUSTER_INPUT_FASTA="$CLEAN_FASTA"

# =========================================================================
# STEP 1: AncestralClust pre-clustering
# =========================================================================
echo ""
echo "=== Step 1/5: AncestralClust pre-clustering ==="
STEP1_START=$(date +%s)
BUILD_STARTED_AT=$(date -Is)

if [[ -f "$AC_DIR/.step1_done" ]]; then
    NUM_CLUSTERS=$(ls "$AC_DIR"/*.fasta 2>/dev/null | wc -l | tr -d ' ')
    echo "  CACHED: Step 1 already complete ($NUM_CLUSTERS clusters). Skipping."
    # AncestralClust sometimes writes cluster FASTAs after .step1_done is touched.
    # Generate taxonomy for any clusters that are missing it.
    for cluster_fasta in "$AC_DIR"/*.fasta; do
        cluster_id=$(basename "$cluster_fasta" .fasta)
        if [[ ! -f "$AC_DIR/${cluster_id}_taxonomy.txt" ]]; then
            echo "  Generating missing taxonomy for cluster $cluster_id..."
            grep '^>' "$cluster_fasta" | sed 's/^>//' | cut -d' ' -f1 | sort > "$CACHE_DIR/accs_${cluster_id}.txt"
            sort "$INPUT_TAXONOMY" | join -t$'\t' "$CACHE_DIR/accs_${cluster_id}.txt" - > "$AC_DIR/${cluster_id}_taxonomy.txt"
            rm "$CACHE_DIR/accs_${cluster_id}.txt"
            echo "  Cluster $cluster_id: $(wc -l < "$AC_DIR/${cluster_id}_taxonomy.txt") taxonomy entries"
        fi
    done
elif [[ "$NUM_SEQS" -le "$AC_CUTOFF" ]]; then
    echo "Only $NUM_SEQS sequences (below cutoff $AC_CUTOFF) — skipping clustering"
    # Single cluster: just copy (use sanitized FASTA)
    cp "$CLUSTER_INPUT_FASTA" "$AC_DIR/0.fasta"
    # Extract taxonomy for these sequences
    cp "$INPUT_TAXONOMY" "$AC_DIR/0_taxonomy.txt"
    NUM_CLUSTERS=1
    touch "$AC_DIR/.step1_done"
else
    # Calculate AncestralClust parameters (CruxV2 formula)
    NUM_BINS=$(( (NUM_SEQS + AC_BIN_SIZE - 1) / AC_BIN_SIZE ))
    NUM_SEEDS=$(( NUM_BINS * 30 ))
    if [[ "$NUM_SEEDS" -gt 4000 ]]; then
        NUM_SEEDS=4000
    fi

    # Count lines in input for -l parameter (ancestralclust defaults to 10000)
    NUM_LINES=$(wc -l < "$CLUSTER_INPUT_FASTA")

    echo "AncestralClust: $NUM_SEQS seqs -> $NUM_BINS bins, $NUM_SEEDS seeds, -p $AC_DESCENDANTS, -l $NUM_LINES"
    echo "Running: ancestralclust -f -i $CLUSTER_INPUT_FASTA -b $NUM_BINS -r $NUM_SEEDS -p $AC_DESCENDANTS -l $NUM_LINES -c $THREADS -d $AC_DIR"

    # Cap ancestralclust threads. Was capped at 4 (comment: "segfaults with high
    # thread counts") by 4bc9c21 on 2026-03-26. Four separate ancestralclust
    # segfault/buffer-overflow fixes have landed since (9611471, eb8e838,
    # ca8336b, 328ffdf) plus 3bf3778's tail-truncation/index-desync fix, none of
    # which re-tested the high-thread-count case, so it's unverified whether the
    # original crash is still live. mstr[opt.numthreads] and threads_array[threads]
    # are both correctly-sized VLAs (no fixed-size overflow), and each worker
    # allocates its own wavefront_aligner_new() rather than sharing one -- no
    # structural reason found for a thread-count-proportional crash. Raised to 32
    # (not higher) as a measured step: this phase is embarrassingly parallel
    # (WFA search per sequence) so real speedup is expected, but a large untested
    # jump maximizes blast radius if a live concurrency bug remains.
    AC_THREADS="$THREADS"
    if [[ "$AC_THREADS" -gt 32 ]]; then
        AC_THREADS=32
    fi

    AC_MAX_RETRIES=10
    AC_ATTEMPT=0
    while true; do
        AC_ATTEMPT=$((AC_ATTEMPT + 1))
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ancestralclust attempt $AC_ATTEMPT of $AC_MAX_RETRIES..."
        # Disable pipefail for ancestralclust (it interacts badly with signal handling)
        set +o pipefail
        if ancestralclust -f "${AC_ARGV[@]}" \
            -i "$CLUSTER_INPUT_FASTA" \
            -b "$NUM_BINS" \
            -r "$NUM_SEEDS" \
            -p "$AC_DESCENDANTS" \
            -l "$NUM_LINES" \
            -c "$AC_THREADS" \
            -d "$AC_DIR"; then
            set -o pipefail
            echo "[$(date '+%Y-%m-%d %H:%M:%S')] ancestralclust succeeded on attempt $AC_ATTEMPT"
            break
        else
            set -o pipefail
            echo "[$(date '+%Y-%m-%d %H:%M:%S')] ancestralclust failed (attempt $AC_ATTEMPT)" >&2
            if [[ "$AC_ATTEMPT" -ge "$AC_MAX_RETRIES" ]]; then
                echo "ERROR: ancestralclust failed after $AC_MAX_RETRIES attempts" >&2
                exit 1
            fi
            echo "Retrying in 5s..."
            sleep 5
            rm -rf "$AC_DIR"
            mkdir -p "$AC_DIR"
        fi
    done

    # AncestralClust can leave sequences out of every cluster (2 of 177,254 for
    # 18S_WANDA_AML2). Move them into the largest cluster so they stay in the
    # database, as clusters too small for a tree are below.
    largest=$(for f in "$AC_DIR"/*.fasta; do echo "$(grep -c '^>' "$f") $f"; done | sort -k1,1nr -k2 | sed -n 1p | cut -d' ' -f2-)
    cat "$AC_DIR"/*.fasta | awk 'NR == FNR { if (/^>/) seen[$1]; next } /^>/ { keep = !($1 in seen) } keep' \
        - "$CLUSTER_INPUT_FASTA" > "$CACHE_DIR/unclustered.fasta"
    if [[ -s "$CACHE_DIR/unclustered.fasta" ]]; then
        echo "  AncestralClust left $(grep -c '^>' "$CACHE_DIR/unclustered.fasta") seqs out of every cluster, moved into cluster $(basename "$largest" .fasta):"
        grep '^>' "$CACHE_DIR/unclustered.fasta" | sed 's/^>/    /'
        cat "$CACHE_DIR/unclustered.fasta" >> "$largest"
    fi
    rm "$CACHE_DIR/unclustered.fasta"

    # AncestralClust outputs {0..N-1}.fasta in the output directory.
    # We need to create matching taxonomy files for each cluster.
    echo "Splitting taxonomy by cluster..."
    # Pre-sort taxonomy once (avoids repeated sort + SIGPIPE with pipefail)
    sort "$INPUT_TAXONOMY" > "$CACHE_DIR/taxonomy_sorted.txt"
    for cluster_fasta in "$AC_DIR"/*.fasta; do
        cluster_id=$(basename "$cluster_fasta" .fasta)
        # Extract accessions from this cluster's FASTA
        grep '^>' "$cluster_fasta" | sed 's/^>//' | cut -d' ' -f1 | sort > "$CACHE_DIR/accs_${cluster_id}.txt"
        # Filter taxonomy to matching accessions
        join -t$'\t' "$CACHE_DIR/accs_${cluster_id}.txt" "$CACHE_DIR/taxonomy_sorted.txt" > "$AC_DIR/${cluster_id}_taxonomy.txt"
        rm "$CACHE_DIR/accs_${cluster_id}.txt"
        n_seqs=$(grep -c '^>' "$cluster_fasta")
        n_tax=$(wc -l < "$AC_DIR/${cluster_id}_taxonomy.txt")
        echo "  Cluster $cluster_id: $n_seqs seqs, $n_tax taxonomy entries"
    done
    rm -f "$CACHE_DIR/taxonomy_sorted.txt"

    NUM_CLUSTERS=$(ls "$AC_DIR"/*.fasta 2>/dev/null | wc -l | tr -d ' ')
    touch "$AC_DIR/.step1_done"
fi

STEP1_END=$(date +%s)
echo "Step 1 complete: $NUM_CLUSTERS clusters in $((STEP1_END - STEP1_START))s"

# =========================================================================
# STEP 2: Per-cluster alignment + tree building
# =========================================================================
echo ""
echo "=== Step 2/5: Per-cluster FAMSA + tree building ==="
STEP2_START=$(date +%s)

build_cluster_tree() {
    local cluster_fasta="$1"
    local cluster_id=$(basename "$cluster_fasta" .fasta)
    local outdir="$2"
    local cluster_threads="${3:-$THREADS}"
    local started=$SECONDS

    local n_seqs
    n_seqs=$(grep -c '^>' "$cluster_fasta")

    # Deduplicate sequences by name (truncated at first space or ':')
    # Also replace ':' with '_' in headers to prevent tree tool name truncation
    local dedup_fasta="$outdir/${cluster_id}_dedup.fasta"
    awk '/^>/{gsub(/:/, "_"); split($0,a," "); h=a[1]; if(seen[h]++){p=0; next} p=1; print; next} p{print}' "$cluster_fasta" > "$dedup_fasta"
    local n_dedup
    n_dedup=$(grep -c '^>' "$dedup_fasta")
    if [[ "$PARALLEL_JOBS" != 1 && "$TREE_TOOL" != "raxml" && "$n_dedup" -lt "$ONE_THREAD_BELOW" ]]; then
        cluster_threads=1
    fi
    if [[ "$n_dedup" -ne "$n_seqs" ]]; then
        echo "  Cluster $cluster_id ($n_seqs seqs, $n_dedup unique, $cluster_threads threads): aligning..."
    else
        echo "  Cluster $cluster_id ($n_seqs seqs, $cluster_threads threads): aligning..."
    fi

    # Skip clusters that are too small after dedup
    if [[ "$n_dedup" -lt 3 ]]; then
        echo "  Cluster $cluster_id: only $n_dedup unique seqs, skipping"
        rm -f "$dedup_fasta"
        return 1
    fi

    # FAMSA alignment
    famsa -t "$cluster_threads" "${FAMSA_ARGV[@]}" "$dedup_fasta" "$outdir/${cluster_id}_MSA.fasta" 2>/dev/null
    rm -f "$dedup_fasta"

    # Unwrap to single-line (tronko-build requirement)
    unwrap_fasta "$outdir/${cluster_id}_MSA.fasta" "$outdir/${cluster_id}_MSA_unwrapped.fasta"
    mv "$outdir/${cluster_id}_MSA_unwrapped.fasta" "$outdir/${cluster_id}_MSA.fasta"

    echo "  Cluster $cluster_id: building tree..."

    if [[ "$TREE_TOOL" == "veryfasttree" ]]; then
        # VeryFastTree with native -threads flag
        local seed_args=()
        [[ "${TREE_SEED:-0}" != "0" ]] && seed_args=("-seed" "$TREE_SEED")
        set +e
        # VeryFastTree 4.0.3 with 2+ threads segfaults, or exits 0 with a tree missing
        # sequences, on alignments with few distinct sequences; one thread never has.
        local vft_threads="$cluster_threads"
        [[ "$n_seqs" -lt 10000 ]] && vft_threads=1
        # -gamma, as tronko-build uses for the partition trees it builds itself.
        $TREE_BIN -threads "$vft_threads" "${seed_args[@]}" -nt -gtr -gamma -nosupport "${TREE_ARGV[@]}" "$outdir/${cluster_id}_MSA.fasta" \
            > "$outdir/RAxML_bestTree.${cluster_id}.unrooted" 2>"$outdir/${cluster_id}_tree.log"
        local tree_rc=$?
        set -e
        if [[ "$tree_rc" -ne 0 ]] || [[ ! -s "$outdir/RAxML_bestTree.${cluster_id}.unrooted" ]]; then
            echo "  WARNING: $TREE_BIN failed for cluster $cluster_id (exit $tree_rc). Log:"
            tail -20 "$outdir/${cluster_id}_tree.log"
            return 1
        fi
    elif [[ "$TREE_TOOL" == "fasttree" ]]; then
        # FastTree uses OMP_NUM_THREADS env var for threading
        local seed_args=()
        [[ "${TREE_SEED:-0}" != "0" ]] && seed_args=("-seed" "$TREE_SEED")
        set +e
        OMP_NUM_THREADS="$cluster_threads" \
        $TREE_BIN "${seed_args[@]}" -nt -gtr -gamma -nosupport "${TREE_ARGV[@]}" "$outdir/${cluster_id}_MSA.fasta" \
            > "$outdir/RAxML_bestTree.${cluster_id}.unrooted" 2>"$outdir/${cluster_id}_tree.log"
        local tree_rc=$?
        set -e
        if [[ "$tree_rc" -ne 0 ]] || [[ ! -s "$outdir/RAxML_bestTree.${cluster_id}.unrooted" ]]; then
            echo "  WARNING: $TREE_BIN failed for cluster $cluster_id (exit $tree_rc). Log:"
            tail -20 "$outdir/${cluster_id}_tree.log"
            return 1
        fi
    else
        # RAxML (CruxV2 uses raxmlHPC-PTHREADS with GTR+Gamma)
        local raxml_dir="$outdir/${cluster_id}_RAxML"
        mkdir -p "$raxml_dir"
        # run inside the directory: fasta2phyml.pl cuts its argument at the first '.',
        # which in a path through the default .cache directory is not the extension
        (cd "$outdir" && fasta2phyml.pl "${cluster_id}_MSA.fasta")
        "$RAXML_BIN" --silent -m GTRGAMMA "${TREE_ARGV[@]}" \
            -w "$(cd "$raxml_dir" && pwd)" \
            -n 1 -p 1234 -T "$cluster_threads" \
            -s "$(cd "$outdir" && pwd)/${cluster_id}_MSA.phymlAln" 2>/dev/null || true
        if [[ ! -f "$raxml_dir/RAxML_bestTree.1" ]]; then
            echo "  ERROR: RAxML failed for cluster $cluster_id"
            return 1
        fi
        cp "$raxml_dir/RAxML_bestTree.1" "$outdir/RAxML_bestTree.${cluster_id}.unrooted"
    fi

    # Strip support values from FastTree trees: )0.996:0.068 -> ):0.068
    # (tronko-build's Newick parser doesn't handle support values)
    python3 -c "
import re, sys
with open(sys.argv[1]) as f: data = f.read()
with open(sys.argv[1], 'w') as f: f.write(re.sub(r'\)([0-9][0-9.eE+-]*):', '):', data))
" "$outdir/RAxML_bestTree.${cluster_id}.unrooted"

    # Midpoint rooting
    set +e
    nw_reroot "$outdir/RAxML_bestTree.${cluster_id}.unrooted" \
        > "$outdir/RAxML_bestTree.${cluster_id}.reroot" 2>/dev/null
    local reroot_rc=$?
    set -e
    if [[ "$reroot_rc" -ne 0 ]] || [[ ! -s "$outdir/RAxML_bestTree.${cluster_id}.reroot" ]]; then
        echo "  ERROR: nw_reroot failed for cluster $cluster_id"
        rm -f "$outdir/RAxML_bestTree.${cluster_id}.reroot"
        return 1
    fi

    echo "  Cluster $cluster_id: done in $((SECONDS - started))s on $cluster_threads threads"
}

echo "  Parallelism: ${PARALLEL_JOBS:-no limit on} jobs at once, threads shared by cluster size"

# Create log directory for per-cluster output
CLUSTER_LOG_DIR="$CACHE_DIR/cluster_logs"
mkdir -p "$CLUSTER_LOG_DIR"

# Track background job PIDs and their cluster IDs
declare -A CLUSTER_PIDS
CLUSTER_FAILURES=0

# Worker function: wraps build_cluster_tree + taxonomy copy, runs as background job
run_cluster() {
    local cluster_fasta="$1"
    local cluster_id=$(basename "$cluster_fasta" .fasta)

    build_cluster_tree "$cluster_fasta" "$NEWICK_DIR" "$2"
    local rc=$?
    if [[ "$rc" -ne 0 ]]; then
        return 1
    fi

    # Copy taxonomy (deduplicated + ':' replaced with '_' to match FASTA dedup)
    if [[ -f "$AC_DIR/${cluster_id}_taxonomy.txt" ]]; then
        awk -F'\t' -v OFS='\t' '{gsub(/:/, "_", $1)} !seen[$1]++' "$AC_DIR/${cluster_id}_taxonomy.txt" > "$NEWICK_DIR/${cluster_id}_taxonomy.txt"
    fi
    return 0
}

# AncestralClust can leave clusters too small for a tree (fewer than 3 sequences).
# Move their sequences into the largest cluster so they stay in the database.
LARGEST_CLUSTER=$(for f in "$AC_DIR"/*.fasta; do echo "$(grep -c '^>' "$f") $f"; done | sort -k1,1nr -k2 | sed -n 1p | cut -d' ' -f2-)
for cluster_fasta in "$AC_DIR"/*.fasta; do
    if [[ "$cluster_fasta" != "$LARGEST_CLUSTER" && "$(grep -c '^>' "$cluster_fasta")" -lt 3 ]]; then
        echo "  Cluster $(basename "$cluster_fasta" .fasta): fewer than 3 seqs, moved into cluster $(basename "$LARGEST_CLUSTER" .fasta)"
        cat "$cluster_fasta" >> "$LARGEST_CLUSTER"
        cat "${cluster_fasta%.fasta}_taxonomy.txt" >> "${LARGEST_CLUSTER%.fasta}_taxonomy.txt"
        rm "$cluster_fasta" "${cluster_fasta%.fasta}_taxonomy.txt"
    fi
done

# A job's thread count is fixed when it starts, so the clusters are launched
# largest first, each with a share of THREADS in proportion to n^1.5 (FastTree's
# time grows about as N^1.5 log N), and a job starts once its threads are free.
# A share never shrinks below its size's due: when the one-thread minimum makes
# them add up to more than THREADS, the small clusters take turns on what the
# large ones leave free. -J can cap how many run at once.
# With -J 1 each cluster gets every thread. Skipped and cached clusters are left
# out first, so a resumed run shares THREADS among the clusters it still builds.
TO_BUILD=()
while read -r n_seqs cluster_fasta; do
    cluster_id=$(basename "$cluster_fasta" .fasta)
    if [[ "$n_seqs" -lt 3 ]]; then
        echo "  Cluster $cluster_id: only $n_seqs seqs, skipping (need >=3 for tree)"
    elif [[ -s "$NEWICK_DIR/RAxML_bestTree.${cluster_id}.reroot" ]]; then
        echo "  Cluster $cluster_id ($n_seqs seqs): CACHED, skipping"
    else
        TO_BUILD+=("$n_seqs $cluster_fasta")
    fi
done < <(for f in "$AC_DIR"/*.fasta; do echo "$(grep -c '^>' "$f") $f"; done | sort -k1,1nr -k2)
CLUSTER_PLAN=()
[[ "${#TO_BUILD[@]}" -eq 0 ]] || mapfile -t CLUSTER_PLAN < <(printf '%s\n' "${TO_BUILD[@]}" \
    | awk -v T="$THREADS" -v one="$([[ "$PARALLEL_JOBS" == 1 ]] && echo 1 || echo 0)" '
        { n[NR] = $1; f[NR] = substr($0, index($0, " ") + 1); W += $1 ^ 1.5 }
        END {
            for (i = 1; i <= NR; i++) {
                t[i] = (one || W == 0) ? T : int(T * n[i] ^ 1.5 / W)
                if (t[i] < 1) t[i] = 1
                s += t[i]
            }
            # Spare threads from rounding down go to the largest clusters, one each in turn.
            if (!one && W > 0) for (i = 1; s < T; i = i % NR + 1) { t[i]++; s++ }
            for (i = 1; i <= NR; i++) print t[i], f[i]
        }')

declare -A JOB_THREADS
FREE_THREADS=$THREADS
RUNNING_JOBS=0
# Wait for any one cluster job to end and give back its threads.
wait_for_cluster() {
    FINISHED_PID=""
    set +e
    wait -n -p FINISHED_PID "${!CLUSTER_PIDS[@]}" 2>/dev/null
    local wait_rc=$?
    set -e
    if [[ -n "$FINISHED_PID" ]]; then
        if [[ "$wait_rc" -ne 0 ]]; then
            echo "  WARNING: Cluster ${CLUSTER_PIDS[$FINISHED_PID]} failed (see log in $CLUSTER_LOG_DIR/)"
            CLUSTER_FAILURES=$((CLUSTER_FAILURES + 1))
        fi
        FREE_THREADS=$((FREE_THREADS + JOB_THREADS[$FINISHED_PID]))
        unset "CLUSTER_PIDS[$FINISHED_PID]" "JOB_THREADS[$FINISHED_PID]"
    fi
    RUNNING_JOBS=$((RUNNING_JOBS - 1))
}

for planned in "${CLUSTER_PLAN[@]}"; do
    job_threads=${planned%% *}
    cluster_fasta=${planned#* }
    cluster_id=$(basename "$cluster_fasta" .fasta)
    n_seqs=$(grep -c '^>' "$cluster_fasta")

    # Wait for enough free threads, and a job slot under -J
    while [[ -n "$PARALLEL_JOBS" && "$RUNNING_JOBS" -ge "$PARALLEL_JOBS" ]] \
        || [[ "$RUNNING_JOBS" -gt 0 && "$job_threads" -gt "$FREE_THREADS" ]]; do
        wait_for_cluster
    done

    # Launch cluster processing in background
    run_cluster "$cluster_fasta" "$job_threads" > "$CLUSTER_LOG_DIR/${cluster_id}.log" 2>&1 &
    CLUSTER_PIDS[$!]="$cluster_id"
    JOB_THREADS[$!]=$job_threads
    FREE_THREADS=$((FREE_THREADS - job_threads))
    RUNNING_JOBS=$((RUNNING_JOBS + 1))
    echo "  Launched cluster $cluster_id (PID $!, $n_seqs seqs, $job_threads threads)"
done

# Wait for all remaining background jobs
for pid in "${!CLUSTER_PIDS[@]}"; do
    set +e
    wait "$pid"
    wait_rc=$?
    set -e
    if [[ "$wait_rc" -ne 0 ]]; then
        echo "  WARNING: Cluster ${CLUSTER_PIDS[$pid]} failed (see log in $CLUSTER_LOG_DIR/)"
        CLUSTER_FAILURES=$((CLUSTER_FAILURES + 1))
    else
        echo "  Cluster ${CLUSTER_PIDS[$pid]}: completed successfully"
    fi
done

# Print all cluster logs (in order) for visibility
for logfile in "$CLUSTER_LOG_DIR"/*.log; do
    if [[ -f "$logfile" ]]; then
        cat "$logfile"
    fi
done

# A failed cluster's sequences would be missing from the database.
if [[ "$CLUSTER_FAILURES" -gt 0 ]]; then
    echo "ERROR: $CLUSTER_FAILURES cluster(s) failed during Step 2" >&2
    exit 1
fi

STEP2_END=$(date +%s)
echo "Step 2 complete in $((STEP2_END - STEP2_START))s"

# =========================================================================
# STEP 3: Merge/renumber clusters for tronko-build
# =========================================================================
echo ""
echo "=== Step 3/5: Merge and renumber clusters ==="
STEP3_START=$(date +%s)

counter=0
for tree_file in "$NEWICK_DIR"/RAxML_bestTree.*.reroot; do
    # Extract original cluster ID from filename
    orig_id=$(basename "$tree_file" | sed 's/RAxML_bestTree\.\(.*\)\.reroot/\1/')

    # Check that all 3 files exist
    if [[ ! -f "$NEWICK_DIR/${orig_id}_MSA.fasta" ]] || [[ ! -f "$NEWICK_DIR/${orig_id}_taxonomy.txt" ]]; then
        echo "ERROR: cluster $orig_id has a tree but no MSA or taxonomy" >&2
        exit 1
    fi

    cp "$tree_file" "$MERGED_DIR/RAxML_bestTree.${counter}.reroot"
    cp "$NEWICK_DIR/${orig_id}_MSA.fasta" "$MERGED_DIR/${counter}_MSA.fasta"
    cp "$NEWICK_DIR/${orig_id}_taxonomy.txt" "$MERGED_DIR/${counter}_taxonomy.txt"

    # Also keep original FASTA for tronko-build partition mode
    if [[ -f "$AC_DIR/${orig_id}.fasta" ]]; then
        # same de-duplication and ':' replacement as the alignment, so it matches the tree
        awk '/^>/{gsub(/:/, "_"); split($0,a," "); h=a[1]; if(seen[h]++){p=0; next} p=1; print; next} p{print}' \
            "$AC_DIR/${orig_id}.fasta" > "$MERGED_DIR/${counter}.fasta"
    fi

    counter=$((counter + 1))
done

NUM_FINAL_CLUSTERS=$counter
STEP3_END=$(date +%s)
echo "Step 3 complete: $NUM_FINAL_CLUSTERS clusters renumbered in $((STEP3_END - STEP3_START))s"

if [[ "$NUM_FINAL_CLUSTERS" -eq 0 ]]; then
    echo "ERROR: No valid clusters produced. Cannot build database." >&2
    exit 1
fi

# =========================================================================
# STEP 4: tronko-build
# =========================================================================
echo ""
echo "=== Step 4/5: tronko-build ==="
STEP4_START=$(date +%s)

TRONKO_FLAGS="--tree-tool $TREE_TOOL"
if [[ "$EXPORT_SUBTREES" -eq 1 ]]; then
    TRONKO_FLAGS="$TRONKO_FLAGS -E"
fi
# Always name the SP formula: tronko-build's own default is --legacy-sp.
if [[ "$LEGACY_SP" -eq 1 ]]; then
    TRONKO_FLAGS="$TRONKO_FLAGS --legacy-sp"
else
    TRONKO_FLAGS="$TRONKO_FLAGS --corrected-sp"
fi
if [[ "${TREE_SEED:-0}" != "0" ]]; then
    TRONKO_FLAGS="$TRONKO_FLAGS --tree-seed $TREE_SEED"
fi
# tronko-build forks 3 partition pipelines per worker; with -J workers
# partitioning clusters at once, each pipeline gets threads/3/J.
TRONKO_THREADS=${TB_THREADS:-$(( THREADS / 3 / TB_JOBS ))}
if [[ "$TRONKO_THREADS" -lt 1 ]]; then TRONKO_THREADS=1; fi
TRONKO_BUILD=(tronko-build -y -e "$MERGED_DIR" -n "$NUM_FINAL_CLUSTERS" -d "$OUTPUT_DIR"
    "${PARTITION_FLAGS[@]}" $TRONKO_FLAGS "${TB_ARGV[@]}" -J "$TB_JOBS" -c "$TRONKO_THREADS")

# A finished tronko-build leaves .step4_done in the output directory (not the
# cache, which other builds may share): its start, end and command. A rerun into
# the same directory with the same command, such as a resumed release, skips it.
STEP4_DONE="$OUTPUT_DIR/.step4_done"
if [[ -s "$STEP4_DONE" && "$(sed -n 2p "$STEP4_DONE")" == "${TRONKO_BUILD[*]}" ]]; then
    read -r STEP4_START STEP4_END < "$STEP4_DONE"
    echo "  CACHED: Step 4 already complete. Skipping."
    # Step 5 gzips reference_tree.txt last; a rerun after that unpacks it for tronko-convert.
    if [[ ! -f "$OUTPUT_DIR/reference_tree.txt" ]]; then
        gunzip -c "$OUTPUT_DIR/reference_tree.txt.gz" > "$OUTPUT_DIR/reference_tree.txt.part"
        mv "$OUTPUT_DIR/reference_tree.txt.part" "$OUTPUT_DIR/reference_tree.txt"
    fi
else
    rm -f "$STEP4_DONE"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Running: ${TRONKO_BUILD[*]}"
    time "${TRONKO_BUILD[@]}"

    # Check for output
    if [[ ! -f "$OUTPUT_DIR/reference_tree.txt" ]]; then
        echo "ERROR: tronko-build did not produce reference_tree.txt" >&2
        exit 1
    fi

    STEP4_END=$(date +%s)
    # On disk before the marker says so: a VM that is powered off hard keeps neither or both.
    sync
    printf '%s %s\n%s\n' "$STEP4_START" "$STEP4_END" "${TRONKO_BUILD[*]}" > "$STEP4_DONE"
    sync
fi
echo "Step 4 complete in $((STEP4_END - STEP4_START))s"

# =========================================================================
# STEP 5: Finalize (concat FASTA + taxonomy, BWA index)
# =========================================================================
echo ""
echo "=== Step 5/5: Finalize (FASTA concat + BWA index) ==="
STEP5_START=$(date +%s)

# Concatenate final partition raw FASTAs (gap-free) and taxonomy
# final_partitions.txt is written by tronko-build listing leaf-level partition numbers
if [ ! -s "$OUTPUT_DIR/final_partitions.txt" ]; then
    echo "ERROR: tronko-build wrote no final_partitions.txt" >&2
    exit 1
fi
> "$OUTPUT_DIR/${PRIMER}.fasta"
> "$OUTPUT_DIR/${PRIMER}_taxonomy.txt"
while read -r partnum; do
    cat "$OUTPUT_DIR/partition${partnum}.fasta" >> "$OUTPUT_DIR/${PRIMER}.fasta"
    cat "$OUTPUT_DIR/partition${partnum}_taxonomy.txt" >> "$OUTPUT_DIR/${PRIMER}_taxonomy.txt"
done < "$OUTPUT_DIR/final_partitions.txt"
# The taxids go beside the taxonomy, in its row order, and the taxid of every lineage
# path tronko-assign can print (lineage_taxids.py) beside them.
if [[ -n "$TAXID_TAXONOMY" ]]; then
    awk -F '\t' -v OFS='\t' 'NR == FNR { taxid[$1] = $2; next }
        !($1 in taxid) { print "ERROR: no taxid for " $1 > "/dev/stderr"; exit 1 }
        { print $1, taxid[$1] }' "$TAXID_TAXONOMY" "$OUTPUT_DIR/${PRIMER}_taxonomy.txt" \
        > "$OUTPUT_DIR/${PRIMER}_taxids.txt"
    python3 "$(dirname "${BASH_SOURCE[0]}")/scripts/lineage_taxids.py" \
        --marker "$PRIMER" --build-dir "$OUTPUT_DIR" --taxdump "$TAXDUMP"
fi

# BWA index
echo "Building BWA index..."
# A tree that is not a numbered partition has no partition FASTA, so its
# sequences are missing from the FASTA above. tronko-build numbers every tree;
# this catches a build made with an older one.
if grep -qvE 'RAxML_bestTree\.partition[0-9]+\.reroot' "$OUTPUT_DIR/tree_list.txt"; then
    echo "ERROR: tree_list.txt has trees that are not numbered partitions (see check-orphaned-partitions.sh)" >&2
    exit 1
fi
bwa index "${BWA_ARGV[@]}" "$OUTPUT_DIR/${PRIMER}.fasta"
# tronko-assign aligns with BWA-MEM3 (make -C tronko-assign bwa-mem3) and would
# otherwise build this index beside the FASTA on its first run.
bwa-mem3 index "$OUTPUT_DIR/${PRIMER}.fasta"

# Convert reference tree to .trkb binary format (required by tronko-assign)
echo "Converting reference tree to .trkb format..."
tronko-convert -i "$OUTPUT_DIR/reference_tree.txt" -o "$OUTPUT_DIR/reference_tree.trkb"
gzip -f "$OUTPUT_DIR/reference_tree.txt"

STEP5_END=$(date +%s)
echo "Step 5 complete in $((STEP5_END - STEP5_START))s"

# =========================================================================
# Summary
# =========================================================================
TOTAL_TIME=$(( STEP5_END - STEP1_START ))
echo ""
echo "================================================================"
echo "  Build complete!"
echo "================================================================"
echo "  Total time:     ${TOTAL_TIME}s ($(( TOTAL_TIME / 60 ))m $(( TOTAL_TIME % 60 ))s)"
echo "  Clusters:       $NUM_FINAL_CLUSTERS"
echo "  Output files:"
# Not the per-partition files: tens of thousands of lines push a later error out of
# the release VM's 100 KiB console.
ls -lh "$OUTPUT_DIR"/ | grep -vE '^total| (partition[0-9]+[._]|RAxML_bestTree\.)' | sed 's/^/    /'
echo "    and $(ls "$OUTPUT_DIR" | grep -cE '^(partition[0-9]+[._]|RAxML_bestTree\.)') partition files"
echo "================================================================"

# Write build metadata
REF_SIZE_MB=$(du -m "$OUTPUT_DIR/reference_tree.txt.gz" 2>/dev/null | cut -f1)
# reference_tree.txt is already gzipped by this point (see above), and this
# branch's tree format has no "^>" headers to grep anyway -- tree_list.txt is
# the authoritative list of final trees (matches what tronko-assign loads).
N_TREES=$(wc -l < "$OUTPUT_DIR/tree_list.txt" 2>/dev/null || echo "$NUM_FINAL_CLUSTERS")
N_FINAL_PARTITIONS=$(wc -l < "$OUTPUT_DIR/final_partitions.txt" 2>/dev/null || echo 0)
N_REF_SEQS=$(grep -c '^>' "$OUTPUT_DIR/${PRIMER}.fasta" 2>/dev/null || echo 0)

# Recover rCRUX provenance from the input FASTA's own location, so a build is
# reproducible without the operator having to remember --rcrux-tag. rCRUX
# publishes each marker as <repo>/databases/<MARKER>/<tier>/, tagged
# <MARKER>_v<version>, with the generating run recorded in the marker's
# build.log and the tier's content hash in <tier>.dvc. An explicit --rcrux-tag
# still wins; everything else is best-effort and emits null when unavailable.
RCRUX_COMMIT=""; RCRUX_DATE=""; RCRUX_RUN_ID=""; RCRUX_STACK=""
RCRUX_TIER=""; RCRUX_TIER_MD5=""; RCRUX_TIER_PROV_SHA=""
detect_rcrux_provenance() {
    local fasta_dir marker_dir repo marker
    fasta_dir=$(cd "$(dirname "$1")" 2>/dev/null && pwd) || return 0
    RCRUX_TIER=$(basename "$fasta_dir")
    marker_dir=$(dirname "$fasta_dir")
    marker=$(basename "$marker_dir")
    # Only trust the layout if it really is <...>/databases/<MARKER>/<tier>
    [ "$(basename "$(dirname "$marker_dir")")" = "databases" ] || { RCRUX_TIER=""; return 0; }
    if [ -f "$marker_dir/${RCRUX_TIER}.dvc" ]; then
        RCRUX_TIER_MD5=$(awk '/md5:/{print $3; exit}' "$marker_dir/${RCRUX_TIER}.dvc")
    fi
    # A rebuilt tier records how it was made (rcrux commit, NCBI snapshot,
    # curation decisions) beside its files.
    if [ -f "$fasta_dir/curated_reference.json" ]; then
        RCRUX_TIER_PROV_SHA=$(sha256sum "$fasta_dir/curated_reference.json" | cut -d' ' -f1)
    fi
    repo=$(git -C "$marker_dir" rev-parse --show-toplevel 2>/dev/null) || return 0
    [ -n "$RCRUX_TAG" ] || RCRUX_TAG=$(git -C "$repo" tag -l "${marker}_v*" --sort=-v:refname 2>/dev/null | head -1)
    if [ -n "$RCRUX_TAG" ]; then
        RCRUX_COMMIT=$(git -C "$repo" rev-parse --short "${RCRUX_TAG}^{commit}" 2>/dev/null || true)
        RCRUX_DATE=$(git -C "$repo" log -1 --format=%cs "$RCRUX_TAG" 2>/dev/null || true)
    fi
    if [ -f "$marker_dir/build.log" ]; then
        RCRUX_RUN_ID=$(grep -oE 'run-id [A-Za-z0-9._-]+' "$marker_dir/build.log" 2>/dev/null | head -1 | awk '{print $2}')
        RCRUX_STACK=$(grep -oE '\-\-stack [A-Za-z0-9._-]+' "$marker_dir/build.log" 2>/dev/null | head -1 | awk '{print $2}')
    fi
    return 0
}
detect_rcrux_provenance "$INPUT_FASTA" || true
# A release builds from a fetched copy, whose path says nothing: what it was given wins.
RCRUX_COMMIT="${GIVEN_RCRUX_COMMIT:-$RCRUX_COMMIT}"
RCRUX_TIER="${GIVEN_RCRUX_TIER:-$RCRUX_TIER}"
RCRUX_TIER_MD5="${GIVEN_RCRUX_TIER_MD5:-$RCRUX_TIER_MD5}"
# JSON string-or-null, so absent provenance doesn't emit bare/empty values
jstr() { [ -n "${1:-}" ] && printf '"%s"' "$1" || printf 'null'; }

cat > "$OUTPUT_DIR/build_metadata.json" << METAEOF
{
  "marker": "$PRIMER",
  "pipeline": "build-tronko-db.sh (AncestralClust + $TREE_TOOL + $([ -n "$MIN_LEAF" ] && echo min-leaf || echo SP) partitioning)",
  "input_sequences": $(grep -c '^>' "$INPUT_FASTA"),
  "input_fasta": "$INPUT_FASTA",
  "input_taxonomy": "${TAXID_TAXONOMY:-$INPUT_TAXONOMY}",
  "rcrux_tag": $(jstr "$RCRUX_TAG"),
  "rcrux_commit": $(jstr "$RCRUX_COMMIT"),
  "rcrux_published_date": $(jstr "$RCRUX_DATE"),
  "rcrux_run_id": $(jstr "$RCRUX_RUN_ID"),
  "rcrux_stack": $(jstr "$RCRUX_STACK"),
  "rcrux_tier": $(jstr "$RCRUX_TIER"),
  "rcrux_tier_md5": $(jstr "$RCRUX_TIER_MD5"),
  "rcrux_tier_provenance_sha256": $(jstr "$RCRUX_TIER_PROV_SHA"),
  "clustering": "$([ "$NUM_SEQS" -le "$AC_CUTOFF" ] && echo none || echo ancestralclust)",
  "ac_bin_size": $AC_BIN_SIZE,
  "ac_descendants": $AC_DESCENDANTS,
  "ac_clusters": $NUM_FINAL_CLUSTERS,
  "partition": "$([ -n "$MIN_LEAF" ] && echo min_leaf || echo sum_of_pairs)",
  "sp_threshold": $SP_THRESHOLD,
  "min_leaf": ${MIN_LEAF:-null},
  "ancestralclust_args": "$AC_ARGS",
  "famsa_args": "$FAMSA_ARGS",
  "tree_args": "$TREE_ARGS",
  "tronko_build_args": "$TB_ARGS",
  "bwa_args": "$BWA_ARGS",
  "bwa_mem3_version": "$(bwa-mem3 version 2>&1 | head -1)",
  "sp_normalization": "$([ "$LEGACY_SP" -eq 1 ] && echo legacy || echo corrected)",
  "tree_tool": "${TREE_TOOL:-FastTree}",
  "n_trees": $N_TREES,
  "n_final_partitions": $N_FINAL_PARTITIONS,
  "reference_sequences": $N_REF_SEQS,
  "total_build_time_seconds": $TOTAL_TIME,
  "tronko_build_time_seconds": $((STEP4_END - STEP4_START)),
  "reference_tree_gz_mb": ${REF_SIZE_MB:-0},
  "ablation_ready": $([ "$EXPORT_SUBTREES" -eq 1 ] && echo true || echo false),
  "threads": $THREADS,
  "parallel_jobs": ${PARALLEL_JOBS:-null},
  "tronko_build_jobs": $TB_JOBS,
  "tronko_build_flags": "${PARTITION_FLAGS[*]} $TRONKO_FLAGS ${TB_ARGV[*]} -J $TB_JOBS -c $TRONKO_THREADS",
  "build_started_at": "$BUILD_STARTED_AT",
  "build_completed_at": "$(date -Is)"
}
METAEOF
echo "  Metadata: $OUTPUT_DIR/build_metadata.json"
