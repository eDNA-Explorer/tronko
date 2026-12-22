/*
 * nodestore.c - node-innermost posterior store and read-blocked scoring
 *
 * What production computes (assignment.c, placement.c):
 * for a job, one mate of one read aligned to the BWA leaf of one candidate tree, giving rows
 * (positions[i], locQuery[i]) for i = 0 .. alength-1, every node n of the tree receives
 *
 *     s(n) = 9999999999                                 if positions[0] == -1
 *     s(n) = (...((+0.0 + x_0(n)) + x_1(n)) + ...) + x_{alength-1}(n)     otherwise
 *
 * with one IEEE binary64 addition per row, in row order, where x_i(n) is what getscore_Arr adds:
 *
 *     positions[i] == -1                           log(0.01)
 *     sigma(n,p) and locQuery[i] == '-'            0          (score = score + 0)
 *     sigma(n,p), any other character              log(0.01)
 *     A, C, G or T in either case                  V[n][p][b]  (posteriornc after store_PPs_Arr)
 *     '-'                                          log(0.25)
 *     any other character                          nothing is added
 *
 * sigma(n,p) is posteriornc[n][p*4+0] == 1, the missing-data sentinel, tested on A only. The
 * traversal (assignScores_Arr_paired) adds s(n) into nodeScores[match][tree][n], which is +0.0
 * when the read starts; the forward mate's jobs all run before the reverse mate's, so a slot ends
 * as (+0.0 + s_F(n)) + s_R(n). The reduction then reads only these values.
 *
 * What this module computes, and why it is the same double:
 *
 * - The store holds, for every node n and column p, the quartet T(p,b,n) = sigma(n,p) ? log(0.01)
 *   : V[n][p][b] over b, a copy with no arithmetic, and the bit S(p,n) = sigma(n,p) taken from the
 *   same double with the same == 1. Most quartets of a tree are repeats (a sentinel column, a
 *   certain base), so each distinct one is kept once, in D, and Q[p*Npad + n] is its index:
 *   T(p,b,n) = D[4*Q[p*Npad + n] + b]. Quartets are matched byte for byte, so the double read
 *   back is the double that was stored.
 *   A nucleotide row adds T, which is log(0.01) exactly where getscore_Arr adds log(0.01) for a
 *   nucleotide and V exactly where it adds V. A -1 row adds log(0.01). A '-' row adds 0 or
 *   log(0.25) and another character adds log(0.01) or nothing, both chosen by S and written as
 *   the literal operations of getscore_Arr. The constants are checked at start-up against what
 *   getscore_Arr itself returns (ns_check_constants); if they differ the path is not used.
 * - Each (job, node) accumulator starts at +0.0 and receives its rows in row order, one addition
 *   each. Tiles only partition the nodes; SIMD lanes are different nodes; the lane-wise additions
 *   of SSE2, AVX2 and AVX-512 round exactly as a scalar addsd under the default MXCSR, which
 *   nothing in the program changes. The kernels contain no multiplication, so contraction into
 *   fused multiply-add cannot occur, and no row is merged, reordered or pre-summed.
 * - A slot is zeroed when its read joins the block (+0.0, what nodeScores holds), then receives
 *   slot = slot + s for each of its jobs in the order they were produced: forward, then reverse.
 *   A candidate whose leaf string is empty has no job and keeps +0.0, as nodeScores does.
 * - Every node is scored exactly once only if the legacy traversal adds to every node exactly
 *   once. ns_build checks that for every tree before anything changes (ns_tree_regular) and
 *   otherwise leaves the whole run on the legacy path.
 * - The leaf string (getSequenceInNodeWithoutNs) takes sigma from S and the arg-max from T,
 *   which equals V wherever sigma is false; the scan starts from A with strict <, as the legacy
 *   one does. The self-check (TRONKO_NODESTORE_CHECK=1) compares every leaf of every tree.
 * - Which reads share a block, the block size and the thread count change no operand and no
 *   order: a slot's value depends only on its own jobs and the tree.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <malloc.h>
#include <sys/mman.h>
#include <time.h>
#include "nodestore.h"
#include "assignment.h"
#include "getSequenceinRoot.h"
#if defined(__x86_64__)
#include <immintrin.h>
#endif

#define NS_BIG 9999999999.0            /* getscore_Arr: score=9999999999 when positions[0] == -1 */
#define NS_ROUND_BYTES (1UL << 30)     /* per-node bytes transposed per round before release */
#define NS_TRIM_BYTES (2UL << 30)      /* released bytes between malloc_trim calls */
#define NS_MAX_QUARTETS (1u << 29)     /* 4*index is a signed 32-bit gather offset */
#define NS_SLAB_BYTES (256UL << 20)    /* small trees are carved from slabs of this size */
#define NS_OWN_MAP_BYTES (32UL << 20)  /* trees at least this large get their own mapping */

ns_tree_t *ns_trees = NULL;
size_t ns_stream_bytes = NS_ROUND_BYTES;   /* per-node bytes ns_build_streamed holds at a time */
int ns_max_npad = 0;
ns_kernel_fn ns_kernel = NULL;
static double ns_log001, ns_log025;    /* getscore_Arr's log(0.01) and log(0.25) */

int ns_options_eligible(int use_nw, int use_leaf_portion, int print_all_nodes, int enable_pruning,
                        int early_termination, int print_alignments, int print_alignments_to_file)
{
	(void)hashmap_base;   /* hashmap_base.h defines this static in every file that includes global.h */
#if defined(OPTIMIZE_MEMORY) || defined(__FAST_MATH__)
	(void)use_nw; (void)use_leaf_portion; (void)print_all_nodes; (void)enable_pruning;
	(void)early_termination; (void)print_alignments; (void)print_alignments_to_file;
	return 0;   /* float posteriors, or a build that may reassociate sums: legacy only */
#else
	return use_nw == 1 && use_leaf_portion == 0 && print_all_nodes == 0 && enable_pruning == 0 &&
	       early_termination == 0 && print_alignments == 0 && print_alignments_to_file == 0;
#endif
}

/* ---------------------------------------------------------------- memory for the store */

typedef struct { void *addr; size_t len; } ns_map_t;
static ns_map_t *ns_maps = NULL;
static int ns_nmaps = 0, ns_cap_maps = 0;
static char *ns_slab = NULL;
static size_t ns_slab_left = 0;

static void *ns_map(size_t len, int huge)
{
	void *p = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
	if (p == MAP_FAILED) {
		fprintf(stderr, "tronko-assign: out of memory mapping %zu bytes for the node store\n", len);
		exit(1);
	}
#ifdef MADV_HUGEPAGE
	if (huge) (void)madvise(p, len, MADV_HUGEPAGE);   /* advice only; failure is harmless */
#else
	(void)huge;
#endif
	if (ns_nmaps == ns_cap_maps) {
		ns_cap_maps = ns_cap_maps ? 2 * ns_cap_maps : 64;
		ns_maps = realloc(ns_maps, (size_t)ns_cap_maps * sizeof(ns_map_t));
		if (!ns_maps) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	ns_maps[ns_nmaps].addr = p;
	ns_maps[ns_nmaps].len = len;
	ns_nmaps++;
	return p;
}

/* zero-filled, 64-byte aligned; bytes is a multiple of 64 */
static void *ns_alloc(size_t bytes)
{
	if (bytes >= NS_OWN_MAP_BYTES) return ns_map(bytes, 1);
	if (bytes > ns_slab_left) {
		ns_slab = ns_map(NS_SLAB_BYTES, 0);
		ns_slab_left = NS_SLAB_BYTES;
	}
	void *p = ns_slab;
	ns_slab += bytes;
	ns_slab_left -= bytes;
	return p;
}

void ns_free_store(int ntrees)
{
	for (int t = 0; ns_trees && t < ntrees; t++) free(ns_trees[t].D);
	for (int i = 0; i < ns_nmaps; i++) munmap(ns_maps[i].addr, ns_maps[i].len);
	free(ns_maps);
	ns_maps = NULL;
	ns_nmaps = ns_cap_maps = 0;
	ns_slab = NULL;
	ns_slab_left = 0;
	free(ns_trees);
	ns_trees = NULL;
}

/* ---------------------------------------------------------------- checks before any change */

/*
 * The legacy traversal (assignScores_Arr_paired, assignment.c) visits the root, and at every
 * visited node: a leaf (both children -1) gets one addition; an internal node (both children not
 * -1) gets one addition and both children are visited; a node with exactly one child -1 is scored
 * and discarded and its subtree is not visited. Replayed here with an explicit stack. The store
 * path scores every node, so it is taken only when every node receives exactly one addition.
 * Child indices outside the tree, cycles and shared subtrees make the tree irregular.
 */
static int ns_tree_regular(int t, int *stack, unsigned char *cnt)
{
	int N = 2 * numspecArr[t] - 1;
	int root = rootArr[t];
	if (N < 1 || root < 0 || root >= N) return 0;
	memset(cnt, 0, (size_t)N);
	long visits = 0;
	int sp = 0;
	stack[sp++] = root;
	while (sp > 0) {
		int node = stack[--sp];
		if (node < 0 || node >= N) return 0;
		if (++visits > N) return 0;
		int c0 = treeArr[t][node].up[0], c1 = treeArr[t][node].up[1];
		if (c0 == -1 && c1 == -1) {
			cnt[node]++;
		} else if (c0 != -1 && c1 != -1) {
			cnt[node]++;
			if (sp + 2 > N + 1) return 0;
			stack[sp++] = c1;
			stack[sp++] = c0;
		} else {
			return 0;
		}
	}
	for (int n = 0; n < N; n++)
		if (cnt[n] != 1) return 0;
	return 1;
}

/*
 * The kernel's constants must be the doubles getscore_Arr adds. Asked of getscore_Arr itself on a
 * real node: rows (p,'N'), (-1,'A') at a non-sentinel column p add nothing and then log(0.01);
 * row (p,'-') adds log(0.25). (A one-row job at position -1 would take the early exit.) If no
 * column of any tree is non-sentinel, log(0.25) can never be added and log(0.01) is checked with
 * (p,'-'), (-1,'A') at a sentinel column, which adds 0 and then log(0.01).
 */
/* The check on the first non-sentinel column of nodes [n0, n1) of tree t; -1 if there is none. */
static int ns_check_constants_nodes(int t, int n0, int n1)
{
	int positions[4];
	char q[4];
	int L = numbaseArr[t];
	for (int n = n0; n < n1; n++) {
		const type_of_PP *pp = treeArr[t][n].posteriornc;
		for (int p = 0; p < L; p++) {
			if (pp[PP_IDX(p, 0)] == 1) continue;
			double v1, v2;
			positions[0] = p; positions[1] = -1; positions[2] = -1;
			q[0] = 'N'; q[1] = 'A'; q[2] = '\0';
			v1 = getscore_Arr(2, n, t, q, positions, 0, NULL, NULL);
			positions[0] = p; positions[1] = -1;
			q[0] = '-'; q[1] = '\0';
			v2 = getscore_Arr(1, n, t, q, positions, 0, NULL, NULL);
			return memcmp(&v1, &ns_log001, sizeof(double)) == 0 &&
			       memcmp(&v2, &ns_log025, sizeof(double)) == 0;
		}
	}
	return -1;
}

static int ns_check_constants(int ntrees)
{
	int positions[4];
	char q[4];
	for (int t = 0; t < ntrees; t++) {
		int r = ns_check_constants_nodes(t, 0, 2 * numspecArr[t] - 1);
		if (r >= 0) return r;
	}
	for (int t = 0; t < ntrees; t++) {
		if (numbaseArr[t] < 1) continue;
		double v1;
		positions[0] = 0; positions[1] = -1; positions[2] = -1;
		q[0] = '-'; q[1] = 'A'; q[2] = '\0';
		v1 = getscore_Arr(2, 0, t, q, positions, 0, NULL, NULL);
		return memcmp(&v1, &ns_log001, sizeof(double)) == 0;
	}
	return 1;   /* no column at all: no constant is ever added */
}

/* ---------------------------------------------------------------- relayout */

static size_t ns_old_bytes(int t)
{
	return (size_t)(2 * numspecArr[t] - 1) * (size_t)numbaseArr[t] * 4 * sizeof(type_of_PP);
}

/* The quartets of the tree being built. D grows by doubling; ns_hslot is an open-addressing table
 * of indices into it, 0 meaning empty. */
static uint32_t *ns_hslot = NULL;
static size_t ns_hcap = 0, ns_dcap = 0;

static size_t ns_hash(const double *q)
{
	uint64_t w[4], h = 0x9e3779b97f4a7c15ULL;
	memcpy(w, q, sizeof w);
	for (int i = 0; i < 4; i++) { h ^= w[i]; h *= 0xff51afd7ed558ccdULL; h ^= h >> 32; }
	return (size_t)h;
}

/* Quartet 0 is +0.0, what the zero-filled Q of the padding lanes points at; quartet 1 is a
 * sentinel column's log(0.01). Neither is looked up, so neither is in the table. */
static void ns_quartets_begin(ns_tree_t *s)
{
	ns_hcap = 1 << 16;
	ns_dcap = 1 << 12;
	ns_hslot = calloc(ns_hcap, sizeof(uint32_t));
	s->D = malloc(ns_dcap * 4 * sizeof(double));
	if (!ns_hslot || !s->D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	for (int b = 0; b < 4; b++) { s->D[b] = 0.0; s->D[4 + b] = ns_log001; }
	s->nD = 2;
}

/* The index of quartet q in the tree, added if new. */
static uint32_t ns_quartet(ns_tree_t *s, const double *q)
{
	size_t mask = ns_hcap - 1, h = ns_hash(q) & mask;
	for (uint32_t i; (i = ns_hslot[h]) != 0; h = (h + 1) & mask)
		if (memcmp(s->D + 4 * (size_t)i, q, 4 * sizeof(double)) == 0) return i;
	if (s->nD == NS_MAX_QUARTETS) {
		fprintf(stderr, "tronko-assign: a tree has more than %u distinct posterior quartets; rerun with TRONKO_NODESTORE=0\n", NS_MAX_QUARTETS);
		exit(1);
	}
	if (s->nD == ns_dcap) {
		ns_dcap *= 2;
		s->D = realloc(s->D, ns_dcap * 4 * sizeof(double));
		if (!s->D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	memcpy(s->D + 4 * (size_t)s->nD, q, 4 * sizeof(double));
	ns_hslot[h] = s->nD++;
	if (2 * (size_t)s->nD > ns_hcap) {
		ns_hcap *= 2;
		free(ns_hslot);
		ns_hslot = calloc(ns_hcap, sizeof(uint32_t));
		if (!ns_hslot) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		mask = ns_hcap - 1;
		for (uint32_t i = 2; i < s->nD; i++) {
			for (h = ns_hash(s->D + 4 * (size_t)i) & mask; ns_hslot[h] != 0; h = (h + 1) & mask) {}
			ns_hslot[h] = i;
		}
	}
	return s->nD - 1;
}

/* Per-tree layout statistics (TRONKO_NS_STATS=1): distinct quartets per column, and what Q would
 * take with 8-, 16- or 32-bit indices chosen per column. Diagnostics only; nothing is changed. */
static void ns_tree_stats(const ns_tree_t *s)
{
	static int want = -1;
	if (want < 0) want = getenv("TRONKO_NS_STATS") && strcmp(getenv("TRONKO_NS_STATS"), "1") == 0;
	if (!want) return;
	uint32_t *stamp = calloc((size_t)s->nD + 1, sizeof(uint32_t));
	if (!stamp) return;
	long c8 = 0, c16 = 0, c32 = 0, maxd = 0;
	double qmix = 0, dcol = 0;
	for (int p = 0; p < s->L; p++) {
		const uint32_t *row = s->Q + (size_t)p * s->Npad;
		long d = 0;
		for (int n = 0; n < s->N; n++) {
			uint32_t q = row[n];
			if (stamp[q] != (uint32_t)p + 1) { stamp[q] = (uint32_t)p + 1; d++; }
		}
		if (d > maxd) maxd = d;
		if (d <= 256) { c8++; qmix += s->Npad; } else if (d <= 65536) { c16++; qmix += 2.0 * s->Npad; } else { c32++; qmix += 4.0 * s->Npad; }
		dcol += 32.0 * d;
	}
	free(stamp);
	const double G = 1024.0 * 1024.0 * 1024.0;
	fprintf(stderr, "NS_STATS N=%d L=%d nD=%u D_gib=%.4f Q32_gib=%.4f Qmix_gib=%.4f Dcol_gib=%.4f maxcol=%ld cols8=%ld cols16=%ld cols32=%ld prunable=%d\n",
	        s->N, s->L, s->nD, 32.0 * s->nD / G, 4.0 * s->Npad * s->L / G, qmix / G, dcol / G, maxd, c8, c16, c32, s->prunable);
}

static void ns_quartets_end(ns_tree_t *s, ns_build_stats_t *st)
{
	free(ns_hslot);
	ns_hslot = NULL;
	s->D = realloc(s->D, (size_t)s->nD * 4 * sizeof(double));
	if (!s->D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	st->store_gib += (double)s->nD * 4 * sizeof(double) / (1024.0 * 1024.0 * 1024.0);
	/* Exact pruning (ns_block_score) needs every value a row can add to be <= 0, so that a partial
	 * sum is an upper bound of the final one. The constants log(0.01), log(0.25) and 0 are; the
	 * quartets are checked here, NaN included (a NaN fails v <= 0). */
	s->prunable = 1;
	for (size_t i = 0; i < 4 * (size_t)s->nD; i++)
		if (!(s->D[i] <= 0)) { s->prunable = 0; break; }
	ns_tree_stats(s);
}

/* Write Q and S for nodes [n0, n1) of tree t from their per-node arrays. Q and S come zero-filled
 * from their mapping, which is what the padding lanes and the unset bits keep. */
static void ns_index_nodes(int t, int n0, int n1)
{
	ns_tree_t *s = &ns_trees[t];
	const size_t Np = (size_t)s->Npad;
	node *nodes = treeArr[t];
	for (int n = n0; n < n1; n++) {
		const type_of_PP *src = nodes[n].posteriornc;
		for (int p = 0; p < s->L; p++) {
			const type_of_PP *v = src + PP_IDX(p, 0);
			if (v[0] == 1) {   /* the sentinel test of getscore_Arr, on the same double */
				s->S[(size_t)p * s->SW + (n >> 3)] |= (uint8_t)(1u << (n & 7));
				s->Q[(size_t)p * Np + n] = 1;
			} else {
				const double q[4] = { v[0], v[1], v[2], v[3] };
				s->Q[(size_t)p * Np + n] = ns_quartet(s, q);
			}
		}
	}
}

static double ns_now(void)
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int ns_sbit(const ns_tree_t *s, int p, int n)
{
	return (s->S[(size_t)p * s->SW + ((size_t)n >> 3)] >> (n & 7)) & 1;
}

/* Self-check of nodes [n0, n1) of one tree against their per-node arrays (TRONKO_NODESTORE_CHECK=1). */
static void ns_check_nodes(int t, int n0, int n1, ns_build_stats_t *st, char *seq_a, int *pos_a, char *seq_b, int *pos_b)
{
	const ns_tree_t *s = &ns_trees[t];
	const size_t Np = (size_t)s->Npad;
	for (int n = n0; n < n1; n++) {
		const type_of_PP *pp = treeArr[t][n].posteriornc;
		for (int p = 0; p < s->L; p++) {
			int sg = pp[PP_IDX(p, 0)] == 1;
			if (ns_sbit(s, p, n) != sg) st->check_S_bad++;
			for (int b = 0; b < 4; b++) {
				double want = sg ? ns_log001 : (double)pp[PP_IDX(p, b)];
				double got = s->D[4 * (size_t)s->Q[(size_t)p * Np + n] + b];
				if (memcmp(&want, &got, sizeof(double)) != 0) st->check_T_bad++;
				if (isnan(pp[PP_IDX(p, b)])) st->check_nan++;
				st->check_values++;
			}
		}
	}
	/* every leaf: the legacy reader (per-node arrays still present) against the store */
	int numspec = numspecArr[t];
	for (int n = n0 > numspec - 1 ? n0 : numspec - 1; n < n1; n++) {
		getSequenceInNodeWithoutNs(t, n, seq_a, pos_a, 0, s->L);
		ns_leaf_sequence(t, n, seq_b, pos_b, 0, s->L);
		size_t la = strlen(seq_a);
		if (la != strlen(seq_b) || memcmp(seq_a, seq_b, la) != 0 || memcmp(pos_a, pos_b, la * sizeof(int)) != 0)
			st->check_leaf_bad++;
		st->check_leaves++;
	}
}

static void ns_check_padding(int t, ns_build_stats_t *st)
{
	const ns_tree_t *s = &ns_trees[t];
	const size_t Np = (size_t)s->Npad;
	for (int p = 0; p < s->L; p++) {
		for (int n = s->N; n < s->Npad; n++) {
			if (ns_sbit(s, p, n) || s->Q[(size_t)p * Np + n] != 0) st->check_pad_bad++;
		}
	}
}

/* Steps 1 and 2 of a build: every tree is checked before anything changes, then the shapes are
 * set. Returns 0 with st->reason when the store cannot be used. */
static int ns_prepare(int ntrees, ns_build_stats_t *st, int *maxL_out)
{
	memset(st, 0, sizeof(*st));
	st->reason = "not attempted";
	ns_log001 = tronko_log001();
	ns_log025 = tronko_log025();
	if (ntrees < 1) { st->reason = "no trees"; return 0; }

	int maxN = 0, maxL = 0;
	for (int t = 0; t < ntrees; t++) {
		if (numspecArr[t] < 1 || numbaseArr[t] < 0) { st->reason = "a tree has no species or a negative length"; return 0; }
		if (2 * numspecArr[t] - 1 > maxN) maxN = 2 * numspecArr[t] - 1;
		if (numbaseArr[t] > maxL) maxL = numbaseArr[t];
	}
	int *stack = malloc(((size_t)maxN + 2) * sizeof(int));
	unsigned char *cnt = malloc((size_t)maxN + 1);
	if (!stack || !cnt) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	int regular = 1;
	for (int t = 0; t < ntrees && regular; t++) regular = ns_tree_regular(t, stack, cnt);
	free(stack);
	free(cnt);
	if (!regular) { st->reason = "a tree is not a proper binary tree reached once from its root"; return 0; }
	*maxL_out = maxL;
	return 1;
}

static void ns_shapes(int ntrees)
{
	ns_trees = calloc((size_t)ntrees, sizeof(ns_tree_t));
	if (!ns_trees) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	ns_max_npad = 0;
	for (int t = 0; t < ntrees; t++) {
		ns_tree_t *s = &ns_trees[t];
		s->N = 2 * numspecArr[t] - 1;
		s->Npad = (s->N + 7) & ~7;
		s->L = numbaseArr[t];
		s->SW = s->Npad / 8;
		if (s->Npad > ns_max_npad) ns_max_npad = s->Npad;
	}
}

/* Zero-filled Q and S of tree t. */
static void ns_alloc_tree(int t, ns_build_stats_t *st)
{
	ns_tree_t *s = &ns_trees[t];
	size_t tbytes = ((size_t)s->L * (size_t)s->Npad * sizeof(uint32_t) + 63) & ~(size_t)63;
	size_t sbytes = ((size_t)s->L * (size_t)s->SW + 63) & ~(size_t)63;
	char *mem = ns_alloc(tbytes + sbytes > 0 ? tbytes + sbytes : 64);
	s->Q = (uint32_t *)mem;
	s->S = (uint8_t *)(mem + tbytes);
	st->store_gib += (double)(tbytes + sbytes) / (1024.0 * 1024.0 * 1024.0);
}

int ns_build(int ntrees, int nthreads, int keep_old, int check, ns_build_stats_t *st)
{
	int maxL = 0;
	if (!ns_prepare(ntrees, st, &maxL)) return 0;
	(void)nthreads;   /* the quartet table has one writer */
	if (!ns_check_constants(ntrees)) { st->reason = "log(0.01) or log(0.25) differs from getscore_Arr"; return 0; }
	ns_shapes(ntrees);

	char *seq_a = NULL, *seq_b = NULL;
	int *pos_a = NULL, *pos_b = NULL;
	if (check) {
		seq_a = malloc((size_t)maxL + 1); seq_b = malloc((size_t)maxL + 1);
		pos_a = malloc(((size_t)maxL + 1) * sizeof(int)); pos_b = malloc(((size_t)maxL + 1) * sizeof(int));
		if (!seq_a || !seq_b || !pos_a || !pos_b) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}

	/* 3. one tree at a time: index its quartets, then release its arrays */
	size_t since_trim = 0;
	for (int t = 0; t < ntrees; t++) {
		ns_tree_t *s = &ns_trees[t];
		double t0 = ns_now();
		ns_alloc_tree(t, st);
		ns_quartets_begin(s);
		ns_index_nodes(t, 0, s->N);
		ns_quartets_end(s, st);
		double t1 = ns_now();
		st->t_transpose += t1 - t0;
		if (check) {
			ns_check_nodes(t, 0, s->N, st, seq_a, pos_a, seq_b, pos_b);
			ns_check_padding(t, st);
			st->checked = 1;
		}
		if (!keep_old) {
			double t2 = ns_now();
			for (int n = 0; n < s->N; n++) {
				free(treeArr[t][n].posteriornc);
				treeArr[t][n].posteriornc = NULL;
			}
			since_trim += ns_old_bytes(t);
			st->freed_gib += (double)ns_old_bytes(t) / (1024.0 * 1024.0 * 1024.0);
			double t3 = ns_now();
			st->t_free += t3 - t2;
			if (since_trim >= NS_TRIM_BYTES) {
				malloc_trim(0);
				st->trims++;
				st->t_trim += ns_now() - t3;
				since_trim = 0;
			}
		}
		st->rounds++;
	}
	if (!keep_old && since_trim > 0) {
		double t4 = ns_now();
		malloc_trim(0);
		st->trims++;
		st->t_trim += ns_now() - t4;
	}
	free(seq_a); free(seq_b); free(pos_a); free(pos_b);
	st->maps = ns_nmaps;
	st->built = 1;
	st->reason = "";
	return 1;
}

/*
 * The same store as ns_build, filled while the reference is read. load_nodes(t, n0, n1) allocates
 * the per-node arrays of nodes [n0, n1) and leaves them as store_PPs_Arr would; they are indexed
 * with ns_build's own function and freed before the next batch is read, so at most
 * ns_stream_bytes of per-node arrays exist at a time (one batch of 64 nodes for wider trees) instead
 * of a whole tree beside its store. Every value written is the double ns_build would have copied.
 * Returns 0, with nothing read or changed, when a tree fails ns_build's checks. The constants are
 * checked on the first batch with a non-sentinel column; a difference is a property of the build,
 * not of the data, and exits with the way back to the per-node arrays.
 */
int ns_build_streamed(int ntrees, int nthreads, int check, int (*load_nodes)(int t, int n0, int n1),
                      void (*tree_loaded)(int t), ns_build_stats_t *st)
{
	int maxL = 0;
	if (!ns_prepare(ntrees, st, &maxL)) return 0;
	(void)nthreads;   /* the quartet table has one writer */
	ns_shapes(ntrees);

	char *seq_a = NULL, *seq_b = NULL;
	int *pos_a = NULL, *pos_b = NULL;
	if (check) {
		seq_a = malloc((size_t)maxL + 1); seq_b = malloc((size_t)maxL + 1);
		pos_a = malloc(((size_t)maxL + 1) * sizeof(int)); pos_b = malloc(((size_t)maxL + 1) * sizeof(int));
		if (!seq_a || !seq_b || !pos_a || !pos_b) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	int constants_checked = 0;
	size_t since_trim = 0;
	for (int t = 0; t < ntrees; t++) {
		ns_tree_t *s = &ns_trees[t];
		ns_alloc_tree(t, st);
		ns_quartets_begin(s);
		size_t node_bytes = (size_t)s->L * 4 * sizeof(type_of_PP);
		int batch = node_bytes ? (int)(ns_stream_bytes / node_bytes) & ~63 : s->N;
		if (batch < 64) batch = 64;
		for (int n0 = 0; n0 < s->N; n0 += batch) {
			int n1 = n0 + batch < s->N ? n0 + batch : s->N;
			double t0 = ns_now();
			if (load_nodes(t, n0, n1) != 0) {
				fprintf(stderr, "tronko-assign: failed to read the posteriors of tree %d\n", t);
				exit(1);
			}
			if (!constants_checked) {
				int r = ns_check_constants_nodes(t, n0, n1);
				if (r == 0) {
					fprintf(stderr, "tronko-assign: log(0.01) or log(0.25) differs from getscore_Arr; rerun with TRONKO_NODESTORE=0\n");
					exit(1);
				}
				constants_checked = r > 0;
			}
			ns_index_nodes(t, n0, n1);
			double t1 = ns_now();
			st->t_transpose += t1 - t0;
			if (check) {
				ns_check_nodes(t, n0, n1, st, seq_a, pos_a, seq_b, pos_b);
				st->checked = 1;
			}
			double t2 = ns_now();
			for (int n = n0; n < n1; n++) {
				free(treeArr[t][n].posteriornc);
				treeArr[t][n].posteriornc = NULL;
			}
			since_trim += (size_t)(n1 - n0) * node_bytes;
			st->freed_gib += (double)(n1 - n0) * (double)node_bytes / (1024.0 * 1024.0 * 1024.0);
			double t3 = ns_now();
			st->t_free += t3 - t2;
			if (since_trim >= NS_TRIM_BYTES) {
				malloc_trim(0);
				st->trims++;
				st->t_trim += ns_now() - t3;
				since_trim = 0;
			}
			st->rounds++;
		}
		ns_quartets_end(s, st);
		if (check) ns_check_padding(t, st);
		tree_loaded(t);
	}
	malloc_trim(0);
	st->trims++;
	free(seq_a); free(seq_b); free(pos_a); free(pos_b);
	st->maps = ns_nmaps;
	st->built = 1;
	st->reason = "";
	return 1;
}

/* getSequenceInNodeWithoutNs (getSequenceinRoot.c) on the store: a sentinel column emits nothing;
 * otherwise the arg-max over A, C, G, T starting from A with strict <, on the node's quartet,
 * which holds the per-node values wherever the column is not a sentinel. */
void ns_leaf_sequence(int t, int node, char *seq, int *posr, int start_position, int end_position)
{
	const ns_tree_t *s = &ns_trees[t];
	const size_t Np = (size_t)s->Npad;
	int count = 0;
	for (int i = start_position; i < end_position; i++) {
		if (ns_sbit(s, i, node)) continue;
		const double *base = s->D + 4 * (size_t)s->Q[(size_t)i * Np + (size_t)node];
		double maximum = base[0];
		int index = 0;
		for (int j = 0; j < 4; j++) {
			if (maximum < base[j]) {
				maximum = base[j];
				index = j;
			}
		}
		seq[count] = "ACGT"[index];
		posr[count] = i;
		count++;
	}
	seq[count] = '\0';
}

/* ---------------------------------------------------------------- kernels */

/*
 * Row codes, one int32 per row (compiled in ns_sink_add_job):
 *   c >= 0             nucleotide row: add D[4*Q[p*Npad + n] + b], c = p*4 + b
 *   c == -1            positions[i] == -1: add log(0.01)
 *   c = -2 - p         '-' at column p: add 0 where S(p,n), else log(0.25)
 *   c = -2 - L - p     any other character at column p: add log(0.01) where S(p,n), else nothing
 */

/* The two rare rows, lane by lane, written as getscore_Arr writes them. */
static void ns_special(const ns_tree_t *t, int32_t c, size_t t0, int w, double *acc)
{
	int s = -2 - c;
	if (s < t->L) {
		const uint8_t *row = t->S + (size_t)s * t->SW;
		for (int x = 0; x < w; x++) {
			size_t n = t0 + (size_t)x;
			if ((row[n >> 3] >> (n & 7)) & 1) acc[x] = acc[x] + 0;
			else acc[x] = acc[x] + ns_log025;
		}
	} else {
		const uint8_t *row = t->S + (size_t)(s - t->L) * t->SW;
		for (int x = 0; x < w; x++) {
			size_t n = t0 + (size_t)x;
			if ((row[n >> 3] >> (n & 7)) & 1) acc[x] = acc[x] + ns_log001;
		}
	}
}

/* One slot, one tile of W nodes at t0, plain C (the compiler vectorises across lanes). */
#define NS_DEF_PLAIN_TILE(W)                                                                     \
static void ns_slot_tile_plain##W(const ns_tree_t *t, const ns_slot_t *sl, const int32_t *codes, \
                                  double *arena, size_t t0)                                      \
{                                                                                                \
	const size_t Np = (size_t)t->Npad;                                                           \
	const double k01 = ns_log001;                                                                \
	double *out = arena + sl->out + t0;                                                          \
	for (int j = 0; j < sl->njob; j++) {                                                         \
		double acc[W] __attribute__((aligned(64)));                                              \
		if (sl->big[j]) {                                                                        \
			for (int x = 0; x < W; x++) acc[x] = NS_BIG;                                         \
		} else {                                                                                 \
			const int32_t *code = codes + sl->code_off[j];                                       \
			const int nc = sl->ncode[j];                                                         \
			for (int x = 0; x < W; x++) acc[x] = 0.0;                                            \
			for (int k = 0; k < nc; k++) {                                                       \
				const int32_t c = code[k];                                                       \
				if (c >= 0) {                                                                    \
					const uint32_t *row = t->Q + (size_t)(c >> 2) * Np + t0;                     \
					const double *d = t->D + (c & 3);                                            \
					for (int x = 0; x < W; x++) acc[x] = acc[x] + d[4 * (size_t)row[x]];         \
				} else if (c == -1) {                                                            \
					for (int x = 0; x < W; x++) acc[x] = acc[x] + k01;                           \
				} else {                                                                         \
					ns_special(t, c, t0, W, acc);                                                \
				}                                                                                \
			}                                                                                    \
		}                                                                                        \
		for (int x = 0; x < W; x++) out[x] = out[x] + acc[x];                                    \
	}                                                                                            \
}
NS_DEF_PLAIN_TILE(8)
NS_DEF_PLAIN_TILE(32)

static void ns_kernel_plain(const ns_tree_t *t, ns_slot_t *const *slots, int nslots,
                            const int32_t *codes, double *arena)
{
	const size_t Np = (size_t)t->Npad;
	size_t t0 = 0;
	for (; t0 + 32 <= Np; t0 += 32)
		for (int i = 0; i < nslots; i++) ns_slot_tile_plain32(t, slots[i], codes, arena, t0);
	for (; t0 < Np; t0 += 8)
		for (int i = 0; i < nslots; i++) ns_slot_tile_plain8(t, slots[i], codes, arena, t0);
}

#if defined(__x86_64__)
/* AVX2: tiles of 32 nodes in eight 4-lane accumulators. Rows of Q start on 32-byte boundaries (Q
 * is 64-byte aligned and Npad is a multiple of 8), t0 is a multiple of 32, slots are multiples of 8
 * doubles into a 64-byte aligned arena: every load and store below is aligned. A gather reads the
 * four doubles D[4*q + b] unchanged. */
#define NS_V2_ROW(i) a##i = _mm256_add_pd(a##i, _mm256_i32gather_pd(d, _mm_slli_epi32(_mm_load_si128((const __m128i *)(row + 4 * (i))), 2), 8))
#define NS_V2_CST(i) a##i = _mm256_add_pd(a##i, k01)
#define NS_V2_SPILL(i) _mm256_store_pd(tmp + 4 * (i), a##i)
#define NS_V2_FILL(i) a##i = _mm256_load_pd(tmp + 4 * (i))
#define NS_V2_OUT(i) _mm256_store_pd(out + 4 * (i), _mm256_add_pd(_mm256_load_pd(out + 4 * (i)), a##i))
#define NS_V2_ALL(M) M(0); M(1); M(2); M(3); M(4); M(5); M(6); M(7)

__attribute__((target("avx2")))
static void ns_kernel_avx2(const ns_tree_t *t, ns_slot_t *const *slots, int nslots,
                           const int32_t *codes, double *arena)
{
	const size_t Np = (size_t)t->Npad;
	const __m256d k01 = _mm256_set1_pd(ns_log001);
	const __m256d big = _mm256_set1_pd(NS_BIG);
	double tmp[32] __attribute__((aligned(64)));
	size_t t0 = 0;
	for (; t0 + 32 <= Np; t0 += 32) {
		for (int i = 0; i < nslots; i++) {
			const ns_slot_t *sl = slots[i];
			double *out = arena + sl->out + t0;
			for (int j = 0; j < sl->njob; j++) {
				__m256d a0, a1, a2, a3, a4, a5, a6, a7;
				if (sl->big[j]) {
					a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = big;
				} else {
					a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = _mm256_setzero_pd();
					const int32_t *code = codes + sl->code_off[j];
					const int nc = sl->ncode[j];
					for (int k = 0; k < nc; k++) {
						const int32_t c = code[k];
						if (c >= 0) {
							const uint32_t *row = t->Q + (size_t)(c >> 2) * Np + t0;
							const double *d = t->D + (c & 3);
							NS_V2_ALL(NS_V2_ROW);
						} else if (c == -1) {
							NS_V2_ALL(NS_V2_CST);
						} else {
							NS_V2_ALL(NS_V2_SPILL);
							ns_special(t, c, t0, 32, tmp);
							NS_V2_ALL(NS_V2_FILL);
						}
					}
				}
				NS_V2_ALL(NS_V2_OUT);
			}
		}
	}
	for (; t0 < Np; t0 += 8)
		for (int i = 0; i < nslots; i++) ns_slot_tile_plain8(t, slots[i], codes, arena, t0);
}

/* AVX-512F: tiles of 64 nodes in eight 8-lane accumulators; alignment as above. */
#define NS_V5_ROW(i) a##i = _mm512_add_pd(a##i, _mm512_i32gather_pd(_mm256_slli_epi32(_mm256_load_si256((const __m256i *)(row + 8 * (i))), 2), d, 8))
#define NS_V5_CST(i) a##i = _mm512_add_pd(a##i, k01)
#define NS_V5_SPILL(i) _mm512_store_pd(tmp + 8 * (i), a##i)
#define NS_V5_FILL(i) a##i = _mm512_load_pd(tmp + 8 * (i))
#define NS_V5_OUT(i) _mm512_store_pd(out + 8 * (i), _mm512_add_pd(_mm512_load_pd(out + 8 * (i)), a##i))

__attribute__((target("avx512f,avx2")))
static void ns_kernel_avx512(const ns_tree_t *t, ns_slot_t *const *slots, int nslots,
                             const int32_t *codes, double *arena)
{
	const size_t Np = (size_t)t->Npad;
	const __m512d k01 = _mm512_set1_pd(ns_log001);
	const __m512d big = _mm512_set1_pd(NS_BIG);
	double tmp[64] __attribute__((aligned(64)));
	size_t t0 = 0;
	for (; t0 + 64 <= Np; t0 += 64) {
		for (int i = 0; i < nslots; i++) {
			const ns_slot_t *sl = slots[i];
			double *out = arena + sl->out + t0;
			for (int j = 0; j < sl->njob; j++) {
				__m512d a0, a1, a2, a3, a4, a5, a6, a7;
				if (sl->big[j]) {
					a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = big;
				} else {
					a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = _mm512_setzero_pd();
					const int32_t *code = codes + sl->code_off[j];
					const int nc = sl->ncode[j];
					for (int k = 0; k < nc; k++) {
						const int32_t c = code[k];
						if (c >= 0) {
							const uint32_t *row = t->Q + (size_t)(c >> 2) * Np + t0;
							const double *d = t->D + (c & 3);
							NS_V2_ALL(NS_V5_ROW);
						} else if (c == -1) {
							NS_V2_ALL(NS_V5_CST);
						} else {
							NS_V2_ALL(NS_V5_SPILL);
							ns_special(t, c, t0, 64, tmp);
							NS_V2_ALL(NS_V5_FILL);
						}
					}
				}
				NS_V2_ALL(NS_V5_OUT);
			}
		}
	}
	for (; t0 < Np; t0 += 8)
		for (int i = 0; i < nslots; i++) ns_slot_tile_plain8(t, slots[i], codes, arena, t0);
}

/*
 * Exact pruning on the AVX2 path.
 *
 * Every value a row adds is <= 0 when the tree is prunable (ns_quartets_end) and the read has no
 * 9999999999 job: log(0.01), log(0.25), +0 and quartets checked <= 0. Round-to-nearest addition is
 * monotone, so a+x <= a for x <= 0: a job's partial sum never increases, and with the forward job
 * done, slot + partial_R >= slot + s_R. So at any row a lane's value bounds its final value from
 * above. The reduction (ns_reduce) votes for k when sc[k] >= maximum - Cinterval, and maximum is at
 * least best, the largest final value of any node of the read computed in full, so
 * fl(best - Cinterval) <= fl(maximum - Cinterval). A tile whose every lane is below
 * thr = fl(best - Cinterval) can neither vote nor set maximum: it stops, and its lanes keep that
 * partial value (still below thr). Every lane that is not pruned receives exactly the original
 * additions in the original order, so maximum, the votes and every printed value are the same.
 * best is a value the kernel computed in full for a node of this read, so maximum >= best.
 */
#define NS_V2_LT(i) _mm256_cmp_pd(a##i, tv, _CMP_LT_OQ)
#define NS_V2_LT_OUT(i) _mm256_cmp_pd(_mm256_add_pd(_mm256_load_pd(out + 4 * (i)), a##i), tv, _CMP_LT_OQ)
#define NS_PRUNE_EVERY 8

/* One slot on one 32-node tile. Returns 1 if the tile was pruned. thr == -inf disables pruning. */
__attribute__((target("avx2")))
static int ns_tile_avx2(const ns_tree_t *t, const ns_slot_t *sl, const int32_t *codes, double *arena,
                        size_t t0, double thr, long *rows_done)
{
	const size_t Np = (size_t)t->Npad;
	const __m256d k01 = _mm256_set1_pd(ns_log001);
	const __m256d big = _mm256_set1_pd(NS_BIG);
	const __m256d tv = _mm256_set1_pd(thr);
	const int check = thr > -INFINITY;
	double tmp[32] __attribute__((aligned(64)));
	double *out = arena + sl->out + t0;
	for (int j = 0; j < sl->njob; j++) {
		__m256d a0, a1, a2, a3, a4, a5, a6, a7;
		if (sl->big[j]) {
			a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = big;
		} else {
			a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = _mm256_setzero_pd();
			const int32_t *code = codes + sl->code_off[j];
			const int nc = sl->ncode[j];
			for (int k = 0; k < nc; k++) {
				const int32_t c = code[k];
				if (c >= 0) {
					const uint32_t *row = t->Q + (size_t)(c >> 2) * Np + t0;
					const double *d = t->D + (c & 3);
					NS_V2_ALL(NS_V2_ROW);
				} else if (c == -1) {
					NS_V2_ALL(NS_V2_CST);
				} else {
					NS_V2_ALL(NS_V2_SPILL);
					ns_special(t, c, t0, 32, tmp);
					NS_V2_ALL(NS_V2_FILL);
				}
				if (check && (k % NS_PRUNE_EVERY) == NS_PRUNE_EVERY - 1 && k + 1 < nc) {
					__m256d m;
					if (j == 0) {
						m = _mm256_and_pd(_mm256_and_pd(_mm256_and_pd(NS_V2_LT(0), NS_V2_LT(1)), _mm256_and_pd(NS_V2_LT(2), NS_V2_LT(3))),
						                  _mm256_and_pd(_mm256_and_pd(NS_V2_LT(4), NS_V2_LT(5)), _mm256_and_pd(NS_V2_LT(6), NS_V2_LT(7))));
					} else {
						m = _mm256_and_pd(_mm256_and_pd(_mm256_and_pd(NS_V2_LT_OUT(0), NS_V2_LT_OUT(1)), _mm256_and_pd(NS_V2_LT_OUT(2), NS_V2_LT_OUT(3))),
						                  _mm256_and_pd(_mm256_and_pd(NS_V2_LT_OUT(4), NS_V2_LT_OUT(5)), _mm256_and_pd(NS_V2_LT_OUT(6), NS_V2_LT_OUT(7))));
					}
					if (_mm256_movemask_pd(m) == 0xF) {
						NS_V2_ALL(NS_V2_OUT);
						*rows_done += k + 1;
						return 1;
					}
				}
			}
			*rows_done += nc;
		}
		NS_V2_ALL(NS_V2_OUT);
	}
	return 0;
}

static inline void ns_update_best(const ns_tree_t *t, const ns_slot_t *sl, const double *arena, size_t t0, double *best)
{
	const double *out = arena + sl->out;
	size_t end = t0 + 32 < (size_t)t->N ? t0 + 32 : (size_t)t->N;
	double b = *best;
	for (size_t n = t0; n < end; n++)
		if (b < out[n]) b = out[n];
	*best = b;
}

/* pass 0: each slot's seed tile (the tile of its BWA leaf), in full. pass 1: every other tile,
 * pruned against the read's best, then the plain tail. */
static void ns_kernel_avx2_prune(const ns_tree_t *t, ns_slot_t *const *slots, int nslots,
                                 const int32_t *codes, double *arena, double *best,
                                 const unsigned char *rprune, int pass, ns_counters_t *cnt)
{
	const size_t Np = (size_t)t->Npad;
	const size_t full = (Np / 32) * 32;
	long rows_done = 0, rows_total = 0, tiles = 0, pruned = 0;
	if (pass == 0) {
		for (int i = 0; i < nslots; i++) {
			const ns_slot_t *sl = slots[i];
			if (sl->seed < 0) continue;
			ns_tile_avx2(t, sl, codes, arena, (size_t)sl->seed, -INFINITY, &rows_done);
			for (int j = 0; j < sl->njob; j++) rows_total += sl->big[j] ? 0 : sl->ncode[j];
			tiles++;
			if (rprune[sl->read]) ns_update_best(t, sl, arena, (size_t)sl->seed, &best[sl->read]);
		}
	} else {
		for (size_t t0 = 0; t0 < full; t0 += 32) {
			for (int i = 0; i < nslots; i++) {
				const ns_slot_t *sl = slots[i];
				if ((size_t)sl->seed == t0) continue;
				const int rp = rprune[sl->read];
				double thr = rp ? best[sl->read] - Cinterval : -INFINITY;
				int pr = ns_tile_avx2(t, sl, codes, arena, t0, thr, &rows_done);
				for (int j = 0; j < sl->njob; j++) rows_total += sl->big[j] ? 0 : sl->ncode[j];
				tiles++;
				if (pr) pruned++;
				else if (rp) ns_update_best(t, sl, arena, t0, &best[sl->read]);
			}
		}
		for (size_t t0 = full; t0 < Np; t0 += 8)
			for (int i = 0; i < nslots; i++) ns_slot_tile_plain8(t, slots[i], codes, arena, t0);
	}
	cnt->rows_done += rows_done;
	cnt->rows_total += rows_total;
	cnt->tiles += tiles;
	cnt->tiles_pruned += pruned;
}
#endif

const char *ns_select_kernel(const char *name)
{
#if defined(__x86_64__)
	__builtin_cpu_init();
	int has_avx2 = __builtin_cpu_supports("avx2");
	int has_avx512 = __builtin_cpu_supports("avx512f");
	if (name == NULL || name[0] == '\0') {
		if (has_avx512) { ns_kernel = ns_kernel_avx512; return "avx512"; }
		if (has_avx2) { ns_kernel = ns_kernel_avx2; return "avx2"; }
		ns_kernel = ns_kernel_plain;
		return "plain";
	}
	if (strcmp(name, "avx512") == 0) {
		if (!has_avx512) return NULL;
		ns_kernel = ns_kernel_avx512;
		return "avx512";
	}
	if (strcmp(name, "avx2") == 0) {
		if (!has_avx2) return NULL;
		ns_kernel = ns_kernel_avx2;
		return "avx2";
	}
#endif
	if (name == NULL || name[0] == '\0' || strcmp(name, "plain") == 0) {
		ns_kernel = ns_kernel_plain;
		return "plain";
	}
	return NULL;
}

/* ---------------------------------------------------------------- blocks */

struct ns_block {
	int max_reads;
	size_t budget;              /* doubles of slots per block, before the admission of a read */
	double *arena;              /* 64-byte aligned, budget + one read's worst case */
	size_t cap, used;           /* doubles */
	ns_slot_t *slots;
	ns_slot_t **order;
	int nslots, cap_slots;
	int32_t *codes;
	size_t ncodes, cap_codes;
	ns_read_t *reads;
	int nreads;
	ns_counters_t cnt;
	double *best;               /* per read: the largest exact final score seen so far */
	unsigned char *rprune;      /* per read: 1 if its slots may be pruned */
};

static void *ns_xmalloc(size_t bytes)
{
	void *p = malloc(bytes ? bytes : 1);
	if (!p) { fprintf(stderr, "tronko-assign: out of memory (%zu bytes)\n", bytes); exit(1); }
	return p;
}

ns_block_t *ns_block_new(int max_reads, size_t budget_bytes)
{
	ns_block_t *B = calloc(1, sizeof(ns_block_t));
	if (!B) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	if (max_reads < 1) max_reads = 1;
	B->max_reads = max_reads;
	B->budget = budget_bytes / sizeof(double);
	B->cap = B->budget + (size_t)MAX_NUM_BWA_MATCHES * (size_t)ns_max_npad;
	void *a = NULL;
	if (posix_memalign(&a, 64, B->cap * sizeof(double) + 64) != 0) {
		fprintf(stderr, "tronko-assign: out of memory for the scoring arena\n");
		exit(1);
	}
	B->arena = a;
	B->cap_slots = max_reads * MAX_NUM_BWA_MATCHES;
	B->slots = ns_xmalloc((size_t)B->cap_slots * sizeof(ns_slot_t));
	B->order = ns_xmalloc((size_t)B->cap_slots * sizeof(ns_slot_t *));
	B->reads = ns_xmalloc((size_t)max_reads * sizeof(ns_read_t));
	B->best = ns_xmalloc((size_t)max_reads * sizeof(double));
	B->rprune = ns_xmalloc((size_t)max_reads);
	B->cap_codes = 1 << 16;
	B->codes = ns_xmalloc(B->cap_codes * sizeof(int32_t));
	return B;
}

void ns_block_free(ns_block_t *B)
{
	if (!B) return;
	free(B->arena);
	free(B->slots);
	free(B->order);
	free(B->reads);
	free(B->codes);
	free(B->best);
	free(B->rprune);
	free(B);
}

void ns_block_reset(ns_block_t *B)
{
	B->nreads = 0;
	B->nslots = 0;
	B->used = 0;
	B->ncodes = 0;
}

int ns_block_nreads(const ns_block_t *B) { return B->nreads; }
ns_read_t *ns_block_read(ns_block_t *B, int i) { return &B->reads[i]; }
const ns_counters_t *ns_block_counters(const ns_block_t *B) { return &B->cnt; }

int ns_block_fits(ns_block_t *B, int **leaf_coordinates, int leaf_iter)
{
	if (B->nreads == 0) return 1;
	if (B->nreads >= B->max_reads) return 0;
	size_t need = 0;
	for (int k = 0; k < leaf_iter; k++) need += (size_t)ns_trees[leaf_coordinates[k][0]].Npad;
	if (B->used + need > B->budget) {
		B->cnt.budget_closes++;
		return 0;
	}
	return 1;
}

ns_read_t *ns_block_add_read(ns_block_t *B, int lineNumber, int iter, int **leaf_coordinates, int leaf_iter)
{
	if (B->nreads >= B->max_reads || leaf_iter > MAX_NUM_BWA_MATCHES) {
		fprintf(stderr, "tronko-assign: scoring block overflow\n");
		abort();
	}
	ns_read_t *r = &B->reads[B->nreads++];
	r->lineNumber = lineNumber;
	r->iter = iter;
	r->leaf_iter = leaf_iter;
	r->fwd_mm = 0;
	r->rev_mm = 0;
	for (int k = 0; k < leaf_iter; k++) {
		int t = leaf_coordinates[k][0];
		size_t np = (size_t)ns_trees[t].Npad;
		if (B->used + np > B->cap || B->nslots >= B->cap_slots) {
			fprintf(stderr, "tronko-assign: scoring arena overflow\n");
			abort();
		}
		r->coords[k][0] = t;
		r->coords[k][1] = leaf_coordinates[k][1];
		ns_slot_t *sl = &B->slots[B->nslots];
		sl->out = B->used;
		sl->tree = t;
		sl->njob = 0;
		sl->read = B->nreads - 1;
		{
			int leaf = leaf_coordinates[k][1];
			size_t full = (np / 32) * 32;
			sl->seed = (leaf >= 0 && (size_t)leaf < full && leaf < ns_trees[t].N) ? (leaf & ~31) : -1;
		}
		/* +0.0 in every lane: what nodeScores holds when a read starts */
		memset(B->arena + B->used, 0, np * sizeof(double));
		B->used += np;
		r->slot[k] = B->nslots++;
	}
	B->cnt.reads++;
	B->cnt.slots += leaf_iter;
	return r;
}

void ns_sink_add_job(ns_block_t *B, int match, const int *positions, const char *locQuery, int alength)
{
	ns_read_t *r = &B->reads[B->nreads - 1];
	ns_slot_t *sl = &B->slots[r->slot[match]];
	if (sl->njob >= 2) {
		fprintf(stderr, "tronko-assign: more than two scoring jobs for one candidate\n");
		abort();
	}
	int j = sl->njob++;
	const int L = ns_trees[sl->tree].L;
	sl->code_off[j] = (int32_t)B->ncodes;
	sl->ncode[j] = 0;
	sl->big[j] = positions[0] == -1;
	B->cnt.jobs++;
	if (sl->big[j]) return;
	if (B->ncodes + (size_t)alength > B->cap_codes) {
		while (B->ncodes + (size_t)alength > B->cap_codes) B->cap_codes *= 2;
		B->codes = realloc(B->codes, B->cap_codes * sizeof(int32_t));   /* jobs hold offsets */
		if (!B->codes) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	int32_t *code = B->codes + B->ncodes;
	for (int i = 0; i < alength; i++) {
		const int p = positions[i];
		const char q = locQuery[i];
		int32_t c;
		if (p == -1) {                         /* tested first, as getscore_Arr does */
			c = -1;
		} else if (p < 0 || p >= L) {
			fprintf(stderr, "tronko-assign: alignment column %d outside tree of %d columns\n", p, L);
			abort();
		} else if (q == 'a' || q == 'A') {
			c = p * 4 + 0;
		} else if (q == 'c' || q == 'C') {
			c = p * 4 + 1;
		} else if (q == 'g' || q == 'G') {
			c = p * 4 + 2;
		} else if (q == 't' || q == 'T') {
			c = p * 4 + 3;
		} else if (q == '-') {
			c = -2 - p;
		} else {
			c = -2 - L - p;
		}
		code[i] = c;
	}
	sl->ncode[j] = alength;
	B->ncodes += (size_t)alength;
	B->cnt.rows += alength;
}

static int ns_slot_cmp(const void *a, const void *b)
{
	const ns_slot_t *x = *(ns_slot_t *const *)a, *y = *(ns_slot_t *const *)b;
	if (x->tree != y->tree) return x->tree < y->tree ? -1 : 1;
	return x < y ? -1 : (x > y);
}

/* TRONKO_NS_PRUNE=0 turns exact pruning off; it is used only with the AVX2 kernel. */
static int ns_prune_on(void)
{
	static int on = -1;
	if (on < 0) on = !(getenv("TRONKO_NS_PRUNE") && strcmp(getenv("TRONKO_NS_PRUNE"), "0") == 0);
	return on;
}

void ns_block_score(ns_block_t *B)
{
	int n = 0;
	for (int i = 0; i < B->nslots; i++)
		if (B->slots[i].njob > 0) B->order[n++] = &B->slots[i];
	qsort(B->order, (size_t)n, sizeof(ns_slot_t *), ns_slot_cmp);
#if defined(__x86_64__)
	if (ns_kernel == ns_kernel_avx2 && ns_prune_on() && Cinterval >= 0) {
		/* a read may be pruned only if no slot of it has a 9999999999 job and all its trees are prunable */
		for (int r = 0; r < B->nreads; r++) { B->rprune[r] = 1; B->best[r] = -INFINITY; }
		for (int i = 0; i < B->nslots; i++) {
			const ns_slot_t *sl = &B->slots[i];
			if (!ns_trees[sl->tree].prunable) B->rprune[sl->read] = 0;
			for (int j = 0; j < sl->njob; j++)
				if (sl->big[j]) B->rprune[sl->read] = 0;
		}
		for (int pass = 0; pass < 2; pass++) {
			for (int i = 0; i < n;) {
				int j = i + 1;
				while (j < n && B->order[j]->tree == B->order[i]->tree) j++;
				ns_kernel_avx2_prune(&ns_trees[B->order[i]->tree], B->order + i, j - i, B->codes, B->arena,
				                     B->best, B->rprune, pass, &B->cnt);
				if (pass == 1) B->cnt.kernel_calls++;
				i = j;
			}
		}
		B->cnt.blocks++;
		return;
	}
#endif
	for (int i = 0; i < n;) {
		int j = i + 1;
		while (j < n && B->order[j]->tree == B->order[i]->tree) j++;
		ns_kernel(&ns_trees[B->order[i]->tree], B->order + i, j - i, B->codes, B->arena);
		B->cnt.kernel_calls++;
		i = j;
	}
	B->cnt.blocks++;
}

const double *ns_read_scores(const ns_block_t *B, const ns_read_t *r, int i)
{
	return B->arena + B->slots[r->slot[i]].out;
}

/* The reduction at the end of place_paired_with_nw (placement.c), reading the read's slots where
 * it reads nodeScores[i][leaf_coordinates[i][0]]: the same loops, literals and comparisons. The
 * print_all_nodes output is not reproduced; that option keeps the legacy path. */
void ns_reduce(const ns_block_t *B, const ns_read_t *r, int **voteRoot, type_of_PP *minimum_score)
{
	int i, k;
	int number_of_matches = r->leaf_iter;
	type_of_PP maximum=-9999999999999999;
	for (i=0; i<number_of_matches;i++){
		const double *sc = ns_read_scores(B, r, i);
		int j = r->coords[i][0];
		for(k=0; k<2*numspecArr[j]-1; k++){
			if ( maximum < sc[k]){
				maximum=sc[k];
			}
		}
	}
	for(i=0; i<number_of_matches; i++){
		const double *sc = ns_read_scores(B, r, i);
		for(k=0; k<2*numspecArr[r->coords[i][0]]-1; k++){
			if ( sc[k] >= (maximum-Cinterval) && sc[k] <= (maximum+Cinterval) ){
				voteRoot[r->coords[i][0]][k]=1;
			}
		}
	}
	minimum_score[0] = maximum;
	minimum_score[1] = r->fwd_mm;
	minimum_score[2] = r->rev_mm;
}
