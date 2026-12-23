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
#include <pthread.h>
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
static int ns_compact = 1;   /* TRONKO_NS_COMPACT=0: keep Q and the tree-wide D */
static void ns_set_ubound(ns_tree_t *s);
static void ns_set_groups(ns_tree_t *s);
static void ns_set_dofs_compact(ns_tree_t *s);

static int ns_w3_on(void)
{
	static int on = -1;
	if (on < 0) on = !(getenv("TRONKO_NS_W3") && strcmp(getenv("TRONKO_NS_W3"), "0") == 0);
	return on;
}

static inline uint32_t ns_get3(const uint8_t *r, size_t n) { const uint8_t *b = r + 3 * n; return (uint32_t)b[0] | (uint32_t)b[1] << 8 | (uint32_t)b[2] << 16; }

/* Where column p's row and table are (either compact form). */
static inline void ns_colsel(const ns_tree_t *t, int p, int b, const double **d, const uint8_t **rb, int *w)
{
	if (t->qflat) {
		*d = t->D + (size_t)b * t->nD;
		*w = t->qtw;
		*rb = t->qflat + (size_t)p * (size_t)t->Npad * (size_t)t->qtw;
	} else {
		*d = t->D + t->dofs[p] + (size_t)b * t->dk[p];
		*w = t->qw[p];
		*rb = t->qrow[p];
	}
}
#define NS_IS_COMPACT(t) ((t)->qrow != NULL || (t)->qflat != NULL)

/* Lane n's index at column p (compact forms). Index 1 is the sentinel's and nothing else's, so
 * a tree loaded by ns_build_streamed_fast keeps no S: sigma(n, p) = (index == 1). */
static inline uint32_t ns_ridx(const uint8_t *rb, int w, size_t n)
{
	return w == 1 ? rb[n] : (w == 2 ? ((const uint16_t *)rb)[n] : (w == 3 ? ns_get3(rb, n) : ((const uint32_t *)rb)[n]));
}
/* The sentinel bits, tile by tile: the 32-bit word of column p and the 32 lanes from 32*T is
 * ((uint32_t *)S)[T*L + p], lane n at bit n%32. A tile's words for consecutive columns are
 * contiguous. */
#define NS_SWORD(s, p, n) (((uint32_t *)(s)->S)[((size_t)(n) >> 5) * (size_t)(s)->L + (size_t)(p)])
#define NS_SBYTES(s) (((((size_t)(s)->Npad + 31) / 32) * (size_t)(s)->L * 4 + 63) & ~(size_t)63)
#define NS_LANE(s, n) ((s)->pos ? (size_t)(s)->pos[(n)] : (size_t)(n))   /* lane of node n */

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
	for (int t = 0; ns_trees && t < ntrees; t++) {
		ns_tree_t *s = &ns_trees[t];
		free(s->pos); free(s->node_at);
		free(s->D);
		if (s->qrow) for (int p = 0; p < s->L; p++) free(s->qrow[p]);
		free(s->qrow); free(s->qw); free(s->dbase); free(s->umax); free(s->G); free(s->dofs); free(s->dk);
	}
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
		const size_t ln = NS_LANE(s, n);
		for (int p = 0; p < s->L; p++) {
			const type_of_PP *v = src + PP_IDX(p, 0);
			if (v[0] == 1) {   /* the sentinel test of getscore_Arr, on the same double */
				NS_SWORD(s, p, ln) |= 1u << (ln & 31);
				s->Q[(size_t)p * Np + ln] = 1;
			} else {
				const double q[4] = { v[0], v[1], v[2], v[3] };
				s->Q[(size_t)p * Np + ln] = ns_quartet(s, q);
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
	if (!s->S) {
		const double *d; const uint8_t *rb; int w;
		ns_colsel(s, p, 0, &d, &rb, &w);
		return ns_ridx(rb, w, (size_t)n) == 1;
	}
	return (NS_SWORD(s, p, n) >> (n & 31)) & 1;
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
			const size_t ln = NS_LANE(s, n);
			if (ns_sbit(s, p, (int)ln) != sg) st->check_S_bad++;
			for (int b = 0; b < 4; b++) {
				double want = sg ? ns_log001 : (double)pp[PP_IDX(p, b)];
				double got = s->D[4 * (size_t)s->Q[(size_t)p * Np + ln] + b];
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

/* Pre-order lanes of a regular tree (ns_tree_regular has passed): the root, then up[0]'s
 * subtree, then up[1]'s. */
static void ns_preorder(int t, ns_tree_t *s)
{
	s->pos = malloc((size_t)s->N * sizeof(int32_t));
	s->node_at = malloc((size_t)s->N * sizeof(int32_t));
	int *stack = malloc(((size_t)s->N + 2) * sizeof(int));
	if (!s->pos || !s->node_at || !stack) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	int sp = 0, k = 0;
	stack[sp++] = rootArr[t];
	while (sp > 0) {
		int node = stack[--sp];
		s->pos[node] = k;
		s->node_at[k] = node;
		k++;
		int c0 = treeArr[t][node].up[0], c1 = treeArr[t][node].up[1];
		if (c0 != -1 && c1 != -1) { stack[sp++] = c1; stack[sp++] = c0; }
	}
	free(stack);
	if (k != s->N) { fprintf(stderr, "tronko-assign: tree %d pre-order covers %d of %d nodes\n", t, k, s->N); exit(1); }
}

static void ns_shapes(int ntrees)
{
	ns_compact = !(getenv("TRONKO_NS_COMPACT") && strcmp(getenv("TRONKO_NS_COMPACT"), "0") == 0);
	int perm = !(getenv("TRONKO_NS_PERM") && strcmp(getenv("TRONKO_NS_PERM"), "0") == 0);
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
		if (perm) ns_preorder(t, s);
	}
}


/* Zero-filled Q and S of tree t. With the compact layout Q is a temporary mapping of its own,
 * released by ns_compact_tree. */
static void ns_alloc_tree(int t, ns_build_stats_t *st)
{
	ns_tree_t *s = &ns_trees[t];
	size_t tbytes = ((size_t)s->L * (size_t)s->Npad * sizeof(uint32_t) + 63) & ~(size_t)63;
	size_t sbytes = NS_SBYTES(s);
	if (ns_compact) {
		size_t len = tbytes > 0 ? tbytes : 64;
		void *q = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
		if (q == MAP_FAILED) { fprintf(stderr, "tronko-assign: out of memory mapping %zu bytes for the node store\n", len); exit(1); }
#ifdef MADV_HUGEPAGE
		(void)madvise(q, len, MADV_HUGEPAGE);
#endif
		s->Q = (uint32_t *)q;
		s->S = (uint8_t *)ns_alloc(sbytes > 0 ? sbytes : 64);
		st->store_gib += (double)sbytes / (1024.0 * 1024.0 * 1024.0);
		return;
	}
	char *mem = ns_alloc(tbytes + sbytes > 0 ? tbytes + sbytes : 64);
	s->Q = (uint32_t *)mem;
	s->S = (uint8_t *)(mem + tbytes);
	st->store_gib += (double)(tbytes + sbytes) / (1024.0 * 1024.0 * 1024.0);
}

/* A zero-filled, 64-byte aligned column row of n bytes. */
static uint8_t *ns_row_alloc(size_t n)
{
	void *p = NULL;
	size_t len = (n + 63) & ~(size_t)63;
	if (posix_memalign(&p, 64, len ? len : 64) != 0) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	memset(p, 0, len ? len : 64);
	return p;
}

static void ns_compact_shapes(ns_tree_t *s)
{
	s->qrow = calloc((size_t)s->L + 1, sizeof(uint8_t *));
	s->qw = malloc((size_t)s->L + 1);
	s->dbase = malloc(((size_t)s->L + 1) * sizeof(uint32_t));
	if (!s->qrow || !s->qw || !s->dbase) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
}

static void ns_set_prunable(ns_tree_t *s, size_t ndoubles)
{
	/* Exact pruning (ns_block_score) needs every value a row can add to be <= 0, so that a partial
	 * sum is an upper bound of the final one. The constants log(0.01), log(0.25) and 0 are; the
	 * quartets are checked here, NaN included (a NaN fails v <= 0). */
	s->prunable = 1;
	for (size_t i = 0; i < ndoubles; i++)
		if (!(s->D[i] <= 0)) { s->prunable = 0; break; }
}

/* The compact layout of a tree built in Q and D (see ns_tree_t), on nthreads threads. Column p
 * numbers its quartets in lane order of first appearance after the two fixed ones; the doubles
 * of each are copied from D. Q and D are then released. */
typedef struct {
	ns_tree_t *s;
	int p0, p1, pass;
	uint32_t *stamp, *loc;    /* nD entries each, this job's own */
	uint32_t *dcount;         /* per column: distinct quartets other than 0 and 1 (pass 0) */
	const double *Dold;
	double *Dnew;
} ns_cjob_t;

static void *ns_compact_job(void *arg)
{
	ns_cjob_t *j = arg;
	ns_tree_t *s = j->s;
	const size_t Np = (size_t)s->Npad;
	for (int p = j->p0; p < j->p1; p++) {
		const uint32_t *row = s->Q + (size_t)p * Np;
		const uint32_t mark = (uint32_t)p + 1;
		if (j->pass == 0) {
			uint32_t d = 0;
			for (size_t n = 0; n < Np; n++) {
				uint32_t q = row[n];
				if (q >= 2 && j->stamp[q] != mark) { j->stamp[q] = mark; d++; }
			}
			j->dcount[p] = d;
			continue;
		}
		double *dcol = j->Dnew + 4 * (size_t)s->dbase[p];
		const size_t k = (size_t)s->dbase[p + 1] - (size_t)s->dbase[p];
		for (int b = 0; b < 4; b++) { dcol[b * k + 0] = j->Dold[b]; dcol[b * k + 1] = j->Dold[4 + b]; }   /* +0.0, log(0.01) */
		uint32_t next = 2;
		const int w = s->qw[p];
		uint8_t *out = s->qrow[p] = ns_row_alloc((size_t)w * Np);
		for (size_t n = 0; n < Np; n++) {
			uint32_t q = row[n], v;
			if (q < 2) {
				v = q;
			} else if (j->stamp[q] == mark) {
				v = j->loc[q];
			} else {
				j->stamp[q] = mark;
				v = j->loc[q] = next++;
				for (int b = 0; b < 4; b++) dcol[b * k + v] = j->Dold[4 * (size_t)q + b];
			}
			if (w == 1) out[n] = (uint8_t)v;
			else if (w == 2) ((uint16_t *)out)[n] = (uint16_t)v;
			else ((uint32_t *)out)[n] = v;
		}
	}
	return NULL;
}

static void ns_compact_tree(int t, int nthreads, ns_build_stats_t *st)
{
	ns_tree_t *s = &ns_trees[t];
	const int L = s->L;
	const double G = 1024.0 * 1024.0 * 1024.0;
	if (nthreads < 1) nthreads = 1;
	if (nthreads > L) nthreads = L > 0 ? L : 1;
	if (nthreads > 64) nthreads = 64;
	uint32_t *dcount = malloc(((size_t)L + 1) * sizeof(uint32_t));
	if (!dcount) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	ns_compact_shapes(s);
	ns_cjob_t job[64];
	for (int i = 0; i < nthreads; i++) {
		job[i].s = s;
		job[i].p0 = (int)((long)L * i / nthreads);
		job[i].p1 = (int)((long)L * (i + 1) / nthreads);
		job[i].stamp = calloc((size_t)s->nD + 1, sizeof(uint32_t));
		job[i].loc = malloc(((size_t)s->nD + 1) * sizeof(uint32_t));
		job[i].dcount = dcount;
		job[i].Dold = s->D;
		if (!job[i].stamp || !job[i].loc) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	pthread_t th[64];
	for (int pass = 0; pass < 2; pass++) {
		if (pass == 1) {
			size_t qbytes = 0, nd = 0;
			for (int p = 0; p < L; p++) {
				size_t k = (size_t)dcount[p] + 2;
				s->qw[p] = k <= 256 ? 1 : (k <= 65536 ? 2 : 4);
				qbytes += ((size_t)s->qw[p] * (size_t)s->Npad + 63) & ~(size_t)63;
				if (nd + k > 0xFFFFFFFFull) { fprintf(stderr, "tronko-assign: compact store index overflow; rerun with TRONKO_NS_COMPACT=0\n"); exit(1); }
				s->dbase[p] = (uint32_t)nd;
				nd += k;
			}
			s->dbase[L] = (uint32_t)nd;
			double *Dn = malloc((nd > 0 ? nd : 1) * 4 * sizeof(double));
			if (!Dn) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
			for (int i = 0; i < nthreads; i++) job[i].Dnew = Dn;
			st->store_gib += (double)qbytes / G + (double)nd * 32.0 / G - (double)s->nD * 32.0 / G;
		}
		for (int i = 0; i < nthreads; i++) {
			job[i].pass = pass;
			if (pass == 1) memset(job[i].stamp, 0, ((size_t)s->nD + 1) * sizeof(uint32_t));
			if (i > 0 && pthread_create(&th[i], NULL, ns_compact_job, &job[i]) != 0) { fprintf(stderr, "tronko-assign: pthread_create failed\n"); exit(1); }
		}
		ns_compact_job(&job[0]);
		for (int i = 1; i < nthreads; i++) pthread_join(th[i], NULL);
	}
	double *Dn = job[0].Dnew;
	for (int i = 0; i < nthreads; i++) { free(job[i].stamp); free(job[i].loc); }
	free(dcount);
	size_t tbytes = ((size_t)s->L * (size_t)s->Npad * sizeof(uint32_t) + 63) & ~(size_t)63;
	munmap(s->Q, tbytes > 0 ? tbytes : 64);
	s->Q = NULL;
	free(s->D);
	s->D = Dn;
	s->nD = 0;
	ns_set_ubound(s);
	ns_set_dofs_compact(s);
}

static void ns_set_dofs_compact(ns_tree_t *s)
{
	s->dofs = malloc(((size_t)s->L + 1) * sizeof(uint64_t));
	s->dk = malloc(((size_t)s->L + 1) * sizeof(uint32_t));
	if (!s->dofs || !s->dk) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	for (int p = 0; p < s->L; p++) {
		s->dofs[p] = 4 * (uint64_t)s->dbase[p];
		s->dk[p] = s->dbase[p + 1] - s->dbase[p];
	}
	free(s->dbase);
	s->dbase = NULL;
}

/* umax and vmax of a compact tree from its per-column quartets (see ns_tile_avx2). */
static int ns_ubound_on(void)
{
	static int on = -1;
	if (on < 0) on = !(getenv("TRONKO_NS_UBOUND") && strcmp(getenv("TRONKO_NS_UBOUND"), "0") == 0);
	return on;
}

static void ns_set_ubound(ns_tree_t *s)
{
	if (!ns_ubound_on()) return;
	double *u = malloc(((size_t)s->L * 4 + 1) * sizeof(double));
	if (!u) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	double vmax = fabs(ns_log001) > fabs(ns_log025) ? fabs(ns_log001) : fabs(ns_log025);
	if (!s->qrow) {
		/* Q and a tree-wide D: the quartets each column uses */
		for (size_t i = 0; i < 4 * (size_t)s->L; i++) u[i] = ns_log001;
		const size_t Np = (size_t)s->Npad;
		for (int p = 0; p < s->L; p++) {
			const uint32_t *row = s->Q + (size_t)p * Np;
			for (size_t n = 0; n < Np; n++) {
				const uint32_t qi = row[n];
				if (qi < 2) continue;
				for (int b = 0; b < 4; b++) {
					double v = s->D[4 * (size_t)qi + b];
					if (u[4 * p + b] < v) u[4 * p + b] = v;
					if (!(fabs(v) < INFINITY)) vmax = INFINITY;
					else if (fabs(v) > vmax) vmax = fabs(v);
				}
			}
		}
	}
	for (int p = 0; s->qrow && p < s->L; p++) {
		const size_t k = (size_t)s->dbase[p + 1] - (size_t)s->dbase[p];
		const double *dcol = s->D + 4 * (size_t)s->dbase[p];
		for (int b = 0; b < 4; b++) {
			double m = ns_log001;
			for (size_t i = 2; i < k; i++) {
				double v = dcol[b * k + i];
				if (m < v) m = v;
				if (!(fabs(v) < INFINITY)) vmax = INFINITY;   /* NaN or an infinity */
				else if (fabs(v) > vmax) vmax = fabs(v);
			}
			u[4 * p + b] = m;
		}
	}
	if (!(vmax < INFINITY)) { free(u); return; }   /* -inf or NaN somewhere: no bound */
	s->umax = u;
	s->vmax = vmax;
	ns_set_groups(s);
}

/* the group flags, from the sentinel words of the group's tiles (real lanes only) */
static void ns_set_groups(ns_tree_t *s)
{
	const size_t ntile = ((size_t)s->N + 31) / 32, ng = (ntile + 7) / 8;
	s->G = malloc(ng * (size_t)s->L + 1);
	if (!s->G) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	for (size_t g = 0; g < ng; g++) {
		uint8_t *gr = s->G + g * (size_t)s->L;
		memset(gr, 3, (size_t)s->L);
		for (size_t T = 8 * g; T < 8 * g + 8 && T < ntile; T++) {
			const size_t t0 = 32 * T;
			const uint32_t real = t0 + 32 <= (size_t)s->N ? 0xFFFFFFFFu : (uint32_t)((1ull << (s->N - t0)) - 1);
			const uint32_t *wd = (const uint32_t *)s->S + T * (size_t)s->L;
			for (int p = 0; p < s->L; p++) {
				uint32_t w = wd[p] & real;
				if (w != real) gr[p] &= (uint8_t)~1u;
				if (w != 0) gr[p] &= (uint8_t)~2u;
			}
		}
	}
}

/* The lane index of (column p, lane n) in the compact layout. */
static inline uint32_t ns_cidx(const ns_tree_t *s, int p, size_t n)
{
	const uint8_t *r = s->qrow[p];
	return s->qw[p] == 1 ? r[n] : (s->qw[p] == 2 ? ((const uint16_t *)r)[n] : ((const uint32_t *)r)[n]);
}

/* The quartet of (column p, lane n) in either layout. */
static inline void ns_quartet_get(const ns_tree_t *s, int p, size_t n, double *out)
{
	if (NS_IS_COMPACT(s)) {
		const double *d;
		const uint8_t *rb;
		int w;
		ns_colsel(s, p, 0, &d, &rb, &w);
		const uint32_t v = w == 1 ? rb[n] : (w == 2 ? ((const uint16_t *)rb)[n] : (w == 3 ? ns_get3(rb, n) : ((const uint32_t *)rb)[n]));
		const size_t k = s->qflat ? (size_t)s->nD : (size_t)s->dk[p];
		for (int b = 0; b < 4; b++) out[b] = d[b * k + v];
		return;
	}
	const double *q = s->D + 4 * (size_t)s->Q[(size_t)p * (size_t)s->Npad + n];
	for (int b = 0; b < 4; b++) out[b] = q[b];
}

int ns_build(int ntrees, int nthreads, int keep_old, int check, ns_build_stats_t *st)
{
	int maxL = 0;
	if (!ns_prepare(ntrees, st, &maxL)) return 0;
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
		if (ns_compact) ns_compact_tree(t, nthreads, st);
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
		if (ns_compact) ns_compact_tree(t, nthreads, st);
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

/*
 * ns_build_streamed_fast: the store of ns_build_streamed, built from the raw float posteriors
 * without per-node arrays, on nthreads threads, straight into the compact layout.
 *
 * Every double of the store is a function of the four stored floats of its quartet: store_PPs_node
 * maps each float x (widened to double) to 1 if x == -1, else log((1-c)*x + (c/3)*(1-x)), and the
 * quartet is a sentinel when the first result == 1. transform() is that same code on four values.
 * So each distinct float quartet of a column (matched bit for bit) is transformed once, and every
 * lane of the column whose floats are that quartet gets the doubles ns_index_nodes would have
 * stored (the S bit where the first is 1, the quartet otherwise). Each column numbers its own
 * quartets (0 +0.0, 1 the sentinel, then in order of first appearance) in 1, 2 or 4 bytes,
 * widened as the column grows. The columns are split among the threads.
 * The constants check of ns_build_streamed runs on real per-node arrays: for the first nodes, one
 * at a time, until a non-sentinel column is found, exactly as there.
 */
typedef struct ns_col {
	uint32_t *hs;     /* open addressing: entry + 1, 0 = empty */
	uint32_t hcap, hcount;
	uint32_t *raw;    /* 4 words per entry: the float bits of a distinct raw quartet */
	uint32_t *lv;     /* per entry: 1 (sentinel) or its local index >= 2 */
	uint32_t *qe;     /* per local index 2 + i: its entry (transformed again by ns_fw_finish) */
	uint32_t ne, ecap, nq, qcap;
} ns_col_t;

typedef struct ns_fw {
	int p_lo, p_hi;
	ns_col_t *col;    /* columns p_lo..p_hi-1 */
	const float *buf;
	int t, n0, n1;
	void (*transform)(const float *raw, double *out);
} ns_fw_t;

static inline size_t ns_hash_raw(const uint32_t *k)
{
	uint64_t a = ((uint64_t)k[0] << 32) | k[1], b = ((uint64_t)k[2] << 32) | k[3];
	uint64_t h = 0x9e3779b97f4a7c15ULL;
	h ^= a; h *= 0xff51afd7ed558ccdULL; h ^= h >> 32;
	h ^= b; h *= 0xc4ceb9fe1a85ec53ULL; h ^= h >> 29;
	return (size_t)h;
}

static void ns_col_grow(ns_col_t *c)
{
	uint32_t ncap = c->hcap ? 2 * c->hcap : 16;
	uint32_t *nh = calloc(ncap, sizeof(uint32_t));
	if (!nh) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	size_t mask = ncap - 1;
	for (uint32_t e = 0; e < c->ne; e++) {
		size_t h = ns_hash_raw(c->raw + 4 * (size_t)e) & mask;
		while (nh[h] != 0) h = (h + 1) & mask;
		nh[h] = e + 1;
	}
	free(c->hs);
	c->hs = nh; c->hcap = ncap;
}

/* Widen column p's lane indices to w bytes. */
static void ns_col_widen(ns_tree_t *s, int p, int w)
{
	const size_t Np = (size_t)s->Npad;
	uint8_t *old = s->qrow[p], *nw = ns_row_alloc((size_t)w * Np);
	for (size_t n = 0; n < Np; n++) {
		uint32_t v = s->qw[p] == 1 ? old[n] : ((const uint16_t *)old)[n];
		if (w == 2) ((uint16_t *)nw)[n] = (uint16_t)v; else ((uint32_t *)nw)[n] = v;
	}
	free(old);
	s->qrow[p] = nw;
	s->qw[p] = (uint8_t)w;
}

static inline uint32_t ns_col_lookup(ns_fw_t *w, ns_tree_t *s, int p, const float *raw)
{
	ns_col_t *c = &w->col[p - w->p_lo];
	uint32_t k[4];
	memcpy(k, raw, 16);
	size_t mask = c->hcap - 1, h = ns_hash_raw(k) & mask;
	for (uint32_t e1; (e1 = c->hs[h]) != 0; h = (h + 1) & mask)
		if (memcmp(c->raw + 4 * (size_t)(e1 - 1), k, 16) == 0) return c->lv[e1 - 1];
	double q[4];
	w->transform(raw, q);
	uint32_t v;
	if (q[0] == 1) {   /* the sentinel test of getscore_Arr, on the same double */
		v = 1;
	} else {
		if (c->nq == c->qcap) {
			c->qcap = c->qcap ? 2 * c->qcap : 8;
			c->qe = realloc(c->qe, (size_t)c->qcap * sizeof(uint32_t));
			if (!c->qe) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		}
		c->qe[c->nq] = c->ne;
		v = c->nq++ + 2;
		if (v == 0xFFFFFFFFu) { fprintf(stderr, "tronko-assign: column index overflow; rerun with TRONKO_NS_COMPACT=0\n"); exit(1); }
		if (v == 256 && s->qw[p] == 1) ns_col_widen(s, p, 2);
		else if (v == 65536 && s->qw[p] == 2) ns_col_widen(s, p, 4);
	}
	if (c->ne == c->ecap) {
		c->ecap = c->ecap ? 2 * c->ecap : 8;
		c->raw = realloc(c->raw, (size_t)c->ecap * 4 * sizeof(uint32_t));
		c->lv = realloc(c->lv, (size_t)c->ecap * sizeof(uint32_t));
		if (!c->raw || !c->lv) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	memcpy(c->raw + 4 * (size_t)c->ne, k, 16);
	c->lv[c->ne] = v;
	c->hs[h] = ++c->ne;
	if (2 * ++c->hcount > c->hcap) ns_col_grow(c);
	return v;
}

static void *ns_fw_batch(void *arg)
{
	ns_fw_t *w = arg;
	ns_tree_t *s = &ns_trees[w->t];
	const size_t L = (size_t)s->L;
	for (int b0 = w->n0; b0 < w->n1; b0 += 64) {
		int b1 = b0 + 64 < w->n1 ? b0 + 64 : w->n1;
		for (int p = w->p_lo; p < w->p_hi; p++) {
			for (int n = b0; n < b1; n++) {
				const float *raw = w->buf + ((size_t)(n - w->n0) * L + (size_t)p) * 4;
				uint32_t v = ns_col_lookup(w, s, p, raw);
				const size_t ln = NS_LANE(s, n);
				if (v == 1) NS_SWORD(s, p, ln) |= 1u << (ln & 31);
				uint8_t *r = s->qrow[p];
				if (s->qw[p] == 1) r[ln] = (uint8_t)v;
				else if (s->qw[p] == 2) ((uint16_t *)r)[ln] = (uint16_t)v;
				else ((uint32_t *)r)[ln] = v;
			}
		}
	}
	return NULL;
}

/* After the last batch of a tree: each column's quartets, base by base, into the tree's D. */
static void *ns_fw_finish(void *arg)
{
	ns_fw_t *w = arg;
	ns_tree_t *s = &ns_trees[w->t];
	for (int p = w->p_lo; p < w->p_hi; p++) {
		ns_col_t *c = &w->col[p - w->p_lo];
		double *dcol = s->D + 4 * (size_t)s->dbase[p];
		const size_t k = (size_t)c->nq + 2;
		for (int b = 0; b < 4; b++) {
			dcol[b * k + 0] = 0.0;
			dcol[b * k + 1] = ns_log001;
		}
		for (size_t i = 0; i < c->nq; i++) {
			double q[4];
			float f[4];
			memcpy(f, c->raw + 4 * (size_t)c->qe[i], sizeof f);   /* the same bits as at the lookup */
			w->transform(f, q);
			for (int b = 0; b < 4; b++) dcol[b * k + 2 + i] = q[b];
		}
		free(c->hs); free(c->raw); free(c->lv); free(c->qe);
		memset(c, 0, sizeof(*c));
	}
	return NULL;
}

typedef struct { int t, n0, n1; } ns_batch_t;
typedef struct { int (*read_floats)(int, int, int, float *); ns_batch_t b; float *buf; int rc; } ns_reader_job_t;
static void *ns_reader_job(void *arg)
{
	ns_reader_job_t *j = arg;
	j->rc = j->read_floats(j->b.t, j->b.n0, j->b.n1, j->buf);
	return NULL;
}

/* The loader's threads, started once (creating threads per batch costs more than the work on a
 * model of many small trees): nthreads - 1 column workers and one reader; the caller is worker
 * 0. A round runs fn on workers 0..nt-1 and, if set, the reader job, then waits for all. */
typedef struct {
	int nthreads, quit, nt;
	void *(*fn)(void *);
	ns_fw_t *w;
	ns_reader_job_t *rj;
	pthread_barrier_t start, done;
	pthread_t th[65];
	int idx[65];
} ns_pool_t;
static ns_pool_t ns_pool;

static void *ns_pool_main(void *arg)
{
	const int i = *(int *)arg;   /* 1..nthreads-1: worker i; nthreads: the reader */
	for (;;) {
		pthread_barrier_wait(&ns_pool.start);
		if (ns_pool.quit) break;
		if (i == ns_pool.nthreads) { if (ns_pool.rj) ns_reader_job(ns_pool.rj); }
		else if (i < ns_pool.nt) ns_pool.fn(&ns_pool.w[i]);
		pthread_barrier_wait(&ns_pool.done);
	}
	return NULL;
}

static void ns_pool_start(int nthreads, ns_fw_t *w)
{
	ns_pool.nthreads = nthreads;
	ns_pool.quit = 0;
	ns_pool.w = w;
	pthread_barrier_init(&ns_pool.start, NULL, (unsigned)nthreads + 1);
	pthread_barrier_init(&ns_pool.done, NULL, (unsigned)nthreads + 1);
	for (int i = 1; i <= nthreads; i++) {
		ns_pool.idx[i] = i;
		if (pthread_create(&ns_pool.th[i], NULL, ns_pool_main, &ns_pool.idx[i]) != 0) { fprintf(stderr, "tronko-assign: pthread_create failed\n"); exit(1); }
	}
}

static void ns_pool_round(int nt, void *(*fn)(void *), ns_reader_job_t *rj)
{
	if (nt == 1) {   /* a small tree: waking the pool costs more than the work */
		fn(&ns_pool.w[0]);
		if (rj) ns_reader_job(rj);
		return;
	}
	ns_pool.nt = nt;
	ns_pool.fn = fn;
	ns_pool.rj = rj;
	pthread_barrier_wait(&ns_pool.start);
	fn(&ns_pool.w[0]);
	pthread_barrier_wait(&ns_pool.done);
}

static void ns_pool_stop(void)
{
	ns_pool.quit = 1;
	pthread_barrier_wait(&ns_pool.start);
	for (int i = 1; i <= ns_pool.nthreads; i++) pthread_join(ns_pool.th[i], NULL);
	pthread_barrier_destroy(&ns_pool.start);
	pthread_barrier_destroy(&ns_pool.done);
}

static void ns_fw_run(ns_fw_t *w, int nt, void *(*fn)(void *))
{
	(void)w;
	ns_pool_round(nt, fn, NULL);
}

/* Layout choice per tree (TRONKO_NS_LAYOUT=auto|compact|legacy, default auto): after a tree is
 * loaded compact, it is rewritten to Q (4-byte indices) and one tree-wide D when that takes less
 * memory, i.e. when the per-column quartet tables repeat each other a lot (many small trees) or
 * columns need 4-byte indices anyway. The doubles are the same in either layout. */
static int ns_layout_mode(void)
{
	static int m = -1;
	if (m < 0) {
		const char *e = getenv("TRONKO_NS_LAYOUT");
		m = !e || strcmp(e, "auto") == 0 ? 0 : (strcmp(e, "compact") == 0 ? 1 : (strcmp(e, "legacy") == 0 ? 2 : 0));
	}
	return m;
}

/* index width of a table of k entries in a final row: 1, 2, 3 or 4 bytes (3: rows carry 4 bytes
 * of slack, the kernel loads 16 bytes for 4 lanes) */
static inline int ns_wof(size_t k) { return k <= 256 ? 1 : (k <= 65536 ? 2 : (k <= 16777216 && ns_w3_on() ? 3 : 4)); }

/* ---- the layout of a tree loaded with per-column tables (ns_build_streamed_fast) ----
 * After the last batch, column p has its distinct raw quartets (cols[p]: raw, qe; local index
 * v >= 2 is raw entry qe[v-2]; 0 is padding and 1 the sentinel). Their doubles are deduplicated
 * tree-wide byte for byte (distinct floats often give the same doubles), split among the pool
 * by hash owner, and the layout with the
 * smallest store is kept (TRONKO_NS_LAYOUT=auto, the default; =compact: per-column tables;
 * =flat (or legacy): every column on the tree-wide table):
 *   compact  each column its own table, base by base, its row 1/2/4 bytes wide;
 *   hybrid   columns whose row in the tree-wide table's index width is smaller than their own row
 *            and table use the tree-wide table, the rest keep their own;
 *   flat     every column on the tree-wide table, all rows in one block.
 * The doubles are transformed once per kept entry, straight into the final table, so the
 * per-column tables of the whole tree never exist as doubles unless compact is kept. The
 * remaining-row bound (umax, vmax) and the prunable flag come out of the same pass. */
static inline size_t ns_r64(size_t b) { return (b + 63) & ~(size_t)63; }

typedef struct {
	ns_tree_t *s;
	ns_col_t *cols;
	void (*transform)(const float *raw, double *out);
	uint32_t *map;      /* map[dbase[p] + v]: the owner's local index (bit 31: reserved 0/1), then global */
	int nt, me;
	double *R;          /* the owner's quartets (doubles, deduplicated byte for byte) */
	uint32_t nD, cap;
	uint32_t base;      /* global index of the owner's first */
	/* the final pass */
	const uint8_t *glob;
	uint8_t **nrow;
	int gw;
	double *Dn;
	size_t gofs;        /* offset of the tree-wide table in Dn */
	size_t gn;          /* its entries */
	double *u;          /* umax */
	double vmax;
	int nonpos;         /* every value <= 0 */
} ns_dd_t;
static ns_dd_t ns_dd[65];
static uint32_t *ns_dd_hh;   /* the (32-bit) hash of every entry, computed once */
static inline uint32_t ns_dd_h32(const double *q) { size_t h = ns_hash(q); return (uint32_t)(h ^ (h >> 32)); }
static inline void ns_dd_tq(const ns_dd_t *j, const uint32_t *raw, double *q)
{
	float f[4];
	memcpy(f, raw, sizeof f);   /* the bits the lookup transformed */
	j->transform(f, q);
}
static inline int ns_dd_owner(uint32_t h, int nt) { return (int)((h >> 26) % (uint32_t)nt); }
static inline size_t ns_dd_slot(uint32_t h) { return (size_t)(h * 0x9E3779B1u); }
static inline const uint32_t *ns_dd_raw(const ns_col_t *c, size_t v) { return c->raw + 4 * (size_t)c->qe[v - 2]; }

/* positional share [lo, hi) of the entries, and the column of lo */
static inline void ns_dd_share(const ns_dd_t *j, size_t *lo, size_t *hi, size_t *p)
{
	const ns_tree_t *s = j->s;
	const size_t nd = s->dbase[s->L];
	*lo = nd * (size_t)j->me / (size_t)j->nt;
	*hi = nd * (size_t)(j->me + 1) / (size_t)j->nt;
	size_t q = 0;
	while (q + 1 < (size_t)s->L && s->dbase[q + 1] <= *lo) q++;
	*p = q;
}

static void *ns_dd_hash(void *arg)
{
	ns_fw_t *w = arg;
	ns_dd_t *j = &ns_dd[w - ns_pool.w];
	const ns_tree_t *s = j->s;
	size_t lo, hi, p;
	ns_dd_share(j, &lo, &hi, &p);
	for (size_t e = lo; e < hi; e++) {
		while (s->dbase[p + 1] <= e) p++;
		const size_t v = e - s->dbase[p];
		if (v < 2) { ns_dd_hh[e] = 0; continue; }
		double q[4];
		ns_dd_tq(j, ns_dd_raw(&j->cols[p], v), q);
		ns_dd_hh[e] = ns_dd_h32(q);
	}
	return NULL;
}

static void *ns_dd_job(void *arg)
{
	ns_fw_t *w = arg;
	ns_dd_t *j = &ns_dd[w - ns_pool.w];
	const ns_tree_t *s = j->s;
	const size_t nd = s->dbase[s->L];
	size_t hcap = 64, nmine = 0;
	while (hcap < 2 * (nd / (size_t)j->nt / 4 + 16)) hcap *= 2;   /* grows as needed */
	uint32_t *hs = calloc(hcap, sizeof(uint32_t));
	j->cap = 1024;
	j->R = malloc((size_t)j->cap * 4 * sizeof(double));
	if (!hs || !j->R) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	j->nD = 0;
	size_t mask = hcap - 1;
	for (int p = 0; p < s->L; p++) {
		const size_t k = (size_t)s->dbase[p + 1] - (size_t)s->dbase[p];
		const uint32_t *hh = ns_dd_hh + s->dbase[p];
		uint32_t *mp = j->map + s->dbase[p];
		if (j->me == 0) { mp[0] = 0x80000000u; if (k > 1) mp[1] = 0x80000001u; }
		for (size_t v = 2; v < k; v++) {
			const uint32_t h = hh[v];
			if (ns_dd_owner(h, j->nt) != j->me) continue;
			double key[4];
			ns_dd_tq(j, ns_dd_raw(&j->cols[p], v), key);
			if (2 * (nmine + 1) > hcap) {
				size_t ncap = hcap * 2;
				uint32_t *nh = calloc(ncap, sizeof(uint32_t));
				if (!nh) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
				for (size_t i = 0; i < hcap; i++) {
					if (!hs[i]) continue;
					size_t g = ns_dd_slot(ns_dd_h32(j->R + 4 * (size_t)(hs[i] - 1))) & (ncap - 1);
					while (nh[g]) g = (g + 1) & (ncap - 1);
					nh[g] = hs[i];
				}
				free(hs); hs = nh; hcap = ncap; mask = hcap - 1;
			}
			size_t g = ns_dd_slot(h) & mask;
			uint32_t i;
			for (; (i = hs[g]) != 0; g = (g + 1) & mask)
				if (memcmp(j->R + 4 * (size_t)(i - 1), key, sizeof key) == 0) break;
			if (i == 0) {
				if (j->nD == j->cap) {
					j->cap *= 2;
					j->R = realloc(j->R, (size_t)j->cap * 4 * sizeof(double));
					if (!j->R) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
				}
				memcpy(j->R + 4 * (size_t)j->nD, key, sizeof key);
				hs[g] = ++j->nD;
				i = j->nD;
				nmine++;
			}
			mp[v] = i - 1;
		}
	}
	free(hs);
	return NULL;
}

static inline void ns_dd_note(ns_dd_t *j, const double *q)
{
	for (int b = 0; b < 4; b++) {
		const double v = q[b];
		if (!(v <= 0)) j->nonpos = 0;
		if (!(fabs(v) < INFINITY)) j->vmax = INFINITY;
		else if (fabs(v) > j->vmax) j->vmax = fabs(v);
	}
}

/* globalise this worker's positional share of map; transform the owner's quartets into the
 * tree-wide table; the tables of this worker's local columns */
static void *ns_dd_fill(void *arg)
{
	ns_fw_t *w = arg;
	ns_dd_t *j = &ns_dd[w - ns_pool.w];
	ns_tree_t *s = j->s;
	size_t lo, hi, p;
	ns_dd_share(j, &lo, &hi, &p);
	for (size_t e = lo; e < hi; e++) {
		uint32_t m = j->map[e];
		if (m & 0x80000000u) { j->map[e] = m & 1u; continue; }
		j->map[e] = ns_dd[ns_dd_owner(ns_dd_hh[e], j->nt)].base + m;
	}
	double *G = j->Dn + j->gofs;
	for (uint32_t i = 0; i < j->nD; i++) {
		const double *q = j->R + 4 * (size_t)i;
		ns_dd_note(j, q);
		for (int b = 0; b < 4; b++) G[(size_t)b * j->gn + j->base + i] = q[b];
	}
	free(j->R); j->R = NULL;
	const int L = s->L;
	const int p_lo = (int)((long)L * j->me / j->nt), p_hi = (int)((long)L * (j->me + 1) / j->nt);
	for (int c = p_lo; c < p_hi; c++) {
		if (j->glob[c]) continue;
		const ns_col_t *col = &j->cols[c];
		const size_t k = (size_t)s->dbase[c + 1] - (size_t)s->dbase[c];
		double *dcol = j->Dn + s->dofs[c];
		for (int b = 0; b < 4; b++) { dcol[b * k + 0] = 0.0; dcol[b * k + 1] = ns_log001; }
		double um[4] = { ns_log001, ns_log001, ns_log001, ns_log001 };
		for (size_t v = 2; v < k; v++) {
			double q[4];
			float f[4];
			memcpy(f, ns_dd_raw(col, v), sizeof f);
			j->transform(f, q);
			ns_dd_note(j, q);
			for (int b = 0; b < 4; b++) { dcol[b * k + v] = q[b]; if (um[b] < q[b]) um[b] = q[b]; }
		}
		if (j->u) for (int b = 0; b < 4; b++) j->u[4 * c + b] = um[b];
	}
	return NULL;
}

/* the rows of this worker's tree-wide columns, their umax; the column tables go */
static void *ns_dd_rows(void *arg)
{
	ns_fw_t *w = arg;
	ns_dd_t *j = &ns_dd[w - ns_pool.w];
	ns_tree_t *s = j->s;
	const size_t Np = (size_t)s->Npad;
	const int L = s->L;
	const int p_lo = (int)((long)L * j->me / j->nt), p_hi = (int)((long)L * (j->me + 1) / j->nt);
	const double *G = j->Dn + j->gofs;
	for (int p = p_lo; p < p_hi; p++) {
		ns_col_t *col = &j->cols[p];
		if (j->glob[p]) {
			if (!j->nrow[p]) j->nrow[p] = ns_row_alloc((size_t)j->gw * Np + 4);
			uint8_t *dst = j->nrow[p];
			const uint32_t *m = j->map + s->dbase[p];
			if (j->gw == 1) for (size_t n = 0; n < Np; n++) dst[n] = (uint8_t)m[ns_cidx(s, p, n)];
			else if (j->gw == 2) for (size_t n = 0; n < Np; n++) ((uint16_t *)dst)[n] = (uint16_t)m[ns_cidx(s, p, n)];
			else if (j->gw == 3) for (size_t n = 0; n < Np; n++) { const uint32_t v = m[ns_cidx(s, p, n)]; dst[3 * n] = (uint8_t)v; dst[3 * n + 1] = (uint8_t)(v >> 8); dst[3 * n + 2] = (uint8_t)(v >> 16); }
			else for (size_t n = 0; n < Np; n++) ((uint32_t *)dst)[n] = m[ns_cidx(s, p, n)];
			free(s->qrow[p]);
			s->qrow[p] = NULL;
			if (j->u) {
				const size_t k = (size_t)s->dbase[p + 1] - (size_t)s->dbase[p];
				double um[4] = { ns_log001, ns_log001, ns_log001, ns_log001 };
				for (size_t v = 2; v < k; v++)
					for (int b = 0; b < 4; b++) { const double x = G[(size_t)b * j->gn + m[v]]; if (um[b] < x) um[b] = x; }
				for (int b = 0; b < 4; b++) j->u[4 * p + b] = um[b];
			}
		}
		free(col->hs); free(col->raw); free(col->lv); free(col->qe);
		memset(col, 0, sizeof(*col));
	}
	return NULL;
}

/* Returns the store bytes kept; *kind = 0 compact, 1 hybrid, 2 flat. */
static double ns_finalize(ns_tree_t *s, int nt, size_t nd, size_t qbytes, ns_col_t *cols, ns_fw_t *fw, int *kind)
{
	const double compact_bytes = (double)qbytes + 32.0 * (double)nd;
	const int mode = ns_layout_mode();
	const size_t Np = (size_t)s->Npad, L = (size_t)s->L;
	*kind = 0;
	for (size_t p = 0; p < L; p++) { free(cols[p].hs); cols[p].hs = NULL; free(cols[p].lv); cols[p].lv = NULL; }
	uint32_t *map = NULL;
	size_t nD = 2;
	int gw = 4;
	uint8_t *glob = NULL;
	double hyb_bytes = 0, flat_bytes = 0;
	size_t nloc = 0, nglob = 0;
	int choice = 0;   /* 0 compact, 1 hybrid, 2 flat */
	if (mode != 1) {
		map = malloc((nd > 0 ? nd : 1) * sizeof(uint32_t));
		ns_dd_hh = malloc((nd > 0 ? nd : 1) * sizeof(uint32_t));
		glob = malloc(L + 1);
		if (!map || !ns_dd_hh || !glob) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		for (int i = 0; i < nt; i++) {
			memset(&ns_dd[i], 0, sizeof ns_dd[i]);
			ns_dd[i].s = s; ns_dd[i].cols = cols; ns_dd[i].map = map; ns_dd[i].nt = nt; ns_dd[i].me = i;
			ns_dd[i].transform = fw[0].transform;
		}
		ns_pool_round(nt, ns_dd_hash, NULL);
		ns_pool_round(nt, ns_dd_job, NULL);
		for (int i = 0; i < nt; i++) { ns_dd[i].base = (uint32_t)nD; nD += ns_dd[i].nD; }
		gw = ns_wof(nD);
		flat_bytes = (double)L * (double)Np * gw + 32.0 * (double)nD;
		hyb_bytes = 32.0 * (double)nD;
		for (size_t p = 0; p < L; p++) {
			const size_t k = (size_t)s->dbase[p + 1] - (size_t)s->dbase[p];
			const double lb = (double)ns_r64((size_t)s->qw[p] * Np) + 32.0 * (double)k;
			const double gb = (double)ns_r64((size_t)gw * Np + 4);
			glob[p] = mode == 2 || !(lb < gb);
			if (glob[p]) { hyb_bytes += gb; nglob++; } else { hyb_bytes += lb; nloc += 4 * k; }
		}
		if (mode == 2 || nglob == L) choice = flat_bytes <= hyb_bytes || mode == 2 ? 2 : 1;
		else choice = hyb_bytes < flat_bytes ? 1 : 2;
		if (mode == 0 && (nglob == 0 || !((choice == 1 ? hyb_bytes : flat_bytes) < compact_bytes))) choice = 0;
		if (nD > 0xFFFFFFF0ull) choice = 0;
		if (getenv("TRONKO_NS_STATS") && strcmp(getenv("TRONKO_NS_STATS"), "2") == 0)
			fprintf(stderr, "NS_LAYOUT N=%d L=%zu nd=%zu nD=%zu gw=%d nglob=%zu compact_mb=%.1f hyb_mb=%.1f flat_mb=%.1f choice=%d\n",
			        s->N, L, nd, nD, gw, nglob, compact_bytes / 1048576.0, hyb_bytes / 1048576.0, flat_bytes / 1048576.0, choice);
	}
	if (choice == 0) {
		for (int i = 0; mode != 1 && i < nt; i++) { free(ns_dd[i].R); ns_dd[i].R = NULL; }
		free(map); free(glob);
		free(ns_dd_hh); ns_dd_hh = NULL;
		s->D = malloc((nd > 0 ? nd : 1) * 4 * sizeof(double));
		if (!s->D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		s->nD = 0;
		ns_fw_run(fw, nt, ns_fw_finish);
		ns_set_prunable(s, 4 * nd);
		ns_set_ubound(s);
		ns_set_dofs_compact(s);
		return compact_bytes;
	}
	if (choice == 2) for (size_t p = 0; p < L; p++) glob[p] = 1;
	/* the final table: [local columns' tables][tree-wide table], each base by base */
	const size_t gofs = choice == 2 ? 0 : nloc;
	double *Dn = malloc((gofs + 4 * nD) * sizeof(double));
	if (!Dn) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	for (int b = 0; b < 4; b++) { Dn[gofs + (size_t)b * nD + 0] = 0.0; Dn[gofs + (size_t)b * nD + 1] = ns_log001; }
	if (choice == 1) {
		s->dofs = malloc((L + 1) * sizeof(uint64_t));
		s->dk = malloc((L + 1) * sizeof(uint32_t));
		if (!s->dofs || !s->dk) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		size_t off = 0;
		for (size_t p = 0; p < L; p++) {
			if (glob[p]) { s->dofs[p] = gofs; s->dk[p] = (uint32_t)nD; continue; }
			const size_t k = (size_t)s->dbase[p + 1] - (size_t)s->dbase[p];
			s->dofs[p] = off;
			s->dk[p] = (uint32_t)k;
			off += 4 * k;
		}
	}
	double *u = NULL;
	if (ns_ubound_on()) {
		u = malloc((4 * L + 1) * sizeof(double));
		if (!u) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	uint8_t **nrow = calloc(L + 1, sizeof(uint8_t *));
	if (!nrow) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	if (choice == 2) {
		s->qflat = (uint8_t *)ns_alloc(L * Np * gw + 4);   /* zero-filled */
		for (size_t p = 0; p < L; p++) nrow[p] = s->qflat + p * Np * gw;
	}
	for (int i = 0; i < nt; i++) {
		ns_dd_t *j = &ns_dd[i];
		j->glob = glob; j->nrow = nrow; j->gw = gw; j->Dn = Dn; j->gofs = gofs; j->gn = nD; j->u = u;
		j->vmax = fabs(ns_log001) > fabs(ns_log025) ? fabs(ns_log001) : fabs(ns_log025);
		j->nonpos = 1;
	}
	ns_pool_round(nt, ns_dd_fill, NULL);
	free(ns_dd_hh); ns_dd_hh = NULL;
	ns_pool_round(nt, ns_dd_rows, NULL);
	free(map);
	double vmax = 0;
	int nonpos = 1;
	for (int i = 0; i < nt; i++) { if (!(ns_dd[i].vmax <= vmax)) vmax = ns_dd[i].vmax; nonpos &= ns_dd[i].nonpos; }
	s->prunable = nonpos;
	if (u && vmax < INFINITY) { s->umax = u; s->vmax = vmax; ns_set_groups(s); }
	else free(u);
	if (choice == 2) {
		free(s->qrow); s->qrow = NULL;
		free(s->qw); s->qw = NULL;
		s->qtw = gw;
		s->nD = (uint32_t)nD;
		*kind = 2;
	} else {
		for (size_t p = 0; p < L; p++) if (glob[p]) { s->qrow[p] = nrow[p]; s->qw[p] = (uint8_t)gw; }
		*kind = 1;
	}
	free(nrow);
	free(glob);
	free(s->dbase); s->dbase = NULL;
	s->D = Dn;
	return choice == 2 ? flat_bytes : hyb_bytes;
}

/* A small tree straight into Q and a tree-wide D (no per-column tables: on a model of many small
 * trees their allocation dominates). Quartets are matched on their raw floats, which equal raw
 * floats transform to equal doubles; two raw quartets with the same doubles just get two entries
 * of D with the same values. buf holds all nodes of the tree. */
static uint32_t *ns_sm_h = NULL, *ns_sm_k = NULL;
static size_t ns_sm_cap = 0;
static void ns_small_tree(ns_tree_t *s, const float *buf, void (*transform)(const float *, double *))
{
	const size_t L = (size_t)s->L, Np = (size_t)s->Npad, nl = (size_t)s->N * L;
	size_t cap = 64;
	while (cap < 2 * nl + 2) cap *= 2;
	if (cap > ns_sm_cap) {
		free(ns_sm_h); free(ns_sm_k);
		ns_sm_h = malloc(cap * sizeof(uint32_t));
		ns_sm_k = malloc(cap * 4 * sizeof(uint32_t));
		if (!ns_sm_h || !ns_sm_k) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		ns_sm_cap = cap;
	}
	memset(ns_sm_h, 0, cap * sizeof(uint32_t));
	const size_t mask = cap - 1;
	size_t dcap = 64;
	double *D = malloc(dcap * 4 * sizeof(double));
	if (!D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	for (int b = 0; b < 4; b++) { D[b] = 0.0; D[4 + b] = ns_log001; }
	uint32_t nD = 2;
	/* 4-byte indices in a scratch block first; the tree keeps them flat in the width they need */
	static uint32_t *qs = NULL;
	static size_t qs_cap = 0;
	if (L * Np > qs_cap) {
		free(qs);
		qs_cap = L * Np;
		qs = malloc(qs_cap * sizeof(uint32_t));
		if (!qs) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	memset(qs, 0, L * Np * sizeof(uint32_t));
	for (int n = 0; n < s->N; n++) {
		const size_t ln = NS_LANE(s, n);
		for (size_t p = 0; p < L; p++) {
			const float *raw = buf + ((size_t)n * L + p) * 4;
			uint32_t k[4];
			memcpy(k, raw, 16);
			size_t h = ns_hash_raw(k) & mask;
			uint32_t v;
			for (; (v = ns_sm_h[h]) != 0; h = (h + 1) & mask)
				if (memcmp(ns_sm_k + 4 * h, k, 16) == 0) break;
			if (v == 0) {
				double q[4];
				transform(raw, q);
				if (q[0] == 1) {   /* the sentinel test of getscore_Arr, on the same double */
					v = 1;
				} else {
					if (nD == dcap) {
						dcap *= 2;
						D = realloc(D, dcap * 4 * sizeof(double));
						if (!D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
					}
					memcpy(D + 4 * (size_t)nD, q, sizeof q);
					v = nD++;
				}
				memcpy(ns_sm_k + 4 * h, k, 16);
				ns_sm_h[h] = v;
			}
			qs[p * Np + ln] = v;   /* no S: index 1 is the sentinel */
		}
	}
	const int gw = ns_wof(nD);
	const size_t qb = L * Np * (size_t)gw + 4;
	s->qflat = (uint8_t *)ns_alloc(qb);   /* zero-filled */
	if (gw == 1) for (size_t i = 0; i < L * Np; i++) s->qflat[i] = (uint8_t)qs[i];
	else if (gw == 2) for (size_t i = 0; i < L * Np; i++) ((uint16_t *)s->qflat)[i] = (uint16_t)qs[i];
	else if (gw == 3) for (size_t i = 0; i < L * Np; i++) { s->qflat[3 * i] = (uint8_t)qs[i]; s->qflat[3 * i + 1] = (uint8_t)(qs[i] >> 8); s->qflat[3 * i + 2] = (uint8_t)(qs[i] >> 16); }
	else memcpy(s->qflat, qs, L * Np * sizeof(uint32_t));
	s->qtw = gw;
	s->D = malloc((size_t)nD * 4 * sizeof(double));
	if (!s->D) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	for (size_t i = 0; i < nD; i++) for (int b = 0; b < 4; b++) s->D[(size_t)b * nD + i] = D[4 * i + b];
	free(D);
	s->nD = nD;
}

int ns_build_streamed_fast(int ntrees, int nthreads,
                           int (*read_floats)(int t, int n0, int n1, float *buf),
                           void (*store_node)(int t, int n),
                           void (*transform)(const float *raw, double *out),
                           void (*tree_loaded)(int t), ns_build_stats_t *st)
{
	int maxL = 0;
	if (getenv("TRONKO_NS_COMPACT") && strcmp(getenv("TRONKO_NS_COMPACT"), "0") == 0) { st->reason = "fast load needs the compact layout"; return 0; }
	if (!ns_prepare(ntrees, st, &maxL)) return 0;
	ns_shapes(ntrees);
	if (nthreads < 1) nthreads = 1;
	if (nthreads > 64) nthreads = 64;
	const double G = 1024.0 * 1024.0 * 1024.0;
	size_t stream_floats = ns_stream_bytes / 16 / sizeof(float);   /* per buffer: 64 MiB of floats by default */

	/* the batches, in file order */
	size_t nb = 0, cb = 256, maxfloats = 0;
	ns_batch_t *bl = malloc(cb * sizeof(ns_batch_t));
	for (int t = 0; t < ntrees; t++) {
		ns_tree_t *s = &ns_trees[t];
		size_t node_floats = (size_t)s->L * 4;
		int batch = node_floats ? (int)(stream_floats / node_floats) & ~63 : s->N;
		if (batch < 64) batch = 64;
		for (int n0 = 0; n0 < s->N; n0 += batch) {
			int n1 = n0 + batch < s->N ? n0 + batch : s->N;
			if (nb == cb) { cb *= 2; bl = realloc(bl, cb * sizeof(ns_batch_t)); }
			bl[nb].t = t; bl[nb].n0 = n0; bl[nb].n1 = n1; nb++;
			size_t f = (size_t)(n1 - n0) * node_floats;
			if (f > maxfloats) maxfloats = f;
		}
	}
	float *bufs[2];
	for (int i = 0; i < 2; i++) {
		bufs[i] = malloc(maxfloats * sizeof(float) + 16);
		if (!bufs[i]) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
	}
	ns_fw_t *w = calloc((size_t)nthreads, sizeof(ns_fw_t));
	ns_pool_start(nthreads, w);
	ns_col_t *cols = NULL;
	int constants_checked = 0;
	int cur_t = -1, nt = 1;
	double t0 = ns_now();
	if (nb > 0 && read_floats(bl[0].t, bl[0].n0, bl[0].n1, bufs[0]) != 0) {
		fprintf(stderr, "tronko-assign: failed to read the posteriors of tree %d\n", bl[0].t);
		exit(1);
	}
	for (size_t bi = 0; bi < nb; bi++) {
		const ns_batch_t *b = &bl[bi];
		float *buf = bufs[bi & 1];
		ns_tree_t *s = &ns_trees[b->t];
		const int small = b->n0 == 0 && b->n1 == s->N && (size_t)s->N * (size_t)s->L < ((size_t)1 << 16)
		                  && ns_layout_mode() != 1;
		if (b->t != cur_t && small) {
			cur_t = b->t;
			s->S = NULL;
		} else if (b->t != cur_t) {
			cur_t = b->t;
			/* S only while the tree loads (for the group flags); released after ns_finalize */
			size_t sbytes = NS_SBYTES(s);
			s->S = (uint8_t *)calloc(sbytes > 0 ? sbytes : 64, 1);
			if (!s->S) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
			ns_compact_shapes(s);
			for (int p = 0; p < s->L; p++) { s->qw[p] = 1; s->qrow[p] = ns_row_alloc((size_t)s->Npad); }
			free(cols);
			cols = calloc((size_t)s->L + 1, sizeof(ns_col_t));
			if (!cols) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
			for (int p = 0; p < s->L; p++) ns_col_grow(&cols[p]);
			nt = nthreads < s->L ? nthreads : (s->L > 0 ? s->L : 1);
			if ((size_t)s->N * (size_t)s->L < ((size_t)1 << 18)) nt = 1;   /* not worth splitting */
			for (int i = 0; i < nt; i++) {
				w[i].p_lo = (int)((long)s->L * i / nt);
				w[i].p_hi = (int)((long)s->L * (i + 1) / nt);
				w[i].col = cols + w[i].p_lo;
				w[i].transform = transform;
			}
		}
		if (!constants_checked) {
			size_t count = (size_t)s->L * 4;
			for (int n = b->n0; n < b->n1 && !constants_checked; n++) {
				type_of_PP *pp = malloc(count * sizeof(type_of_PP) + 1);
				if (!pp) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
				const float *raw = buf + (size_t)(n - b->n0) * count;
				for (size_t i = 0; i < count; i++) pp[i] = (double)raw[i];
				treeArr[b->t][n].posteriornc = pp;
				store_node(b->t, n);
				int r = ns_check_constants_nodes(b->t, n, n + 1);
				free(pp);
				treeArr[b->t][n].posteriornc = NULL;
				if (r == 0) {
					fprintf(stderr, "tronko-assign: log(0.01) or log(0.25) differs from getscore_Arr; rerun with TRONKO_NODESTORE=0\n");
					exit(1);
				}
				constants_checked = r > 0;
			}
		}
		if (small) {
			ns_small_tree(s, buf, transform);
			if (bi + 1 < nb && read_floats(bl[bi + 1].t, bl[bi + 1].n0, bl[bi + 1].n1, bufs[(bi + 1) & 1]) != 0) {
				fprintf(stderr, "tronko-assign: failed to read the posteriors of tree %d\n", bl[bi + 1].t);
				exit(1);
			}
			st->rounds++;
			st->freed_gib += (double)s->N * (double)s->L * 4 * sizeof(type_of_PP) / G;
			ns_set_prunable(s, 4 * (size_t)s->nD);
			/* no remaining-row bound: on a small tree it saves little, and its 32 bytes per
			 * column add up over many trees */
			st->store_gib += ((double)s->L * (double)s->Npad * s->qtw + 32.0 * (double)s->nD) / G;
			st->legacy_trees++;
			tree_loaded(b->t);
			continue;
		}
		for (int i = 0; i < nt; i++) { w[i].buf = buf; w[i].t = b->t; w[i].n0 = b->n0; w[i].n1 = b->n1; }
		/* read the next batch while this one is indexed */
		ns_reader_job_t rj;
		int have_next = bi + 1 < nb;
		if (have_next) { rj.read_floats = read_floats; rj.b = bl[bi + 1]; rj.buf = bufs[(bi + 1) & 1]; rj.rc = 0; }
		ns_pool_round(nt, ns_fw_batch, have_next ? &rj : NULL);
		if (have_next && rj.rc != 0) { fprintf(stderr, "tronko-assign: failed to read the posteriors of tree %d\n", rj.b.t); exit(1); }
		st->rounds++;
		st->freed_gib += (double)(b->n1 - b->n0) * (double)s->L * 4 * sizeof(type_of_PP) / G;
		int last_of_tree = !have_next || bl[bi + 1].t != b->t;
		if (last_of_tree) {
			size_t nd = 0, qbytes = 0;
			for (int p = 0; p < s->L; p++) {
				size_t k = (size_t)cols[p].nq + 2;
				if (nd + k > 0xFFFFFFFFull) { fprintf(stderr, "tronko-assign: compact store index overflow; rerun with TRONKO_NS_COMPACT=0\n"); exit(1); }
				s->dbase[p] = (uint32_t)nd;
				nd += k;
				qbytes += ((size_t)s->qw[p] * (size_t)s->Npad + 63) & ~(size_t)63;
			}
			s->dbase[s->L] = (uint32_t)nd;
			int kind;
			st->store_gib += ns_finalize(s, nt, nd, qbytes, cols, w, &kind) / G;
			free(s->S);
			s->S = NULL;
			if (kind == 2) st->legacy_trees++;
			else if (kind == 1) st->hybrid_trees++;
		}
		if (last_of_tree) tree_loaded(b->t);
	}
	st->t_transpose = ns_now() - t0;
	ns_pool_stop();
	free(cols);
	free(w);
	free(bufs[0]); free(bufs[1]);
	free(bl);
	malloc_trim(0);
	st->trims++;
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
	const size_t ln = NS_LANE(s, node);
	for (int i = start_position; i < end_position; i++) {
		if (ns_sbit(s, i, (int)ln)) continue;
		double base[4];
		ns_quartet_get(s, i, ln, base);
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
	if (!t->S) {
		const int col = s < t->L ? s : s - t->L;
		const double *d; const uint8_t *rb; int wd;
		ns_colsel(t, col, 0, &d, &rb, &wd);
		if (s < t->L) {
			for (int x = 0; x < w; x++) {
				if (ns_ridx(rb, wd, t0 + (size_t)x) == 1) acc[x] = acc[x] + 0;
				else acc[x] = acc[x] + ns_log025;
			}
		} else {
			for (int x = 0; x < w; x++)
				if (ns_ridx(rb, wd, t0 + (size_t)x) == 1) acc[x] = acc[x] + ns_log001;
		}
		return;
	}
	if (s < t->L) {
		for (int x = 0; x < w; x++) {
			size_t n = t0 + (size_t)x;
			if ((NS_SWORD(t, s, n) >> (n & 31)) & 1) acc[x] = acc[x] + 0;
			else acc[x] = acc[x] + ns_log025;
		}
	} else {
		for (int x = 0; x < w; x++) {
			size_t n = t0 + (size_t)x;
			if ((NS_SWORD(t, s - t->L, n) >> (n & 31)) & 1) acc[x] = acc[x] + ns_log001;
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
				if (c >= 0 && NS_IS_COMPACT(t)) {                                                \
					const double *d;                                                             \
					const uint8_t *rb;                                                           \
					int w_;                                                                      \
					ns_colsel(t, c >> 2, c & 3, &d, &rb, &w_);                                   \
					if (w_ == 1) {                                                               \
						const uint8_t *row = rb + t0;                                            \
						for (int x = 0; x < W; x++) acc[x] = acc[x] + d[(size_t)row[x]];         \
					} else if (w_ == 3) {                                                        \
						for (int x = 0; x < W; x++) acc[x] = acc[x] + d[(size_t)ns_get3(rb, t0 + x)]; \
					} else if (w_ == 2) {                                                        \
						const uint16_t *row = (const uint16_t *)rb + t0;                         \
						for (int x = 0; x < W; x++) acc[x] = acc[x] + d[(size_t)row[x]];         \
					} else {                                                                     \
						const uint32_t *row = (const uint32_t *)rb + t0;                         \
						for (int x = 0; x < W; x++) acc[x] = acc[x] + d[(size_t)row[x]];         \
					}                                                                            \
				} else if (c >= 0) {                                                             \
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
/* A nucleotide row c in either layout. Compact: the 32 indices of the tile are 1, 2 or 4 bytes
 * each, zero-extended to the same 32-bit gather offsets into the column's own quartets. */
#define NS_V2_G(i, IDX) a##i = _mm256_add_pd(a##i, _mm256_i32gather_pd(d, (IDX), 8))
#define NS_V2_ROWP(i) a##i = _mm256_add_pd(a##i, _mm256_i32gather_pd(d, _mm_loadu_si128((const __m128i *)(row + 4 * (i))), 8))
#define NS_V2_G3(i) NS_V2_G(i, _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(r3_ + 12 * (i))), sh_))
#define NS_V2_NUC() do {                                                                         \
	if (NS_IS_COMPACT(t)) {                                                                      \
		const double *d;                                                                         \
		const uint8_t *rb;                                                                       \
		int w_;                                                                                  \
		ns_colsel(t, c >> 2, c & 3, &d, &rb, &w_);                                               \
		if (w_ == 1) {                                                                           \
			const __m256i x_ = _mm256_loadu_si256((const __m256i *)(rb + t0));                    \
			const __m128i lo_ = _mm256_castsi256_si128(x_), hi_ = _mm256_extracti128_si256(x_, 1); \
			NS_V2_G(0, _mm_cvtepu8_epi32(lo_));                                                  \
			NS_V2_G(1, _mm_cvtepu8_epi32(_mm_srli_si128(lo_, 4)));                               \
			NS_V2_G(2, _mm_cvtepu8_epi32(_mm_srli_si128(lo_, 8)));                               \
			NS_V2_G(3, _mm_cvtepu8_epi32(_mm_srli_si128(lo_, 12)));                              \
			NS_V2_G(4, _mm_cvtepu8_epi32(hi_));                                                  \
			NS_V2_G(5, _mm_cvtepu8_epi32(_mm_srli_si128(hi_, 4)));                               \
			NS_V2_G(6, _mm_cvtepu8_epi32(_mm_srli_si128(hi_, 8)));                               \
			NS_V2_G(7, _mm_cvtepu8_epi32(_mm_srli_si128(hi_, 12)));                              \
		} else if (w_ == 2) {                                                                    \
			const uint16_t *r16_ = (const uint16_t *)rb + t0;                                    \
			const __m256i x0_ = _mm256_loadu_si256((const __m256i *)r16_);                        \
			const __m256i x1_ = _mm256_loadu_si256((const __m256i *)(r16_ + 16));                 \
			const __m128i l0_ = _mm256_castsi256_si128(x0_), h0_ = _mm256_extracti128_si256(x0_, 1); \
			const __m128i l1_ = _mm256_castsi256_si128(x1_), h1_ = _mm256_extracti128_si256(x1_, 1); \
			NS_V2_G(0, _mm_cvtepu16_epi32(l0_));                                                 \
			NS_V2_G(1, _mm_cvtepu16_epi32(_mm_srli_si128(l0_, 8)));                              \
			NS_V2_G(2, _mm_cvtepu16_epi32(h0_));                                                 \
			NS_V2_G(3, _mm_cvtepu16_epi32(_mm_srli_si128(h0_, 8)));                              \
			NS_V2_G(4, _mm_cvtepu16_epi32(l1_));                                                 \
			NS_V2_G(5, _mm_cvtepu16_epi32(_mm_srli_si128(l1_, 8)));                              \
			NS_V2_G(6, _mm_cvtepu16_epi32(h1_));                                                 \
			NS_V2_G(7, _mm_cvtepu16_epi32(_mm_srli_si128(h1_, 8)));                              \
		} else if (w_ == 3) {                                                                    \
			const uint8_t *r3_ = rb + 3 * t0;                                                    \
			const __m128i sh_ = _mm_setr_epi8(0, 1, 2, -1, 3, 4, 5, -1, 6, 7, 8, -1, 9, 10, 11, -1); \
			NS_V2_ALL(NS_V2_G3);                                                                 \
		} else {                                                                                 \
			const uint32_t *row = (const uint32_t *)rb + t0;                                     \
			NS_V2_ALL(NS_V2_ROWP);                                                               \
		}                                                                                        \
	} else {                                                                                     \
		const uint32_t *row = t->Q + (size_t)(c >> 2) * Np + t0;                                 \
		const double *d = t->D + (c & 3);                                                        \
		NS_V2_ALL(NS_V2_ROW);                                                                    \
	}                                                                                            \
} while (0)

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
							NS_V2_NUC();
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

/*
 * Remaining-row bound (TRONKO_NS_UBOUND, default on; compact layout). For a tile and a row, U is
 * a value no real lane of the tile can exceed on that row: log(0.01) for a -1 row; for a
 * nucleotide row at column p, log(0.01) if every lane of the tile is a sentinel there, else
 * umax[4p+b] = max(log(0.01), the largest base-b double of column p's quartets); for '-',
 * log(0.25) if no lane is a sentinel, else 0; for another character, log(0.01) if every lane is a
 * sentinel, else 0. With R(k) the sum of U over the rows after k (and over the reverse mate's
 * job while the forward one runs), a lane's final value is at most acc + R(k) up to the rounding
 * of these sums, which is below slack = 1e-15 * rows^2 * vmax + 1e-9 (rows of both jobs, vmax
 * the largest magnitude of any value a row can add; the rounding of n additions of values of
 * magnitude <= vmax is at most n^2 * vmax * 2^-53 per sum, three such sums). So a lane with
 * acc + R(k) < thr - slack is below thr, and is pruned like a lane with acc < thr. A tile whose
 * bound is below before its first row is not computed at all; its lanes get -inf (below thr).
 */
static __thread double *ns_rbuf = NULL;
static __thread size_t ns_rcap = 0;

static inline uint32_t ns_sbits32(const ns_tree_t *t, int p, size_t t0)
{
	uint32_t v = 0;
	if (!t->S) {
		const double *d; const uint8_t *rb; int w;
		ns_colsel(t, p, 0, &d, &rb, &w);
		for (size_t x = 0; x < 32 && t0 + x < (size_t)t->Npad; x++) v |= (uint32_t)(ns_ridx(rb, w, t0 + x) == 1) << x;
		return v;
	}
	v = NS_SWORD(t, p, t0);
	return v;
}

/* R[k] for k = 0..nc: the sum of U over rows k..nc-1 (R[nc] = 0). */
static void ns_suffix_bound(const ns_tree_t *t, const int32_t *code, int nc, size_t t0, uint32_t real, double *R)
{
	R[nc] = 0;
	for (int k = nc - 1; k >= 0; k--) {
		const int32_t c = code[k];
		double u;
		if (c >= 0) {
			uint32_t s = ns_sbits32(t, c >> 2, t0) & real;
			u = s == real ? ns_log001 : t->umax[c];
		} else if (c == -1) {
			u = ns_log001;
		} else {
			int s_ = -2 - c;
			if (s_ < t->L) {
				uint32_t s = ns_sbits32(t, s_, t0) & real;
				u = s == 0 ? ns_log025 : 0.0;
			} else {
				uint32_t s = ns_sbits32(t, s_ - t->L, t0) & real;
				u = s == real ? ns_log001 : 0.0;
			}
		}
		R[k] = u + R[k + 1];
	}
}

/* The bound of every real lane of group g over all rows of the slot's jobs (see ns_tile_avx2). */
static double ns_group_bound(const ns_tree_t *t, const ns_slot_t *sl, const int32_t *codes, size_t g)
{
	const uint8_t *gr = t->G + g * (size_t)t->L;
	double whole = 0;
	for (int j = 0; j < sl->njob; j++) {
		const int32_t *code = codes + sl->code_off[j];
		double R = 0;
		for (int k = sl->ncode[j] - 1; k >= 0; k--) {
			const int32_t c = code[k];
			double u;
			if (c >= 0) u = (gr[c >> 2] & 1) ? ns_log001 : t->umax[c];
			else if (c == -1) u = ns_log001;
			else {
				int s_ = -2 - c;
				if (s_ < t->L) u = (gr[s_] & 2) ? ns_log025 : 0.0;
				else u = (gr[s_ - t->L] & 1) ? ns_log001 : 0.0;
			}
			R = u + R;
		}
		whole = whole + R;
	}
	return whole;
}

/* R[k] for the group's flags, like ns_suffix_bound (a valid, looser bound for each tile of the group). */
static void ns_suffix_group(const ns_tree_t *t, const int32_t *code, int nc, const uint8_t *gr, double *R)
{
	R[nc] = 0;
	for (int k = nc - 1; k >= 0; k--) {
		const int32_t c = code[k];
		double u;
		if (c >= 0) u = (gr[c >> 2] & 1) ? ns_log001 : t->umax[c];
		else if (c == -1) u = ns_log001;
		else {
			int s_ = -2 - c;
			if (s_ < t->L) u = (gr[s_] & 2) ? ns_log025 : 0.0;
			else u = (gr[s_ - t->L] & 1) ? ns_log001 : 0.0;
		}
		R[k] = u + R[k + 1];
	}
}

static int ns_tilebound_on(void)
{
	static int on = -1;
	if (on < 0) on = getenv("TRONKO_NS_TILEBOUND") && strcmp(getenv("TRONKO_NS_TILEBOUND"), "1") == 0;
	return on;
}

static double ns_slack(const ns_tree_t *t, const ns_slot_t *sl)
{
	double rows = 0;
	for (int j = 0; j < sl->njob; j++) rows += sl->ncode[j];
	return 1e-15 * rows * rows * t->vmax + 1e-9;
}

/* One slot on one 32-node tile. Returns 1 if the tile was pruned. thr == -inf disables pruning. */
__attribute__((target("avx2")))
static int ns_tile_avx2(const ns_tree_t *t, const ns_slot_t *sl, const int32_t *codes, double *arena,
                        size_t t0, double thr, long *rows_done, const double *gR)
{
	const size_t Np = (size_t)t->Npad;
	const __m256d k01 = _mm256_set1_pd(ns_log001);
	const __m256d big = _mm256_set1_pd(NS_BIG);
	const __m256d tv = _mm256_set1_pd(thr);
	const int check = thr > -INFINITY;
	double tmp[32] __attribute__((aligned(64)));
	double *out = arena + sl->out + t0;
	/* the remaining-row bounds of both jobs */
	const double *R[2] = { NULL, NULL };
	double rtail[2] = { 0, 0 };   /* R of the jobs after this one, from their first row */
	__m256d tvu = tv;
	int ub = check && t->umax != NULL;
	if (ub && gR) {
		/* the group's suffix bounds, computed once for all its tiles (the group bound itself is
		 * above thr, so no instant test here) */
		R[0] = gR;
		if (sl->njob == 2) { R[1] = gR + sl->ncode[0] + 1; rtail[0] = R[1][0]; }
		tvu = _mm256_set1_pd(thr - ns_slack(t, sl));
	} else if (ub) {
		int tot = 0;
		for (int j = 0; j < sl->njob; j++) tot += sl->ncode[j] + 1;
		if ((size_t)tot > ns_rcap) {
			ns_rcap = (size_t)tot * 2;
			free(ns_rbuf);
			ns_rbuf = malloc(ns_rcap * sizeof(double));
			if (!ns_rbuf) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		}
		const uint32_t real = t0 + 32 <= (size_t)t->N ? 0xFFFFFFFFu : (uint32_t)((1ull << (t->N - t0)) - 1);
		double *rb = ns_rbuf;
		double rows = 0;
		for (int j = 0; j < sl->njob; j++) {
			ns_suffix_bound(t, codes + sl->code_off[j], sl->ncode[j], t0, real, rb);
			R[j] = rb;
			rb += sl->ncode[j] + 1;
			rows += sl->ncode[j];
		}
		if (sl->njob == 2) rtail[0] = R[1][0];
		(void)rows;
		const double slack = ns_slack(t, sl);
		const double thru = thr - slack;
		tvu = _mm256_set1_pd(thru);
		double whole = sl->njob > 0 ? R[0][0] + rtail[0] : 0.0;
		if (sl->njob > 0 && whole < thru) {
			const __m256d ninf = _mm256_set1_pd(-INFINITY);
			for (int i = 0; i < 8; i++) _mm256_store_pd(out + 4 * i, ninf);
			*rows_done -= 1;   /* tells the driver: pruned before any row */
			return 1;
		}
	}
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
					NS_V2_NUC();
				} else if (c == -1) {
					NS_V2_ALL(NS_V2_CST);
				} else {
					NS_V2_ALL(NS_V2_SPILL);
					ns_special(t, c, t0, 32, tmp);
					NS_V2_ALL(NS_V2_FILL);
				}
				if (check && (k % NS_PRUNE_EVERY) == NS_PRUNE_EVERY - 1 && k + 1 < nc) {
					__m256d m;
					if (ub) {
						/* acc (+ out) + R: the bound of the final value */
						const __m256d rv = _mm256_set1_pd(R[j][k + 1] + rtail[j]);
#define NS_V2_UB(i) _mm256_cmp_pd(_mm256_add_pd(j == 0 ? a##i : _mm256_add_pd(_mm256_load_pd(out + 4 * (i)), a##i), rv), tvu, _CMP_LT_OQ)
						m = _mm256_and_pd(_mm256_and_pd(_mm256_and_pd(NS_V2_UB(0), NS_V2_UB(1)), _mm256_and_pd(NS_V2_UB(2), NS_V2_UB(3))),
						                  _mm256_and_pd(_mm256_and_pd(NS_V2_UB(4), NS_V2_UB(5)), _mm256_and_pd(NS_V2_UB(6), NS_V2_UB(7))));
#undef NS_V2_UB
					} else if (j == 0) {
						m = _mm256_and_pd(_mm256_and_pd(_mm256_and_pd(NS_V2_LT(0), NS_V2_LT(1)), _mm256_and_pd(NS_V2_LT(2), NS_V2_LT(3))),
						                  _mm256_and_pd(_mm256_and_pd(NS_V2_LT(4), NS_V2_LT(5)), _mm256_and_pd(NS_V2_LT(6), NS_V2_LT(7))));
					} else {
						m = _mm256_and_pd(_mm256_and_pd(_mm256_and_pd(NS_V2_LT_OUT(0), NS_V2_LT_OUT(1)), _mm256_and_pd(NS_V2_LT_OUT(2), NS_V2_LT_OUT(3))),
						                  _mm256_and_pd(_mm256_and_pd(NS_V2_LT_OUT(4), NS_V2_LT_OUT(5)), _mm256_and_pd(NS_V2_LT_OUT(6), NS_V2_LT_OUT(7))));
					}
					if (_mm256_movemask_pd(m) == 0xF) {
						/* every lane's final value is below thr; -inf says so whatever the
						 * partial sums are (with the bound they may still be above thr) */
						const __m256d ninf = _mm256_set1_pd(-INFINITY);
						for (int i = 0; i < 8; i++) _mm256_store_pd(out + 4 * i, ninf);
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
			ns_tile_avx2(t, sl, codes, arena, (size_t)sl->seed, -INFINITY, &rows_done, NULL);
			for (int j = 0; j < sl->njob; j++) rows_total += sl->big[j] ? 0 : sl->ncode[j];
			tiles++;
			if (rprune[sl->read]) ns_update_best(t, sl, arena, (size_t)sl->seed, &best[sl->read]);
		}
	} else {
		unsigned char gdead[nslots > 0 ? nslots : 1];
		long instant = 0, gpruned = 0;
		/* per slot: its group suffix bounds, at goff[i] in the thread's buffer */
		size_t goff[nslots > 0 ? nslots : 1], gtot = 0;
		const int use_g = t->G != NULL && !ns_tilebound_on();
		for (int i = 0; i < nslots; i++) {
			goff[i] = gtot;
			for (int j = 0; j < slots[i]->njob; j++) gtot += (size_t)slots[i]->ncode[j] + 1;
		}
		static __thread double *gbuf = NULL;
		static __thread size_t gcap = 0;
		if (use_g && gtot > gcap) {
			gcap = gtot * 2;
			free(gbuf);
			gbuf = malloc(gcap * sizeof(double));
			if (!gbuf) { fprintf(stderr, "tronko-assign: out of memory\n"); exit(1); }
		}
		for (size_t g0 = 0; g0 < full; g0 += 256) {
			const size_t g1 = g0 + 256 < full ? g0 + 256 : full;
			/* a group whose bound is below a slot's threshold: none of its tiles is computed */
			for (int i = 0; i < nslots; i++) {
				const ns_slot_t *sl = slots[i];
				gdead[i] = 0;
				if (!rprune[sl->read] || t->G == NULL) continue;
				/* this group's suffix bounds, filled before the threshold test: the tile loop
				 * below reads them once the read's best turns finite inside this group, and a
				 * previous group's bounds are not valid for this group's tiles */
				if (use_g) {
					const uint8_t *gr = t->G + (g0 / 256) * (size_t)t->L;
					double *R = gbuf + goff[i];
					for (int j = 0; j < sl->njob; j++) {
						ns_suffix_group(t, codes + sl->code_off[j], sl->ncode[j], gr, R);
						R += sl->ncode[j] + 1;
					}
				}
				const double thr = best[sl->read] - Cinterval;
				if (!(thr > -INFINITY)) continue;
				double gb;
				if (use_g) {
					gb = gbuf[goff[i]] + (sl->njob == 2 ? gbuf[goff[i] + sl->ncode[0] + 1] : 0.0);
					if (sl->njob == 0) gb = 0;
				} else gb = ns_group_bound(t, sl, codes, g0 / 256);
				if (gb < thr - ns_slack(t, sl)) {
					gdead[i] = 1;
					gpruned++;
					for (size_t t0 = g0; t0 < g1; t0 += 32) {
						if ((size_t)sl->seed == t0) continue;   /* computed in full already (and below thr) */
						double *out = arena + sl->out + t0;
						for (int x = 0; x < 32; x++) out[x] = -INFINITY;
						for (int j = 0; j < sl->njob; j++) rows_total += sl->big[j] ? 0 : sl->ncode[j];
						tiles++; pruned++; instant++;
					}
				}
			}
			for (size_t t0 = g0; t0 < g1; t0 += 32) {
				for (int i = 0; i < nslots; i++) {
					const ns_slot_t *sl = slots[i];
					if ((size_t)sl->seed == t0 || gdead[i]) continue;
					const int rp = rprune[sl->read];
					double thr = rp ? best[sl->read] - Cinterval : -INFINITY;
					long before = rows_done;
					const int gok = use_g && rp && best[sl->read] - Cinterval > -INFINITY;
					int pr = ns_tile_avx2(t, sl, codes, arena, t0, thr, &rows_done, gok ? gbuf + goff[i] : NULL);
					if (rows_done == before - 1) { rows_done = before; instant++; }
					for (int j = 0; j < sl->njob; j++) rows_total += sl->big[j] ? 0 : sl->ncode[j];
					tiles++;
					if (pr) pruned++;
					else if (rp) ns_update_best(t, sl, arena, t0, &best[sl->read]);
				}
			}
		}
		cnt->tiles_instant += instant;
		cnt->groups_pruned += gpruned;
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
	/* the AVX-512 kernel reads only the uncompacted layout (Q); the compact one takes AVX2 */
	if (ns_compact) has_avx512 = 0;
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
			sl->seed = -1;
			if (leaf >= 0 && leaf < ns_trees[t].N) {
				size_t ln = NS_LANE(&ns_trees[t], leaf);
				if (ln < full) sl->seed = (int)(ln & ~(size_t)31);
			}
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
	/* sc is in lane order (ns_tree_t.pos). The maximum above is the same double in any order (no
	 * score is -0.0: every sum starts at +0.0), and each vote depends on its own node's value. */
	for(i=0; i<number_of_matches; i++){
		const double *sc = ns_read_scores(B, r, i);
		const ns_tree_t *s = &ns_trees[r->coords[i][0]];
		for(k=0; k<2*numspecArr[r->coords[i][0]]-1; k++){
			if ( sc[k] >= (maximum-Cinterval) && sc[k] <= (maximum+Cinterval) ){
				voteRoot[r->coords[i][0]][s->node_at ? s->node_at[k] : k]=1;
			}
		}
	}
	minimum_score[0] = maximum;
	minimum_score[1] = r->fwd_mm;
	minimum_score[2] = r->rev_mm;
}
