/*
 * nodestore.h - node-innermost posterior store and read-blocked scoring
 *
 * The production scoring loop (assignScores_Arr_paired and getscore_Arr in assignment.c) scores
 * one read against every node of a candidate tree, fetching each node's per-position quartet from
 * that node's own array. This module keeps, per tree, the same transformed posteriors with the
 * node index innermost, and scores a block of a thread's reads against tiles of nodes that stay in
 * cache. Every (read, node) score is the same sum of the same doubles in the same order, starting
 * from +0.0, so the output is byte-identical; the argument is written out at the top of
 * nodestore.c.
 *
 * The path is taken only for the production options (see ns_options_eligible) and only when every
 * tree passes the checks of ns_build; otherwise the run keeps the per-node arrays and the legacy
 * loop.
 */
#ifndef _NODESTORE_
#define _NODESTORE_

#include <stdint.h>
#include <stddef.h>
#include "global.h"

/* One tree in the node-innermost layout. */
typedef struct ns_tree {
	int N;        /* nodes, 2*numspecArr[t]-1 */
	int Npad;     /* N rounded up to a multiple of 8; lanes N..Npad-1 hold +0.0 */
	int L;        /* alignment columns, numbaseArr[t] */
	int SW;       /* Npad/8 (unused: S is stored tile by tile, see NS_SWORD in nodestore.c) */
	uint32_t *Q;  /* Q[p*Npad + n] = index into D of node n's quartet at column p */
	double *D;    /* D[4*q + b] = sigma(n,p) ? log(0.01) : posteriornc[n][p*4+b]; each distinct quartet once */
	uint32_t nD;  /* quartets in D; 0 is +0.0 (padding lanes), 1 is log(0.01) (sentinel columns) */
	uint8_t *S;   /* sigma(n,p) = (posteriornc[n][p*4] == 1), 32 lanes per word, tile by tile (NS_SWORD) */
	int prunable; /* every double in D is <= 0 and none is NaN: partial sums never increase */
	/* Compact layout (TRONKO_NS_COMPACT, default on); Q is then NULL. Column p has its own
	 * quartets, stored base by base: entry i of base b is D[4*dbase[p] + b*k + i] with
	 * k = dbase[p+1] - dbase[p]; i = 0 is the +0.0 quartet and i = 1 the sentinel's log(0.01).
	 * The Npad lane indices i of column p are qw[p] bytes each (1, 2 or 4) at qrow[p] (64-byte
	 * aligned). Every (n, p) reads back the same four doubles as from Q and D.
	 * Node order (TRONKO_NS_PERM, default on): node n sits in lane pos[n], the pre-order of the
	 * tree from its root, so that a 32-lane tile is a piece of one subtree; node_at is the
	 * inverse. NULL: lane n is node n. */
	int32_t *pos, *node_at;
	double *umax;     /* compact only: umax[4p+b] = max(log(0.01), largest base-b double of column p), or NULL */
	double vmax;      /* largest magnitude of any value a row can add (finite when umax is set) */
	uint8_t *G;       /* with umax: G[g*L + p] for the 256 lanes of group g: bit 0 every real lane is a
	                   * sentinel at column p, bit 1 none is */
	uint8_t **qrow;
	uint8_t *qw;
	uint32_t *dbase;  /* while building: column p's quartets are entries dbase[p]..dbase[p+1]-1 */
	/* the compact layout, as the kernels read it. Per column (qrow set): row qrow[p] of qw[p]-byte
	 * indices into a base-by-base table, entry i of base b at D[dofs[p] + b*dk[p] + i]; a column's
	 * table is its own or the tree-wide one (TRONKO_NS_LAYOUT). Flat (qflat set): one block of
	 * qtw-byte indices, column p's row at qflat + p*Npad*qtw, into the tree-wide table, entry i of
	 * base b at D[b*nD + i]. Entry 0 is the +0.0 quartet, entry 1 the sentinel's log(0.01). */
	uint64_t *dofs;
	uint32_t *dk;
	uint8_t *qflat;
	int qtw;
} ns_tree_t;

extern ns_tree_t *ns_trees;   /* NULL unless ns_build succeeded */
extern int ns_max_npad;       /* largest Npad over all trees */
extern size_t ns_stream_bytes;   /* per-node bytes ns_build_streamed holds at a time (1 GiB) */

/* 1 when the command line is the production one this path reproduces. */
int ns_options_eligible(int use_nw, int use_leaf_portion, int print_all_nodes, int enable_pruning,
                        int early_termination, int print_alignments, int print_alignments_to_file);

typedef struct ns_build_stats {
	int built;              /* 1: the store exists and the per-node arrays are released */
	const char *reason;     /* why not, when built == 0 */
	const char *kernel;     /* kernel chosen for scoring */
	int rounds;             /* relayout rounds (groups of trees transposed together) */
	int trims;              /* malloc_trim calls */
	int legacy_trees;       /* fast load: flat trees (one tree-wide table; TRONKO_NS_LAYOUT) */
	int hybrid_trees;       /* fast load: trees with some columns on the tree-wide table */
	double store_gib;       /* bytes of Q, D and S */
	double freed_gib;       /* bytes of per-node arrays released */
	int maps;               /* mmap regions holding the store (256 MiB slabs and large trees) */
	double t_transpose, t_free, t_trim;   /* seconds in each step of the relayout */
	/* self-check (TRONKO_NODESTORE_CHECK=1) */
	int checked;
	long check_values, check_T_bad, check_S_bad, check_pad_bad, check_nan;
	long check_leaves, check_leaf_bad;
} ns_build_stats_t;

/*
 * Build the store for trees 0..ntrees-1 from treeArr[t][n].posteriornc (after store_PPs_Arr), with
 * nthreads worker threads. Checks every tree first (a proper binary tree reached from rootArr[t],
 * every node added exactly once by the legacy traversal) and the scoring constants; if any check
 * fails nothing is changed and 0 is returned. On success the per-node arrays are freed and their
 * pointers set to NULL, unless keep_old is set (tests). check: compare the store with the per-node
 * arrays value by value and every leaf string with the legacy reader before releasing them.
 */
int ns_build(int ntrees, int nthreads, int keep_old, int check, ns_build_stats_t *st);
/* The same store, filled while the reference is read: load_nodes(t, n0, n1) supplies the per-node
 * arrays of a batch of nodes (as after store_PPs_Arr), which are transposed and freed before the next
 * batch, and tree_loaded(t) is called after each tree. Returns 0 before reading anything if a tree
 * fails ns_build's checks. */
int ns_build_streamed(int ntrees, int nthreads, int check, int (*load_nodes)(int t, int n0, int n1),
                      void (*tree_loaded)(int t), ns_build_stats_t *st);
/* ns_build_streamed from the raw float posteriors (read_floats), without per-node arrays, on
 * nthreads threads; transform(raw, out) is store_PPs_node's arithmetic on four values and
 * store_node(t, n) is store_PPs_node itself (for the constants check). Not used with check. */
int ns_build_streamed_fast(int ntrees, int nthreads,
                           int (*read_floats)(int t, int n0, int n1, float *buf),
                           void (*store_node)(int t, int n),
                           void (*transform)(const float *raw, double *out),
                           void (*tree_loaded)(int t), ns_build_stats_t *st);
void ns_free_store(int ntrees);

/* getSequenceInNodeWithoutNs from the store: the sentinel from S, the arg-max from T. */
void ns_leaf_sequence(int t, int node, char *seq, int *posr, int start_position, int end_position);

/* ---------------------------------------------------------------- blocked scoring */

/* A (read, candidate) score vector: Npad doubles in the block arena, receiving its jobs in order. */
typedef struct ns_slot {
	size_t out;       /* offset in doubles into the arena, a multiple of 8 */
	int tree;
	int njob;         /* 0, 1 or 2: the forward mate's job, then the reverse mate's */
	int32_t code_off[2], ncode[2];
	int big[2];       /* positions[0] == -1: getscore_Arr returns 9999999999 for every node */
	int read;         /* index of the slot's read in the block */
	int seed;         /* first node of the 32-node tile holding the candidate's BWA leaf, or -1 */
} ns_slot_t;

/* The per-read state that phase C needs, saved in phase A. */
typedef struct ns_read {
	int lineNumber, iter, leaf_iter;
	int coords[MAX_NUM_BWA_MATCHES][2];   /* results->leaf_coordinates[0..leaf_iter) */
	int slot[MAX_NUM_BWA_MATCHES];        /* slot index per candidate */
	type_of_PP fwd_mm, rev_mm;            /* forward and reverse mismatch counts */
} ns_read_t;

typedef struct ns_block ns_block_t;

typedef struct ns_counters {
	long blocks, reads, slots, jobs, rows, kernel_calls, budget_closes;
	long tiles, tiles_pruned, rows_done, rows_total;   /* exact pruning (TRONKO_NS_PRUNE) */
	long tiles_instant, groups_pruned;                 /* pruned before any row: by the tile's or its group's bound */
} ns_counters_t;

/* Kernel: every slot's jobs, tile by tile. Chosen once, before any placement thread starts. */
typedef void (*ns_kernel_fn)(const ns_tree_t *t, ns_slot_t *const *slots, int nslots,
                             const int32_t *codes, double *arena);
/* Select by name ("plain", "avx2", "avx512") or, for NULL or "", the best the CPU supports.
 * Returns the selected name, or NULL if the name is unknown or the CPU lacks it. */
const char *ns_select_kernel(const char *name);
extern ns_kernel_fn ns_kernel;

ns_block_t *ns_block_new(int max_reads, size_t budget_bytes);
void ns_block_free(ns_block_t *B);
void ns_block_reset(ns_block_t *B);
int ns_block_nreads(const ns_block_t *B);
ns_read_t *ns_block_read(ns_block_t *B, int i);
const ns_counters_t *ns_block_counters(const ns_block_t *B);
/* 1 if a read with these candidates may join: the block is empty, or it has room for one more
 * read and its slots fit the arena budget. */
int ns_block_fits(ns_block_t *B, int **leaf_coordinates, int leaf_iter);
/* Add a read: saves its candidates and gives each a zeroed slot. Its jobs arrive through
 * ns_sink_add_job until the next read is added. */
ns_read_t *ns_block_add_read(ns_block_t *B, int lineNumber, int iter, int **leaf_coordinates, int leaf_iter);
/* place_paired_with_nw's scoring call on this path: compile one mate's rows for candidate match. */
void ns_sink_add_job(ns_block_t *B, int match, const int *positions, const char *locQuery, int alength);
/* Phase B: score every slot of the block, tree by tree. */
void ns_block_score(ns_block_t *B);
/* The score vector of candidate i of read r. */
const double *ns_read_scores(const ns_block_t *B, const ns_read_t *r, int i);
/* Phase C: the reduction of place_paired_with_nw (placement.c), on the read's slots. */
void ns_reduce(const ns_block_t *B, const ns_read_t *r, int **voteRoot, type_of_PP *minimum_score);

#endif /* _NODESTORE_ */
