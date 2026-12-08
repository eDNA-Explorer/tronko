/* The paired SAM parse (sam_parse.c) must give a pair the same candidates wherever a pair the
 * aligner left unaligned (flags 77 and 141, RNAME *) stands in the batch. Pairs A and B are
 * aligned, U is not; B's candidate slots in every order holding U must equal those in A, B. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "global.h"
#include "sam_parse.h"

struct node **treeArr;
struct queryMatPaired *pairedQueryMat;
struct queryMatSingle *singleQueryMat;
int *numspecArr, *numbaseArr, *rootArr;

static char *record(const char *name, int mate, const char *ref)
{
	char *s = malloc(512);
	if (ref) snprintf(s, 512, "%s\t%d\t%s\t1\t60\t50M\t=\t1\t%d\tACGT\t*\tNM:i:0\tMD:Z:50\tAS:i:50\tXS:i:0\n", name, mate == 1 ? 99 : 147, ref, mate == 1 ? 50 : -50);
	else snprintf(s, 512, "%s\t%d\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\tAS:i:0\tXS:i:0\n", name, mate == 1 ? 77 : 141);
	return s;
}

/* parses the pairs named by order ('A', 'B', 'U') and writes B's 4 * MAX_NUM_BWA_MATCHES slots to b */
static void parse(const char *order, int *b)
{
	int n = strlen(order), i, k;
	bwaMatches res[4];
	char *sam[8], names[4][3];
	for (i = 0; i < n; i++) {
		const char *ref = order[i] == 'A' ? "refA" : order[i] == 'B' ? "refB" : NULL;
		int *slots = malloc(4 * MAX_NUM_BWA_MATCHES * sizeof(int));
		for (k = 0; k < 4 * MAX_NUM_BWA_MATCHES; k++) slots[k] = -1;
		res[i].concordant_matches_roots = slots;
		res[i].concordant_matches_nodes = slots + MAX_NUM_BWA_MATCHES;
		res[i].discordant_matches_roots = slots + 2 * MAX_NUM_BWA_MATCHES;
		res[i].discordant_matches_nodes = slots + 3 * MAX_NUM_BWA_MATCHES;
		res[i].use_portion = 0;
		names[i][0] = order[i];
		names[i][1] = '0' + i;
		names[i][2] = 0;
		pairedQueryMat->forward_name[i] = names[i];
		sam[2 * i] = record(names[i], 1, ref);
		sam[2 * i + 1] = record(names[i], 2, ref);
	}
	sam_parse_ctx_t ctx = { res, 0, 1, 0, 1, 64, 64 };
	sam_parse_batch(&ctx, 2 * n, sam);
	for (i = 0; i < n; i++) {
		if (order[i] == 'B') memcpy(b, res[i].concordant_matches_roots, 4 * MAX_NUM_BWA_MATCHES * sizeof(int));
		if (order[i] == 'U' && res[i].concordant_matches_roots[0] != -1) {
			printf("FAIL order %s: the unaligned pair has a candidate\n", order);
			exit(1);
		}
		free(res[i].concordant_matches_roots);
		free(sam[2 * i]);
		free(sam[2 * i + 1]);
	}
}

int main(void)
{
	static node tree[3];
	static node *trees[1] = { tree };
	static int nspec[1] = { 2 };
	static const char *orders[] = { "ABU", "AUB", "UAB", "UB", "AUUB" };
	int want[4 * MAX_NUM_BWA_MATCHES], got[4 * MAX_NUM_BWA_MATCHES], failed = 0;
	size_t o;
	tree[1].name = "refA";
	tree[2].name = "refB";
	treeArr = trees;
	numspecArr = nspec;
	pairedQueryMat = malloc(sizeof *pairedQueryMat);
	pairedQueryMat->forward_name = malloc(4 * sizeof(char *));
	parse("AB", want);
	if (want[0] != 0 || want[MAX_NUM_BWA_MATCHES] != 2) {
		printf("FAIL order AB: B's candidate is %d:%d, not 0:2\n", want[0], want[MAX_NUM_BWA_MATCHES]);
		return 1;
	}
	for (o = 0; o < sizeof orders / sizeof *orders; o++) {
		parse(orders[o], got);
		if (memcmp(want, got, sizeof want) != 0) {
			printf("FAIL order %s: B's candidate is %d:%d, not %d:%d\n", orders[o], got[0], got[MAX_NUM_BWA_MATCHES], want[0], want[MAX_NUM_BWA_MATCHES]);
			failed = 1;
		}
	}
	if (!failed) printf("test_sam_parse: PASS\n");
	return failed;
}
