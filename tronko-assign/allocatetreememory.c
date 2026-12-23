#include "allocatetreememory.h"
#include <string.h>

void allocatetreememory_for_nucleotide_Arr(int numberOfTrees){
	int i, j;
	for(i=0; i<numberOfTrees; i++){
		for (j=0; j<(numspecArr[i]*2-1); j++){
			/* Single allocation: numbase positions * 4 nucleotides (calloc zeros memory) */
			treeArr[i][j].posteriornc = (type_of_PP*)calloc(numbaseArr[i] * 4, sizeof(type_of_PP));
		}
	}
}
/* Compact strings (set by the .trkb zstd reader): taxonomy strings interned, node names at their
 * length, both in one arena; the strings are only read after loading. */
int g_compact_strings = 0;
static char *g_arena = NULL;
static size_t g_arena_left = 0;
static char **g_arena_chunks = NULL;
static size_t g_arena_nchunks = 0, g_arena_capchunks = 0;
static char **g_intern = NULL;
static size_t g_intern_cap = 0, g_intern_n = 0;
static char g_empty[1] = { 0 };

char *str_arena_copy(const char *s, size_t n)
{
	if (n == 0) return g_empty;
	if (n + 1 > g_arena_left) {
		size_t sz = n + 1 > (1u << 20) ? n + 1 : (1u << 20);
		if (g_arena_nchunks == g_arena_capchunks) {
			g_arena_capchunks = g_arena_capchunks ? 2 * g_arena_capchunks : 64;
			g_arena_chunks = realloc(g_arena_chunks, g_arena_capchunks * sizeof(char *));
			if (!g_arena_chunks) { fprintf(stderr, "Out of memory!\n"); exit(1); }
		}
		g_arena = malloc(sz);
		if (!g_arena) { fprintf(stderr, "Out of memory!\n"); exit(1); }
		g_arena_chunks[g_arena_nchunks++] = g_arena;
		g_arena_left = sz;
	}
	char *p = g_arena;
	memcpy(p, s, n);
	p[n] = 0;
	g_arena += n + 1;
	g_arena_left -= n + 1;
	return p;
}

static size_t str_hash(const char *s, size_t n)
{
	size_t h = 1469598103934665603ULL;
	for (size_t i = 0; i < n; i++) { h ^= (unsigned char)s[i]; h *= 1099511628211ULL; }
	return h;
}

char *str_intern(const char *s)
{
	const size_t n = strlen(s);
	if (n == 0) return g_empty;
	if (2 * (g_intern_n + 1) > g_intern_cap) {
		size_t nc = g_intern_cap ? 2 * g_intern_cap : 4096;
		char **nt = calloc(nc, sizeof(char *));
		if (!nt) { fprintf(stderr, "Out of memory!\n"); exit(1); }
		for (size_t i = 0; i < g_intern_cap; i++) {
			if (!g_intern[i]) continue;
			size_t h = str_hash(g_intern[i], strlen(g_intern[i])) & (nc - 1);
			while (nt[h]) h = (h + 1) & (nc - 1);
			nt[h] = g_intern[i];
		}
		free(g_intern);
		g_intern = nt;
		g_intern_cap = nc;
	}
	size_t h = str_hash(s, n) & (g_intern_cap - 1);
	for (; g_intern[h]; h = (h + 1) & (g_intern_cap - 1))
		if (strcmp(g_intern[h], s) == 0) return g_intern[h];
	g_intern[h] = str_arena_copy(s, n);
	g_intern_n++;
	return g_intern[h];
}

/* after loading: the intern table is not needed any more */
void str_intern_done(void)
{
	free(g_intern);
	g_intern = NULL;
	g_intern_cap = g_intern_n = 0;
}

void str_arena_free(void)
{
	str_intern_done();
	for (size_t i = 0; i < g_arena_nchunks; i++) free(g_arena_chunks[i]);
	free(g_arena_chunks);
	g_arena_chunks = NULL;
	g_arena_nchunks = g_arena_capchunks = 0;
	g_arena = NULL;
	g_arena_left = 0;
}

void allocateTreeArrMemory(int whichPartition, int max_nodename, int with_posteriors){
	int i,j;
	treeArr[whichPartition]=malloc((numspecArr[whichPartition]*2-1)*(sizeof(struct node)));
	for (i=0; i<(numspecArr[whichPartition]*2-1); i++){
		treeArr[whichPartition][i].up[0] = -2;  // -2 is uninitialized / NULL value
		treeArr[whichPartition][i].up[1] = -2;
		treeArr[whichPartition][i].down = -2;
		treeArr[whichPartition][i].depth = -2;
		/* Single allocation: numbase positions * 4 nucleotides (calloc zeros memory) */
		treeArr[whichPartition][i].posteriornc = with_posteriors ? (type_of_PP*)calloc(numbaseArr[whichPartition] * 4, sizeof(type_of_PP)) : NULL;
	}
	for(i=numspecArr[whichPartition]-1; i<(numspecArr[whichPartition]*2-1) && g_compact_strings; i++)
		treeArr[whichPartition][i].name = g_empty;   /* set by the reader if the node has a name */
	for(i=numspecArr[whichPartition]-1; i<(numspecArr[whichPartition]*2-1) && !g_compact_strings; i++){
		treeArr[whichPartition][i].name = (char *)malloc(max_nodename*sizeof(char));
		for(j=0; j<max_nodename; j++){
			treeArr[whichPartition][i].name[j]='\0';
		}
	}
}
// by default calloc returns a pointer to allocated memory that has been
// initialized to zero (vs malloc, which just returns a pointer to allocated
// memory and doesn't initialize it), but it's good practice to check that the
// returned pointer is valid, since calloc (and malloc) will return NULL if
// the system is out of memory.
void *calloc_check(size_t nmemb, size_t size){
	void *ptr = calloc(nmemb, size);
	if(!ptr){   // if calloc returns NULL, we've run out of memory
		fprintf(stderr, "Out of memory!\n");
		exit(1);
	}
	return ptr;
}
/* g_compact_strings: the pointers only, one block of 7 per tree; the reader interns the strings */
void allocateMemoryForTaxArrCompact(int whichPartitions){
	taxonomyArr = (char ****)calloc_check(whichPartitions,sizeof(char ***));
	for(int k=0;k<whichPartitions;k++){
		taxonomyArr[k] = (char ***)calloc_check(numspecArr[k] > 0 ? numspecArr[k] : 1, sizeof(char **));
		char **blk = (char **)calloc_check((size_t)(numspecArr[k] > 0 ? numspecArr[k] : 1) * 7, sizeof(char *));
		for(int i=0; i<numspecArr[k]; i++){
			taxonomyArr[k][i] = blk + 7 * (size_t)i;
			for (int j = 0; j < 7; j++) taxonomyArr[k][i][j] = g_empty;
		}
		if (numspecArr[k] <= 0) free(blk);
	}
}
void allocateMemoryForTaxArr(int whichPartitions, int max_tax_name_len){
	int phylogenyLevels = 7;
	max_tax_name_len++;
	int i,j,k;
	// allocate the array to contain the different 'base' taxonomies / lists
	taxonomyArr = (char ****)calloc_check(whichPartitions,sizeof(char ***));
	for(k=0;k<whichPartitions;k++){
		taxonomyArr[k] = (char ***)calloc_check(numspecArr[k], sizeof(char **));
		for(i=0; i<numspecArr[k]; i++){
		// first, allocate the space for each taxonomy  (= list of taxonomic
		// classifications, from most specific to least specific)
		taxonomyArr[k][i] = (char **)calloc_check(phylogenyLevels, sizeof(char *));
			for(j=0; j<phylogenyLevels; j++){
				taxonomyArr[k][i][j] = (char *)calloc_check(max_tax_name_len, sizeof(char));
			}
		}
	}
}
void getReverseComplement(char *read, char *reverseComplement, int max_query_length){
	static const unsigned char basemap[256] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 'T', 'V', 'G', 'H', 'E', 'F', 'C', 'D', 'I', 'J', 'M', 'L', 'K', 'N', 'O', 'P', 'Q', 'Y', 'S', 'A', 'A', 'B', 'W', 'X', 'R', 'Z', 91, 92, 93, 94, 95, 64, 't', 'v', 'g', 'h', 'e', 'f', 'c', 'd', 'i', 'j', 'm', 'l', 'k', 'n', 'o', 'p', 'q', 'y', 's', 'a', 'a', 'b', 'w', 'x', 'r', 'z', 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159,  160, 161, 162, 163, 164, 165, 166, 167, 168, 169, 170, 171, 172, 173, 174, 175, 176, 177, 178, 179, 180, 181, 182, 183, 184, 185, 186, 187, 188, 189, 190, 191, 192, 193, 194, 195, 196, 197, 198, 199, 200, 201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215, 216, 217, 218, 219, 220, 221, 222, 223, 224, 225, 226, 227, 228, 229, 230, 231, 232, 233, 234, 235, 236, 237, 238, 239, 240, 241, 242, 243, 244, 245, 246, 247, 248, 249, 250, 251, 252, 253, 254, 255 };
	int length=0;
	int i;
	for (i=0; i<max_query_length; i++){
		if ( read[i] != '\0' ){
			length++;
		}else{
			break;
		}
	}
	int j=0;
	for (i=length-1; i>=0; i--){
		reverseComplement[j] = basemap[(int)read[i]];
		j++;
	}
	reverseComplement[length]='\0';
}
/*void printNewick(FILE* file, int whichRoot, int idx) {
    if (idx == -1) return;

    node current = treeArr[whichRoot][idx];

    // If this is a leaf node
    if (current.up[0] == -1 && current.up[1] == -1) {
        fprintf(file, "%s", current.name);
    } else {
        fprintf(file,"(");
        printNewick(file,whichRoot, current.up[0]);
        fprintf(file,",");
        printNewick(file,whichRoot, current.up[1]);
        fprintf(file,")");
    }

    fprintf(file,":%.4f", current.bl); // Assuming 4 decimal places for branch length
}*/
