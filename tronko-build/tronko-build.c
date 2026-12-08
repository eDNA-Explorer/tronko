#include <string.h>
#include <stdio.h>
#include <zlib.h>
#include <stdlib.h>
#include <assert.h>
#include <stdbool.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <pthread.h>
#include <sys/wait.h>
#include <spawn.h>
#include <errno.h>
#include <limits.h>
#include <ctype.h>
#include <dirent.h>
#include "global.h"
#include "opt.h"
#include "options.h"
#include "hashmap.h"
#include "allocatetreememory.h"
#include "printtree.h"
#include "likelihood.h"
#include "getclade.h"
#include "readfasta.h"
#include "readreference.h"

HASHMAP(int, struct masterArr) mastermap;
struct node **treeArr;
int numspec, numbase, **seq, numundspec[MAXNUMBEROFINDINSPECIES+1];
char **nodeIDs;
char ***nodeIDsArr;
__thread int root,tip,comma=0; /*globals used to read in the tree*/
double Logfactorial[MAXNUMBEROFINDINSPECIES+1]; /* initlogfactorial fills 0..MAXNUMBEROFINDINSPECIES */
double LRVEC[STATESPACE][STATESPACE], RRVEC[STATESPACE][STATESPACE], RRVAL[STATESPACE], PMAT1[STATESPACE][STATESPACE], PMAT2[STATESPACE][STATESPACE];
double LRVECnc[4][4], RRVECnc[4][4], RRVALnc[4], PMATnc[2][4][5];
double *statevector, UFC, *UFCnc, **templike_nc;
int COUNT2;
int COUNT;
double *localpi;
int localnode;
double parameters[10] = {0.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0};
type_of_PP ***PP;
type_of_PP ***PPcopy;
type_of_PP ****PP_Arr;
char ****taxonomyArr;
int *SPscoreArr;
int *numspecArr, *numbaseArr, ***seqArr, *rootArr;
int **columnMaskArr;
double minVariance = 99999999999999;
int minVarNode = -1;
int returnNode=-1;
int *partitionSizes;
int *nodesToCut;
int *nodesToCutMinVar;
node **treeArr;

/* Lock order, where both are ever held at once: spscore_mutex before mastermap_mutex. */
static pthread_mutex_t mastermap_mutex = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t spscore_mutex = PTHREAD_MUTEX_INITIALIZER;

/* Order partitions by lineage: input cluster index, then the child position
   of each split, compared numerically ("4.1" < "4.1.0" < "4.2" < "10").
   Slot numbers (m->index) are claimed first-come under -J, so sorting by
   them would make tree positions in reference_tree.txt depend on thread
   timing; the lineage is the same at every -J, so position N is stable for
   downstream consumers that splice rebuilt partitions back into a database. */
static int compare_lineage(const char *la, const char *lb) {
	while (*la && *lb) {
		char *ea, *eb;
		long ia = strtol(la, &ea, 10), ib = strtol(lb, &eb, 10);
		if (ia != ib) return ia < ib ? -1 : 1;
		la = (*ea == '.') ? ea + 1 : ea;
		lb = (*eb == '.') ? eb + 1 : eb;
	}
	return (*la != '\0') - (*lb != '\0');
}
static int compare_master_by_index(const void *a, const void *b) {
	return compare_lineage((*(struct masterArr * const *)a)->lineage, (*(struct masterArr * const *)b)->lineage);
}

/* Every split made under -J > 1: the lineage of the partition that was split and the first
   of the three slots its parts took. renumber_partitions() reads it once the workers are done. */
typedef struct { char *lineage; int slot; } split_event_t;
static split_event_t *split_log;
static int n_split_log, cap_split_log;
static int compare_split_event(const void *a, const void *b) {
	return compare_lineage(((const split_event_t *)a)->lineage, ((const split_event_t *)b)->lineage);
}

/* name with the partition number that follows tok replaced by its new number;
   0 if name has no partition number to replace */
static int renumbered_name(const char *name, const char *tok, const int *newnum, char *out) {
	const char *t = strstr(name, tok);
	if (!t || !isdigit((unsigned char)t[strlen(tok)])) return 0;
	char *rest;
	long old = strtol(t + strlen(tok), &rest, 10);
	if (old > MAX_NUMBEROFROOTS || newnum[old] == 0) return 0;
	snprintf(out, BUFFER_SIZE, "%.*s%d%s", (int)(t + strlen(tok) - name), name, newnum[old], rest);
	return 1;
}

/* Workers claim partition numbers first-come, so under -J > 1 the numbers depend on thread
   timing. Give every partition, and each of its files, the number -J 1 gives it: -J 1
   splits depth first, so its splits take three numbers each in lineage order. */
static void renumber_partitions(const Options *opt) {
	int *newnum = calloc(MAX_NUMBEROFROOTS + 4, sizeof(int));
	char tok[BUFFER_SIZE], renamed[BUFFER_SIZE], from[2*BUFFER_SIZE + 16], to[2*BUFFER_SIZE + 16];
	int k, p, i, pass, key;
	struct masterArr *m;
	qsort(split_log, n_split_log, sizeof(split_event_t), compare_split_event);
	for (k = 0; k < n_split_log; k++) {
		for (p = 1; p <= 3; p++) newnum[split_log[k].slot + p] = opt->number_of_partitions + 3 * k + p;
		free(split_log[k].lineage);
	}
	free(split_log);
	snprintf(tok, BUFFER_SIZE, "%spartition", opt->prefix);
	struct dirent **files;
	int nfiles = scandir(opt->partitions_directory, &files, NULL, NULL);
	/* two passes, through a temporary name, so no file lands on one that has yet to move */
	for (pass = 0; pass < 2; pass++) {
		for (i = 0; i < nfiles; i++) {
			if (!renumbered_name(files[i]->d_name, tok, newnum, renamed)) continue;
			if (pass == 0) {
				snprintf(from, sizeof(from), "%s/%s", opt->partitions_directory, files[i]->d_name);
				snprintf(to, sizeof(to), "%s/renum.%s", opt->partitions_directory, renamed);
			} else {
				snprintf(from, sizeof(from), "%s/renum.%s", opt->partitions_directory, renamed);
				snprintf(to, sizeof(to), "%s/%s", opt->partitions_directory, renamed);
			}
			if (rename(from, to) != 0) {
				fprintf(stderr, "Cannot rename %s: %s\n", from, strerror(errno));
				exit(EXIT_FAILURE);
			}
		}
	}
	for (i = 0; i < nfiles; i++) free(files[i]);
	free(files);
	hashmap_foreach(key, m, &mastermap) {
		(void)key;
		char *base = strrchr(m->filename, '/');
		base = base ? base + 1 : m->filename;
		if (renumbered_name(base, tok, newnum, renamed)) strcpy(base, renamed);
	}
	free(newnum);
}

/* Build a flat array of all masterArr* in mastermap, sorted by
   lineage. Caller frees the returned array; the masterArr*
   values inside still belong to mastermap. */
static struct masterArr **sorted_master_array(int *out_n) {
	int n = 0;
	int _key;
	struct masterArr *_m;
	hashmap_foreach(_key, _m, &mastermap) { (void)_key; n++; }
	struct masterArr **arr = malloc(n * sizeof(struct masterArr *));
	if (!arr) { fprintf(stderr, "Out of memory in sorted_master_array\n"); exit(1); }
	int idx = 0;
	hashmap_foreach(_key, _m, &mastermap) { (void)_key; arr[idx++] = _m; }
	qsort(arr, n, sizeof(struct masterArr *), compare_master_by_index);
	*out_n = n;
	return arr;
}

/*This function calculates the number of  desdencents of each node in the tree stored in tree[node].nd*/
int get_number_descendantsArr(int node, struct masterArr *m){
	if (node==-1) return 0;
	if (m->tree[node].up[0]==-1) return (m->tree[node].nd=1);
	else return (m->tree[node].nd=(get_number_descendantsArr(m->tree[node].up[0],m)+get_number_descendantsArr(m->tree[node].up[1],m)));
}
void changePP_Arr (int node, int whichRoot){
	int child0 = treeArr[whichRoot][node].up[0];
	int child1 = treeArr[whichRoot][node].up[1];
	int i,j;
	if ( child0 < 0 || child1 < 0 ){
		/* Leaf node or degenerate node with missing child — mark gaps */
		for (i=0; i<numbaseArr[whichRoot]; i++){
			if ( seqArr[whichRoot][node-numspecArr[whichRoot]+1][i] == 4 ){
				for(j=0;j<4;j++){
					treeArr[whichRoot][node].posteriornc[i][j]=-1;
				}
			}
		}
		return;
	}else{
		changePP_Arr(child0,whichRoot);
		changePP_Arr(child1,whichRoot);
		return;
	}
}
void changePP_parents_Arr(int node, int whichRoot){
	int maxNodes = 2 * numspecArr[whichRoot] - 1;
	int iter = 0;
	while (iter < maxNodes) {
		int parent = treeArr[whichRoot][node].down;
		if ( parent < 0 ){
			return;
		}
		int child0 = treeArr[whichRoot][node].up[0];
		int child1 = treeArr[whichRoot][node].up[1];
		if ( child0 < 0 || child1 < 0 ){
			node = parent;
			iter++;
			continue;
		}
		int i,j;
		for( i=0; i<numbaseArr[whichRoot]; i++){
			for (j=0; j<4; j++){
				if ( treeArr[whichRoot][child0].posteriornc[i][j] == -1 && treeArr[whichRoot][child1].posteriornc[i][j] == -1 ){
					treeArr[whichRoot][node].posteriornc[i][j]=-1;
				}
			}
		}
		node = parent;
		iter++;
	}
}
void assignDepthArr(int node0, int node1, int depth, struct masterArr *m){
	if( node0 != -1 && node1 != -1){
		m->tree[node0].depth = depth;
		m->tree[node1].depth = depth;
		assignDepthArr(m->tree[node0].up[0], m->tree[node0].up[1],depth+1,m);
		assignDepthArr(m->tree[node1].up[0], m->tree[node1].up[1],depth+1,m);
	}
}
void findMaxTaxName(FILE* file, int* specs){
	int max_tax_name=0;
	char buffer[BUFFER_SIZE];
	char *s;
	char *lineTaxonomy;
	int max_line = 0;
	char *save;
	while( fgets(buffer,BUFFER_SIZE,file) != NULL ){
		s = strtok_r(buffer,"\t",&save);
		lineTaxonomy = strtok_r(NULL,"\n",&save);
		if (lineTaxonomy == NULL) continue;
		/* Fewer ranks, or an empty one, would shift the ranks that follow, and the
		   LCA of two leaves would then be read off the wrong rank. */
		int ranks = 1, empty = (lineTaxonomy[0] == ';' || lineTaxonomy[0] == '\0');
		for (char *p = lineTaxonomy; *p; p++){
			if (*p == ';'){ ranks++; if (p[1] == ';' || p[1] == '\0' || p[1] == '\r') empty = 1; }
		}
		if (ranks != 7 || empty){
			fprintf(stderr, "Error: the taxonomy of %s needs 7 non-empty ranks separated by ';', got: %s\n", s, lineTaxonomy);
			exit(EXIT_FAILURE);
		}
		int taxsize = strlen(lineTaxonomy);
		if ( max_line < taxsize ){
			max_line = taxsize;
		}
		int j=6;
		while(j>-1){
			s = strtok_r(lineTaxonomy,";",&lineTaxonomy);
			if (s == NULL) break;
			int size = strlen(s);
			if ( max_tax_name < size ){
				max_tax_name = size;
			}
			j--;
		}
	}
	if ( specs[0] < max_tax_name ){
		specs[0] = max_tax_name;
	}
	if (specs[1] < max_line ){
		specs[1] = max_line;
	}
}
void assignTaxonomyToLeavesArr(char *tax,struct masterArr *m, int max_nodename, int max_tax_name){
	char buffer[BUFFER_SIZE];
	char *lineAccession, *lineTaxonomy, *taxLevelName;
	int i, j;
	FILE *taxonomy_file;

	/* Set internal nodes' taxIndex to -1 */
	for(i=0; i<m->numspec - 1; i++){
		m->tree[i].taxIndex[0] = -1;
		m->tree[i].taxIndex[1] = -1;
	}

	/* Opt 2: Build name->leaf-index hashmap for O(1) lookup */
	HASHMAP(char, int) name_map;
	hashmap_init(&name_map, hashmap_hash_string, strcmp);
	hashmap_set_key_alloc_funcs(&name_map, strdup, free);

	for(i = m->numspec - 1; i < 2*m->numspec - 1; i++){
		int *idx = malloc(sizeof(int));
		*idx = i;
		hashmap_put(&name_map, m->tree[i].name, idx);
	}

	/* Read taxonomy file ONCE (was re-opened N times before) */
	if ((taxonomy_file = fopen(tax,"r")) == (FILE *) NULL){
		fprintf(stderr, "*** taxonomy file could not be opened: %s\n", tax);
		exit(-1);
	}
	/* strtok_r: partitions load on -J workers at once, and strtok's position is one
	   static for the whole process (readSeqArr on another thread moved it, giving a leaf
	   no taxonomy or a slice of an alignment row as its taxonomy) */
	char *save;
	while(fgets(buffer, BUFFER_SIZE, taxonomy_file) != NULL){
		lineAccession = strtok_r(buffer, "\t", &save);
		lineTaxonomy = strtok_r(NULL, "\n", &save);
		if (lineAccession == NULL || lineTaxonomy == NULL) continue;

		int *leaf_ptr = hashmap_get(&name_map, lineAccession);
		/* If exact match fails, try with colons replaced by underscores.
		   Newick format uses ':' for branch lengths, so tree-building tools
		   (RAxML/FastTree) replace ':' with '_' in leaf names. */
		char normalized[BUFFER_SIZE];
		if (leaf_ptr == NULL && strchr(lineAccession, ':') != NULL) {
			strncpy(normalized, lineAccession, BUFFER_SIZE - 1);
			normalized[BUFFER_SIZE - 1] = '\0';
			for (char *p = normalized; *p; p++) {
				if (*p == ':') *p = '_';
			}
			leaf_ptr = hashmap_get(&name_map, normalized);
		}
		if (leaf_ptr != NULL){
			i = *leaf_ptr;
			m->tree[i].taxIndex[0] = i - m->numspec + 1;
			m->tree[i].taxIndex[1] = 0;
			j = 6;
			while(j > -1){
				taxLevelName = strtok_r(lineTaxonomy, ";", &lineTaxonomy);
				if (taxLevelName == NULL) break;
				strncpy(m->taxonomy[i - m->numspec + 1][j], taxLevelName, max_tax_name);
				j--;
			}
		}
	}
	fclose(taxonomy_file);

	/* Cleanup hashmap */
	const char *hkey;
	int *hdata;
	hashmap_foreach(hkey, hdata, &name_map){
		free(hdata);
	}
	hashmap_cleanup(&name_map);
	/*if ( child0 == -1 && child1 == -1 ){
		if (( taxonomy_file = fopen(tax,"r")) == (FILE *) NULL) printf("*** taxonomy file could not be opened.\n");
		while( fgets(buffer,BUFFER_SIZE,taxonomy_file) != NULL){
			lineAccession = strtok(buffer,"\t");
			lineTaxonomy = strtok(NULL,"\n");
			assert(strlen(lineAccession) <= max_nodename);
			strncpy(&accessionID[0], lineAccession, max_nodename);
			if ( strcmp(accessionID,m->tree[node].name)==0 ){
				m->tree[node].taxIndex[0]=node-m->numspec+1;
				m->tree[node].taxIndex[1]=0;
				int j=6;
				while(j>-1){
					taxLevelName = strtok_r(lineTaxonomy,";",&lineTaxonomy);
					strncpy(m->taxonomy[node-m->numspec+1][j], taxLevelName, max_tax_name); 
					j--;
				}
			}
		}
		fclose(taxonomy_file);
		return;
	}else{
		m->tree[node].taxIndex[0] = -1;
		m->tree[node].taxIndex[1] = -1;
	}
	if(child0 != -1){
		assignTaxonomyToLeavesArr(child0,tax,m,max_nodename,max_tax_name);
	}
	if(child1 != -1){
		assignTaxonomyToLeavesArr(child1,tax,m,max_nodename,max_tax_name);
	}*/
}
/* Opt 3: Stack-allocated recursion — void + output parameter instead of malloc per call */
void getTaxonomyArr(int node, struct masterArr *m, int *out){
	int taxIndexA[2], taxIndexB[2];
	out[0] = -1;
	out[1] = -1;
	if ( m->tree[node].up[0] != -1 ){
		if ( m->tree[node].taxIndex[0] == -1 ){
			getTaxonomyArr(m->tree[node].up[0],m,taxIndexA);
			getTaxonomyArr(m->tree[node].up[1],m,taxIndexB);
			if ( taxIndexA[0]==-1 || taxIndexB[0]==-1 ){
				m->tree[node].taxIndex[0]=-1;
				m->tree[node].taxIndex[1]=-1;
			}else{
				int i;
				int phylogenyLevel=-1;
				int maxABLevel = (taxIndexA[1] > taxIndexB[1]) ? taxIndexA[1] : taxIndexB[1];
				/* The lowest rank the two share, counting a rank as shared only if every
				   rank above it is too (6 is the domain, 0 the species). Taking the first
				   rank whose names match put two leaves of different families at species
				   level when both were "NA" there. */
				for(i=6;i>=maxABLevel;i--){
					if ( strcmp(m->taxonomy[taxIndexA[0]][i],m->taxonomy[taxIndexB[0]][i])!=0 ) break;
					phylogenyLevel = i;
				}
				if ( phylogenyLevel != -1 ){
					out[0] = taxIndexA[0];
					out[1] = phylogenyLevel;
					m->tree[node].taxIndex[0] = taxIndexA[0];
					m->tree[node].taxIndex[1] = phylogenyLevel;
				}
			}
		}
	}else{
		out[0] = m->tree[node].taxIndex[0];
		out[1] = m->tree[node].taxIndex[1];
	}
}
int* getTaxonomyArr_UsePartitions(int node, int whichPartitions, char**** taxonomyArr_heap){
	int* taxIndexA = NULL;
	int* taxIndexB = NULL;
	int* taxonomyOfNode = malloc(sizeof(int)*2);
	taxonomyOfNode[0] = -1;
	taxonomyOfNode[1] = -1;
	if ( treeArr[whichPartitions][node].up[0] != -1 ){
		if ( treeArr[whichPartitions][node].taxIndex[0] == -1 ){
			taxIndexA = getTaxonomyArr_UsePartitions(treeArr[whichPartitions][node].up[0],whichPartitions,taxonomyArr_heap);
			taxIndexB = getTaxonomyArr_UsePartitions(treeArr[whichPartitions][node].up[1],whichPartitions,taxonomyArr_heap);
			if ( taxIndexA[0]==-1 || taxIndexB[0]==-1 ){
				treeArr[whichPartitions][node].taxIndex[0]=-1;
				treeArr[whichPartitions][node].taxIndex[1]=-1;
			}else{
				int i=0;
				int phylogenyLevel=0;
				int maxABLevel = (taxIndexA[1] > taxIndexB[1]) ? taxIndexA[1] : taxIndexB[1];
				//int maxABLevel = 0;
				for(i=maxABLevel;i<7;i++){
					if ( strcmp(taxonomyArr_heap[whichPartitions][taxIndexA[0]][i],taxonomyArr_heap[whichPartitions][taxIndexB[0]][i])==0){
						phylogenyLevel = i;
						taxonomyOfNode[0] = taxIndexA[0];
						taxonomyOfNode[1] = phylogenyLevel;
						treeArr[whichPartitions][node].taxIndex[0] = taxIndexA[0];
						treeArr[whichPartitions][node].taxIndex[1] = phylogenyLevel;
						break;
					}
				}
			}
		}
	}else{
		taxonomyOfNode[0] = treeArr[whichPartitions][node].taxIndex[0];
		taxonomyOfNode[1] = treeArr[whichPartitions][node].taxIndex[1];
	}
	if(taxIndexA != NULL) free(taxIndexA);
	if(taxIndexB != NULL) free(taxIndexB);
	return taxonomyOfNode;
}
void readSeqArr(gzFile partitionsFile, int maxname, struct masterArr *master){
	char buffer[FASTA_MAXLINE];
	int i, j, m, k=0, row=0;
	char c;
	int size;
	char nodename[maxname+1];
	char *s;
	int firstIter=1;
	int index=0;
	char *save;   /* strtok_r: concurrent -J workers (see assignTaxonomyToLeavesArr) */
	while( gzgets(partitionsFile,buffer,FASTA_MAXLINE) != NULL){
		s = strtok_r(buffer,"\n",&save);
		size = strlen(s);
		if ( buffer[0] == '>'){
			if ( size > maxname ){ size = maxname; }
			for(i=1; buffer[i]!='\0' && (i-1) < maxname; i++){
				nodename[i-1]=buffer[i];
			}
			nodename[size-1]='\0';
			strcpy(master->names[index], nodename);
			index++;
		}else{
			if ( firstIter==1 ){ 
				int l=0;
				int length=0;
				for(l=0; buffer[l] != '\0'; l++){
					length++;
				}
				master->numbase=length;
				master->msa = (int**)malloc(master->numspec*sizeof(int*));
				for (i=0; i<master->numspec; i++){
					master->msa[i]=(int *)malloc(master->numbase*(sizeof(int)));
				}
				firstIter=0;
				i=0;
			}
			for( m=0; m<master->numbase; m++){
				c=tolower(buffer[m]);
				if ((c!=' ')&&(c!='\t')) {
					if (c=='a' || c=='A') master->msa[row][m] = 0;
					else if (c=='c' || c=='C') master->msa[row][m] = 1;
					else if (c=='g' || c=='G') master->msa[row][m] = 2;
					else if (c=='t' || c=='T') master->msa[row][m] = 3;
					else if (c=='n'||c=='-'||c=='~' || c=='N') master->msa[row][m] = 4;
					else{
						/* IUPAC ambiguity codes (Y,R,W,S,K,M,B,D,H,V,etc.) → treat as missing data */
						master->msa[row][m] = 4;
					}
				}
			}
			row++;
		}
	}
	if (master->numspec < 3) {printf("This is for more than two seq.s only!\n"); exit(-1);}
}
char* readNewickFile( FILE *file){
	fseek(file, 0, SEEK_END);        // Move to the end of the file
	long fileSize = ftell(file);     // Get the size of the file
	fseek(file, 0, SEEK_SET);        // Move back to the beginning
	char *buffer = malloc(fileSize + 1); // +1 for null terminator
	if (buffer == NULL) {
		fprintf(stderr, "Error: Memory allocation failed while reading Newick file.\n");
		exit(EXIT_FAILURE);
	}
	size_t bytesRead = fread(buffer, 1, fileSize, file);
	if (bytesRead != fileSize) {
		fprintf(stderr, "Error: Could not read the entire Newick file.\n");
		free(buffer);
		exit(EXIT_FAILURE);
	}
	buffer[bytesRead] = '\0';
	return buffer;
}
int *findLeavesOfMinVarArr(int node, int *leafNodeList, int size, struct masterArr *m, int local_minVarNode){
	if (node==-1){ return leafNodeList; }
	int child0 = m->tree[node].up[0];
	int child1 = m->tree[node].up[1];
	int i=0;
	int currentPos=-1;
	if ( node == local_minVarNode ){ return leafNodeList; }
	if (child0 ==-1 && child1 == -1){
		for(i=size-1;i>=0;i--){
			if (leafNodeList[i] == -1){
				currentPos = i;
			}
		}
		if (currentPos < 0 || currentPos >= size){
			fprintf(stderr, "ERROR: findLeavesOfMinVarArr overflow: node=%d, size=%d, currentPos=%d\n", node, size, currentPos);
			return leafNodeList;
		}
		leafNodeList[currentPos]=node;
		return leafNodeList;
	}
	findLeavesOfMinVarArr(child0,leafNodeList,size,m,local_minVarNode);
	findLeavesOfMinVarArr(child1,leafNodeList,size,m,local_minVarNode);
	return leafNodeList;
}
char *removeDashArr(int *sequenceWithDash,int length, char *sequenceWithoutDash){
	int i,j;
	int countDash;
	countDash=0;
	for(i=0;i<length;i++){
		if( sequenceWithDash[i] < 4){
			if ( sequenceWithDash[i]==0 ){ sequenceWithoutDash[countDash]='A'; }
				else if (sequenceWithDash[i]==1 ){ sequenceWithoutDash[countDash]='C'; }
				else if (sequenceWithDash[i]==2 ){ sequenceWithoutDash[countDash]='G'; }
				else { sequenceWithoutDash[countDash]='T'; }
			countDash++;
		}
	}
	sequenceWithoutDash[countDash]='\0';
	return sequenceWithoutDash;
}
void printPartitionsToFileArr(int *partition1,int partition1size, int *partition2,int partition2size, int *partition3, int partition3size,int whichPartitions, int partitionCount, Options opt, struct masterArr *m){
	int i=0;
	int j=0;
	char buf_fasta[BUFFER_SIZE];
	char buf_tax[BUFFER_SIZE];
	int which = partitionCount;
	char *seqWithoutDash;
	struct stat st = {0};
	if ( stat(opt.partitions_directory, &st) == -1){
		mkdir(opt.partitions_directory, 0700);
	}
	if ( opt.prefix[0] == '\0' ){
		snprintf(buf_fasta,BUFFER_SIZE,"%s/partition%d.fasta",opt.partitions_directory,which);
	}else{
		snprintf(buf_fasta,BUFFER_SIZE,"%s/%spartition%d.fasta",opt.partitions_directory,opt.prefix,which);
	}
	FILE *p1=fopen(buf_fasta,"w");
	if ( opt.prefix[0] == '\0' ){
		snprintf(buf_tax,BUFFER_SIZE,"%s/partition%d_taxonomy.txt",opt.partitions_directory,which);				
	}else{
		snprintf(buf_tax,BUFFER_SIZE,"%s/%spartition%d_taxonomy.txt",opt.partitions_directory,opt.prefix,which);
	}
	FILE *p1_tax=fopen(buf_tax,"w");
	seqWithoutDash = (char *)malloc((m->numbase+1)*sizeof(char));
	for(i=0; i<m->numbase+1; i++){
		seqWithoutDash[i]='\0';
	}
	for(i=0;i<partition1size;i++){
		fprintf(p1,">%s\n",m->names[partition1[i]-m->numspec+1]);
		seqWithoutDash = removeDashArr(m->msa[partition1[i]-m->numspec+1],m->numbase,seqWithoutDash);
		fprintf(p1,"%s\n",seqWithoutDash);
		int tidx = m->tree[partition1[i]].taxIndex[0];
		if (tidx >= 0 && tidx < m->numspec) {
			fprintf(p1_tax,"%s\t%s;%s;%s;%s;%s;%s;%s\n",m->names[partition1[i]-m->numspec+1],m->taxonomy[tidx][6],m->taxonomy[tidx][5],m->taxonomy[tidx][4],m->taxonomy[tidx][3],m->taxonomy[tidx][2],m->taxonomy[tidx][1],m->taxonomy[tidx][0]);
		} else {
			fprintf(p1_tax,"%s\t;;;;;;;\n",m->names[partition1[i]-m->numspec+1]);
		}
		for (j=0; j<m->numbase; j++){
			seqWithoutDash[j]='\0';
		}
	}
	fclose(p1);
	fclose(p1_tax);
	which = partitionCount+1;
	if ( opt.prefix[0] == '\0' ){
		snprintf(buf_fasta,BUFFER_SIZE,"%s/partition%d.fasta",opt.partitions_directory,which);				
	}else{
		snprintf(buf_fasta,BUFFER_SIZE,"%s/%spartition%d.fasta",opt.partitions_directory,opt.prefix,which);
	}
	FILE *p2=fopen(buf_fasta,"w");
	if ( opt.prefix[0] == '\0' ){
		snprintf(buf_tax,BUFFER_SIZE,"%s/partition%d_taxonomy.txt",opt.partitions_directory,which);				
	}else{
		snprintf(buf_tax,BUFFER_SIZE,"%s/%spartition%d_taxonomy.txt",opt.partitions_directory,opt.prefix,which);
	}
	FILE *p2_tax=fopen(buf_tax,"w");
	for(i=0;i<partition2size;i++){
		fprintf(p2,">%s\n",m->names[partition2[i]-m->numspec+1]);
		seqWithoutDash = removeDashArr(m->msa[partition2[i]-m->numspec+1],m->numbase,seqWithoutDash);
		fprintf(p2,"%s\n",seqWithoutDash);
		int tidx2 = m->tree[partition2[i]].taxIndex[0];
		if (tidx2 >= 0 && tidx2 < m->numspec) {
			fprintf(p2_tax,"%s\t%s;%s;%s;%s;%s;%s;%s\n",m->names[partition2[i]-m->numspec+1],m->taxonomy[tidx2][6],m->taxonomy[tidx2][5],m->taxonomy[tidx2][4],m->taxonomy[tidx2][3],m->taxonomy[tidx2][2],m->taxonomy[tidx2][1],m->taxonomy[tidx2][0]);
		} else {
			fprintf(p2_tax,"%s\t;;;;;;;\n",m->names[partition2[i]-m->numspec+1]);
		}
		for(j=0; j<m->numbase+1; j++){
			seqWithoutDash[j]='\0';
		}
	}
	fclose(p2);
	fclose(p2_tax);
	which=partitionCount+2; 
	if ( opt.prefix[0] == '\0' ){
		snprintf(buf_fasta,BUFFER_SIZE,"%s/partition%d.fasta",opt.partitions_directory,which);				
	}else{
		 snprintf(buf_fasta,BUFFER_SIZE,"%s/%spartition%d.fasta",opt.partitions_directory,opt.prefix,which);
	}
	FILE *p3=fopen(buf_fasta,"w");
	if ( opt.prefix[0] == '\0' ){
		snprintf(buf_tax,BUFFER_SIZE,"%s/partition%d_taxonomy.txt",opt.partitions_directory,which);				
	}else{
		snprintf(buf_tax,BUFFER_SIZE,"%s/%spartition%d_taxonomy.txt",opt.partitions_directory,opt.prefix,which);
	}
	FILE *p3_tax=fopen(buf_tax,"w");
	for(i=0;i<partition3size;i++){
		fprintf(p3,">%s\n",m->names[partition3[i]-m->numspec+1]);
		seqWithoutDash = removeDashArr(m->msa[partition3[i]-m->numspec+1],m->numbase,seqWithoutDash);
		fprintf(p3,"%s\n",seqWithoutDash);
		int tidx3 = m->tree[partition3[i]].taxIndex[0];
		if (tidx3 >= 0 && tidx3 < m->numspec) {
			fprintf(p3_tax,"%s\t%s;%s;%s;%s;%s;%s;%s\n",m->names[partition3[i]-m->numspec+1],m->taxonomy[tidx3][6],m->taxonomy[tidx3][5],m->taxonomy[tidx3][4],m->taxonomy[tidx3][3],m->taxonomy[tidx3][2],m->taxonomy[tidx3][1],m->taxonomy[tidx3][0]);
		} else {
			fprintf(p3_tax,"%s\t;;;;;;;\n",m->names[partition3[i]-m->numspec+1]);
		}
		for(j=0; j<m->numbase; j++){
			seqWithoutDash[j]='\0';
		}
	}
	free(seqWithoutDash);
	fclose(p3);
	fclose(p3_tax);
}
/* Below this much work (pairs * columns) the loop is under a millisecond and
   OpenMP team setup dominates. Gate on work, not on numspec: numbase spans
   314..6252 across this dataset, so an n-only threshold mis-fires by 20x. */
#define SP_MIN_PARALLEL_WORK 50000000LL

double calculateSPArr(struct masterArr *m, int legacy_sp, int max_threads){
	int i,j,k;
	int ns = m->numspec;
	int nb = m->numbase;
	int **msa = m->msa;
	/* The old code built partition[i] = numspec-1+i and then indexed
	   msa[partition[j]-numspec+1], which is exactly msa[j] -- an identity map.
	   Dropping it also drops a malloc/free of 4*numspec bytes per call, which
	   for large partitions exceeds glibc's mmap threshold and so took mmap_lock
	   for write on every one of ~68,000 calls. */
	/* Optimized loop order: for j, for k>j, for i
	   Original order (for i, for j, for k) accessed msa[j][i] and msa[k][i] with
	   stride = numbase*sizeof(int) between rows — causing O(numspec^2 * numbase)
	   scattered cache misses on large partitions (144M misses for 80K seqs).
	   New order keeps row j in L1 cache for all k at the same j level, and reads
	   row k sequentially so the hardware prefetcher can pipeline it.
	   Using long long raw accumulation avoids FP rounding and is order-independent. */
	long long raw_score = 0;
	long long numpairs = 0;

	/* Thread count. A lane already occupies 3*c threads during the tool phase,
	   and the waitpid join before the scoring loop means the two phases never
	   overlap within a lane -- but 3*c*J = 180 exceeds the 128 cores here, and
	   an integer loop realizes ~100% of its threads where the tool phase was
	   measured realizing 5%. So cap at a real per-lane share of the machine. */
	long long work = (long long)ns * (ns - 1) / 2 * nb;
	int t = 1;
	if (work >= SP_MIN_PARALLEL_WORK && max_threads > 1){
		long long by_work = work / (SP_MIN_PARALLEL_WORK / 4);
		t = (by_work < max_threads) ? (int)by_work : max_threads;
		if (t > ns) t = ns;
		if (t < 1)  t = 1;
	}

	/* schedule(dynamic,1): the nest is triangular (k=j+1), so static/guided
	   hand the heaviest leading rows to one thread as one indivisible chunk --
	   at ns=63802,t=30 that is 6.6% of the whole job, capping speedup at ~15x.
	   dynamic issues j in increasing order, i.e. heaviest-first, and the tail
	   imbalance is a single row. One atomic per j is ~19 ms at ns=63802.
	   if(t>1) rather than num_threads(1): the latter still builds a team.
	   The long long reduction is order-independent, so the result is
	   bit-identical at any thread count -- that was the point of the integer
	   accumulation noted above. */
	#pragma omp parallel for schedule(dynamic,1) if(t > 1) num_threads(t) \
	        shared(msa, ns, nb) private(i, k) reduction(+:raw_score, numpairs)
	for( j=0; j<ns; j++){
		int *row_j = msa[j];
		for( k=j+1; k<ns; k++){
			int *row_k = msa[k];
			long long pair_score = 0;
			for (i=0; i<nb; i++){
				int a = row_j[i];
				int b = row_k[i];
				/* Branchless scoring — enables auto-vectorization:
				   eq*(5-gap) - 2 + gap
				   (a==b, no gap): 1*(5-0)-2+0 =  3
				   (a!=b, no gap): 0*(5-0)-2+0 = -2
				   (a!=b, one gap):0*(5-1)-2+1 = -1
				   (a==b, gap-gap):1*(5-1)-2+1 =  3 */
				int eq  = (a == b);
				int gap = (a == 4) | (b == 4);
				pair_score += eq * (5 - gap) - 2 + gap;
			}
			raw_score += pair_score;
			numpairs += nb;
		}
	}
	/* Normalize by numpairs only: SPscore = raw_score / numpairs
	   Range: [-2, +3] where +3 = all pairs identical, -2 = all pairs mismatched.
	   Previously divided by numspec a second time (bug), which made max achievable
	   SPscore = 3/numspec — causing any partition with numspec > 3/sp_score to
	   always fail the threshold regardless of sequence similarity. */
	double SPscore = (double)raw_score / (double)numpairs;
	if (legacy_sp) SPscore = SPscore / (double)ns;
	printf("SPscore: %lf%s\n",SPscore, legacy_sp ? "" : " (corrected)");
	return SPscore;
}
void writeNewick(FILE* file, masterArr* m, int nodeIndex) {
	/* Iterative Newick writer using an explicit stack to avoid stack overflow on deep trees.
	   State machine: each frame tracks which child we're about to descend into.
	   phase 0 = entering node for first time
	   phase 1..nd = about to descend into child (phase-1); already printed children 0..phase-2 */
	typedef struct { int node; int phase; } frame_t;
	int capacity = 2 * m->numspec;
	frame_t *stack = (frame_t *)malloc(capacity * sizeof(frame_t));
	if (!stack) { fprintf(stderr, "writeNewick: malloc failed\n"); return; }
	int sp = 0;
	stack[0].node = nodeIndex;
	stack[0].phase = 0;
	while (sp >= 0) {
		frame_t *f = &stack[sp];
		node *cur = &m->tree[f->node];
		if (cur->up[0] == -1) {
			/* Leaf: print name:bl and pop */
			fprintf(file, "%s:%f", cur->name ? cur->name : "UnnamedLeaf", cur->bl);
			sp--;
		} else if (f->phase == 0) {
			/* Entering internal node: print '(' and advance to child 0 */
			fprintf(file, "(");
			f->phase = 1;
			/* Push child 0 */
			if (sp + 1 >= capacity) { capacity *= 2; stack = realloc(stack, capacity * sizeof(frame_t)); f = &stack[sp]; }
			sp++;
			stack[sp].node = cur->up[0];
			stack[sp].phase = 0;
		} else if (f->phase < cur->nd) {
			/* Returned from child (phase-1), more children remain: print ',' and push next */
			fprintf(file, ",");
			int next_child = f->phase;
			f->phase++;
			if (sp + 1 >= capacity) { capacity *= 2; stack = realloc(stack, capacity * sizeof(frame_t)); f = &stack[sp]; }
			sp++;
			stack[sp].node = cur->up[next_child];
			stack[sp].phase = 0;
		} else {
			/* All children done: print '):bl' and pop */
			fprintf(file, "):%f", cur->bl);
			sp--;
		}
	}
	free(stack);
}
void exportTreeToNewick(struct masterArr* m, const char* filename){
	FILE* file = fopen(filename, "w");
	if ( file == NULL ){
		fprintf(stderr, "Error: Cannot open file %s for writing.\n", filename);
		exit(EXIT_FAILURE);
	}
	fprintf(stderr, "  writeNewick start (root=%d, numspec=%d)\n", m->root, m->numspec); fflush(stderr);
	if (m->numspec == 0) {
		fprintf(stderr, "  writeNewick skipped (empty tree)\n"); fflush(stderr);
		fclose(file);
		return;
	}
	writeNewick(file, m, m->root);
	fprintf(stderr, "  writeNewick returned\n"); fflush(stderr);
	fprintf(file, ";\n");
	fprintf(stderr, "  semicolon written\n"); fflush(stderr);
	fclose(file);
	fprintf(stderr, "  fclose done\n"); fflush(stderr);
}
void findMinVarianceArr(int node, int size, struct masterArr *m, double *out_minVariance, int *out_minVarNode){
	if (node==-1){ return; }
	int child0 = m->tree[node].up[0];
	int child1 = m->tree[node].up[1];
	int parent = m->tree[node].down;
	int i=0;
	if ( parent == -1 ){
		findMinVarianceArr(child0,size,m,out_minVariance,out_minVarNode);
		findMinVarianceArr(child1,size,m,out_minVariance,out_minVarNode);
		return;
	}
	if (child0 == -1 ){ return; }
	if (child1 == -1 ){ return; }
	int num_children0 = m->tree[child0].nd;
	int num_children1 = m->tree[child1].nd;
	int num_ancestors = size-num_children1-num_children0;
	double mean = (double)(num_children0 + num_children1 + num_ancestors )/3;
	double variance = (double)((num_ancestors-mean)*(num_ancestors-mean) + (num_children0-mean)*(num_children0-mean) + (num_children1-mean)*(num_children1-mean))/3;
	if (*out_minVariance > variance){
		*out_minVariance = variance;
		*out_minVarNode = node;
	}
	findMinVarianceArr(child0,size,m,out_minVariance,out_minVarNode);
	findMinVarianceArr(child1,size,m,out_minVariance,out_minVarNode);
	return;
}
/* Unwrap multi-line FASTA sequences in-place (replaces gsed call) */
static void unwrap_fasta_inplace(const char *filepath){
	FILE *fp = fopen(filepath, "r");
	if (!fp){ fprintf(stderr, "unwrap_fasta_inplace: cannot open %s\n", filepath); return; }
	/* Read entire file into memory */
	fseek(fp, 0, SEEK_END);
	long fsize = ftell(fp);
	fseek(fp, 0, SEEK_SET);
	char *data = (char *)malloc(fsize + 1);
	if (!data){ fclose(fp); return; }
	fsize = fread(data, 1, fsize, fp);
	data[fsize] = '\0';
	fclose(fp);
	/* Write back with continuation lines joined */
	fp = fopen(filepath, "w");
	if (!fp){ free(data); return; }
	int in_header = 0;
	long i;
	for (i = 0; i < fsize; i++){
		if (data[i] == '>'){
			in_header = 1;
			fputc(data[i], fp);
		} else if (data[i] == '\n'){
			if (in_header){
				/* End of header line: always keep this newline */
				fputc('\n', fp);
				in_header = 0;
			} else if (i + 1 >= fsize || data[i + 1] == '>'){
				/* End of sequence or EOF: keep newline */
				fputc('\n', fp);
			}
			/* Otherwise: skip newline to join continuation sequence lines */
		} else {
			fputc(data[i], fp);
		}
	}
	fclose(fp);
	free(data);
}
/* Convert FASTA to PHYLIP format (replaces fasta2phyml.pl) */
static void fasta_to_phylip(const char *fasta_path){
	FILE *fp = fopen(fasta_path, "r");
	if (!fp){ fprintf(stderr, "fasta_to_phylip: cannot open %s\n", fasta_path); return; }
	/* Output filename: replace the file's extension with .phymlAln.
	   fasta2phyml.pl cut at the first '.' of the whole path, so an output
	   directory or -i prefix with a dot in it sent the file somewhere RAxML never looked. */
	char outpath[BUFFER_SIZE];
	strncpy(outpath, fasta_path, BUFFER_SIZE - 1);
	outpath[BUFFER_SIZE - 1] = '\0';
	char *slash = strrchr(outpath, '/');
	char *dot = strrchr(slash ? slash : outpath, '.');
	if (dot) *dot = '\0';
	strncat(outpath, ".phymlAln", BUFFER_SIZE - strlen(outpath) - 1);
	/* Read all sequences */
	int capacity = 1024;
	int nseqs = 0;
	char **names = (char **)malloc(capacity * sizeof(char *));
	char **seqs = (char **)malloc(capacity * sizeof(char *));
	int maxNameLen = 0, maxSeqLen = 0;
	char line[65536];
	char *curName = NULL;
	char *curSeq = NULL;
	int curSeqLen = 0, curSeqCap = 0;
	while (fgets(line, sizeof(line), fp)){
		int len = strlen(line);
		while (len > 0 && (line[len-1] == '\n' || line[len-1] == '\r')) line[--len] = '\0';
		if (line[0] == '>'){
			if (curName){
				if (nseqs >= capacity){ capacity *= 2; names = realloc(names, capacity * sizeof(char *)); seqs = realloc(seqs, capacity * sizeof(char *)); }
				names[nseqs] = curName;
				curSeq[curSeqLen] = '\0';
				seqs[nseqs] = curSeq;
				if (curSeqLen > maxSeqLen) maxSeqLen = curSeqLen;
				nseqs++;
			}
			int nameLen = len - 1;
			curName = (char *)malloc(nameLen + 1);
			memcpy(curName, line + 1, nameLen);
			curName[nameLen] = '\0';
			if (nameLen > maxNameLen) maxNameLen = nameLen;
			curSeqCap = 4096;
			curSeqLen = 0;
			curSeq = (char *)malloc(curSeqCap);
		} else {
			if (curSeq){
				while (curSeqLen + len + 1 > curSeqCap){ curSeqCap *= 2; curSeq = realloc(curSeq, curSeqCap); }
				memcpy(curSeq + curSeqLen, line, len);
				curSeqLen += len;
			}
		}
	}
	if (curName){
		if (nseqs >= capacity){ capacity *= 2; names = realloc(names, capacity * sizeof(char *)); seqs = realloc(seqs, capacity * sizeof(char *)); }
		names[nseqs] = curName;
		curSeq[curSeqLen] = '\0';
		seqs[nseqs] = curSeq;
		if (curSeqLen > maxSeqLen) maxSeqLen = curSeqLen;
		nseqs++;
	}
	fclose(fp);
	/* Write PHYLIP format */
	FILE *out = fopen(outpath, "w");
	if (!out){ fprintf(stderr, "fasta_to_phylip: cannot open %s for writing\n", outpath); goto cleanup; }
	fprintf(out, "  %d %d\n", nseqs, maxSeqLen);
	int i, j;
	for (i = 0; i < nseqs; i++){
		fputs(names[i], out);
		int padName = 4 + maxNameLen - (int)strlen(names[i]);
		for (j = 0; j < padName; j++) fputc(' ', out);
		fputs(seqs[i], out);
		int padSeq = maxSeqLen - (int)strlen(seqs[i]);
		for (j = 0; j < padSeq; j++) fputc('-', out);
		fputc('\n', out);
	}
	fclose(out);
cleanup:
	for (i = 0; i < nseqs; i++){ free(names[i]); free(seqs[i]); }
	free(names);
	free(seqs);
}
/* Copy a file using native C I/O (replaces system("cp ...")) */
/* An unsplit input cluster's tree: the binarised copy in the output dir when
   FastTree/VeryFastTree mode wrote one, else the input file. */
static void cluster_tree_path(char *dst, const Options *opt, const char *id){
	snprintf(dst, BUFFER_SIZE, "%s/RAxML_bestTree.%s.reroot", opt->partitions_directory, id);
	if (access(dst, F_OK) != 0)
		snprintf(dst, BUFFER_SIZE, "%s/RAxML_bestTree.%s.reroot", opt->readdir, id);
}
static void copy_file(const char *src, const char *dst){
	FILE *in = fopen(src, "rb");
	if (!in){ fprintf(stderr, "copy_file: cannot open %s\n", src); return; }
	FILE *out = fopen(dst, "wb");
	if (!out){ fclose(in); fprintf(stderr, "copy_file: cannot open %s for writing\n", dst); return; }
	char buf[8192];
	size_t n;
	while ((n = fread(buf, 1, sizeof(buf), in)) > 0){
		fwrite(buf, 1, n, out);
	}
	fclose(in);
	fclose(out);
}
/* Write dst as a gap-free copy of an aligned FASTA. Used when materialising an
 * unsplit cluster whose input dir carries only the MSA: the documented input
 * convention is {N}_MSA.fasta / {N}_taxonomy.txt / RAxML_bestTree.{N}.reroot,
 * with no raw {N}.fasta, but downstream consumers (build-tronko-db.sh step 5)
 * concatenate the raw partition{N}.fasta. */
static int degap_fasta(const char *src, const char *dst){
	FILE *in = fopen(src, "rb");
	if (!in) return 0;
	FILE *out = fopen(dst, "wb");
	if (!out){ fclose(in); return 0; }
	int c, at_header = 0, line_start = 1;
	while ((c = fgetc(in)) != EOF){
		if (line_start){ at_header = (c == '>'); line_start = 0; }
		if (c == '\n'){ line_start = 1; fputc(c, out); continue; }
		if (!at_header && (c == '-' || c == '.')) continue;
		fputc(c, out);
	}
	fclose(in);
	fclose(out);
	return 1;
}
/* Copy src to dst; if src is absent, fall back to de-gapping msa_src. */
static void copy_file_or_degap(const char *src, const char *msa_src, const char *dst){
	FILE *probe = fopen(src, "rb");
	if (probe){ fclose(probe); copy_file(src, dst); return; }
	if (!degap_fasta(msa_src, dst))
		fprintf(stderr, "copy_file_or_degap: cannot produce %s\n", dst);
}
/* Write tree_list.txt and final_partitions.txt for the final partitions, in lineage order. */
static void write_partition_lists(struct masterArr **sorted, int n_sorted, Options *opt){
	char list_path[BUFFER_SIZE];
	snprintf(list_path,BUFFER_SIZE,"%s/tree_list.txt",opt->partitions_directory);
	FILE* list_newick_files = fopen(list_path,"w");
	if ( list_newick_files == NULL ){ printf("Error opening tree_list.txt file!\n"); exit(1); }
	snprintf(list_path,BUFFER_SIZE,"%s/final_partitions.txt",opt->partitions_directory);
	FILE* fp_file = fopen(list_path,"w");
	if ( fp_file == NULL ){ printf("Error opening final_partitions.txt file!\n"); exit(1); }
	/* A top-level cluster whose FIRST split is rejected by the <4 guard in
	 * createNewRoots() never reaches printPartitionsToFileArr(), so no
	 * partition files are written for it and its data stays in opt->readdir.
	 * A non-root node in the same situation is fine: its parent's split
	 * already wrote its files. Left alone, such a cluster is absent from
	 * final_partitions.txt (its filename carries no "partition" token), so
	 * build-tronko-db.sh's step-5 FASTA concat silently drops its sequences
	 * from the reference FASTA and the BWA index. Materialise it here under
	 * a fresh partition number so it is indistinguishable from any other
	 * leaf downstream. */
	int max_partition_idx = 0;
	for (int s = 0; s < n_sorted; s++) {
		char *fn = strrchr(sorted[s]->filename, '/');
		fn = fn ? fn + 1 : sorted[s]->filename;
		char *start = strstr(fn, "partition");
		if (start) {
			int v = atoi(start + strlen("partition"));
			if (v > max_partition_idx) max_partition_idx = v;
		}
	}
	for (int s = 0; s < n_sorted; s++) {
		struct masterArr *final = sorted[s];
		{
			char dirbuf[BUFFER_SIZE];
			char *last_slash = strrchr(final->filename, '/');
			if (last_slash != NULL) {
				size_t dlen = (size_t)(last_slash - final->filename);
				if (dlen < BUFFER_SIZE) {
					memcpy(dirbuf, final->filename, dlen);
					dirbuf[dlen] = '\0';
					/* Files still in the input dir == never materialised. */
					if (strcmp(dirbuf, opt->readdir) == 0) {
						char id[BUFFER_SIZE];
						char *base = last_slash + 1;
						char *st = strstr(base, "RAxML_bestTree.");
						char *en = strstr(base, ".reroot");
						if (st != NULL && en != NULL) {
							st += strlen("RAxML_bestTree.");
							size_t ilen = (size_t)(en - st);
							if (ilen > 0 && ilen < BUFFER_SIZE) {
								memcpy(id, st, ilen);
								id[ilen] = '\0';
								int newIdx = ++max_partition_idx;
								char src[BUFFER_SIZE], dst[BUFFER_SIZE];
								printf("materialising unsplit cluster %s as partition%d\n", id, newIdx);
								{
									char msa_src[BUFFER_SIZE];
									snprintf(src,BUFFER_SIZE,"%s/%s.fasta",opt->readdir,id);
									snprintf(msa_src,BUFFER_SIZE,"%s/%s_MSA.fasta",opt->readdir,id);
									snprintf(dst,BUFFER_SIZE,"%s/partition%d.fasta",opt->partitions_directory,newIdx);
									copy_file_or_degap(src,msa_src,dst);
								}
								snprintf(src,BUFFER_SIZE,"%s/%s_MSA.fasta",opt->readdir,id);
								snprintf(dst,BUFFER_SIZE,"%s/partition%d_MSA.fasta",opt->partitions_directory,newIdx);
								copy_file(src,dst);
								snprintf(src,BUFFER_SIZE,"%s/%s_taxonomy.txt",opt->readdir,id);
								snprintf(dst,BUFFER_SIZE,"%s/partition%d_taxonomy.txt",opt->partitions_directory,newIdx);
								copy_file(src,dst);
								cluster_tree_path(src,opt,id);
								snprintf(dst,BUFFER_SIZE,"%s/RAxML_bestTree.partition%d.reroot",opt->partitions_directory,newIdx);
								copy_file(src,dst);
								/* Point tree_list.txt at the materialised copy. The
								 * line's position is unchanged, so tree indices --
								 * which are line numbers -- stay correct. */
								snprintf(final->filename,BUFFER_SIZE,"%s",dst);
							}
						}
					}
				}
			}
		}
		fprintf(list_newick_files,"%s\n",final->filename);
		/* Extract partition number from filename for final_partitions.txt */
		{
			char *fn = strrchr(final->filename, '/');
			fn = fn ? fn + 1 : final->filename;
			char *start = strstr(fn, "partition");
			if (start) {
				start += strlen("partition");
				char *end = strchr(start, '.');
				if (end) {
					fprintf(fp_file, "%.*s\n", (int)(end - start), start);
				}
			}
		}
	}
	fclose(list_newick_files);
	fclose(fp_file);
}
/* Get number of available CPU cores */
static int get_num_cores(void){
	long n = sysconf(_SC_NPROCESSORS_ONLN);
	return (n > 0) ? (int)n : 1;
}

/* ---------------------------------------------------------------------------
   External tool launching.

   These used to be fork()+execvp(). On this workload a lane process holds a
   ~16 GB resident address space (the input cluster's MSA + tree arrays), and
   fork() must copy its page tables: measured 839 ms per fork at 16 GB RSS,
   scaling linearly at ~52 ms/GB. Worse, the pthread_atfork prepare handler
   above takes spscore_mutex + mastermap_mutex around every fork(), so all
   lanes serialize on it. Measured on a real CO1 build: 3 pipeline forks per
   split x 24,694 splits x 839 ms = 17.2 h against 16.1 h wall clock -- i.e.
   serialized forking accounted for essentially the entire runtime.

   posix_spawn() uses CLONE_VM|CLONE_VFORK, so it copies no page tables
   (measured flat 0.73 ms whether RSS is 1 GB or 16 GB), and it does not run
   pthread_atfork handlers, so it also takes no global lock.
   --------------------------------------------------------------------------- */

extern char **environ;

/* environ + OMP_NUM_THREADS=n, with any inherited OMP_NUM_THREADS removed.
   We must not use setenv() here: the lane process now runs its own OpenMP
   regions (SP scoring), so mutating our own environment would resize those
   teams as a side effect. */
static char **build_tool_env(int threads){
	int n = 0, i, j = 0;
	while (environ[n]) n++;
	char **e = malloc(sizeof(char *) * (n + 2));
	if (!e) return NULL;
	for (i = 0; i < n; i++){
		if (strncmp(environ[i], "OMP_NUM_THREADS=", 16) == 0) continue;
		e[j++] = environ[i];
	}
	char *omp = malloc(32);
	if (!omp){ free(e); return NULL; }
	snprintf(omp, 32, "OMP_NUM_THREADS=%d", threads > 0 ? threads : 1);
	e[j++] = omp;
	e[j] = NULL;
	return e;
}
static void free_tool_env(char **e){
	int i;
	if (!e) return;
	for (i = 0; e[i]; i++){
		if (strncmp(e[i], "OMP_NUM_THREADS=", 16) == 0){ free(e[i]); break; }
	}
	free(e);
}

/* Spawn one tool. stdout_path != NULL redirects stdout to it; stderr always
   goes to /dev/null, matching the previous fork/dup2 behaviour.
   Returns pid, or -1 on failure. */
static pid_t spawn_tool(const char *file, char *const argv[], char *const envp[],
                        const char *stdout_path, int stdout_flags){
	posix_spawn_file_actions_t fa;
	pid_t pid = -1;
	int rc;
	posix_spawn_file_actions_init(&fa);
	if (stdout_path)
		posix_spawn_file_actions_addopen(&fa, STDOUT_FILENO, stdout_path, stdout_flags, 0666);
	posix_spawn_file_actions_addopen(&fa, STDERR_FILENO, "/dev/null", O_WRONLY, 0);
	rc = posix_spawnp(&pid, file, &fa, NULL, argv, envp);
	posix_spawn_file_actions_destroy(&fa);
	if (rc != 0){
		fprintf(stderr, "can't spawn %s: %s\n", file, strerror(rc));
		return -1;
	}
	return pid;
}

/* Path helpers so the three stages cannot disagree about a filename. */
static void partition_path(char *dst, const Options *opt, const char *suffix, int which){
	if (opt->prefix[0] == '\0')
		snprintf(dst, BUFFER_SIZE, "%s/partition%d%s", opt->partitions_directory, which, suffix);
	else
		snprintf(dst, BUFFER_SIZE, "%s/%spartition%d%s", opt->partitions_directory, opt->prefix, which, suffix);
}
static void tree_out_path(char *dst, const Options *opt, int which){
	if (opt->prefix[0] == '\0')
		snprintf(dst, BUFFER_SIZE, "%s/RAxML_bestTree.partition%d.reroot", opt->partitions_directory, which);
	else
		snprintf(dst, BUFFER_SIZE, "%s/RAxML_bestTree.%spartition%d.reroot", opt->partitions_directory, opt->prefix, which);
}

/* The tree as the tree tool wrote it, before nw_reroot. */
static void tree_unrooted_path(char *dst, const Options *opt, int which){
	snprintf(dst, BUFFER_SIZE, "%s/RAxML_bestTree.%spartition%d", opt->partitions_directory, opt->prefix, which);
}

static long count_fasta_records(const char *path, long stop_at);

/* One thread for a partition of fewer than --one-thread-below sequences (most of them),
   when -J workers run many partitions at once: on the busy build machine a multithreaded
   tool mostly waits for its own descheduled threads, and only one-thread FAMSA and
   VeryFastTree runs repeat exactly. Measured on the 18S V8f build at nice 19 beside it:
   VeryFastTree on 162 sequences 0.6 s on 1 thread, 149 s on 8; on 2,103 sequences 49 s
   against more than 10 minutes; FAMSA on 603 sequences 0.25 s against 0.83 s, and on a
   6-sequence partition one 8-thread run in 12 gave another alignment. *envp is replaced by a
   one-thread environment, which the caller frees with free_tool_env(*single_env). Returns
   the thread count to use. */
static int partition_threads(const char *fasta, const Options *opt, int t, char *const **envp, char ***single_env){
	*single_env = NULL;
	if (opt->one_thread_below <= 0 || t <= 1) return t;
	long n = count_fasta_records(fasta, opt->one_thread_below);
	if (n < 0 || n >= opt->one_thread_below) return t;
	*single_env = build_tool_env(1);
	if (!*single_env) return t;   /* out of memory: keep the thread count the env says */
	*envp = *single_env;
	return 1;
}

/* Stage 1: alignment. */
static pid_t spawn_famsa(int which, const Options *opt, int famsa_t, char *const envp[]){
	char in[BUFFER_SIZE], out[BUFFER_SIZE], tstr[32];
	char **single_env;
	partition_path(in,  opt, ".fasta",     which);
	partition_path(out, opt, "_MSA.fasta", which);
	famsa_t = partition_threads(in, opt, famsa_t, &envp, &single_env);
	snprintf(tstr, sizeof(tstr), "%d", famsa_t > 0 ? famsa_t : 1);
	char *argv[] = {"famsa", "-t", tstr, in, out, NULL};
	/* posix_spawnp has copied argv and envp into the child when it returns */
	pid_t pid = spawn_tool("famsa", argv, envp, NULL, 0);
	free_tool_env(single_env);
	return pid;
}

/* Stage 2: in-process, between alignment and tree inference. Cheap file I/O
   that used to run inside the forked pipeline child. */
static void partition_midstage(int which, const Options *opt){
	char msa[BUFFER_SIZE];
	partition_path(msa, opt, "_MSA.fasta", which);
	unwrap_fasta_inplace(msa);
	if (opt->tree_tool == TREE_RAXML) fasta_to_phylip(msa);
}

/* Records in a FASTA file (lines starting with '>'), counting no further than stop_at;
   -1 if it cannot be read. */
static long count_fasta_records(const char *path, long stop_at){
	FILE *f = fopen(path, "r");
	if (!f) return -1;
	char *line = NULL;
	size_t cap = 0;
	long n = 0;
	while (n < stop_at && getline(&line, &cap, f) != -1){
		if (line[0] == '>') n++;
	}
	free(line);
	fclose(f);
	return n;
}

/* Stage 3: tree inference. VeryFastTree/FastTree run on one thread below
   --one-thread-below sequences (partition_threads); RAxML keeps -c. */
static pid_t spawn_tree(int which, const Options *opt, int tree_t, char *const envp[]){
	char in[BUFFER_SIZE], out[BUFFER_SIZE], tstr[32], seed_str[32];

	if (opt->tree_tool == TREE_RAXML){
		/* Spawned, not system(): system() blocks, which would serialize the
		   three tree builds that previously ran concurrently in the three
		   pipeline children. It also forks a /bin/sh from a large address
		   space, which is the cost this whole change exists to remove. */
		/* -T stays 8, as main has always passed: RAxML's branch lengths shift
		   with the thread count, so scaling it would change the database. */
		char wdir[PATH_MAX + 2], name[BUFFER_SIZE], aln[BUFFER_SIZE];
		/* RAxML rejects a relative -w */
		if (!realpath(opt->partitions_directory, wdir)){
			fprintf(stderr, "Cannot resolve %s: %s\n", opt->partitions_directory, strerror(errno));
			exit(EXIT_FAILURE);
		}
		strcat(wdir, "/");
		if (opt->prefix[0] == '\0'){
			snprintf(name, BUFFER_SIZE, "partition%d", which);
			snprintf(aln,  BUFFER_SIZE, "%s/partition%d_MSA.phymlAln", opt->partitions_directory, which);
		}else{
			snprintf(name, BUFFER_SIZE, "%spartition%d", opt->prefix, which);
			snprintf(aln,  BUFFER_SIZE, "%s/%spartition%d_MSA.phymlAln", opt->partitions_directory, opt->prefix, which);
		}
		/* RAxML refuses to run over its own output files, which a -b resume
		   into a finished directory leaves behind for partitions above -b. */
		static const char *raxml_out[] = {"bestTree","info","log","parsimonyTree","result"};
		char stale[PATH_MAX + BUFFER_SIZE];
		for (int r = 0; r < 5; r++){
			snprintf(stale, sizeof(stale), "%sRAxML_%s.%s", wdir, raxml_out[r], name);
			unlink(stale);
		}
		char *argv[] = {"raxmlHPC-PTHREADS","--silent","-m","GTRGAMMA","-w",wdir,
		                "-n",name,"-p","1234","-T","8","-s",aln,NULL};
		return spawn_tool("raxmlHPC-PTHREADS", argv, envp, NULL, 0);
	}

	partition_path(in, opt, "_MSA.fasta", which);
	tree_unrooted_path(out, opt, which);
	char **single_env;
	tree_t = partition_threads(in, opt, tree_t, &envp, &single_env);
	snprintf(tstr, sizeof(tstr), "%d", tree_t > 0 ? tree_t : 1);

	char *argv[16];
	int ai = 0;
	if (opt->tree_tool == TREE_VERYFASTTREE){
		/* VeryFastTree 4.0.3 with 2+ threads segfaults, or exits 0 with a tree
		   missing sequences, on alignments with few distinct sequences: seen
		   up to 38 records, at 2 to 64 threads, on arm64 and x86, and never
		   with one thread. One thread below 10,000 sequences at any -J; it is
		   also the faster choice there (see partition_threads). */
		if (count_fasta_records(in, 10000) < 10000) snprintf(tstr, sizeof(tstr), "1");
		argv[ai++] = "VeryFastTree";
		argv[ai++] = "-threads"; argv[ai++] = tstr;
	}else{
		argv[ai++] = "FastTree";
	}
	if (opt->tree_seed != 0){
		snprintf(seed_str, sizeof(seed_str), "%d", opt->tree_seed);
		argv[ai++] = "-seed"; argv[ai++] = seed_str;
	}
	argv[ai++] = "-gtr";
	if (!opt->no_gamma) argv[ai++] = "-gamma";
	argv[ai++] = "-nt";
	argv[ai++] = "-nosupport";
	argv[ai++] = in;
	argv[ai]   = NULL;

	/* posix_spawnp has copied argv and envp into the child when it returns */
	pid_t pid = spawn_tool(argv[0], argv, envp, out, O_WRONLY | O_CREAT | O_TRUNC);
	free_tool_env(single_env);
	return pid;
}

/* Stage 4: reroot on the longest branch, whichever tool built the tree. */
static pid_t spawn_reroot(int which, const Options *opt, char *const envp[]){
	char in[BUFFER_SIZE], out[BUFFER_SIZE];
	tree_unrooted_path(in, opt, which);
	tree_out_path(out, opt, which);
	char *argv[] = {"nw_reroot", in, NULL};
	return spawn_tool("nw_reroot", argv, envp, out, O_WRONLY | O_CREAT | O_TRUNC);
}

/* Wait for one stage's tools (partitions first..first+n-1). A tool that could
   not start, or exited non-zero or on a signal, leaves an empty or partial file
   behind, so stop rather than build a database missing those sequences. */
static void wait_batch(pid_t *pids, int n, const char *tool, int first){
	int i, status;
	for (i = 0; i < n; i++){
		if (pids[i] < 0){
			fprintf(stderr, "Error: could not start %s for partition%d\n", tool, first + i);
			exit(EXIT_FAILURE);
		}
		waitpid(pids[i], &status, 0);
		if (WIFSIGNALED(status)){
			fprintf(stderr, "Error: %s killed by signal %d on partition%d\n", tool, WTERMSIG(status), first + i);
			exit(EXIT_FAILURE);
		}
		if (WEXITSTATUS(status) != 0){
			fprintf(stderr, "Error: %s exited %d on partition%d\n", tool, WEXITSTATUS(status), first + i);
			exit(EXIT_FAILURE);
		}
	}
}

/* Remove partition files using unlink (replaces system("rm ...") calls) */
static void remove_partition_files(const char *partitions_directory, const char *tempfilename){
	char path[BUFFER_SIZE];
	snprintf(path, BUFFER_SIZE, "%s/%s_MSA.fasta", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/%s_taxonomy.txt", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/RAxML_bestTree.%s", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/RAxML_bestTree.%s.reroot", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/%s_MSA.phymlAln", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/%s_MSA.phymlAln.reduced", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/RAxML_log.%s", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/RAxML_result.%s", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/RAxML_info.%s", partitions_directory, tempfilename);
	unlink(path);
	snprintf(path, BUFFER_SIZE, "%s/RAxML_parsimonyTree.%s", partitions_directory, tempfilename);
	unlink(path);
}
/* Forward declarations for functions used in createNewRoots before their definitions */
void parseNewick(struct masterArr* m, const char* newick, int max_nodename);
void makeBinary(struct masterArr* m, int max_nodename, unsigned int *seed);

/* Seed for resolvePolytomy's tie-breaking, derived from the tree itself rather than
   from the partition number. Partition numbers depend on the global free-slot scan and
   therefore on thread scheduling, which would make -J N diverge from -J 1 and break the
   runbook's independent-recompute spot-check. Hashing the Newick keeps resolution
   identical for identical input across runs, thread counts, and -b replays. */
static unsigned int polytomy_seed(const char *newick){
	unsigned int h = 2166136261u;
	const unsigned char *p = (const unsigned char *)newick;
	for (; *p; p++) h = (h ^ *p) * 16777619u;
	return h ? h : 1u;
}

void createNewRoots(int rootCount, Options *opt, int max_nodename, int max_lineTaxonomy, struct masterArr *m);

/* Step 4's splits as tasks while the -J pool runs: a partition that needs splitting goes on
   this stack instead of being split depth-first by the thread that made it, so the splits of
   a large cluster spread over every worker rather than queueing behind one (18S V8f: one
   cluster of 73,722 sequences, thousands of splits). A split reads and frees only its own
   partition (m), and everything shared is under its own mutex, as between clusters. */
typedef struct { int root; struct masterArr *m; } split_task_t;
static struct {
	int active;                 /* the pool is running: queue, do not recurse */
	pthread_mutex_t lock;       /* the stack, busy, and the pool's next cluster */
	pthread_cond_t cond;
	split_task_t *tasks;
	int ntasks, cap;
	int busy;                   /* workers running a cluster or a split */
} split_pool = { 0, PTHREAD_MUTEX_INITIALIZER, PTHREAD_COND_INITIALIZER, NULL, 0, 0, 0 };

/* Split m (partition root+1) now, or queue it for the pool. */
static void split_partition(int root, Options *opt, int max_nodename, int max_lineTaxonomy, struct masterArr *m){
	if (!split_pool.active){
		createNewRoots(root, opt, max_nodename, max_lineTaxonomy, m);
		return;
	}
	pthread_mutex_lock(&split_pool.lock);
	if (split_pool.ntasks == split_pool.cap){
		split_pool.cap = split_pool.cap ? 2 * split_pool.cap : 64;
		split_pool.tasks = realloc(split_pool.tasks, sizeof(split_task_t) * split_pool.cap);
		if (!split_pool.tasks){ fprintf(stderr, "out of memory for the split queue\n"); exit(EXIT_FAILURE); }
	}
	split_pool.tasks[split_pool.ntasks].root = root;
	split_pool.tasks[split_pool.ntasks].m = m;
	split_pool.ntasks++;
	pthread_cond_signal(&split_pool.cond);
	pthread_mutex_unlock(&split_pool.lock);
}

void createNewRoots(int rootCount, Options *opt, int max_nodename, int max_lineTaxonomy, struct masterArr *m){
	int i,j,k,count;
	char buffer[BUFFER_SIZE];
	int *leaves;
	gzFile partition;
	double local_minVariance = 99999999999999;
	int local_minVarNode = -1;
	findMinVarianceArr(m->root,m->numspec,m,&local_minVariance,&local_minVarNode);
	int *partition1 = (int *)malloc(sizeof(int)*m->tree[m->tree[local_minVarNode].up[0]].nd);
	for(i=0; i<m->tree[m->tree[local_minVarNode].up[0]].nd; i++){
		partition1[i]=-1;
	}
	int *partition2 = (int *)malloc(sizeof(int)*m->tree[m->tree[local_minVarNode].up[1]].nd);
	for(i=0; i<m->tree[m->tree[local_minVarNode].up[1]].nd; i++){
		partition2[i]=-1;
	}
	int *partition3 = (int *)malloc(sizeof(int)*(m->tree[m->root].nd-m->tree[local_minVarNode].nd));
	for(i=0; i<(m->tree[m->root].nd-m->tree[local_minVarNode].nd); i++){
		partition3[i]=-1;
	}
	partition1 = findLeavesOfMinVarArr(m->tree[local_minVarNode].up[0],partition1,m->tree[m->tree[local_minVarNode].up[0]].nd,m,local_minVarNode);
	partition2 = findLeavesOfMinVarArr(m->tree[local_minVarNode].up[1],partition2,m->tree[m->tree[local_minVarNode].up[1]].nd,m,local_minVarNode);
	partition3 = findLeavesOfMinVarArr(m->root,partition3,(m->tree[m->root].nd-m->tree[local_minVarNode].nd),m,local_minVarNode);
	int *partitionSizes = (int *)malloc(sizeof(int)*3);
	partitionSizes[0]=m->tree[m->tree[local_minVarNode].up[0]].nd;
	partitionSizes[1]=m->tree[m->tree[local_minVarNode].up[1]].nd;
	partitionSizes[2]=(m->tree[m->root].nd-m->tree[local_minVarNode].nd);
	fprintf(stderr, "  createNewRoots: partitionSizes = [%d, %d, %d], rootCount=%d\n",
		partitionSizes[0], partitionSizes[1], partitionSizes[2], rootCount);
	if ( partitionSizes[0] < 4 || partitionSizes[1] < 4 || partitionSizes[2] < 4){
		fprintf(stderr, "  createNewRoots: partition too small, returning early\n");
		pthread_mutex_lock(&spscore_mutex);
		SPscoreArr[rootCount]=1;
		pthread_mutex_unlock(&spscore_mutex);
		free(partition1); free(partition2); free(partition3); free(partitionSizes);
		return;
	}
	int partitionCount=-1;
	int freeSlots=0;
	pthread_mutex_lock(&spscore_mutex);
	for(i=MAX_NUMBEROFROOTS-1;i>=0;i--){
		if(SPscoreArr[i]==-1){
			partitionCount=i;
			freeSlots++;
		}
	}
	if (freeSlots < 3){
		pthread_mutex_unlock(&spscore_mutex);
		fprintf(stderr, "ERROR: partition slot limit reached (%d). Too many partitions for this dataset/threshold combination.\n", MAX_NUMBEROFROOTS);
		exit(EXIT_FAILURE);
	}
	SPscoreArr[partitionCount]=1;
	SPscoreArr[partitionCount+1]=1;
	SPscoreArr[partitionCount+2]=1;
	if (opt->parallel_jobs > 1){
		if (n_split_log == cap_split_log){
			cap_split_log = cap_split_log ? 2 * cap_split_log : 1024;
			split_log = realloc(split_log, sizeof(split_event_t) * cap_split_log);
		}
		split_log[n_split_log].lineage = strdup(m->lineage);
		split_log[n_split_log++].slot = partitionCount;
	}
	pthread_mutex_unlock(&spscore_mutex);
	partitionCount++;
	if (partitionCount > opt->restart){
		printPartitionsToFileArr(partition1,partitionSizes[0],partition2,partitionSizes[1],partition3,partitionSizes[2],rootCount,partitionCount,*opt,m);
	}
	for(i=0; i<m->numspec; i++){
		for(j=0; j<7; j++){
			free(m->taxonomy[i][j]);
		}
		free(m->taxonomy[i]);
		free(m->msa[i]);
		free(m->names[i]);
	}
	for(i=0; i<2*m->numspec-1; i++){
		free(m->tree[i].like);
		free(m->tree[i].posterior);
		free(m->tree[i].name);
	}
	free(m->taxonomy);
	free(m->msa);
	free(m->names);
	free(m->tree);
	free(m->filename);
	pthread_mutex_lock(&mastermap_mutex);
	hashmap_remove(&mastermap,m->index);
	pthread_mutex_unlock(&mastermap_mutex);
	char *parent_lineage = m->lineage;
	free(m);
	rootCount=partitionCount;
	int which,status;
	char buf[BUFFER_SIZE];
	/* Run all 3 partition pipelines concurrently, staged.
	   This used to fork 3 pipeline children which each forked famsa and the
	   tree tool -- 9 forks per split, each copying the page tables of a ~16 GB
	   address space, and the 3 outer ones serialized against every other lane
	   by the atfork handler. Staging the tools with posix_spawn instead keeps
	   exactly the same concurrency (3 alignments at once, then 3 tree builds
	   at once) and the same 3*c thread footprint, with zero fork() calls. */
	int total_cores = get_num_cores();
	int active_workers = (opt->parallel_jobs > 1) ? opt->parallel_jobs : 1;
	int pipeline_threads = total_cores / (3 * active_workers);
	if (pipeline_threads < 1) pipeline_threads = 1;
	int tool_t = (opt->famsa_threads > 0) ? opt->famsa_threads : pipeline_threads;
	if (tool_t < 1) tool_t = 1;
	/* SP scoring budget: a lane's tool-phase footprint is 3*tool_t, but that
	   times J overshoots the machine, so cap at this lane's share of cores. */
	int sp_threads = 3 * tool_t;
	if (sp_threads > total_cores / active_workers) sp_threads = total_cores / active_workers;
	if (sp_threads > total_cores) sp_threads = total_cores;
	if (sp_threads < 1) sp_threads = 1;
	pid_t pipeline_pids[3];
	int p;
	int do_pipeline = (rootCount > opt->restart);   /* -b resume gate, unchanged */
	if (do_pipeline){
		char **tool_env = build_tool_env(tool_t);
		/* Stage 1: align all 3 */
		for(p = 0; p < 3; p++) pipeline_pids[p] = spawn_famsa(rootCount + p, opt, tool_t, tool_env);
		wait_batch(pipeline_pids, 3, "famsa", rootCount);
		/* Stage 2: in-process unwrap (+ phylip for RAxML) */
		for(p = 0; p < 3; p++) partition_midstage(rootCount + p, opt);
		/* Stage 3: build all 3 trees */
		for(p = 0; p < 3; p++) pipeline_pids[p] = spawn_tree(rootCount + p, opt, tool_t, tool_env);
		wait_batch(pipeline_pids, 3, opt->tree_tool == TREE_RAXML ? "raxmlHPC-PTHREADS" : opt->tree_tool == TREE_VERYFASTTREE ? "VeryFastTree" : "FastTree", rootCount);
		/* Stage 4: reroot */
		for(p = 0; p < 3; p++) pipeline_pids[p] = spawn_reroot(rootCount + p, opt, tool_env);
		wait_batch(pipeline_pids, 3, "nw_reroot", rootCount);
		/* nw_reroot writes nothing, and still exits 0, for a tree whose branch lengths are all
		   zero, which FastTree and VeryFastTree give a partition of identical sequences. Such a
		   tree has no longest branch to root on: keep it as the tool wrote it. Any other tree
		   nw_reroot wrote nothing for stays empty and stops the build when it is read. */
		if (opt->tree_tool != TREE_RAXML){
			for(p = 0; p < 3; p++){
				char unrooted[BUFFER_SIZE], rerooted[BUFFER_SIZE];
				struct stat st;
				FILE *f;
				tree_unrooted_path(unrooted, opt, rootCount + p);
				tree_out_path(rerooted, opt, rootCount + p);
				if (stat(rerooted, &st) != 0 || st.st_size != 0 || (f = fopen(unrooted, "r")) == NULL) continue;
				char *newick = readNewickFile(f), *c = strchr(newick, ':');
				fclose(f);
				int all_zero = c != NULL;
				for(; all_zero && c; c = strchr(c + 1, ':')) all_zero = strtod(c + 1, NULL) == 0;
				free(newick);
				if (all_zero) rename(unrooted, rerooted);
			}
		}
		free_tool_env(tool_env);
	}
	/* Sequential loading/parsing/scoring of the 3 partitions */
	for(which=rootCount;which<rootCount+3;which++){
		if ( opt->prefix[0] == '\0' ){
			snprintf(buf,BUFFER_SIZE,"%s/partition%d_MSA.fasta",opt->partitions_directory,which);
		}else{
			snprintf(buf,BUFFER_SIZE,"%s/%spartition%d_MSA.fasta",opt->partitions_directory,opt->prefix,which);
		}
		printf("buffer: %s\n",buf);
		struct masterArr *t=malloc(sizeof(masterArr));
		t->tree = NULL;
		t->treeCapacity = 0;
		t->filename = calloc(BUFFER_SIZE, 1);
		sprintf(t->index,"%d",which-1);
		if ((partition = gzopen(buf,"r")) == NULL ){
			fprintf(stderr, "Cannot open %s: %s\n", buf, strerror(errno));
			exit(EXIT_FAILURE);
		}
		t->numspec=setNumspecArr(partition);
		gzclose(partition);
		if (t->numspec < 3){
			fprintf(stderr, "Error: partition%d has %d sequences, need at least 3\n", which, t->numspec);
			exit(EXIT_FAILURE);
		}
		t->tree=(struct node*)malloc((2*t->numspec-1)*sizeof(struct node));
		t->names=(char**)malloc(sizeof(char*)*t->numspec);
		for(i=0; i<t->numspec; i++){
			t->names[i]=(char*)malloc(sizeof(char)*(max_nodename+1));
		}
		t->msa=(int**)malloc(t->numspec*sizeof(int*));
		t->taxonomy=(char***)malloc(t->numspec*sizeof(char**));
		if ((partition = gzopen(buf,"r")) == NULL ){
			fprintf(stderr, "Cannot open %s: %s\n", buf, strerror(errno));
			exit(EXIT_FAILURE);
		}
		readSeqArr(partition,max_nodename,t);
		gzclose(partition);
		if ( opt->prefix[0] == '\0' ){
			snprintf(buf,BUFFER_SIZE,"%s/RAxML_bestTree.partition%d.reroot",opt->partitions_directory,which);
		}else{
			snprintf(buf,BUFFER_SIZE,"%s/RAxML_bestTree.%spartition%d.reroot",opt->partitions_directory,opt->prefix,which);
		}
		strcpy(t->filename,buf);
		/* Check if tree file exists and is non-empty before parsing */
		{
			FILE *_treechk = fopen(buf, "r");
			if (_treechk == NULL){
				fprintf(stderr, "Error: tree file not found for partition%d: %s\n", which, buf);
				exit(EXIT_FAILURE);
			}
			fseek(_treechk, 0, SEEK_END);
			long _treesz = ftell(_treechk);
			fclose(_treechk);
			if (_treesz < 5){
				fprintf(stderr, "Error: tree file for partition%d is %ld bytes: %s\n", which, _treesz, buf);
				exit(EXIT_FAILURE);
			}
		}
		if ( opt->tree_tool == TREE_RAXML ){
			allocateTreeArrMemory(t,max_nodename);
			comma=0;
			tip=0;
			t->root=getcladeArr_fast(buf,t,max_nodename)-1;
			t->tree[t->root].down = -1;
		}
		if ( opt->tree_tool != TREE_RAXML ){
			FILE *fasttreefile = fopen(buf,"r");
			if (fasttreefile == NULL ){
				fprintf(stderr, "Error: Could not open Newick file %s.\n", buf);
				exit(EXIT_FAILURE);
			}
			char* newick = readNewickFile(fasttreefile);
			fclose(fasttreefile);
			/* Empty or malformed tree file */
			if (newick == NULL || strlen(newick) < 3){
				fprintf(stderr, "Error: empty or malformed tree file for partition%d: %s\n", which, buf);
				exit(EXIT_FAILURE);
			}
			int msa_numspec = t->numspec;
			t->numspec = 0;
			t->numNodes = 0;
			unsigned int poly_seed = polytomy_seed(newick);
			parseNewick(t, newick, max_nodename);
			free(newick);
			/* VeryFastTree 4.0.3 with several threads can exit 0 having written a
			   tree with only some of the sequences; everything after this indexes
			   the alignment by leaf count. */
			if (t->numspec != msa_numspec){
				fprintf(stderr, "Error: tree for partition%d has %d leaves but its alignment has %d sequences: %s\n", which, t->numspec, msa_numspec, buf);
				exit(EXIT_FAILURE);
			}
			makeBinary(t,max_nodename,&poly_seed);
			exportTreeToNewick(t,buf);
			/* Free parseNewick tree and re-allocate for getcladeArr_fast */
			int idx;
			for(idx=0; idx<t->numNodes; idx++){
				free(t->tree[idx].name);
				free(t->tree[idx].like);
				free(t->tree[idx].posterior);
			}
			free(t->tree);
			t->numspec = t->numspec;  /* parseNewick set this */
			t->tree = malloc((2*t->numspec-1) * sizeof(node));
			t->treeCapacity = 2*t->numspec-1;
			t->numNodes = 2*t->numspec-1;
			allocateTreeArrMemory(t,max_nodename);
			comma=0;
			tip=0;
			t->root=getcladeArr_fast(buf,t,max_nodename)-1;
			t->tree[t->root].down = -1;
		}
		get_number_descendantsArr(t->root,t);
		int child0 = t->tree[t->root].up[0];
		int child1 = t->tree[t->root].up[1];
		t->tree[t->root].depth = 0;
		assignDepthArr(child0,child1,1,t);
		if ( opt->prefix[0] == '\0' ){
			snprintf(buf,BUFFER_SIZE,"%s/partition%d_taxonomy.txt",opt->partitions_directory,which);
		}else{
			snprintf(buf,BUFFER_SIZE,"%s/%spartition%d_taxonomy.txt",opt->partitions_directory,opt->prefix,which);
		}
		printf("buffer: %s\n",buf);
		for(j=0; j<t->numspec; j++){
			t->taxonomy[j] = (char **)calloc_check(7, sizeof(char *));
			for(k=0; k<7; k++){
				t->taxonomy[j][k] = (char *)calloc_check(max_lineTaxonomy, sizeof(char));
			}
		}
		assignTaxonomyToLeavesArr(buf,t,max_nodename,max_lineTaxonomy);
		{ int _tax_out[2]; getTaxonomyArr(t->root,t,_tax_out); }
		t->lineage = malloc(strlen(parent_lineage) + 3);
		sprintf(t->lineage, "%s.%d", parent_lineage, which - rootCount);
		pthread_mutex_lock(&mastermap_mutex);
		hashmap_put(&mastermap, t->index, t);
		pthread_mutex_unlock(&mastermap_mutex);
		double initialSPscore=-1;
		if ( opt->use_spscore==1 && opt->use_min_leaves==0){
				initialSPscore = calculateSPArr(t, opt->legacy_sp, sp_threads);
				if (initialSPscore < opt->sp_score){
					pthread_mutex_lock(&spscore_mutex);
					SPscoreArr[which-1]=0;
					pthread_mutex_unlock(&spscore_mutex);
					split_partition(which-1,opt,max_nodename,max_lineTaxonomy,t);
				}else{
					pthread_mutex_lock(&spscore_mutex);
					SPscoreArr[which-1]=1;
					pthread_mutex_unlock(&spscore_mutex);
				}
		}
		if ( opt->use_spscore==0 && opt->use_min_leaves==1  ){
			if ( t->numspec > opt->min_leaves ){
				pthread_mutex_lock(&spscore_mutex);
				SPscoreArr[which-1]=0;
				pthread_mutex_unlock(&spscore_mutex);
				split_partition(which-1,opt,max_nodename,max_lineTaxonomy,t);
			}else{
				pthread_mutex_lock(&spscore_mutex);
				SPscoreArr[which-1]=1;
				pthread_mutex_unlock(&spscore_mutex);
			}
		}
		if ( opt->use_spscore==1 && opt->use_min_leaves==1 ){
			initialSPscore = calculateSPArr(t, opt->legacy_sp, sp_threads);
			if (initialSPscore < opt->sp_score && t->numspec > opt->min_leaves){
				split_partition(which-1,opt,max_nodename,max_lineTaxonomy,t);
			}else{
				pthread_mutex_lock(&spscore_mutex);
				SPscoreArr[which-1]=1;
				pthread_mutex_unlock(&spscore_mutex);
			}
		}
	}
	free(partition1);
	free(partition2);
	free(partition3);
	free(partitionSizes);
	free(parent_lineage);
}
void populate(int* nodes, char** taxnames, int node){
	int child0 = treeArr[0][node].up[0];
	int child1 = treeArr[0][node].up[1];
	int parent = treeArr[0][node].down;
	int i,j;
	int no_add=0;
	//if ( treeArr[0][node].taxIndex[1] == 2 ){ 
		for(i=0; i<100; i++){
			//if (strcmp(taxonomyArr[0][treeArr[0][node].taxIndex[0]][treeArr[0][node].taxIndex[1]],taxnames[i])==0){
			if (strcmp(taxonomyArr[0][treeArr[0][node].taxIndex[0]][2],taxnames[i])==0){
				if ( treeArr[0][node].depth > treeArr[0][nodes[i]].depth ){
					nodes[i]=node;
				}
				no_add=1;
			}
		}
		if ( no_add == 0 ){
			for(i=0; i<100; i++){
				if ( nodes[i]==-1 ){
					break;
				}
			}
			nodes[i] = node;
			//strcpy(taxnames[i],taxonomyArr[0][treeArr[0][node].taxIndex[0]][treeArr[0][node].taxIndex[1]]);
			strcpy(taxnames[i],taxonomyArr[0][treeArr[0][node].taxIndex[0]][2]);
		}
	//}else{
		if ( child0 != -1 && child1 != -1 ){
			populate(nodes,taxnames,child0);
			populate(nodes,taxnames,child1);
		}
	//}

}
/*void printFamilySeqs(){
	int* nodes = (int*)malloc(sizeof(int)*100);
	int i, j;
	for(i=0; i<100; i++){
		nodes[i]=-1;
	}
	char** taxnames = (char**)malloc(sizeof(char*)*100);
	for(i=0; i<100; i++){
		taxnames[i]=malloc(sizeof(char)*100);
		for(j=0; j<100; j++){
			taxnames[i][j]='\0';
		}
	}
	populate(nodes,taxnames,rootArr[0]);
	for(i=0; i<100; i++){
		if ( nodes[i] == -1 ){ break; }
		char* seq = (char*)malloc(sizeof(char)*1000);
		for(j=0; j<1000; j++){
			seq[j] = '\0';
		}
		printf(">%s\n",taxnames[i]);
		getSequenceInNode(0,nodes[i],seq);
		printf("%s\n",seq);
	}
}*/
int createNode( struct masterArr* m, int max_nodename){
	int newIndex = m->numNodes++;
	if (m->numNodes > m->treeCapacity){
		/* Double capacity to amortize realloc cost and reduce pointer invalidation */
		int newCap = m->treeCapacity * 2;
		if (newCap < m->numNodes) newCap = m->numNodes;
		if (newCap < 64) newCap = 64;
		node* newTree = realloc(m->tree, newCap * sizeof(node));
		if ( newTree == NULL ){
			fprintf(stderr, "Error: Memory allocation failed in createNode().\n");
			exit(EXIT_FAILURE);
		}
		m->tree = newTree;
		m->treeCapacity = newCap;
	}
	node* newNode = &m->tree[newIndex];
	int i;
	for(i=0; i<MAX_NODE_CHILDREN; i++){
		newNode->up[i] = -1;
	}
	newNode->down = -2;
	newNode->nd = 0;
	newNode->depth = 0;
	newNode->bl = 0.0;
	newNode->name = malloc((max_nodename+1)*sizeof(char));
	memset(newNode->name, '\0', max_nodename+1);  // name is 20 bytes
	newNode->like = malloc(STATESPACE*(sizeof(double)));
	newNode->posterior = malloc(STATESPACE*(sizeof(double)));
	newNode->likenc = NULL;
	newNode->posteriornc = NULL;
	return newIndex;
}
int addChild( struct masterArr* m, int parentIndex, int childIndex){
	node* parent = &m->tree[parentIndex];
	if (parent->nd >= MAX_NODE_CHILDREN - 1) {
		/* Overflow: create intermediate node to hold half the children,
		   keeping parent degree manageable for resolvePolytomy later */
		int intermediateIndex = createNode(m, 30);
		parent = &m->tree[parentIndex]; /* refresh after potential realloc */
		node* intermediate = &m->tree[intermediateIndex];
		int half = parent->nd / 2;
		int i;
		for (i = half; i < parent->nd; i++) {
			intermediate->up[intermediate->nd] = parent->up[i];
			m->tree[parent->up[i]].down = intermediateIndex;
			intermediate->nd++;
			parent->up[i] = -1;
		}
		parent->nd = half;
		intermediate->down = parentIndex;
		parent->up[parent->nd] = intermediateIndex;
		parent->nd++;
	}
	parent = &m->tree[parentIndex];
	node* child = &m->tree[childIndex];
	parent->up[parent->nd] = childIndex;
	parent->nd++;
	child->down = parentIndex;
}
void parseNewick( struct masterArr* m, const char* newick, int max_nodename ){
	int current = -1;
	int tipIndex = 0;
	int parent = -1;
	/* Pre-allocate tree capacity: count '(' and ',' to estimate nodes.
	   Each '(' is an internal node, each ',' + 1 gives leaf count within a clade.
	   Upper bound: 2 * (commas + 1) for a binary tree. Add 50% extra for polytomy resolution. */
	{
		int est_nodes = 0;
		const char *q = newick;
		while (*q){ if (*q == '(' || *q == ',') est_nodes++; q++; }
		est_nodes = est_nodes * 3; /* generous overallocation for resolvePolytomy */
		if (est_nodes < 64) est_nodes = 64;
		if (m->tree) free(m->tree);
		m->tree = malloc(est_nodes * sizeof(node));
		m->treeCapacity = est_nodes;
		m->numNodes = 0;
	}
	const char* p = newick;
	while( *p ){
		if ( *p == '(' ){
			int newIndex = createNode(m,max_nodename);
			if ( current != -1 ){
				addChild(m, current, newIndex);
			}else{
				m->root = newIndex;
			}
			current = newIndex;
			p++;
		}else if ( *p == ')' ){
			// Close current internal node and move up
			if ( current == -1 ){
				fprintf(stderr, "Error: Mismatched parentheses in Newick string.\n");
				exit(EXIT_FAILURE);
			}
			p++;
			// After ')', there may be a node label or branch length
			const char* start = p;
			// Parse node label if present
			if (*p && strchr("():,;", *p) == NULL && *p != ':') {
				// Read node label
				while (*p && strchr("():,;", *p) == NULL && *p != ':') {
					p++;
				}
				size_t len = p - start;
				if ( len > 0 ){
					//m->tree[current].name = malloc(len + 1);
					strncpy(m->tree[current].name, start, len);
					m->tree[current].name[len] = '\0';
				}
			}
			// Check for branch length
			if (*p == ':') {
				p++;
				m->tree[current].bl = strtod(p, (char**)&p);
			}
			// Check if we're at the root (no parent)
			if ( current == m->root ){
				// At root, no parent to move up to; simply continue
				current = -1;
			}else{
				// Otherwise, move up to the parent node
				current = m->tree[current].down;
			}
		}else if ( *p == ':' ){
			p++;
			m->tree[current].bl = strtod(p, (char**)&p);
		}else if ( *p == ','){
			// Move to sibling processing
			p++;
		} else if ( *p == ';' ){
			break;
		}else{
			//Parse node name
			const char* start = p;
			while (*p && strchr("():,;", *p) == NULL) {
				p++;
			}
			size_t len = p - start;
			if ( len > 0 ){
				int newIndex = createNode(m,max_nodename);
				//m->tree[newIndex].name = malloc( len + 1);
				strncpy(m->tree[newIndex].name, start, len);
				m->tree[newIndex].name[len] = '\0';
				m->tree[newIndex].nd = 0;
				m->tree[newIndex].depth = 1;
				m->numspec++;

				// Link to the current node
				addChild(m, current, newIndex);
				current = newIndex;
			}
			// Check for branch length
			if (*p == ':') {
				p++;
				m->tree[current].bl = strtod(p, (char**)&p);
			}
			// Move back up to parent
			current = m->tree[current].down;
		}
	}
	// Ensure we finish at the root
	if ( current != -1 ){
		fprintf(stderr, "Error: Unmatched opening parenthesis in Newick string.\n");
		exit(EXIT_FAILURE);
	}
}
void resolvePolytomy(struct masterArr* m, int nodeIndex, int max_nodename, unsigned int *seed){
	while( m->tree[nodeIndex].nd > 2 ){
		node* current = &m->tree[nodeIndex];
		// Create a new internal node
		int newNodeIndex = createNode(m,max_nodename);
		current = &m->tree[nodeIndex];
		node* newNode = &m->tree[newNodeIndex];
		int nd = current->nd;
		//Randomly select two distinct children to combine
		int idx1 = rand_r(seed) % nd;
		int idx2;
		do {
			idx2 = rand_r(seed) % nd;
		}while(idx2 == idx1);

		//Get the child indices
		int childIndex1 = current->up[idx1];
		int childIndex2 = current->up[idx2];

		//Ensure idx1 and idx2 are in order to remove them correctly
		if ( idx1 > idx2 ){
			int tempIdx = idx1;
			idx1 = idx2;
			idx2 = tempIdx;

			int tempChild = childIndex1;
			childIndex1 = childIndex2;
			childIndex2 = tempChild;
		}

		// Remove the moved child from the current node's `up[]` array
		for (int i = idx1; i < current->nd - 1; i++) {
			current->up[i] = current->up[i + 1];
		}
		current->nd--;  // Decrement the number of descendants for the parent
	
		//Adjust idx2 since the array has shifted
		idx2--;
		for (int i = idx2; i < current->nd - 1; i++) {
			current->up[i] = current->up[i + 1];
		}
		current->nd--;

		// Clear the now unused slots
		current->up[current->nd] = -1;
		current->up[current->nd + 1] = -1;

		// Set the new internal node's children and parent relationships
		newNode->up[0] = childIndex1;
		newNode->up[1] = childIndex2;
		newNode->nd = 2;
		newNode->down = nodeIndex;

		// Update the moved children's parent relationships
		m->tree[childIndex1].down = newNodeIndex;
		m->tree[childIndex2].down = newNodeIndex;

		// Add the new internal node as a child of the current node
		current->up[current->nd] = newNodeIndex;
		current->nd++;  // Increment the number of descendants for the parent

		//printf("Resolving polytomy at node %d: combined children %d and %d into new internal node %d\n",nodeIndex, childIndex1, childIndex2, newNodeIndex);

		// Debugging: Print the current and newNode state
		//printf("Updated node %d: nd=%d, up={", nodeIndex, current->nd);
		//for (int i = 0; i < current->nd; i++) {
		//	printf("%d ", current->up[i]);
		//}
		//printf("}\n");
		//printf("New Node %d: nd=%d, up={%d, %d}, down=%d\n", newNodeIndex, newNode->nd, newNode->up[0], newNode->up[1], newNode->down);
	}
}
void makeBinary( struct masterArr* m, int max_nodename, unsigned int *seed){
	int i, changed;

	/* Pass 1: Suppress unifurcations (nd == 1) produced by nw_prune.
	   Repeat until none remain since splicing may create new unifurcations. */
	do {
		changed = 0;
		for(i=0; i<m->numNodes; i++){
			if (m->tree[i].nd != 1) continue;
			int child = m->tree[i].up[0];
			if (i == m->root) {
				/* Root unifurcation: promote the single child to root */
				m->tree[child].down = -1;
				m->tree[child].bl = 0.0;
				m->root = child;
				/* Mark old root inactive */
				m->tree[i].nd = 0;
				m->tree[i].up[0] = -1;
			} else {
				/* Internal unifurcation: splice out, connect parent to child */
				int parent = m->tree[i].down;
				m->tree[child].down = parent;
				m->tree[child].bl += m->tree[i].bl;
				/* Replace i with child in parent's up[] array */
				int j;
				for(j=0; j<m->tree[parent].nd; j++){
					if (m->tree[parent].up[j] == i){
						m->tree[parent].up[j] = child;
						break;
					}
				}
				/* Mark spliced node inactive */
				m->tree[i].nd = 0;
				m->tree[i].up[0] = -1;
			}
			changed = 1;
		}
	} while(changed);

	/* Pass 2: Pre-allocate tree capacity for all nodes that resolvePolytomy will create.
	   Each polytomy of degree d creates d-2 new internal nodes. */
	int extraNodes = 0;
	for(i=0; i<m->numNodes; i++){
		if (m->tree[i].nd > 2){
			extraNodes += m->tree[i].nd - 2;
		}
	}
	if (extraNodes > 0) {
		int needed = m->numNodes + extraNodes;
		if (needed > m->treeCapacity) {
			int newCap = needed + 64;
			node* newTree = realloc(m->tree, newCap * sizeof(node));
			if (newTree == NULL) {
				fprintf(stderr, "Error: Memory allocation failed in makeBinary pre-alloc.\n");
				exit(EXIT_FAILURE);
			}
			m->tree = newTree;
			m->treeCapacity = newCap;
		}
	}

	/* Pass 3: Resolve polytomies (nd > 2) */
	for(i=0; i<m->numNodes; i++){
		node* n = &m->tree[i];
		// Skip leaves and inactive nodes
		if ( n->nd <= 2 ){
			continue;
		}
		// Resolve polytomy for nodes with more than 2 children
		resolvePolytomy(m,i,max_nodename,seed);
	}
}
/* Read input cluster i, build its tree, and recursively partition it. Every variable
   it touches is either a local, a disjoint index, or read-only after parse_options —
   so it is safe to run for distinct i on concurrent threads. */
static void process_one_cluster(int i, Options *opt, partition_files *pf, int max_nodename, int max_lineTaxonomy){
	int j, k;
	char buffer[BUFFER_SIZE];
	gzFile partition;
	struct masterArr *m = malloc(sizeof(masterArr));
	m->tree = NULL;
	m->treeCapacity = 0;
	sprintf(m->index,"%d",i);
	m->lineage = strdup(m->index);
	snprintf(buffer,BUFFER_SIZE,"%s/%s",opt->readdir,pf->msa_files[i]);
	if ((partition=gzopen(buffer,"r"))==NULL){
		fprintf(stderr, "Cannot open %s: %s\n", buffer, strerror(errno));
		exit(EXIT_FAILURE);
	}
	m->numspec = setNumspecArr(partition);
	printf("m->numspec: %d\n",m->numspec);
	gzclose(partition);
	m->numNodes = 0;
	m->tree=(struct node*)malloc((2*m->numspec-1)*sizeof(struct node));
	m->msa=(int**)malloc(m->numspec*sizeof(int*));
	m->taxonomy=(char***)malloc(m->numspec*sizeof(char**));
	m->names=(char**)malloc(m->numspec*sizeof(char*));
	m->filename = calloc(BUFFER_SIZE, 1);
	for(j=0;j<m->numspec;j++){
		m->names[j]=(char*)malloc(sizeof(char)*(max_nodename+1));
	}
	if ((partition=gzopen(buffer,"r"))==NULL){
		fprintf(stderr,"Cannot open %s: %s\n", buffer, strerror(errno));
		exit(EXIT_FAILURE);
	}
	readSeqArr(partition,max_nodename,m);
	gzclose(partition);
	allocateTreeArrMemory(m,max_nodename);
	snprintf(buffer,BUFFER_SIZE,"%s/%s",opt->readdir,pf->tree_files[i]);
	strcpy(m->filename,buffer);
	if ( opt->tree_tool != TREE_RAXML ){
		FILE *tmpTree = fopen(buffer, "r");
		if (!tmpTree){ fprintf(stderr, "*** tree file could not be opened: %s\n", buffer); exit(-1); }
		char* newick = readNewickFile(tmpTree);
		fclose(tmpTree);
		int saved_numspec = m->numspec;
		m->numspec = 0;
		m->numNodes = 0;
		unsigned int poly_seed = polytomy_seed(newick);
		parseNewick(m, newick, max_nodename);
		free(newick);
		if (m->numspec != saved_numspec){
			fprintf(stderr, "Error: tree %s has %d leaves but its alignment has %d sequences\n", pf->tree_files[i], m->numspec, saved_numspec);
			exit(EXIT_FAILURE);
		}
		makeBinary(m, max_nodename, &poly_seed);
		/* Write the binarised tree to the output dir, never over the input. */
		mkdir(opt->partitions_directory, 0700);
		snprintf(buffer,BUFFER_SIZE,"%s/%s",opt->partitions_directory,pf->tree_files[i]);
		exportTreeToNewick(m, buffer);
		int idx;
		for(idx=0; idx<m->numNodes; idx++){
			free(m->tree[idx].name);
			free(m->tree[idx].like);
			free(m->tree[idx].posterior);
		}
		free(m->tree);
		m->numspec = saved_numspec;
		m->tree = malloc((2*m->numspec-1) * sizeof(node));
		m->treeCapacity = 2*m->numspec-1;
		m->numNodes = 2*m->numspec-1;
		allocateTreeArrMemory(m,max_nodename);
	}
	comma=0;
	tip=0;
	m->root=getcladeArr_fast(buffer,m,max_nodename)-1;
	m->tree[m->root].down = -1;
	get_number_descendantsArr(m->root,m);
	int child0 = m->tree[m->root].up[0];
	int child1 = m->tree[m->root].up[1];
	m->tree[m->root].depth=0;
	assignDepthArr(child0,child1,1,m);
	snprintf(buffer,BUFFER_SIZE,"%s/%s",opt->readdir,pf->tax_files[i]);
	m->taxonomy = (char ***)calloc_check(m->numspec, sizeof(char **));
	for(j=0; j<m->numspec; j++){
		m->taxonomy[j] = (char **)calloc_check(7, sizeof(char *));
		for(k=0; k<7; k++){
			m->taxonomy[j][k] = (char *)calloc_check(max_lineTaxonomy, sizeof(char));
		}
	}
	assignTaxonomyToLeavesArr(buffer,m,max_nodename,max_lineTaxonomy);
	{ int _tax_out[2]; getTaxonomyArr(m->root,m,_tax_out); }
	pthread_mutex_lock(&mastermap_mutex);
	hashmap_put(&mastermap, m->index, m);
	pthread_mutex_unlock(&mastermap_mutex);
	if ( opt->use_partitions==1 && m->numspec > opt->min_leaves ){
		pthread_mutex_lock(&spscore_mutex);
		SPscoreArr[i]=0;
		pthread_mutex_unlock(&spscore_mutex);
		createNewRoots(i,opt,max_nodename,max_lineTaxonomy,m);
	}
	free(pf->tax_files[i]);
	free(pf->msa_files[i]);
	free(pf->tree_files[i]);
}
typedef struct {
	int next_idx, partition_count;   /* next_idx under split_pool.lock */
	int *order;      /* cluster indices in dispatch order (largest first) */
	int n_order;
	Options *opt;
	partition_files *pf;
	int max_nodename, max_lineTaxonomy;
} cluster_dispatch_t;

/* A -J worker: queued splits first (the stack keeps the frontier small), then the next
   cluster; done when neither is left and no worker can queue more. */
static void *cluster_worker(void *arg){
	cluster_dispatch_t *ctx = arg;
	pthread_mutex_lock(&split_pool.lock);
	for (;;){
		if (split_pool.ntasks > 0){
			split_task_t t = split_pool.tasks[--split_pool.ntasks];
			split_pool.busy++;
			pthread_mutex_unlock(&split_pool.lock);
			createNewRoots(t.root, ctx->opt, ctx->max_nodename, ctx->max_lineTaxonomy, t.m);
			pthread_mutex_lock(&split_pool.lock);
			split_pool.busy--;
			pthread_cond_broadcast(&split_pool.cond);
		}else if (ctx->next_idx < ctx->n_order){
			int my_idx = ctx->order[ctx->next_idx++];
			split_pool.busy++;
			pthread_mutex_unlock(&split_pool.lock);
			process_one_cluster(my_idx, ctx->opt, ctx->pf, ctx->max_nodename, ctx->max_lineTaxonomy);
			pthread_mutex_lock(&split_pool.lock);
			split_pool.busy--;
			pthread_cond_broadcast(&split_pool.cond);
		}else if (split_pool.busy == 0){
			break;
		}else{
			pthread_cond_wait(&split_pool.cond, &split_pool.lock);
		}
	}
	pthread_mutex_unlock(&split_pool.lock);
	return NULL;
}

typedef struct { int idx; long size; } cluster_size_t;

static int compare_cluster_size_desc(const void *a, const void *b){
	const cluster_size_t *ca = a, *cb = b;
	if (ca->size > cb->size) return -1;
	if (ca->size < cb->size) return 1;
	return ca->idx - cb->idx;   /* stable: ties keep input order */
}

/* Build the dispatch order for the worker pool: largest cluster first.
 *
 * Cluster sizes span 6 to 182,587 sequences. Handing clusters out in index order puts
 * the biggest one near the end, where it runs alone long after the pool has drained --
 * the classic makespan blowup. Longest-processing-time-first starts it immediately and
 * packs everything else behind it, bounding the makespan near the largest cluster's own
 * runtime.
 *
 * Sequence count is the ordering key, not MSA file size. Measured on a real CO1 build,
 * cost tracks the number of partitions produced (each one costs a famsa + tree-inference
 * fork), which is proportional to sequence count -- 97% of CPU was in those forked
 * children, only 3% in the O(n^2) SP scoring the main thread does. File size is
 * n * alignment_length, and alignment length varies ~10x across clusters, so sorting by
 * bytes mis-ranks: cluster 160 is the largest file (1.2 GB / 133k seqs) but cluster 216
 * has more sequences (182k) and therefore more work.
 *
 * cluster_nseq comes free from the pre-scan loop, which already reads every MSA. */
static int *build_dispatch_order(int lo, int hi, const int *cluster_nseq, int *out_n){
	int n = hi - lo;
	*out_n = n;
	if (n <= 0) return NULL;
	int *order = malloc(sizeof(int) * n);
	cluster_size_t *cs = malloc(sizeof(cluster_size_t) * n);
	if (!order || !cs){ free(order); free(cs); return NULL; }
	int i;
	for (i = 0; i < n; i++){
		cs[i].idx  = lo + i;
		cs[i].size = (long)cluster_nseq[lo + i];
	}
	qsort(cs, n, sizeof(cluster_size_t), compare_cluster_size_desc);
	for (i = 0; i < n; i++) order[i] = cs[i].idx;
	fprintf(stderr, "dispatch order: %d clusters, largest first (cluster %d = %ld seqs)\n",
		n, order[0], cs[0].size);
	free(cs);
	return order;
}
int main(int argc, char **argv){
	Options opt;
	opt.min_leaves=0;
	opt.use_partitions=0;
	opt.use_spscore=0;
	opt.use_min_leaves=0;
	opt.sp_score = 0.05;
	opt.tree_tool=TREE_RAXML;
	opt.missing_data=1;
	opt.restart = 0;
	opt.two_step = 0;
	opt.number_of_partitions = 0;
	opt.number_of_trees = 0;
	opt.famsa_threads = 0; /* 0 = auto-detect in pipeline */
	opt.remove_unused = 0;
	opt.export_subtrees = 0;
	opt.parallel_jobs = 1;
	opt.sequential_clusters = 0;
	opt.column_gap_threshold = 1.0; /* 1.0 = no masking (impossible to exceed 100% gaps) */
	opt.legacy_sp = 1;
	opt.tree_seed = 0;
	opt.no_gamma  = 0;
	opt.one_thread_below = -1;   /* auto: 10,000 with -J > 1, else never */
	int i, j, k, numberOfTrees;
	opt.partitions_directory[0] = '\0';
	opt.readdir[0] = '\0';
	opt.prefix[0] = '\0';
	parse_options(argc, argv, &opt);
	/* One-thread partitions pay off when -J workers keep the cores busy; with -J 1 only
	   three tools run at a time and need their threads. */
	if (opt.one_thread_below < 0) opt.one_thread_below = opt.parallel_jobs > 1 ? 10000 : 0;
	/* -b reloads partition files by number, and with -J > 1 a partition gets its final
	   number only when the build ends, so a resume would load other subsets as its own */
	if (opt.restart > 0 && opt.parallel_jobs > 1){
		fprintf(stderr, "-b (resume at a partition number) needs -J 1: with -J > 1 partitions get their final numbers only when the build ends\n");
		exit(-1);
	}
	if ( opt.partitions_directory[0] == '\0' ){
		fprintf(stderr, "You must specify an output directory with -d\n");
		exit(-1);
	}
	/* Every path built from these goes into a BUFFER_SIZE buffer. */
	if (strlen(opt.partitions_directory) + strlen(opt.prefix) + 64 > BUFFER_SIZE || strlen(opt.readdir) + 64 > BUFFER_SIZE){
		fprintf(stderr, "The -d and -e paths (with the -i prefix) are too long: the limit is about %d characters\n", BUFFER_SIZE - 64);
		exit(-1);
	}
	/* Only a split used to create it, so a build where no cluster splits had nowhere to write. */
	if (mkdir(opt.partitions_directory, 0700) != 0 && errno != EEXIST){
		fprintf(stderr, "Cannot create output directory %s: %s\n", opt.partitions_directory, strerror(errno));
		exit(-1);
	}
	int max_nodename = 0;
	int max_tax_name = 0;
	int max_lineTaxonomy = 0;
	hashmap_init(&mastermap,hashmap_hash_string,strcmp);
	if (opt.number_of_trees==1 && opt.use_partitions==0){
		printf("Using a single tree... \n");
		numberOfTrees=1;
		struct masterArr *m = malloc(sizeof(masterArr));
		m->tree = malloc(sizeof(node *));
		m->treeCapacity = 0;
		int *specifications = (int*)malloc(3*sizeof(int));
		specifications[0]=0;
		specifications[1]=0;
		specifications[2]=0;
		gzFile infile;
		if (( infile = gzopen(opt.msa_file,"r")) == NULL) fprintf(stderr,"MSA file could not be opened.\n");
		setNumspec(infile,specifications);
		gzclose(infile);
		m->numspec = specifications[0];
		max_nodename = specifications[1];
		m->numbase = specifications[2];
		free(specifications);
		initlogfactorial();
		//nodeIDsArr = (char ***)malloc(sizeof(char**));
		//itoa(0,m->index,10);
		sprintf(m->index,"%d",0);
		m->lineage = strdup(m->index);
		m->tree = (struct node*)malloc((2*m->numspec-1)*sizeof(struct node));
		m->names = (char **)malloc(sizeof(char *)*m->numspec);
		for(i=0; i<m->numspec;i++) {
			m->names[i] = malloc((max_nodename+1)*sizeof(char));
		}
		//seqArr = (int ***)malloc(sizeof(int **));
		m->msa = (int **)malloc(m->numspec*sizeof(int *));
		for(i=0; i<m->numspec; i++){
			m->msa[i]=(int *)malloc(m->numbase*sizeof(int));
		}
		if (( infile = gzopen(opt.msa_file,"r")) == NULL) fprintf(stderr,"MSA file could not be opened.\n");
		readseq(infile,max_nodename,m);
		gzclose(infile);
		allocateTreeArrMemory(m,max_nodename);
		comma=0;
		tip=0;
		m->root=getcladeArr_fast(opt.tree_file,m,max_nodename)-1;
		m->tree[m->root].down = -1;
		get_number_descendantsArr(m->root,m);
		int child0 = m->tree[m->root].up[0];
		int child1 = m->tree[m->root].up[1];
		m->tree[m->root].depth=0;
		assignDepthArr(child0,child1,1,m);
		int* tax_specs = (int*)malloc(2*sizeof(int));
		tax_specs[0]=0;
		tax_specs[1]=0;
		FILE* taxfile;
		if (( taxfile = fopen(opt.taxonomy_file,"r")) == (FILE *) NULL) fprintf(stderr,"Taxonomy file could not be opened.\n");
		findMaxTaxName(taxfile,tax_specs);
		fclose(taxfile);
		max_tax_name = tax_specs[0];
		max_lineTaxonomy = tax_specs[1];
		free(tax_specs);
		m->taxonomy = (char ***)calloc_check(m->numspec, sizeof(char **));
		for(j=0; j<m->numspec; j++){
			m->taxonomy[j] = (char **)calloc_check(7, sizeof(char *));
			for(k=0; k<7; k++){
				m->taxonomy[j][k] = (char *)calloc_check(max_lineTaxonomy, sizeof(char));
			}
		}
		assignTaxonomyToLeavesArr(opt.taxonomy_file,m,max_nodename,max_tax_name);
		{ int _tax_out[2]; getTaxonomyArr(m->root,m,_tax_out); }
		m->filename = malloc(strlen(opt.tree_file)+1);
		strcpy(m->filename, opt.tree_file);
		hashmap_put(&mastermap,m->index,m);
		/*treeArr = malloc(sizeof(node*));
		treeArr[0] = m->tree;
		taxonomyArr = (char****)malloc(sizeof(char***));
		taxonomyArr[0] = m->taxonomy;
		seqArr = (int***)malloc(sizeof(int**));
		seqArr[0] = m->msa;
		numbaseArr = (int*)malloc(sizeof(int));
		numbaseArr[0] = m->numbase;
		numspecArr = (int*)malloc(sizeof(int));
		numspecArr[0] = m->numspec;
		rootArr = (int*)malloc(sizeof(int));
		rootArr[0] = m->root;*/
	}else{
		printf("Using %d trees... \n",opt.number_of_partitions);
		//treeArr = malloc(sizeof(node *)*opt.number_of_partitions);
		SPscoreArr = malloc(sizeof(int)*MAX_NUMBEROFROOTS);
		for(i=0;i<MAX_NUMBEROFROOTS;i++){
			SPscoreArr[i]=-1;
		}
		//numspecArr = (int *)malloc(sizeof(int)*opt.number_of_partitions);
		//numbaseArr = (int *)malloc(sizeof(int)*opt.number_of_partitions);
		//rootArr = (int *)malloc(sizeof(int)*opt.number_of_partitions);
		partition_files* pf = malloc(sizeof(partition_files));
		pf->tree_files = (char **)malloc(sizeof(char *)*opt.number_of_partitions);
		pf->msa_files = (char **)malloc(sizeof(char *)*opt.number_of_partitions);
		pf->tax_files = (char **)malloc(sizeof(char *)*opt.number_of_partitions);
		for (i=0; i<opt.number_of_partitions; i++){
			pf->tree_files[i] = (char *)malloc(sizeof(char)*MAXFILENAME);
			pf->msa_files[i] = (char *)malloc(sizeof(char)*MAXFILENAME);
			pf->tax_files[i] = (char *)malloc(sizeof(char)*MAXFILENAME);
		}
		readFilesInDir(opt.readdir,opt.number_of_partitions,pf);
		printf("Input files...\n");
		for (i=0; i<opt.number_of_partitions; i++){
			printf("%d : %s\n",i,pf->msa_files[i]);
			printf("%d : %s\n",i,pf->tree_files[i]);
			printf("%d : %s\n",i,pf->tax_files[i]);
		}
		int* tax_specs = (int*)malloc(2*sizeof(int));
		tax_specs[0]=0;
		tax_specs[1]=0;
		char buffer[BUFFER_SIZE];
		int* specifications = (int*)malloc(3*sizeof(int));
		specifications[0]=0;
		specifications[1]=0;
		specifications[2]=0;
		int *cluster_nseq = (int*)calloc(opt.number_of_partitions, sizeof(int));
		if (!cluster_nseq){ fprintf(stderr, "Out of memory for cluster_nseq\n"); exit(1); }
		for(i=0; i<opt.number_of_partitions; i++){
			FILE *taxfiles;
			snprintf(buffer,BUFFER_SIZE,"%s/%s",opt.readdir,pf->tax_files[i]);
			if (NULL==(taxfiles=fopen(buffer,"r"))){ puts ("Cannot open tax file!"); exit(-1); }
			findMaxTaxName(taxfiles,tax_specs);
			fclose(taxfiles);
			gzFile msafiles;
			snprintf(buffer,BUFFER_SIZE,"%s/%s",opt.readdir,pf->msa_files[i]);
			if ((msafiles=gzopen(buffer,"r"))==NULL){
				fprintf(stderr, "Cannot open %s: %s\n", buffer, strerror(errno));
				exit(EXIT_FAILURE);
			}
			/* Capture this cluster's own sequence count for -J dispatch ordering.
			   setNumspec only merges maxima into its output, so read into a scratch
			   triple and fold the maxima in by hand -- max(max) is unchanged. */
			int per_cluster[3] = {0,0,0};
			setNumspec(msafiles,per_cluster);
			cluster_nseq[i] = per_cluster[0];
			if (specifications[0] < per_cluster[0]) specifications[0] = per_cluster[0];
			if (specifications[1] < per_cluster[1]) specifications[1] = per_cluster[1];
			if (specifications[2] < per_cluster[2]) specifications[2] = per_cluster[2];
			gzclose(msafiles);
		}
		max_tax_name = tax_specs[0];
		max_lineTaxonomy = tax_specs[1];
		free(tax_specs);
		int max_numspec = specifications[0];
		max_nodename = specifications[1];
		int max_numbase = specifications[2];
		free(specifications);
		int partition_count = opt.number_of_partitions;
		for(i=0; i<partition_count; i++){
			SPscoreArr[i]=0;
		}
		//taxonomyArr = (char ****)malloc(opt.number_of_partitions*sizeof(char ***));
		//nodeIDsArr = (char ***)malloc(opt.number_of_partitions*sizeof(char**));
		//seqArr = (int ***)malloc(opt.number_of_partitions*sizeof(int **));
		/*for(i=0; i<MAX_NUMBEROFROOTS; i++){
			nodeIDsArr[i] = (char**)malloc(sizeof(char*)*max_numspec);
			seqArr[i] = (int **)malloc(max_numspec*sizeof(int*));
			for(j=0; j<max_numspec; j++){
				nodeIDsArr[i][j]=malloc(max_nodename*sizeof(char));
				seqArr[i][j]=malloc(max_numbase*sizeof(int));
				for(k=0; k<max_numbase; k++){
					nodeIDsArr[i][j][k]='\0';
					seqArr[i][j][k]=0;
				}
			}
		}*/
		int seq_bound = opt.sequential_clusters;
		if (seq_bound > partition_count) seq_bound = partition_count;
		for(i=0; i<seq_bound; i++)
			process_one_cluster(i, &opt, pf, max_nodename, max_lineTaxonomy);

		if (opt.parallel_jobs <= 1){
			for(i=seq_bound; i<partition_count; i++)
				process_one_cluster(i, &opt, pf, max_nodename, max_lineTaxonomy);
		}else{
			cluster_dispatch_t ctx;
			ctx.next_idx = 0;
			ctx.partition_count = partition_count;
			ctx.order = build_dispatch_order(seq_bound, partition_count, cluster_nseq, &ctx.n_order);
			if (ctx.order == NULL){
				/* stat/alloc failed -- fall back to plain index order, no LPT benefit */
				fprintf(stderr, "dispatch order: falling back to index order\n");
				ctx.n_order = partition_count - seq_bound;
				ctx.order = malloc(sizeof(int) * (ctx.n_order > 0 ? ctx.n_order : 1));
				for (i = 0; i < ctx.n_order; i++) ctx.order[i] = seq_bound + i;
			}
			ctx.opt = &opt;
			ctx.pf = pf;
			ctx.max_nodename = max_nodename;
			ctx.max_lineTaxonomy = max_lineTaxonomy;
			/* not capped at the cluster count: splits keep every worker busy */
			int nworkers = opt.parallel_jobs;
			if (nworkers < 1) nworkers = 1;
			pthread_t *workers = malloc(sizeof(pthread_t)*nworkers);
			int w;
			split_pool.active = 1;
			int started = 0;
			for (w=0; w<nworkers; w++){
				if (pthread_create(&workers[started], NULL, cluster_worker, &ctx) == 0) started++;
			}
			if (started == 0){
				fprintf(stderr, "could not start any -J worker thread\n");
				exit(EXIT_FAILURE);
			}
			if (started < nworkers) fprintf(stderr, "started %d of %d -J workers\n", started, nworkers);
			for (w=0; w<started; w++) pthread_join(workers[w], NULL);
			split_pool.active = 0;
			renumber_partitions(&opt);
			free(split_pool.tasks);
			split_pool.tasks = NULL;
			split_pool.cap = 0;
			free(workers);
			free(ctx.order);
		}
		free(pf->tax_files);
		free(pf->msa_files);
		free(pf->tree_files);
		free(pf);
		free(cluster_nseq);
	}
	free(SPscoreArr);
		if ( opt.two_step == 1 ){
			printf("Partitioning has finished and you've requested a two-step build ('-p') exiting...\n");
			int numberOfTrees=0;
			int key;
			struct masterArr* final;
			if ( opt.remove_unused == 1 ){
				struct dirent *de;
				DIR *dr = opendir(opt.partitions_directory);
				regex_t regex1;
				char msgbuf[100];
				int reti = regcomp(&regex1, "_MSA\\.fasta$",0);
				if (reti){
					fprintf(stderr, "Could not compile regex\n");
					exit(-1);
				}
				if (dr == NULL){
					printf("Could not open directory for reads\n");
					exit(-1);
				}
				while ((de = readdir(dr)) != NULL){
					reti = regexec(&regex1, de->d_name, 0, NULL, 0);
					if (!reti) {
						int index;
						char *tempfilename = (char*)malloc(100*sizeof(char));
						for(index=0; index<100; index++){
							tempfilename[index]='\0';
						}
						strcpy(tempfilename,de->d_name);
						for(index=strlen(tempfilename)-10; index<strlen(tempfilename); index++){
							tempfilename[index]='\0';
						}
						char* tempfilename2 = (char*)malloc(100*sizeof(char));
						for(index=0; index<100; index++){
							tempfilename2[index]='\0';
						}
						int index2=0;
						for(index=9; index<strlen(tempfilename); index++){
							tempfilename2[index2]=tempfilename[index];
							index2++;
						}
						char partition_buffer[BUFFER_SIZE];
						snprintf(partition_buffer,BUFFER_SIZE,"%s/RAxML_bestTree.%s.reroot",opt.partitions_directory,tempfilename);
						printf("%s\n",partition_buffer);
						int found = 0;
						hashmap_foreach(key,final,&mastermap){
							if ( strcmp(partition_buffer,final->filename) == 0 ){
								found = 1;
							}
						}
						if ( found == 0 ){
							printf("removing %s...\n",tempfilename);
							remove_partition_files(opt.partitions_directory, tempfilename);
						}
						free(tempfilename);
						free(tempfilename2);
					} else if ( reti != REG_NOMATCH){
						regerror(reti, &regex1, msgbuf, sizeof(msgbuf));
						fprintf(stderr, "Regex match failed: %s\n", msgbuf);
						exit(1);
					}
				}
				closedir(dr);
			}
			{
				int n_two_step = 0;
				struct masterArr **two_step_sorted = sorted_master_array(&n_two_step);
				write_partition_lists(two_step_sorted, n_two_step, &opt);
			}
			exit(0);
		}
	numberOfTrees=0;
	int key;
	struct masterArr* final;
	hashmap_foreach(key,final,&mastermap){
		numberOfTrees++;
	}
	printf("Number of trees: %d\n",numberOfTrees);
	treeArr = malloc(numberOfTrees*sizeof(node*));
	taxonomyArr = (char****)malloc(numberOfTrees*sizeof(char***));
	seqArr = (int***)malloc(numberOfTrees*sizeof(int**));
	numbaseArr = (int*)malloc(numberOfTrees*sizeof(int));
	numspecArr = (int*)malloc(numberOfTrees*sizeof(int));
	rootArr = (int*)malloc(numberOfTrees*sizeof(int));
	int n_sorted = 0;
	struct masterArr **sorted = sorted_master_array(&n_sorted);
	write_partition_lists(sorted, n_sorted, &opt);
	for (int s = 0; s < n_sorted; s++) {
		final = sorted[s];
		treeArr[s] = final->tree;
		taxonomyArr[s] = final->taxonomy;
		seqArr[s] = final->msa;
		numbaseArr[s] = final->numbase;
		numspecArr[s] = final->numspec;
		rootArr[s] = final->root;
	}
	free(sorted);

	/* Export final subtrees for ablation studies */
	if (opt.export_subtrees) {
		char export_dir[BUFFER_SIZE];
		snprintf(export_dir, BUFFER_SIZE, "%s/exported_subtrees", opt.partitions_directory);
		struct stat est = {0};
		if (stat(export_dir, &est) == -1) {
			mkdir(export_dir, 0755);
		}

		int export_idx = 0;
		struct masterArr* efinal;
		int n_export_sorted = 0;
		struct masterArr **export_sorted = sorted_master_array(&n_export_sorted);
		for (int es = 0; es < n_export_sorted; es++) {
			efinal = export_sorted[es];
			/* Derive source file paths from the partition's Newick filename on disk.
			   Example: /path/to/RAxML_bestTree.partition42.reroot
			   → MSA:      /path/to/partition42_MSA.fasta
			   → Taxonomy: /path/to/partition42_taxonomy.txt  */
			char src_dir[BUFFER_SIZE], partition_name[BUFFER_SIZE];
			strncpy(src_dir, efinal->filename, BUFFER_SIZE - 1);
			src_dir[BUFFER_SIZE - 1] = '\0';
			char *last_slash = strrchr(src_dir, '/');
			char *base = last_slash ? last_slash + 1 : src_dir;
			if (last_slash) *last_slash = '\0';
			else strcpy(src_dir, ".");
			/* Extract partition name: "RAxML_bestTree.XXXX.reroot" → "XXXX" */
			char *dot1 = strchr(base, '.');
			char *dot2 = dot1 ? strrchr(dot1 + 1, '.') : NULL;
			if (dot1 && dot2 && dot2 > dot1 + 1) {
				int len = (int)(dot2 - dot1 - 1);
				strncpy(partition_name, dot1 + 1, len);
				partition_name[len] = '\0';
			} else {
				snprintf(partition_name, BUFFER_SIZE, "%d", export_idx);
			}

			/* Copy tree file */
			char dst_tree[BUFFER_SIZE];
			snprintf(dst_tree, BUFFER_SIZE, "%s/RAxML_bestTree.%d.reroot", export_dir, export_idx);
			{
				FILE *src = fopen(efinal->filename, "r");
				FILE *dst = fopen(dst_tree, "w");
				if (src && dst) {
					char cpbuf[65536];
					size_t n;
					while ((n = fread(cpbuf, 1, sizeof(cpbuf), src)) > 0) fwrite(cpbuf, 1, n, dst);
				}
				if (src) fclose(src);
				if (dst) fclose(dst);
			}

			/* Copy MSA file */
			char src_msa[BUFFER_SIZE], dst_msa[BUFFER_SIZE];
			snprintf(src_msa, BUFFER_SIZE, "%s/%s_MSA.fasta", src_dir, partition_name);
			snprintf(dst_msa, BUFFER_SIZE, "%s/%d_MSA.fasta", export_dir, export_idx);
			{
				FILE *src = fopen(src_msa, "r");
				FILE *dst = fopen(dst_msa, "w");
				if (src && dst) {
					char cpbuf[65536];
					size_t n;
					while ((n = fread(cpbuf, 1, sizeof(cpbuf), src)) > 0) fwrite(cpbuf, 1, n, dst);
				}
				if (src) fclose(src);
				if (dst) fclose(dst);
			}

			/* Copy taxonomy file */
			char src_tax[BUFFER_SIZE], dst_tax[BUFFER_SIZE];
			snprintf(src_tax, BUFFER_SIZE, "%s/%s_taxonomy.txt", src_dir, partition_name);
			snprintf(dst_tax, BUFFER_SIZE, "%s/%d_taxonomy.txt", export_dir, export_idx);
			{
				FILE *src = fopen(src_tax, "r");
				FILE *dst = fopen(dst_tax, "w");
				if (src && dst) {
					char cpbuf[65536];
					size_t n;
					while ((n = fread(cpbuf, 1, sizeof(cpbuf), src)) > 0) fwrite(cpbuf, 1, n, dst);
				}
				if (src) fclose(src);
				if (dst) fclose(dst);
			}

			export_idx++;
		}
		free(export_sorted);
		printf("Exported %d subtrees to %s\n", export_idx, export_dir);
	}

	/* Column masking: compute per-tree, per-column gap fraction.
	   Columns exceeding opt.column_gap_threshold are masked (set to 0).
	   Default threshold is 1.0 (no masking). */
	columnMaskArr = (int**)malloc(numberOfTrees * sizeof(int*));
	{
		int totalMasked = 0, totalCols = 0;
		for (i = 0; i < numberOfTrees; i++) {
			int nb = numbaseArr[i];
			int ns = numspecArr[i];
			columnMaskArr[i] = (int*)malloc(nb * sizeof(int));
			totalCols += nb;
			for (j = 0; j < nb; j++) {
				int gaps = 0;
				for (k = 0; k < ns; k++) {
					if (seqArr[i][k][j] == 4) gaps++;
				}
				double gapFrac = (double)gaps / ns;
				columnMaskArr[i][j] = (gapFrac <= opt.column_gap_threshold) ? 1 : 0;
				if (!columnMaskArr[i][j]) totalMasked++;
			}
		}
		if (opt.column_gap_threshold < 1.0) {
			printf("Column masking: %d/%d columns masked (threshold=%.2f)\n",
				totalMasked, totalCols, opt.column_gap_threshold);
		}
	}

	/* Batched posterior computation — process trees in chunks to limit memory usage.
	   Each tree's likenc/posteriornc is independent, so we allocate, compute, write,
	   and free in batches rather than loading everything at once. */
	int BATCH_SIZE = 500;

	/* Write header section (metadata + taxonomy — no posteriors needed) */
	printf("Writing reference_tree.txt header (%d trees)...\n", numberOfTrees);
	fflush(stdout);
	FILE *refTree = printTreeFileHeader(numberOfTrees, max_nodename, max_tax_name, max_lineTaxonomy, opt);

	/* Open progress file for external monitoring */
	char progress_path[BUFFER_SIZE];
	snprintf(progress_path, BUFFER_SIZE, "%s/_progress.txt", opt.partitions_directory);
	FILE *progress_fp = fopen(progress_path, "w");

	/* Process trees in batches */
	printf("Computing and writing posteriors for %d trees in batches of %d...\n", numberOfTrees, BATCH_SIZE);
	fflush(stdout);
	int batch_start, batch_end;
	for (batch_start = 0; batch_start < numberOfTrees; batch_start += BATCH_SIZE) {
		batch_end = batch_start + BATCH_SIZE;
		if (batch_end > numberOfTrees) batch_end = numberOfTrees;

		printf("  Batch %d-%d of %d\n", batch_start + 1, batch_end, numberOfTrees);
		fflush(stdout);

		/* 1. Allocate likenc/posteriornc for this batch */
		allocatetreememory_for_nucleotide_range(batch_start, batch_end);

		/* 2. Compute posteriors (parallelized within batch) */
		#pragma omp parallel for schedule(dynamic) private(i)
		for (i = batch_start; i < batch_end; i++) {
			double local_params[10] = {0.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0};
			estimatenucparameters_Arr(local_params, i);
			getposterior_nc_Arr(local_params, i);
		}

		/* 3. Missing data adjustment (if enabled) */
		if (opt.missing_data == 1) {
			#pragma omp parallel for schedule(dynamic) private(i, j)
			for (i = batch_start; i < batch_end; i++) {
				changePP_Arr(rootArr[i], i);
				for (j = numspecArr[i]-1; j < 2*numspecArr[i]-1; j++) {
					changePP_parents_Arr(j, i);
				}
			}
		}

		/* 4. Write this batch's posteriors to file */
		printTreeFilePosteriors(refTree, batch_start, batch_end, opt);

		/* 5. Free this batch's likenc/posteriornc */
		for (i = batch_start; i < batch_end; i++) {
			freeTreePosteriorMemory(i);
		}

		if (progress_fp) {
			fseek(progress_fp, 0, SEEK_SET);
			ftruncate(fileno(progress_fp), 0);
			fprintf(progress_fp, "stage=posteriors\ntrees_total=%d\ntrees_done=%d\n", numberOfTrees, batch_end);
			fflush(progress_fp);
		}
	}

	if (progress_fp) fclose(progress_fp);
	printTreeFileFinalize(refTree, numberOfTrees, opt);
	printf("Done.\n");
	/*hashmap_foreach(key,final,&mastermap){
		for(i=0; i<final->numspec; i++){
			free(final->names[i]);
			for(j=0; j<7; j++){
				free(final->taxonomy[i][j]);
			}
			free(final->taxonomy[i]);
			free(final->msa[i]);
		}
		free(final->taxonomy);
		free(final->names);
		free(final->msa);
	}*/
	for(i=0; i<numberOfTrees; i++){
		freeTreeMemory(i);
		for(j=0; j<numspecArr[i]; j++){
			free(seqArr[i][j]);
			for(k=0; k<7; k++){
				free(taxonomyArr[i][j][k]);
			}
			free(taxonomyArr[i][j]);
		}
		free(taxonomyArr[i]);
		free(seqArr[i]);
	}
	free(treeArr);
	//hashmap_cleanup(&mastermap);
	free(taxonomyArr);
	free(seqArr);
	free(numbaseArr);
	free(numspecArr);
	free(rootArr);
}
