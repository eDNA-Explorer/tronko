#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <assert.h>
#include <pthread.h>
#include <string.h>
#include <dirent.h>
#include <regex.h>
#include <zlib.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <errno.h>
#include "needleman_wunsch.h"
#include "global.h"
#include "hashmap.h"
#include "WFA2/wavefront_align.h"

//struct hashmap map;
char*** clusters;
//char** seqNames;
//char** sequences;
pthread_mutex_t lock;
double LRVECnc[4][4], RRVECnc[4][4], RRVALnc[4], PMATnc[2][4][5];
double LRVEC[STATESPACE][STATESPACE], RRVEC[STATESPACE][STATESPACE], RRVAL[STATESPACE], PMAT1[STATESPACE][STATESPACE], PMAT2[STATESPACE][STATESPACE];
double parameters[10] = {0.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0};
int COUNT2;//counting the number of tiems the likelihood function is called.
int COUNT; //this one counts how many times the likelihood function has been called
int localnode;
double *localpi, *statevector, *UFCnc, **templike_nc;
double Logfactorial[MAXNUMBEROFINDINSPECIES];
double currentestimate[10]; //DELETEME
node** treeArr;
char** rootSeqs;
int* rootSeqLens; // OPT6: Pre-cached strlen of each rootSeqs[i]
double** distMat;
readsToAssign* readsStruct;

// Forward declarations for optimizations
double compute_JC_from_CIGAR(cigar_t* const cigar, char* seq1, char* seq2, int seq1_len, int seq2_len);
double findShortestDist_WFA_reuse(int index, char* seq, wavefront_aligner_t* wf_aligner, int seq2_len);

void setNumSeq(FILE* fasta, int* fasta_specs){
	char buffer[FASTA_MAXLINE];
	int numSeq = 0;
	int maxLine = 0;
	int maxName = 0;
	int i=0;
	int seqLength = 0;
	fasta_specs[3] = 0;
	int minSeq = 0;
	int iter = 0;
	while( fgets(buffer,FASTA_MAXLINE,fasta) != NULL ){
		if ( buffer[0] == '>' ){
			numSeq++;
			int nameLength = 0;
			for(i=0; buffer[i]!='\0'; i++){
				nameLength++;
			}
			if (nameLength > maxName ){
				maxName = nameLength;
			}
			seqLength=0;
		}else{
			for(i=0; buffer[i]!='\0'; i++){
				seqLength++;
			}
			if ( seqLength > maxLine ){
				maxLine = seqLength;
			}
			if ( seqLength < minSeq ){
				minSeq = seqLength;
			}
			if ( iter == 0 ){
				minSeq = seqLength;
				iter = 1;
			}
		}
	}
	fasta_specs[0] = numSeq; //set number of sequences
	fasta_specs[1] = maxLine; //set maxline
	fasta_specs[2] = maxName; //set max name length
	fasta_specs[3] = minSeq; // set min sequence length
}

/*void allocateMemForArr(int* fasta_specs, char** seqNames, char** sequences){
	int i;
	seqNames = (char **)malloc(fasta_specs[0]*sizeof(char *));
	sequences = (char **)malloc(fasta_specs[0]*sizeof(char *));
	for(i=0; i<fasta_specs[0]; i++){
		seqNames[i]=(char *)malloc(fasta_specs[2]*sizeof(char));
		sequences[i]=(char *)malloc(fasta_specs[1]*sizeof(char));
	}
}*/
void printtreerecurse(int node, FILE* outfile,  int whichTree){
	int i;
	if (treeArr[whichTree][node].up[0]==-1){
		fprintf(outfile,"%s",treeArr[whichTree][node].name);
		fprintf(outfile,":%lf", treeArr[whichTree][node].bl);
	}else{
		fprintf(outfile,"(");
		printtreerecurse(treeArr[whichTree][node].up[0],outfile,whichTree);
		fprintf(outfile,",");
		printtreerecurse(treeArr[whichTree][node].up[1],outfile,whichTree);
		fprintf(outfile,")");
		if (treeArr[whichTree][node].down != -1){
			fprintf(outfile,":%lf", treeArr[whichTree][node].bl);
		}
	}
}
void printtree_newick(int node,int whichTree, FILE* outfile){
	printtreerecurse(node,outfile,whichTree);
	fprintf(outfile,";\n");
	fclose(outfile);
}
void assignDepth(node** tree, int node0, int node1, int depth, int whichTree){
	if( node0 != -1 && node1 != -1){
		tree[whichTree][node0].depth = depth;
		tree[whichTree][node1].depth = depth;
		assignDepth(tree,tree[whichTree][node0].up[0], tree[whichTree][node0].up[1],depth+1, whichTree);
		assignDepth(tree,tree[whichTree][node1].up[0], tree[whichTree][node1].up[1],depth+1, whichTree);
	}
}
void readInFasta(FILE* fasta, char** seqNames, char** sequences){
	char buffer[FASTA_MAXLINE];
	int i=0;
	int j=0;
	while( fgets(buffer,FASTA_MAXLINE,fasta) != NULL ){
		if ( buffer[0] == '>' ){
			for(j=1;buffer[j]!='\n';j++){
				seqNames[i][j-1]=buffer[j];
			}
			seqNames[i][j-1]='\0';
		}else{
			//for(j=0; j<100; j++){
			for(j=0;buffer[j]!='\n';j++){
				sequences[i][j]=buffer[j];
			}
			sequences[i][j]='\0';
			//hashmap_put(&map,seqNames[i],sequences[i]);
			i++;
		}
	}
}
/*int readInFastaToAssign(FILE* fasta, char** seqNames, char** sequences, struct hashmap mapToAssign){
	char buffer[FASTA_MAXLINE];
	int i=0;
	int j=0;
	while( fgets(buffer,FASTA_MAXLINE,fasta) != NULL ){
		if ( buffer[0] == '>' ){
			for(j=1;buffer[j]!='\n';j++){
				seqNames[i][j-1]=buffer[j];
			}
			seqNames[i][j-1]='\0';
		}else{
			char sequence[FASTA_MAXLINE];
			for(j=0;buffer[j]!='\n';j++){
				sequence[j]=buffer[j];
			}
			sequence[j-1]='\0';
			strcpy(sequences[i],sequence);
			hashmap_put(&mapToAssign,seqNames[i],sequence);
			i++;
		}
	}
	return i;
}*/
void readInClusterSeqs(char** filesForReading, int number_of_clusters){
	char buffer[FASTA_MAXLINE];
	int i=0;
	int j=0;
	FILE *fasta;
	for(i=0; i<number_of_clusters; i++){
		int k=0;
		if (( fasta= fopen(filesForReading[i],"r")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
		while( fgets(buffer,FASTA_MAXLINE,fasta) != NULL ){
			if ( buffer[0] == '>' ){
				for(j=1;buffer[j]!='\n';j++){
					clusters[i][k][j-1]=buffer[j];
				}
				clusters[i][k][j-1]='\0';
			}else{
				char sequences[FASTA_MAXLINE];
				for(j=0;buffer[j]!='\n';j++){
					sequences[j]=buffer[j];
				}
				sequences[j-1]='\0';
				//hashmap_put(&map,clusters[i][k],sequences);
				k++;
			}
		}
	}
}
int generateRandom(int numSeq){
	int i;
	int num = (rand() % (numSeq+1));
	return num;
}

void print_distance_matrix(double** distMat, int whichCluster, int clusterSize){
	int i,j;
	for(i=0; i<clusterSize; i++){
		printf("row %i %s\t",i,clusters[whichCluster][i]);
		for(j=0; j<clusterSize; j++){
			printf("%lf\t",distMat[i][j]);
		}
		printf("\n");
	}
}
int populate_DATA(char* query1, char* query2, int** DATA, int alignment_length, int* mult){
	
	int i;
	//printf("query1: %s\n",query1);
	for(i=0; i<alignment_length; i++){
		//printf("%d %c",i,query1[i]);
		if (query1[i] == 'a' || query1[i] == 'A'){
			DATA[0][i]=0;
		}else if ( query1[i] == 'c' || query1[i] == 'C'){
			DATA[0][i]=1;
		}else if ( query1[i] == 'g' || query1[i] == 'G'){
			DATA[0][i]=2;
		}else if ( query1[i] == 't' || query1[i] == 'u' || query1[i] == 'T' || query1[i] == 'U'){
			DATA[0][i]=3;
		}else if ( query1[i] == 'n' || query1[i] == '-' || query1[i] == 'N'
			|| query1[i] == 'R' || query1[i] == 'r'
			|| query1[i] == 'Y' || query1[i] == 'y'
			|| query1[i] == 'S' || query1[i] == 's'
			|| query1[i] == 'W' || query1[i] == 'w'
			|| query1[i] == 'K' || query1[i] == 'k'
			|| query1[i] == 'M' || query1[i] == 'm'
			|| query1[i] == 'B' || query1[i] == 'b'
			|| query1[i] == 'D' || query1[i] == 'd'
			|| query1[i] == 'H' || query1[i] == 'h'
			|| query1[i] == 'V' || query1[i] == 'v'){
			DATA[0][i]=-1;
		}else if ( query1[i] == '\n'){
		}else{
			printf("\nBAD BASE in sequence 1 base %i: %c\n",i,query1[i]);  exit(-1);
		}
	}
	//printf("query2: %s\n",query2);
	for(i=0; i<alignment_length; i++){
		if (query2[i] == 'a' || query2[i] == 'A'){
			DATA[1][i]=0;
		}else if ( query2[i] == 'c' || query2[i] == 'C'){
			DATA[1][i]=1;
		}else if ( query2[i] == 'g' || query2[i] == 'G'){
			DATA[1][i]=2;
		}else if ( query2[i] == 't' || query2[i] == 'u' || query2[i] == 'T' || query2[i] == 'U'){
			DATA[1][i]=3;
		}else if ( query2[i] == 'n' || query2[i] == '-' || query2[i] == 'N'
			|| query2[i] == 'R' || query2[i] == 'r'
			|| query2[i] == 'Y' || query2[i] == 'y'
			|| query2[i] == 'S' || query2[i] == 's'
			|| query2[i] == 'W' || query2[i] == 'w'
			|| query2[i] == 'K' || query2[i] == 'k'
			|| query2[i] == 'M' || query2[i] == 'm'
			|| query2[i] == 'B' || query2[i] == 'b'
			|| query2[i] == 'D' || query2[i] == 'd'
			|| query2[i] == 'H' || query2[i] == 'h'
			|| query2[i] == 'V' || query2[i] == 'v'){
			DATA[1][i]=-1;
		}else if (query2[i] == '\n'){
		}else{
			printf("\nBAD BASE in sequence 2 base %i: %c\n",i,query2[i]);  exit(-1);
		}
	}
	alignment_length = sortseq(alignment_length, 2, DATA, mult);
	/*for(i=0; i<alignment_length; i++){
		printf("%d",DATA[0][i]);
	}
	printf("\n");
	for(i=0; i<alignment_length; i++){
		printf("%d",DATA[1][i]);
	}
	printf("\n");*/
	return alignment_length;
}
double Get_dist_JC_avg(int alignment_length, int** DATA, int* mult){
	int i;
	double rawd, dmax;
	int numdiff, numrealsites;
	numdiff=0;
	numrealsites=0;
	double distance=0;
	dmax = 0.75*(1.0 - exp(-4.0*DISTMAX/3.0)); //precalculate instead
	for( i=0; i<alignment_length; i++){
		if (DATA[0][i]> -1 && DATA[1][i] > -1){
			numrealsites=numrealsites+mult[i];
			if (DATA[0][i]!=DATA[1][i]){
				numdiff=numdiff+mult[i];
			}
		}
	}
	if (numrealsites < 5) {
		printf("Wacky distance in function 'Get_dist_JC' between sequence"); return 1;}
	if (numdiff==0) {
		distance=0.0;
		return distance;
	}else{
		if (numdiff == 0) {
			distance=0.0;
			return distance;
		}else{
			rawd = (double)numdiff/(double)numrealsites;
			if (rawd >= dmax){
				distance=DISTMAX;
				return distance;
			}else{
				distance=- 0.75*log(1.0 -4.0*rawd/3.0);
				return distance;
			}
		}
	}
}
void Get_dist_JC(int alignment_length, double **M, int** DATA, int* mult, int index1, int index2){
	int i;
	double rawd, dmax;
	int numdiff, numrealsites;
	numdiff=0;
	numrealsites=0;
	dmax = 0.75*(1.0 - exp(-4.0*DISTMAX/3.0)); //precalculate instead
	for( i=0; i<alignment_length; i++){
		if (DATA[0][i]> -1 && DATA[1][i] > -1){
			numrealsites=numrealsites+mult[i];
			if (DATA[0][i]!=DATA[1][i]){
				numdiff=numdiff+mult[i];
			}
		}
	}
	//if (numrealsites < 1) {printf("Wacky distance in function 'Get_dist_JC' between sequence %i and %i\n",index1,index2); exit(-1);}
	if (numrealsites < 5) {
		printf("Wacky distance in function 'Get_dist_JC' between sequence %i and %i\n",index1,index2); M[index1][index2]=1; return;}
	if (numdiff==0) {
		M[index1][index2] = 0.0;
	}else{
		if (numdiff == 0) {
			M[index1][index2] = 0.0;
		}else{
			rawd = (double)numdiff/(double)numrealsites;
			if (rawd >= dmax) M[index1][index2] = DISTMAX; //printf("upper bound hit on distances in Get_dist_JC (%i %i)\n",numdiff,numrealsites);}'
			else M[index1][index2]= - 0.75*log(1.0 -4.0*rawd/3.0);
			//printf("distMat [%d,%d]= %lf\n",index1,index2,M[index1][index2]);
		}
	}
}
void elimfrom(int site, int alignment_length, int number_of_sequences, int **seq){
	int i,j;
	for(i=0; i<number_of_sequences; i++){
		for(j=site;j<alignment_length-1;j++){
			seq[i][j] = seq[i][j+1];
		}
	}
}
int sortseq(int alignment_length, int number_of_sequences, int** seq, int* mult){
	int i,j;
	for(i=0; i<alignment_length; i++){
		mult[i]=1;
	}
	for(i=0; i<alignment_length; i++){
		for(j=i+1; j<alignment_length; j++){
			if(seqid(i,j,number_of_sequences,seq)==1){
				elimfrom(j,alignment_length,number_of_sequences,seq);
				j--;
				alignment_length--;
				mult[i]++;
			}
		}
	}
	return alignment_length;
}
int seqid(int i, int j, int number_of_sequences, int** seq){
	int n;
	for(n=0; n<number_of_sequences; n++){
		if( seq[n][i] != seq[n][j]){
			return 0;
		}
	}
	return 1;
}
void updateChooseK(int* chooseK, int index, int clusterSize){
	int i;
	int tmp[clusterSize];
	for(i=0; i<clusterSize; i++){
		tmp[i] = chooseK[i];
	}
	for(i=0; i<clusterSize-1; i++){
		if ( i>=index ){
			chooseK[i]=tmp[i+1];
		}
	}
}
//this algorithm takes an nxn upper triangular matrix and converts it to an (n-1)x(n-1)
//upper triangular matrix by deleting row k and column k
void updatematrix(double **matrix, int k, int n){
	int i,j;
	for (i=0; i<n-1; i++){
		for (j=i+1; j<n-1; j++){
			if (i>=k && j>=k){
				matrix[i][j]=matrix[i+1][j+1];
			}else if (i>=k) {
				matrix[i][j]=matrix[i+1][j];
			}else if (j>=k) {
				matrix[i][j]=matrix[i][j+1];
			}
		}
	}
}
int NJ(node** tree, double** distMat,int clusterSize,int whichTree, int whichTree2){
	double *r, minval, D, u1;
	int child1, child2, i, j, n, min, pair[2], newnode, *nodenum;
	r = malloc(clusterSize*(sizeof(double)));
	nodenum = malloc(clusterSize*(sizeof(int)));
	n=clusterSize;
	int* index = (int *)malloc(clusterSize*sizeof(int));
	for(i=0; i<clusterSize; i++){
		nodenum[i]=i;
		tree[whichTree][i].up[0]=tree[whichTree][i].up[1]=-1;
		index[i]=i;
	}
	//recurse until tree is found
	do{
		for (i=0; i<n; i++){
			r[i]=0;
			for (j=0; j<i; j++){
				r[i] = r[i] + distMat[j][i];
			}
			for (j=i+1; j<n; j++){
				r[i] = r[i] + distMat[i][j];
			}
			r[i] = r[i]/(double)(n-2);
		}
		//find minival value of D
		minval = DISTMAX;
		for (i=0; i<n; i++){
			for (j=i+1; j<n; j++){
				if ((D=distMat[i][j] -(r[i]+r[j])) < minval){
					minval=D;
					pair[0]=i;
					pair[1]=j;
				}
			}
		}
		if (minval==DISTMAX) {
			printf("error in 'NJ' (%lf, %i)",minval,n); exit(-1);
		}
		newnode=2*clusterSize-n;
		child1 = nodenum[pair[0]];
		child2 = nodenum[pair[1]];
		tree[whichTree][newnode].up[0]=child1;
		tree[whichTree][newnode].up[1]=child2;
		tree[whichTree][child1].down=newnode;
		tree[whichTree][child2].down=newnode;
		if (tree[whichTree][child1].up[0]==-1){
			strcpy(tree[whichTree][child1].name,clusters[whichTree2][index[pair[0]]]);
		}
		if (tree[whichTree][child2].up[1]==-1){
			strcpy(tree[whichTree][child2].name,clusters[whichTree2][index[pair[1]]]);
		}
		// HERE WE DISALLOW NEGATIVE BRANCHLENGTHS!  IS THIS THE BEST THING TO DO?
		tree[whichTree][child2].distance = distMat[pair[0]][pair[1]];
		if ((u1 = (distMat[pair[0]][pair[1]] +r[pair[0]]-r[pair[1]])/2.0) < MINBL){
			tree[whichTree][child1].bl = MINBL;
		}else{
			tree[whichTree][child1].bl = u1;
		}
		if ((tree[whichTree][child2].bl = distMat[pair[0]][pair[1]]-u1) < MINBL)/*(DM[pair[0]][pair[1]] +r[pair[1]]-r[pair[0]])/2.0;*/{
			tree[whichTree][child2].bl = MINBL;
			tree[whichTree][child2].distance = distMat[pair[0]][pair[1]];
		}
		for (i=0; i<n; i++){
			if (i != pair[0] && i != pair[1]){
				if (i<pair[0]) {
					distMat[i][n] = (distMat[i][pair[0]]+distMat[i][pair[1]] - distMat[pair[0]][pair[1]])/2.0;
				}else if (i<pair[1]){
					distMat[i][n] = (distMat[pair[0]][i]+distMat[i][pair[1]] - distMat[pair[0]][pair[1]])/2.0;
				}else{
					distMat[i][n] = (distMat[pair[0]][i]+distMat[pair[1]][i] - distMat[pair[0]][pair[1]])/2.0;
				}
			}
		}
		for (i=pair[0]; i<pair[1]-1;i++){
			nodenum[i]=nodenum[i+1];
		}
		for (i=pair[1]-1; i<n-2;i++){
			nodenum[i]=nodenum[i+2];
		}
		nodenum[n-2]=newnode;
		updatematrix(distMat, pair[1], n+1);
		updatematrix(distMat, pair[0], n);
		updateChooseK(index, pair[1], clusterSize);
		updateChooseK(index, pair[0], clusterSize);
		n--;
	} while (n>2);
	if (clusterSize>2){
	newnode=2*clusterSize-2;
	child1 = nodenum[0];
	child2 = nodenum[1];
	tree[whichTree][newnode].up[0]=child1;
	tree[whichTree][newnode].up[1]=child2;
	tree[whichTree][newnode].down=-1;
	tree[whichTree][newnode].bl=-1.0;
	tree[whichTree][child1].down=newnode;
	tree[whichTree][child2].down=newnode;
	if (tree[whichTree][child1].up[0]==-1 ){
		strcpy(tree[whichTree][child1].name,clusters[whichTree2][index[0]]);
	}
	if (tree[whichTree][child2].up[0]==-1 /*&& strcmp(tree[whichTree][child2].name,"internal")==0*/){
		strcpy(tree[whichTree][child1].name,clusters[whichTree2][index[0]]);
	}	
	if (distMat[0][1] > MINBL*2.0)  // HERE WE DISALLOW NEGATIVE BRANCHLENGTHS!  IS THIS THE BEST THING TO DO?
		tree[whichTree][child1].bl = tree[whichTree][child2].bl = distMat[0][1]/2.0;
	else tree[whichTree][child1].bl = tree[whichTree][child2].bl = MINBL;
	//for (i=0; i<opt.number_of_kseqs+1; i++){
	//	free(distMat[i]);
	//}
	//free(distMat);
	}
	free(nodenum);
	free(r);
	free(index);
	return(newnode);
}
void printtree(node** tree, int whichTree, int clusterSize){
	int i;
	for(i=0; i<2*clusterSize-1; i++){
		printf("%i: up: %i %i, down: %i, bl: %f, depth: %d, distanceFR: %lf, clusternumber: %d, nd: %d\n",i,tree[whichTree][i].up[0],tree[whichTree][i].up[1],tree[whichTree][i].down,tree[whichTree][i].bl/*totsites*/,tree[whichTree][i].depth,tree[whichTree][i].distanceFromRoot,tree[whichTree][i].clusterNumber,tree[whichTree][i].nd);
	}
}
/* Paired struct for qsort-based descending sort of branch lengths with indices */
typedef struct { double bl; int idx; } bl_idx_pair;
static int cmp_bl_desc(const void *a, const void *b){
	double da = ((const bl_idx_pair *)a)->bl;
	double db = ((const bl_idx_pair *)b)->bl;
	return (db > da) - (db < da); /* descending */
}
void sortArray(double* branchLengths, int* indexArray, int kseqs){
	int i;
	int n = 2*kseqs-1;
	bl_idx_pair *pairs = (bl_idx_pair *)malloc(n * sizeof(bl_idx_pair));
	for(i=0; i<n; i++){
		pairs[i].bl = branchLengths[i];
		pairs[i].idx = i;
	}
	qsort(pairs, n, sizeof(bl_idx_pair), cmp_bl_desc);
	for(i=0; i<n; i++){
		branchLengths[i] = pairs[i].bl;
		indexArray[i] = pairs[i].idx;
	}
	free(pairs);
}
int get_number_descendants(node** tree, int node, int whichTree){
	if (tree[whichTree][node].up[0]==-1)  return (tree[whichTree][node].nd=1);
	else return (tree[whichTree][node].nd=(get_number_descendants(tree,tree[whichTree][node].up[0],whichTree)+get_number_descendants(tree,tree[whichTree][node].up[1],whichTree)));
}
void printdescendants(node** tree, int node, int clusterNumber, int whichTree, int kseqs){
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	int i;
	if (tree[whichTree][node].nodeToCut==1){
		return;
	}
	if (tree[whichTree][node].up[0]==-1 && tree[whichTree][node].up[1]==-1){
		int count=0;
		for(i=kseqs-1; i>=0; i--){
			if (clusters[clusterNumber][i][0]=='\0'){
				count=i;
			}
		}
		printf("count %d node %d: %s\n",count,node,tree[whichTree][node].name);
		strcpy(clusters[clusterNumber][count],tree[whichTree][node].name);
	}else{
		printdescendants(tree,child1,clusterNumber,whichTree,kseqs);
		printdescendants(tree,child2,clusterNumber,whichTree,kseqs);
	}
}
void clearDescendants(node** tree, int node, int whichTree){
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	if (tree[whichTree][node].up[0] == -1 && tree[whichTree][node].up[1] == -1){
		tree[whichTree][node].nd = 0;
		return;
	}else{
		tree[whichTree][node].nd = 0;
		clearDescendants(tree,child1,whichTree);
		clearDescendants(tree,child2,whichTree);
	}
}
int countNumInCluster(int index, int kseqs){
	int i,j=-1;
	for(i=0; i<kseqs; i++){
		if(clusters[index][i][0]!='\0'){
			j=i;
		}
	}
	return j+1;
}
void allocateMemForTreeArr(int numberOfClusters, int* clusterSize, node** treeArr, int kseqs){
	int i,j;
	treeArr=(node **)malloc(numberOfClusters*sizeof(node *));
	for(i=0; i<numberOfClusters; i++){
		treeArr[i]=malloc((2*kseqs-1)*sizeof(node));
		for(j=0; j<2*kseqs-1; j++){
			treeArr[i][j].name = (char *)malloc(MAXNAME*sizeof(char));
		}
	}
}
void *fillInMat_avg(void *ptr){
	struct distStruct_Avg *dstr = (distStruct_Avg *) ptr;
	int start_i = dstr->starti;
	int end_i = dstr->endi;
	int start_j = dstr->startj;
	int end_j = dstr->endj;
	int indexA = dstr->indexA;
	int indexB = dstr->indexB;
	int indexA_start = dstr->indexA_start;
	int indexA_end = dstr->indexA_end;
	int indexB_start = dstr->indexB_start;
	int indexB_end = dstr->indexB_end;
	int *clusterSize = dstr->clusterSize;
	//struct resultsStruct results = dstr->str;
	/*affine_penalties_t affine_penalties = {
		.match = 0,
		.mismatch =4,
		.gap_opening = 6,
		.gap_extension = 2,
	};
	mm_allocator_t* const mm_allocator = mm_allocator_new(BUFFER_SIZE_16M);*/
	wavefront_aligner_attr_t attributes = wavefront_aligner_attr_default;
	attributes.distance_metric = gap_affine;
	attributes.affine_penalties.mismatch =4;
	attributes.affine_penalties.gap_opening = 6;
	attributes.affine_penalties.gap_extension = 2;
	attributes.alignment_form.span = alignment_endsfree;
	//attributes.alignment_form.pattern_begin_free = 0;
	//attributes.alignment_form.pattern_end_free = 0;
	//attributes.alignment_form.text_begin_free = 0;
	//attributes.alignment_form.text_end_free = 0;
	// Initialize Wavefront Aligner
	wavefront_aligner_t* const wf_aligner = wavefront_aligner_new(&attributes);
	int i,j,k,l;
	double sum;
	double average_on_columns=0;
	int number_of_pairs=0;
	int number_of_columns = 0;
	for(i=indexA_start; i<indexA_end; i++){
		/* Pre-cache strlen for all seqs in cluster i */
		end_i = clusterSize[i];
		int cached_len_i[end_i];
		for(k=0; k<end_i; k++) cached_len_i[k] = strlen(dstr->seq[i][k]);
		for(j=indexB_start; j<indexB_end; j++){
			/* Pre-cache strlen for all seqs in cluster j */
			end_j = clusterSize[j];
			int cached_len_j[end_j];
			for(l=0; l<end_j; l++) cached_len_j[l] = strlen(dstr->seq[j][l]);
			sum=0;
			number_of_pairs=0;
			k=0;
			while(k<end_i){
				l=0;
				while(l<end_j){
					wavefront_align(wf_aligner,dstr->seq[i][k],cached_len_i[k],dstr->seq[j][l],cached_len_j[l]);
					double distance=compute_JC_from_CIGAR(wf_aligner->cigar,dstr->seq[i][k],dstr->seq[j][l],cached_len_i[k],cached_len_j[l]);
					sum=sum+distance;
					number_of_pairs++;
					l++;
				}
				k++;
			}
			//printf("SUM: %lf PAIRS: %d\n",sum,number_of_pairs);
			sum=sum/number_of_pairs;
			average_on_columns = average_on_columns + sum;
			number_of_columns++;
		}
	}
	wavefront_aligner_delete(wf_aligner);
	average_on_columns=average_on_columns/number_of_columns;
	//printf("AVERAGE: %lf\n",average_on_columns);
	dstr->result=average_on_columns;
	pthread_exit(NULL);
}
void *fillInMat(void *ptr){
	struct distStruct *dstr = (distStruct *) ptr;
	int start_i = dstr->starti;
	int end_i = dstr->endi;
	int start_j = dstr->startj;
	int end_j = dstr->endj;
	if (end_i > end_j){
		end_i = end_j;
	}
	int i,j;
	// OPT1: Create aligner once, reuse across all iterations
	wavefront_aligner_attr_t attributes = wavefront_aligner_attr_default;
	attributes.distance_metric = gap_affine;
	attributes.affine_penalties.mismatch =4;
	attributes.affine_penalties.gap_opening = 6;
	attributes.affine_penalties.gap_extension = 2;
	attributes.alignment_form.span = alignment_endsfree;
	wavefront_aligner_t* const wf_aligner = wavefront_aligner_new(&attributes);
	for(i=start_i; i<end_i; i++){
		int len_i = strlen(dstr->seq[i]); // OPT3: Cache strlen
		for(j=start_j; j<end_j; j++){
				if (j <= i) continue; // OPT5: Upper-triangle only — skip diagonal and lower half
				int len_j = strlen(dstr->seq[j]);
				wavefront_align(wf_aligner,dstr->seq[i],len_i,dstr->seq[j],len_j);
				// OPT2: Direct CIGAR-to-JC distance (no string materialization)
				double dist = compute_JC_from_CIGAR(wf_aligner->cigar,dstr->seq[i],dstr->seq[j],len_i,len_j);
				distMat[i][j] = dist;
				distMat[j][i] = dist; // Mirror for NJ's lower-triangle reads
		}
	}
	wavefront_aligner_delete(wf_aligner);
	/*for(i=start_i; i<end_i; i++){
		for(j=start_j; j<end_j; j++){
			if (distMat[i][j]==0 && i !=j){
				printf("distMat[%d][%d]=0\n",i,j);
			}
		}
	}*/
	pthread_exit(NULL);
}
void createDistMat_WFA(char** seqsInCluster, double** distMat, int clusterSize, int threads){
	int i,j;
	pthread_t threads_array[threads];
	int k;
	distStruct dstr[threads];
	/*
	 * Balanced triangular partitioning for upper-triangle pairwise comparisons.
	 * Column j requires j work units (comparing against rows 0..j-1).
	 * Total work = 1 + 2 + ... + (N-1) = N*(N-1)/2.
	 * Each thread gets columns whose cumulative work is ~equal.
	 * Solve: j*(j+1)/2 = k * total_work / threads  =>  j = sqrt(2*k*total/T)
	 */
	{
		int N = clusterSize;
		long total_work = (long)N * (N - 1) / 2;
		for(k=0; k<threads; k++){
			dstr[k].starti = 0;
			dstr[k].endi = N;
			dstr[k].seq = seqsInCluster;
			/* startj: smallest j such that cumulative work >= k/T * total */
			long target_start = (long)k * total_work / threads;
			long target_end = (long)(k + 1) * total_work / threads;
			int sj = (int)(0.5 + sqrt(2.0 * target_start + 0.25));
			int ej = (k == threads - 1) ? N : (int)(0.5 + sqrt(2.0 * target_end + 0.25));
			if (sj < 1) sj = 1;
			if (ej > N) ej = N;
			dstr[k].startj = sj;
			dstr[k].endj = ej;
		}
	}
	//for(k=0; k<threads; k++){
	//	printf("thread %d starti %d endi %d startj %d endj %d\n",k,dstr[k].starti,dstr[k].endi,dstr[k].startj,dstr[k].endj);
	//}
	//for (i=0; i<clusterSize; i++){
	//	for(k=0; k<threads; k++){
	//		dstr[k].starti = l;
	//		dstr[k].endi = l + divide;
	//		if (k==threads-1){
	//			dstr[k].endi = clusterSize;
	//		}
	//		dstr[k].startj = l+1;
	//		dstr[k].endj = clusterSize;
	//		dstr[k].seq = seqsInCluster;
	//		l=l+divide;
	//	}
		//for(j=i+1; j<clusterSize; j=j+threads){
		//	for(k=0; k<threads; k++){
		//		dstr[k].starti=i;
		//		dstr[k].startj=j+threads;
		//		if (j+k==clusterSize){ break; }
				//mm_allocator_t* const mm_allocator = mm_allocator_new(BUFFER_SIZE_8M);
				//char* seq1 = strdup(seqsInCluster[i]);
				//char* seq2 = strdup(seqsInCluster[j+k]);
				//affine_wavefronts_t* affine_wavefronts = affine_wavefronts_new_complete(strlen(seq1),strlen(seq2),&affine_penalties,NULL,mm_allocator);
				//affine_wavefronts_align(affine_wavefronts,seq1,strlen(seq1),seq2,strlen(seq2));
				//const int score = edit_cigar_score_gap_affine(&affine_wavefronts->edit_cigar,&affine_penalties);
				//fprintf(stderr,"  PATTERN  %s\n",seq1);
				//fprintf(stderr,"  TEXT     %s\n",seq2);
				//fprintf(stderr,"  SCORE COMPUTED %d\t",score);
				//edit_cigar_print_pretty(stderr,seq1,strlen(seq1),seq2,strlen(seq2),&affine_wavefronts->edit_cigar,mm_allocator);
				//char* const pattern_alg = mm_allocator_calloc(mm_allocator,strlen(seq1)+strlen(seq2)+1,char,true);
				//char* const text_alg = mm_allocator_calloc(mm_allocator,strlen(seq1)+strlen(seq2)+1,char,true);
				//dstr[k].seq1 = seqsInCluster[i];
				//dstr[k].seq2 = seqsInCluster[j+k];
			//dstr[k].affine_wavefronts = affine_wavefronts;
			//strcpy(dstr[k].pattern_alg,pattern_alg);
			//strcpy(dstr[k].text_alg,text_alg);
			//dstr[k].mm_allocator = mm_allocator;
			/*int k, alg_pos =0, pattern_pos= 0, text_pos =0;
			for (k=affine_wavefronts->edit_cigar.begin_offset;k<affine_wavefronts->edit_cigar.end_offset;++k) {
				switch (affine_wavefronts->edit_cigar.operations[k]) {
					case 'M':
						if (seq1[pattern_pos] != seq2[text_pos]) {
							pattern_alg[alg_pos] = seq1[pattern_pos];
							text_alg[alg_pos++] = seq2[text_pos];
						}else{
							pattern_alg[alg_pos] = seq1[pattern_pos];
							text_alg[alg_pos++] = seq2[text_pos];
						}
						pattern_pos++; text_pos++;
						break;
					case 'X':
						if (seq1[pattern_pos] != seq2[text_pos]) {
							pattern_alg[alg_pos] = seq1[pattern_pos++];
							text_alg[alg_pos++] = seq2[text_pos++];
						}else{
							pattern_alg[alg_pos] = seq1[pattern_pos++];
							text_alg[alg_pos++] = seq2[text_pos++];
						}
						break;
					case 'I':
						pattern_alg[alg_pos] = '-';
						text_alg[alg_pos++] = seq2[text_pos++];
						break;
					case 'D':
						pattern_alg[alg_pos] = seq1[pattern_pos++];
						text_alg[alg_pos++] = '-';
						break;
					default:
						break;
				}
			}
			k=0;
			while (pattern_pos < strlen(seq1)) {
				pattern_alg[alg_pos+k] = seq1[pattern_pos++];
				++k;
			}
			while (text_pos < strlen(seq2)) {
				text_alg[alg_pos+k] = seq2[text_pos++];
				++k;
			}*/
			//}
	for(k=0; k<threads; k++){
		pthread_create(&threads_array[k], NULL,fillInMat, &dstr[k]); 
	}
	for(k=0; k<threads; k++){
		pthread_join(threads_array[k], NULL);
	}
			/*int alignment_length = perform_WFA_alignment(affine_wavefronts,mm_allocator,seq1,seq2,pattern_alg,text_alg);
			int** DATA = (int **)malloc(2*sizeof(int *));
			int k;
			for(k=0; k<2; k++){
				DATA[k] = (int *)malloc(alignment_length*sizeof(int));
			}
			int* mult = (int *)malloc(alignment_length*sizeof(int));
			alignment_length = populate_DATA(pattern_alg,text_alg,DATA,alignment_length,mult);
			Get_dist_JC(alignment_length,distMat,DATA,mult,i,j);
			free(mult);
			free(DATA[0]);
			free(DATA[1]);
			free(DATA);
			affine_wavefronts_delete(affine_wavefronts);
			mm_allocator_delete(mm_allocator);
			free(seq1);
			free(seq2);*/
	//	}
	//}
}
void createDistMat(char** seqsInCluster, double** distMat, int clusterSize, int* fasta_specs){
	int i,j;
	nw_aligner_t *nw;
	alignment_t *aln;
	scoring_t *scoring;
	nw=needleman_wunsch_new();
	aln=alignment_create(2*fasta_specs[1]);
	scoring=malloc(sizeof(scoring_t));
	int match=2;
        int mismatch=-1;
        int gap_open=-3;
        int gap_extend=-1;
        int num_of_mismatches=0;
        int num_of_indels = 0;
        bool no_start_gap_penalty=true;
        bool no_end_gap_penalty=true;
        bool no_gaps_in_a = false;
        bool no_gaps_in_b = false;
        bool no_mismatches = false;
        bool case_sensitive=false;
        scoring_init(scoring, match, mismatch, gap_open, gap_extend, no_start_gap_penalty, no_end_gap_penalty, no_gaps_in_a, no_gaps_in_b, no_mismatches, case_sensitive);
	for (i=0; i<clusterSize; i++){
		for (j=i+1; j<clusterSize; j++){
			needleman_wunsch_align(seqsInCluster[i],seqsInCluster[j], scoring, nw, aln);
			int alignment_length = strlen(aln->result_a);
			//printf("alignment length: %d\n",alignment_length);
			//printf("RESULT_A: %s\n",aln->result_a);
			//printf("RESULT_B: %s\n",aln->result_b);
			int** DATA = (int **)malloc(2*sizeof(int *));
			int k;
			for(k=0; k<2; k++){
				DATA[k] = (int *)malloc(alignment_length*sizeof(int));
			}
			int* mult = (int *)malloc(alignment_length*sizeof(int));
			alignment_length = populate_DATA(aln->result_a,aln->result_b,DATA,alignment_length,mult);
			Get_dist_JC(alignment_length,distMat,DATA,mult,i,j);
			free(mult);
			free(DATA[0]);
			free(DATA[1]);
			free(DATA);
		}
	}
	free(scoring);
	alignment_free(aln);
	needleman_wunsch_free(nw);
}
void updateNumberOfDescendants(node** tree, int node, int descendants, int whichTree){
	int parent = tree[whichTree][node].down;
	if ( tree[whichTree][node].down == -1 ){
		return;
	}
	if ( tree[whichTree][node].nd == 0 ){
		return;
	}
	tree[whichTree][node].nd=tree[whichTree][node].nd-descendants;
	updateNumberOfDescendants(tree,parent,descendants,whichTree);
}
double calculateAverageDist_WFA(char*** cluster_seqs, int *clusterSizes, int threads,int number_of_clusters){
	int i,j;
	pthread_t threads_array[threads];
	int k;
	int l=1;
	int m=0;
	int n=0;
	distStruct_Avg dstr[threads];
	int divide = number_of_clusters/threads;
	//int divideB = sizeB/threads;
	for(k=0; k<threads; k++){
		//dstr[k].str = malloc(sizeof(struct resultsStruct));
		dstr[k].indexA_start = l;
		dstr[k].indexA_end = l+divide;
		dstr[k].starti = 0;
		dstr[k].endi = clusterSizes[l];
		if( k==threads-1){
			dstr[k].indexA_end = number_of_clusters;
		}
		dstr[k].indexB_start = l + 1;
		dstr[k].indexB_end = number_of_clusters;
		dstr[k].startj = 0;
		dstr[k].endj = clusterSizes[l+1];
		if (k==threads-1){
			dstr[k].indexB_end = number_of_clusters;
		}
		dstr[k].seq = cluster_seqs;
		dstr[k].thread = k;
		dstr[k].clusterSize = clusterSizes;
		//dstr[k].indexA = indexA;
		//dstr[k].indexB = indexB;
		l=l+divide;
		//m=m+divideB;
	}
	//affine_penalties_t affine_penalties = {
	//	.match = 0,
	//	.mismatch =4,
	//	.gap_opening = 6,
	//	.gap_extension = 2,
	//};
	/*for(i=0; i<sizeA; i++){
		for(j=0; j<sizeB; j++){
			mm_allocator_t* const mm_allocator = mm_allocator_new(BUFFER_SIZE_8M);
			char* seq1 = strdup(seqsA[i]);
			char* seq2 = strdup(seqsB[j]);
			affine_wavefronts_t* affine_wavefronts = affine_wavefronts_new_complete(strlen(seq1),strlen(seq2),&affine_penalties,NULL,mm_allocator);
			affine_wavefronts_align(affine_wavefronts,seq1,strlen(seq1),seq2,strlen(seq2));
			//const int score = edit_cigar_score_gap_affine(&affine_wavefronts->edit_cigar,&affine_penalties);
			char* const pattern_alg = mm_allocator_calloc(mm_allocator,strlen(seq1)+strlen(seq2)+1,char,true);
			char* const text_alg = mm_allocator_calloc(mm_allocator,strlen(seq1)+strlen(seq2)+1,char,true);
			int k, alg_pos =0, pattern_pos= 0, text_pos =0;
			for (k=affine_wavefronts->edit_cigar.begin_offset;k<affine_wavefronts->edit_cigar.end_offset;++k) {
				switch (affine_wavefronts->edit_cigar.operations[k]) {
					case 'M':
						if (seq1[pattern_pos] != seq2[text_pos]) {
							pattern_alg[alg_pos] = seq1[pattern_pos];
							text_alg[alg_pos++] = seq2[text_pos];
						}else{
							pattern_alg[alg_pos] = seq1[pattern_pos];
							text_alg[alg_pos++] = seq2[text_pos];
						}
						pattern_pos++; text_pos++;
						break;
					case 'X':
						if (seq1[pattern_pos] != seq2[text_pos]) {
							pattern_alg[alg_pos] = seq1[pattern_pos++];
							text_alg[alg_pos++] = seq2[text_pos++];
						}else{
							pattern_alg[alg_pos] = seq1[pattern_pos++];
							text_alg[alg_pos++] = seq2[text_pos++];
						}
						break;
					case 'I':
						pattern_alg[alg_pos] = '-';
						text_alg[alg_pos++] = seq2[text_pos++];
						break;
					case 'D':
						pattern_alg[alg_pos] = seq1[pattern_pos++];
						text_alg[alg_pos++] = '-';
						break;
					default:
						break;
				}
			}
			k=0;
			while (pattern_pos < strlen(seq1)) {
				pattern_alg[alg_pos+k] = seq1[pattern_pos++];
				++k;
			}
			while (text_pos < strlen(seq2)) {
				text_alg[alg_pos+k] = seq2[text_pos++];
				++k;
			}
			int alignment_length = strlen(pattern_alg);
			int** DATA = (int **)malloc(2*sizeof(int *));
			for(k=0; k<2; k++){
				DATA[k] = (int *)malloc(alignment_length*sizeof(int));
			}
			int* mult = (int *)malloc(alignment_length*sizeof(int));
			alignment_length = populate_DATA(pattern_alg,text_alg,DATA,alignment_length,mult);
			Get_dist_JC(alignment_length,distMat,DATA,mult,i,j);
			free(mult);
			free(DATA[0]);
			free(DATA[1]);
			free(DATA);
			affine_wavefronts_delete(affine_wavefronts);
			mm_allocator_delete(mm_allocator);
			free(seq1);
			free(seq2);
		}
	}*/
	for(k=0; k<threads; k++){
		pthread_create(&threads_array[k], NULL,fillInMat_avg, &dstr[k]);
	}
	for(k=0; k<threads; k++){
		pthread_join(threads_array[k], NULL);
	}
	double totalDist=0;
	for(k=0; k<threads; k++){
		totalDist=totalDist+dstr[k].result;
	}
	//printf("total distance: %lf\n",totalDist);
	totalDist=totalDist/threads;
	//double numberOfPairs=calculateAvg[1];
	//for(i=0; i<sizeA; i++){
	//	for(j=0; j<sizeB; j++){
	//		totalDist = totalDist + distMat[i][j];
	//		numberOfPairs++;
	//	}
	//}
	//calculateAvg[0]=totalDist;
	//calculateAvg[1]=numberOfPairs;
	return totalDist;
}
void calculateAverageDist(char** seqsA, char** seqsB, int sizeA, int sizeB, int longestSeq, double** distMat, double* calculateAvg){
	int i,j;
	nw_aligner_t *nw;
	alignment_t *aln;
	scoring_t *scoring;
	nw=needleman_wunsch_new();
	aln=alignment_create(longestSeq);
	scoring=malloc(sizeof(scoring_t));
	int match=2;
        int mismatch=-1;
        int gap_open=-3;
        int gap_extend=-1;
        int num_of_mismatches=0;
        int num_of_indels = 0;
        bool no_start_gap_penalty=true;
        bool no_end_gap_penalty=true;
        bool no_gaps_in_a = false;
        bool no_gaps_in_b = false;
        bool no_mismatches = false;
        bool case_sensitive=false;
        scoring_init(scoring, match, mismatch, gap_open, gap_extend, no_start_gap_penalty, no_end_gap_penalty, no_gaps_in_a, no_gaps_in_b, no_mismatches, case_sensitive);
	for(i=0; i<sizeA; i++){
		for(j=0; j<sizeB; j++){
			needleman_wunsch_align(seqsA[i],seqsB[j],scoring,nw,aln);
			int alignment_length = strlen(aln->result_a);
			//printf("alignment length: %d\n",alignment_length);
			//printf("RESULT_A: %s\n",aln->result_a);
			//printf("RESULT_B: %s\n",aln->result_b);
			int** DATA = (int **)malloc(2*sizeof(int *));
			int k;
			for(k=0; k<2; k++){
				DATA[k] = (int *)malloc(alignment_length*sizeof(int));
			}
			int* mult = (int *)malloc(alignment_length*sizeof(int));
			alignment_length = populate_DATA(aln->result_a,aln->result_b,DATA,alignment_length,mult);
			Get_dist_JC(alignment_length,distMat,DATA,mult,i,j);
			free(mult);
			free(DATA[0]);
			free(DATA[1]);
			free(DATA);
		}
	}
	double totalDist=calculateAvg[0];
	double numberOfPairs=calculateAvg[1];
	for(i=0; i<sizeA; i++){
		for(j=0; j<sizeB; j++){
			totalDist = totalDist + distMat[i][j];
			numberOfPairs++;
		}
	}
	calculateAvg[0]=totalDist;
	calculateAvg[1]=numberOfPairs;
	free(scoring);
	alignment_free(aln);
	needleman_wunsch_free(nw);
}
// OPT2: Compute JC distance directly from CIGAR operations in O(L) time.
// Replaces the chain: perform_WFA_alignment -> populate_DATA -> sortseq -> Get_dist_JC
// sortseq is provably a no-op for 2-sequence pairwise alignments (deduplicating
// identical columns doesn't change the numdiff/numrealsites ratio).

/* 256-entry lookup table: char -> nucleotide index.
 * A/a=0, C/c=1, G/g=2, T/t/U/u=3, everything else=-1.
 * Eliminates branch-heavy switch in the inner CIGAR loop. */
static const int NUC_LUT[256] = {
	[0 ... 255] = -1,
	['A'] = 0, ['a'] = 0,
	['C'] = 1, ['c'] = 1,
	['G'] = 2, ['g'] = 2,
	['T'] = 3, ['t'] = 3, ['U'] = 3, ['u'] = 3
};
#define encode_base(c) NUC_LUT[(unsigned char)(c)]
double compute_JC_from_CIGAR(cigar_t* const cigar, char* seq1, char* seq2, int seq1_len, int seq2_len){
	int numdiff = 0;
	int numrealsites = 0;
	int pattern_pos = 0, text_pos = 0;
	int k;
	for(k = cigar->begin_offset; k < cigar->end_offset; ++k){
		switch(cigar->operations[k]){
			case 'M':
			case 'X': {
				int b1 = encode_base(seq1[pattern_pos++]);
				int b2 = encode_base(seq2[text_pos++]);
				if(b1 > -1 && b2 > -1){
					numrealsites++;
					if(b1 != b2) numdiff++;
				}
				break;
			}
			case 'I':
				text_pos++;
				break;
			case 'D':
				pattern_pos++;
				break;
			default:
				break;
		}
	}
	// Trailing endsfree bases (if any) are effectively gaps, not counted
	if(numrealsites < 5) return 1.0;
	if(numdiff == 0) return 0.0;
	double dmax = 0.75*(1.0 - exp(-4.0*DISTMAX/3.0));
	double rawd = (double)numdiff/(double)numrealsites;
	if(rawd >= dmax) return DISTMAX;
	return -0.75*log(1.0 - 4.0*rawd/3.0);
}
double findShortestDist_WFA(int index, char* seq, int clusterSize, double** distMat2, int** DATA, int* mult){
	int i,j;
	wavefront_aligner_attr_t attributes = wavefront_aligner_attr_default;
	attributes.distance_metric = gap_affine;
	attributes.affine_penalties.mismatch =4;
	attributes.affine_penalties.gap_opening = 6;
	attributes.affine_penalties.gap_extension = 2;
	attributes.alignment_form.span = alignment_endsfree;
	wavefront_aligner_t* const wf_aligner = wavefront_aligner_new(&attributes);
	int seq1_len = strlen(rootSeqs[index]);
	int seq2_len = strlen(seq);
	for(i=0; i<clusterSize; i++){
		wavefront_align(wf_aligner,rootSeqs[index],seq1_len,seq,seq2_len);
		distMat2[i][0] = compute_JC_from_CIGAR(wf_aligner->cigar,rootSeqs[index],seq,seq1_len,seq2_len);
	}
	wavefront_aligner_delete(wf_aligner);
	double shortestDist = 1;
	for(i=0; i<clusterSize; i++){
		if (shortestDist > distMat2[i][0]){
			shortestDist = distMat2[i][0];
		}
	}
	return shortestDist;
}
// OPT4: Version that accepts a pre-created aligner (avoids create/destroy per call)
// Used in runAssignToCluster where findShortestDist_WFA is called C times per sequence
double findShortestDist_WFA_reuse(int index, char* seq, wavefront_aligner_t* wf_aligner, int seq2_len){
	int seq1_len = rootSeqLens[index]; // OPT6: Use pre-cached length
	wavefront_align(wf_aligner,rootSeqs[index],seq1_len,seq,seq2_len);
	return compute_JC_from_CIGAR(wf_aligner->cigar,rootSeqs[index],seq,seq1_len,seq2_len);
}
double findShortestDist(int index, char* seq, int clusterSize, nw_alignment* nw_struct, double** distMat, int** DATA, int* mult){
	int i,j;
	/*nw_aligner_t *nw;
	alignment_t *aln;
	scoring_t *scoring;
	nw=needleman_wunsch_new();
	aln=alignment_create(longestSeq);
	scoring=malloc(sizeof(scoring_t));
	int match=2;
        int mismatch=-1;
        int gap_open=-3;
        int gap_extend=-1;
        int num_of_mismatches=0;
        int num_of_indels = 0;
        bool no_start_gap_penalty=true;
        bool no_end_gap_penalty=true;
        bool no_gaps_in_a = false;
        bool no_gaps_in_b = false;
        bool no_mismatches = false;
        bool case_sensitive=false;
        scoring_init(scoring, match, mismatch, gap_open, gap_extend, no_start_gap_penalty, no_end_gap_penalty, no_gaps_in_a, no_gaps_in_b, no_mismatches, case_sensitive);
	double** distMat = (double**)malloc(clusterSize*sizeof(double *));
	for(i=0;i<clusterSize; i++){
		distMat[i] = (double*)malloc(sizeof(double));
	}
	*/
	for(i=0; i<clusterSize; i++){
		//pthread_mutex_lock(&lock);
		needleman_wunsch_align(rootSeqs[index],seq,nw_struct->scoring,nw_struct->nw,nw_struct->aln);
		//pthread_mutex_unlock(&lock);
		int alignment_length = strlen(nw_struct->aln->result_a);
		//int** DATA = (int **)malloc(2*sizeof(int *));
		//int k;
		//for(k=0; k<2; k++){
		//	DATA[k] = (int *)malloc(alignment_length*sizeof(int));
		//}
		//int* mult = (int *)malloc(alignment_length*sizeof(int));
		alignment_length = populate_DATA(nw_struct->aln->result_a,nw_struct->aln->result_b,DATA,alignment_length,mult);
		//pthread_mutex_lock(&lock);
		Get_dist_JC(alignment_length,distMat,DATA,mult,i,0);
		//pthread_mutex_unlock(&lock);
	}
	double shortestDist = 1;
	for(i=0; i<clusterSize; i++){
		//printf("distMat[%d][0]: %lf\n",i,distMat[i][0]);
		if (shortestDist > distMat[i][0]){
			shortestDist = distMat[i][0];
		}
		//free(distMat[i]);
	}
	//free(distMat);
	//printf("shortest distance: %lf\n",shortestDist);
	//free(scoring);
	//alignment_free(aln);
	//needleman_wunsch_free(nw);
	return shortestDist;
}
void makeNewCluster(char*** clusterSeqs, int number_of_clusters, char* sequence_to_add,int kseqs){
	strcpy(clusterSeqs[number_of_clusters][0],sequence_to_add);
	strcpy(clusterSeqs[0][kseqs],sequence_to_add);
}
void addToCluster(int index, int clusterNumber, resultsStruct *results, int sizeOfChunk){
	int i;
	for(i=sizeOfChunk-1; i>=0; i--){
		if (results->clusterNumber[i]!=-1){
			break;
		}
	}
	//strcpy(results->accession[i+1],sequence_to_add);
	results->index[i+1]=index;
	results->clusterNumber[i+1]=clusterNumber;
}
void printClusters(int start, int number_of_clusters, Options opt, char** taxonomy, mystruct mstr, int numToPrint, struct hashmap taxMap, int hasTaxFile, int* fasta_specs, int numberToAssign){
	FILE *clusterFile, *clusterTaxFile;
	char fileName[FASTA_MAXLINE];
	char *directory = strdup(opt.output_directory);
	int i, j, k;
	/* Allocate enough for worst case: all sequences in one cluster. */
	int allocPerCluster = numToPrint;
	char*** assignedSeqs = (char ***)malloc(number_of_clusters*sizeof(char **));
	for (i=0; i<number_of_clusters; i++){
		assignedSeqs[i] = (char **)malloc(allocPerCluster*sizeof(char *));
		for(j=0; j<allocPerCluster; j++){
			assignedSeqs[i][j] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
		}
	}
	int *clusterSizes = (int *)malloc(number_of_clusters*sizeof(int));
	for(i=0; i<number_of_clusters; i++){
		clusterSizes[i]=0;
	}
	for(i=0; i<numToPrint; i++){
		int cn = mstr.str->clusterNumber[i];
		if (cn < 1 || cn > number_of_clusters) {
			fprintf(stderr, "BUG: clusterNumber[%d]=%d out of range [1,%d], index=%d, numToPrint=%d\n",
				i, cn, number_of_clusters, mstr.str->index[i], numToPrint);
			continue;
		}
		strcpy(assignedSeqs[cn-1][clusterSizes[cn-1]],readsStruct->name[mstr.str->index[i]]);
		clusterSizes[cn-1]++;
	}
	for(i=1; i<number_of_clusters; i++){
		if (opt.slash==0 && opt.default_directory==0){
			snprintf(fileName,FASTA_MAXLINE,"%s/%d.fasta",directory,i+start-2);
		}else if (opt.slash==1){
			snprintf(fileName,FASTA_MAXLINE,"%s%d.fasta",directory,i+start-2);
		}else if (opt.default_directory==1){
			snprintf(fileName,FASTA_MAXLINE,"%d.fasta",i+start-2);
		}
		clusterFile = fopen(fileName, "a");
		if (clusterFile == NULL){ printf("Error opening cluster file!"); exit(1); }
		if (hasTaxFile==1){
		if (opt.slash==0 && opt.default_directory==0){
			snprintf(fileName,FASTA_MAXLINE, "%s/%d_taxonomy.txt",directory,i+start-2);
		}else if (opt.slash==1){
			snprintf(fileName,FASTA_MAXLINE, "%s%d_taxonomy.txt",directory,i+start-2);
		}else if (opt.default_directory==1){
			snprintf(fileName,FASTA_MAXLINE, "%d_taxonomy.txt",i+start-2);
		}
		clusterTaxFile = fopen(fileName, "a");
		if (clusterTaxFile == NULL){ printf("Error opening cluster taxonomy file!"); exit(1); }
		}
		/*for(j=0; j<clusterSizes[i]; j++){
			for(k=0; k<number_of_total_seqs; k++){
				if (strcmp(clusters[i][j],seqNames[k])==0){
					fprintf(clusterFile,">%s\n",seqNames[k]);
					fprintf(clusterFile,"%s\n",sequences[k]);
					fprintf(clusterTaxFile,"%s\t%s\n",seqNames[k],taxonomy[k]);
				}
			}
		}*/
		for(j=0; j<clusterSizes[i-1]; j++){
			fprintf(clusterFile,">%s\n",assignedSeqs[i-1][j]);
			//fprintf(clusterFile,"%s\n",(char *)hashmap_get(&map,assignedSeqs[i-1][j]));
			for(k=0; k<numToPrint; k++){
				if ( strcmp(readsStruct->name[mstr.str->index[k]],assignedSeqs[i-1][j])==0 ){
					break;
				}
			}
			if (k == numToPrint){
				fprintf(stderr, "Warning: sequence '%s' not found in index, skipping\n", assignedSeqs[i-1][j]);
				continue;
			}
			fprintf(clusterFile,"%s\n",readsStruct->sequence[mstr.str->index[k]]);
			if (hasTaxFile==1){
				//fprintf(clusterTaxFile,"%s\t%s\n",assignedSeqs[i-1][j],(char *)hashmap_get(&taxMap,assignedSeqs[i-1][j]));
				fprintf(clusterTaxFile,"%s\t%s\n",assignedSeqs[i-1][j],readsStruct->taxonomy[mstr.str->index[k]]);
			}
		}
		fclose(clusterFile);
		if (hasTaxFile==1){
			fclose(clusterTaxFile);
		}
	}
	free(clusterSizes);
	for(i=0; i<number_of_clusters; i++){
		for(j=0; j<allocPerCluster; j++){
			free(assignedSeqs[i][j]);
		}
		free(assignedSeqs[i]);
	}
	free(assignedSeqs);
	free(directory);
}
void saveCLSTR(int start, int number_of_total_seqs, mystruct mstr, int numToPrint, char*** clstr, int** clstr_lengths, int max_length, int numberToAssign, int* fasta_specs){
	int i,j,k,l;
	int index = -1;
	for(i=MAXNUMBEROFCLUSTERS-1; i>=0; i--){
		if(clstr[i][0][0]=='\0'){
			index = i;
		}
	}
	int number_of_clusters=index;
	int *clusterSizes = (int *)malloc(number_of_clusters*sizeof(int));
	for(i=0; i<number_of_clusters; i++){
		clusterSizes[i]=0;
	}
	int allocPerCluster2 = numToPrint;
	char*** assignedSeqs = (char ***)malloc(number_of_clusters*sizeof(char **));
	for (i=0; i<number_of_clusters; i++){
		assignedSeqs[i] = (char **)malloc(allocPerCluster2*sizeof(char *));
		for(j=0; j<allocPerCluster2; j++){
			assignedSeqs[i][j] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
		}
	}
	for(i=0; i<numToPrint; i++){
		strcpy(assignedSeqs[start-1+mstr.str->clusterNumber[i]-1][clusterSizes[start-1+mstr.str->clusterNumber[i]-1]],readsStruct->name[mstr.str->index[i]]);
		clusterSizes[start-1+mstr.str->clusterNumber[i]-1]++;
	}
	for(i=0; i<number_of_clusters; i++){
		for(j=0; j<clusterSizes[i]; j++){
			for(k=0; k<numToPrint; k++){
				if ( strcmp(readsStruct->name[mstr.str->index[k]],assignedSeqs[i][j])==0 ){
					break;
				}
			}
			if (k == numToPrint){
				fprintf(stderr, "Warning: sequence '%s' not found in index, skipping\n", assignedSeqs[i][j]);
				continue;
			}
			int length = strlen(readsStruct->sequence[mstr.str->index[k]]);
			//for(l=0; l<max_length; l++){
			//	if ( sequences[k][l]=='\0' ){
			//		length=l;
			//		break;
			//	}
			//}
			int place=-1;
			for(l=number_of_total_seqs-1; l>=0; l--){
				if ( clstr[i][l][0]=='\0' ){
					place = l;
				}
			}
			strcpy(clstr[i][place],readsStruct->name[mstr.str->index[k]]);
			clstr_lengths[i][place]=length;
		}
	}
	free(clusterSizes);
	for(i=0; i<number_of_clusters; i++){
		for(j=0; j<allocPerCluster2; j++){
			free(assignedSeqs[i][j]);
		}
		free(assignedSeqs[i]);
	}
	free(assignedSeqs);
}
void printLessThanFour(gzFile fasta_to_assign, int numberOfUnassigned, Options opt, int starting_number_of_clusters, FILE* taxonomy_file, int max_read_name, int max_read_length, int* readsToFind, char** seqsToPrint, char** actualSeqsToPrint){
	int i;
	FILE *clusterFile, *clusterTaxFile;
	char fileName[FASTA_MAXLINE];
	char *directory = strdup(opt.output_directory);
	char* buffer;
	buffer = (char *)malloc(sizeof(char)*max_read_length);
	char seqname[max_read_name+1];
	char* query= (char *)malloc(sizeof(char)*max_read_length);
	int size;
	char *s;
	int k=0;
	int iter=0;
	char** taxfiles;
	while(gzgets(fasta_to_assign,buffer,max_read_length)!=NULL){
		s = strtok(buffer,"\n");
		size = strlen(s);
		if ( iter==readsToFind[k]*2 && buffer[0] =='>'){
			for(i=1; i<size; i++){
				seqname[i-1]=buffer[i];
			}
			seqname[i-1] = '\0';
			iter++;
		}else if( iter==readsToFind[k]*2+1 ){
			for(i=0; i<size; i++){
				query[i]=toupper(buffer[i]);
			}
			query[size]='\0';
			strcpy(seqsToPrint[k],seqname);
			strcpy(actualSeqsToPrint[k],query);
			iter++;
			k++;
		}else{
			iter++;
		}
	}
	gzclose(fasta_to_assign);
	free(query);
	if (opt.hasTaxFile==1){
		taxfiles = (char **)malloc(numberOfUnassigned*sizeof(char *));
		for(i=0; i<numberOfUnassigned; i++){
			taxfiles[i] = (char *)malloc(FASTA_MAXLINE*sizeof(char));
		}
		if (( taxonomy_file = fopen(opt.taxonomy,"r")) == (FILE *) NULL ) fprintf(stderr,"TAXONOMY file could not be opened.\n");
		char* accession;
		char* lineTaxonomy;
		k=0;
		int lineNumber=0;
		while(fgets(buffer,FASTA_MAXLINE,taxonomy_file)!=NULL){
			accession = strtok(buffer,"\t");
			lineTaxonomy = strtok(NULL,"\n");
			assert(strlen(accession) <= MAXNAME);
			if ( readsToFind[k] == lineNumber ){
				strcpy(taxfiles[k],lineTaxonomy);
				k++;
			}
			lineNumber++;
		}
		fclose(taxonomy_file);
	}
	free(buffer);
	for(i=0; i<numberOfUnassigned; i++){
		if(opt.slash==0 && opt.default_directory==0){
			snprintf(fileName,FASTA_MAXLINE,"%s/%d.fasta",directory,i+starting_number_of_clusters-1);
		}else if (opt.slash==1){
			snprintf(fileName,FASTA_MAXLINE,"%s%d.fasta",directory,i+starting_number_of_clusters-1);
		}else if (opt.default_directory==1){
			snprintf(fileName,FASTA_MAXLINE,"%d.fasta",i+starting_number_of_clusters-1);
		}
		clusterFile = fopen(fileName,"w");
		if (clusterFile == NULL){ printf("Error opening fasta file!"); exit(1); }
		if ( opt.hasTaxFile == 1 ){
			if(opt.slash==0 && opt.default_directory==0){
				snprintf(fileName,FASTA_MAXLINE, "%s/%d_taxonomy.txt",directory,i+starting_number_of_clusters-1);
			}else if (opt.slash==1){
				snprintf(fileName,FASTA_MAXLINE,"%s%d_taxonomy.txt",directory,i+starting_number_of_clusters-1);
			}else if (opt.default_directory==1){
				snprintf(fileName,FASTA_MAXLINE,"%d_taxonomy.txt",i+starting_number_of_clusters-1);
			}
			clusterTaxFile = fopen(fileName, "w");
			if (clusterTaxFile==NULL){ printf("Error opening taxonomy file!"); exit(1); }
			fprintf(clusterTaxFile,"%s\t%s\n",seqsToPrint[i],taxfiles[i]);
			fclose(clusterTaxFile);
		}
		fprintf(clusterFile,">%s\n",seqsToPrint[i]);
		fprintf(clusterFile,"%s\n",actualSeqsToPrint[i]);
		fclose(clusterFile);
	}
	if (opt.hasTaxFile==1){	
		for(i=0; i<numberOfUnassigned; i++){
			free(taxfiles[i]);
		}
		free(taxfiles);
	}
}
void printLessThanFour_CLSTR(int numberOfUnAssigned, char*** clstr, int** clstr_lengths, int max_length, char** seqsToPrint, char** actualSeqsToPrint){
	int i,j;
	int index = -1;
	int length = -1;
	for(i=MAXNUMBEROFCLUSTERS-1; i>=0; i--){
		if(clstr[i][0][0]=='\0'){
			index = i;
		}
	}
	for(i=0; i<numberOfUnAssigned; i++){
		strcpy(clstr[index+i][0],seqsToPrint[i]);
		/*for(j=0; j<max_length; j++){
			if (sequences[i][j] == '\0' ){
				length = j;
				break;
			}
		}*/
		length = strlen(actualSeqsToPrint[i]);
		clstr_lengths[index+i][0]=length;
	}
}
void readInTaxFile(FILE* taxonomyFile, char** taxonomy, struct hashmap taxMap){
	char buffer[FASTA_MAXLINE];
	char *accession, *lineTaxonomy;
	//char accession[MAXNAME];
	//char lineTaxonomy[FASTA_MAXLINE];
	int i=0;
	while( fgets(buffer,FASTA_MAXLINE,taxonomyFile) != NULL){
		accession = strtok(buffer,"\t");
		lineTaxonomy = strtok(NULL,"\n");
		assert(strlen(accession) <= MAXNAME);
		strcpy(taxonomy[i],lineTaxonomy);
		char *acc= strdup(accession);
		char *tax = strdup(lineTaxonomy);
		//strcpy(acc,accession);
		//strcpy(tax,lineTaxonomy);
		hashmap_put(&taxMap,acc,tax);
		i++;
	}
}
void print_taxonomy(int clusterNumber, int clusterSize, int* chooseK, int kseqs, struct hashmap taxMap,int hasTaxFile){
	int i, j;
	printf("cluster %d:\n",clusterNumber);
	for(i=0; i<clusterSize; i++){
		for(j=0; j<kseqs; j++){
			if (strcmp(clusters[clusterNumber][i],clusters[0][j])==0){
				if (hasTaxFile==1){
					//printf("%s\t%s\n",seqNames[chooseK[j]],taxonomy[chooseK[j]]);
					//printf("%s\t%s\n",seqNames[chooseK[j]],(char *)hashmap_get(&taxMap,seqNames[chooseK[j]]));
					printf("%s\t%s\n",clusters[0][j],(char *)hashmap_get(&taxMap,clusters[0][j]));
				}else{
					//printf("%s\n",seqNames[chooseK[j]]);
					printf("%s\n",clusters[0][j]);
				}
			}
		}
	}
}
void freeDistMat(double** distMat, int size){
	int i;
	for(i=0; i<size; i++){
		free(distMat[i]);
	}
	free(distMat);
}
void freeDistMatAvg(double*** distMatAvg, int* clusterSize, int number_of_clusters){
	int i, j;
	for(i=0; i<number_of_clusters; i++){
		for(j=0; j<clusterSize[i+1]; j++){
			free(distMatAvg[i][j]);
		}
		free(distMatAvg[i]);
	}
	free(distMatAvg);
}
void freeSeqsInClusterAvg(char*** seqsInClusterAvg, int number_of_kseqs, int number_of_clusters){
	int i,j;
	for(i=0; i<number_of_clusters-1; i++){
		for(j=0; j<number_of_kseqs; j++){
			free(seqsInClusterAvg[i][j]);
		}
		free(seqsInClusterAvg[i]);
	}
	free(seqsInClusterAvg);
}
void freeClusters(int num_clusters, int kseqs, char*** cluster_seqs){
	int i,j;
	for(i=0; i<num_clusters; i++){
		for(j=0; j<kseqs; j++){
			free(clusters[i][j]);
			free(cluster_seqs[i][j]);
		}
		free(clusters[i]);
		free(cluster_seqs[i]);
	}
	free(clusters);
	free(cluster_seqs);
}
void freeSequences(int number_of_seqs, char** taxonomy){
	int i;
	for(i=0;i<number_of_seqs; i++){
		//free(sequences[i]);
		//free(seqNames[i]);
		free(taxonomy[i]);
		//free(sequencesToClusterLater[i]);
		//free(assigned[i]);
	}
	//free(sequences);
	//free(seqNames);
	free(taxonomy);
	//free(sequencesToClusterLater);
	//free(assigned);
}
void freeSeqsInCluster(char** seqsInCluster, int number_of_kseqs){
	int i;
	for(i=0; i<number_of_kseqs; i++){
		free(seqsInCluster[i]);
	}
	free(seqsInCluster);
}
nw_alignment* initialize_nw(int longestSeq){
	nw_alignment* nw_struct = malloc(sizeof(nw_alignment));
	nw_struct->nw=needleman_wunsch_new();
	nw_struct->aln=alignment_create(2*longestSeq); //MAX alignment length is 2 times the longest sequence
	nw_struct->scoring=malloc(sizeof(scoring_t));
	int match=2;
        int mismatch=-1;
        int gap_open=-3;
        int gap_extend=-1;
        int num_of_mismatches=0;
        int num_of_indels = 0;
        bool no_start_gap_penalty=true;
        bool no_end_gap_penalty=true;
        bool no_gaps_in_a = false;
        bool no_gaps_in_b = false;
        bool no_mismatches = false;
        bool case_sensitive=false;
        scoring_init(nw_struct->scoring, match, mismatch, gap_open, gap_extend, no_start_gap_penalty, no_end_gap_penalty, no_gaps_in_a, no_gaps_in_b, no_mismatches, case_sensitive);
	return nw_struct;	
}
void free_nw(nw_alignment* nw_struct){
	free(nw_struct->scoring);
	alignment_free(nw_struct->aln);
	needleman_wunsch_free(nw_struct->nw);
	free(nw_struct);
}
int findLargestCluster(int* clusterSizes, int numberOfClusters){
	int i;
	int largest = clusterSizes[1];
	int largestCluster = 1;
	for(i=1; i<numberOfClusters; i++){
		if ( clusterSizes[i] > largest ){
			largest = clusterSizes[i];
			largestCluster = i;
		}
	}
	return largestCluster;
}
void allocateMemForDistMat(int* clusterSizes, int largestCluster, double** distMat){
	int i;
	distMat = (double**)malloc(clusterSizes[largestCluster]*sizeof(double *));
	for(i=0; i<clusterSizes[largestCluster]; i++){
		distMat[i] = (double*)malloc(sizeof(double));
	}
}
void allocateMemForAlign(int** DATA, int longest_seq, int* mult){
	DATA = (int **)malloc(2*sizeof(int *));
	int k;
	for(k=0; k<2; k++){
		DATA[k] = (int *)malloc(longest_seq*sizeof(int));
	}
	mult = (int *)malloc(longest_seq*sizeof(int));
}
void freeMemForAlign(int** DATA, int longest_seq, int* mult){
	free(DATA[0]);
	free(DATA[1]);
	free(DATA);
	free(mult);
}
void freeMemForDistMat(int* clusterSizes, int largestCluster, double** distMat){
	int i;
	for(i=0; i<clusterSizes[largestCluster]; i++){
		free(distMat[i]);
	}
	free(distMat);
}
void allocateMemForResults( resultsStruct *results, int sizeOfChunk, int num_threads, int number_of_clusters, double average, int* fasta_specs){
	int i,j;
	results->accession = (char **)malloc((sizeOfChunk)*sizeof(char *));
	results->savedForNewClusters = (char **)malloc((sizeOfChunk)*sizeof(char *));
	for(i=0; i<sizeOfChunk; i++){
		results->accession[i] = malloc((fasta_specs[2]+1)*sizeof(char));
		results->savedForNewClusters[i] = malloc((fasta_specs[2]+1)*sizeof(char));
		results->clusterNumber=-1;
		memset(results->accession[i],'\0',fasta_specs[2]+1);
		memset(results->savedForNewClusters[i],'\0',fasta_specs[2]+1);
	}
	results->clusterNumber = malloc(sizeOfChunk*sizeof(int));
	results->average = average;
	results->number_of_clusters = number_of_clusters;
	results->clusterSizes = (int *)malloc((fasta_specs[4]+1)*sizeof(int));
}
void saveForLater(int index, resultsStruct *results, int sizeOfChunk, int iteration, int* assigned, int* fasta_specs, int kseqs, int* skipped){
	int i;
	for(i=sizeOfChunk-1; i>=0; i--){
		if (results->savedForNewClusters[i]!=-1){
			break;
		}
	}
	int place = i+1;
	int index_in_original_file=0;
	int count_unassigned=0;
	for(i=0; i<fasta_specs[0]; i++){
		if ( skipped[i]==0 ){
			break;
		}else if (skipped[i]==-1 && count_unassigned <= index){
			index_in_original_file++;
		}else if (skipped[i]==1){
			count_unassigned++;
		}
	}
	//strcpy(results->savedForNewClusters[i+1],accToSave);
	results->savedForNewClusters[place]=index+iteration+index_in_original_file;
}
int perform_WFA_alignment(cigar_t* const cigar, mm_allocator_t* mm_allocator,char* seq1, char* seq2,char* const pattern_alg,char* const text_alg,char* const ops_alg, int begin_offset, int end_offset){
	char* const operations = cigar->operations;
	int k, alg_pos =0, pattern_pos= 0, text_pos =0;
	for (k=begin_offset;k<end_offset;++k) {
		switch (operations[k]) {
			case 'M':
				if (seq1[pattern_pos] != seq2[text_pos]) {
					pattern_alg[alg_pos] = seq1[pattern_pos];
					ops_alg[alg_pos] = 'X';
					text_alg[alg_pos++] = seq2[text_pos];
				}else{
					pattern_alg[alg_pos] = seq1[pattern_pos];
					ops_alg[alg_pos] = "|";
					text_alg[alg_pos++] = seq2[text_pos];
				}
				pattern_pos++; text_pos++;
				break;
			case 'X':
				if (seq1[pattern_pos] != seq2[text_pos]) {
					pattern_alg[alg_pos] = seq1[pattern_pos++];
					ops_alg[alg_pos] = ' ';
					text_alg[alg_pos++] = seq2[text_pos++];
				}else{
					pattern_alg[alg_pos] = seq1[pattern_pos++];
					ops_alg[alg_pos] = 'X';
					text_alg[alg_pos++] = seq2[text_pos++];
				}
				break;
			case 'I':
				pattern_alg[alg_pos] = '-';
				ops_alg[alg_pos] = ' ';
				text_alg[alg_pos++] = seq2[text_pos++];
				break;
			case 'D':
				pattern_alg[alg_pos] = seq1[pattern_pos++];
				ops_alg[alg_pos] = ' ';
				text_alg[alg_pos++] = '-';
				break;
			default:
				break;
		}
	}
	k=0;
	while (pattern_pos < strlen(seq1)) {
		pattern_alg[alg_pos+k] = seq1[pattern_pos++];
		ops_alg[alg_pos+k] = '?';
		++k;
	}
	while (text_pos < strlen(seq2)) {
		text_alg[alg_pos+k] = seq2[text_pos++];
		ops_alg[alg_pos+k] = '?';
		++k;
	}
	int alignment_length = strlen(pattern_alg);
	return alignment_length;
}
unsigned long factorial( unsigned long n){
	/*int res = 1, i;
	for(i=2; i<=n; i++){
		res *= i;
	}
	return res;*/
	if (n==0) return 1;
	return n * factorial(n-1);
}
double binomialCoeff(double n, double k){
	if (k==0.0) return 1.0;
	if(n<=k) return 0.0;
	return (n*binomialCoeff(n-1,k-1))/k;
}
void *runAssignToCluster(void *ptr){
	struct mystruct *mstr = (mystruct *) ptr;
	resultsStruct *results=mstr->str;
	int start=mstr->start;
	int end=mstr->end;
	int num_threads = mstr->num_threads;
	int sizeOfChunk=end-start;
	//printf("sizeOfChunk is %d\n",sizeOfChunk);
	double average = mstr->average;
	//double average = 0.2;
	int number_of_clusters = mstr->number_of_clusters;
	int number_of_kseqs = mstr->number_of_kseqs;
	int largest_cluster = mstr->largest_cluster;
	int* fasta_specs = mstr->fasta_specs;
	//char** sequences = mstr->sequences;
	//char** seqNames = mstr->seqNames;
	//char** taxonomy = mstr->taxonomy;
	//struct hashmap seqsToCompare = mstr->seqsToCompare;
	//struct hashmap assignedSeqs = mstr->assignedSeqs;
	//char** assignedSeqs = mstr->assignedSeqs;
	int* chooseK = mstr->chooseK;
	int i,j,k,l,m;
	/* A round that made at most one cut has a threshold of 1, and a JC distance
	 * passes 1 at 55% mismatches, so a sequence at 1 or more from every cluster
	 * is assigned all the same: to the nearest cluster. The search below used to
	 * start at 1, no cluster won it, and the sequence went to whatever
	 * closestCluster held: the cluster of the sequence before it in this thread
	 * or, before the thread had set one, stack garbage, which printClusters
	 * skipped and saveCLSTR used as an array index (12S_Chon01-F_Chon01-R,
	 * 33,871 sequences of 42-124 bp: a segmentation fault on every run). */
	int closestCluster=1;
	double distance=0;
	double shortest_distance=INFINITY;
	int* clusterSize = mstr->clusterSize;
	//int next=0;
	int numAssigned=0;
	//int number_assigned_in_cluster=results->numassigned;
	//for(i=0; i<sizeOfChunk; i++){
	//	results->clusterNumber[i]=-1;
	//	memset(results->accession[i],'\0',fasta_specs[2]+1);
	//	memset(results->savedForNewClusters[i],'\0',fasta_specs[2]+1);
	//}
	//char** seqsInCluster = (char **)malloc(number_of_kseqs*sizeof(char *));
	//for(i=0; i<number_of_kseqs; i++){
	//	seqsInCluster[i] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
	//}
	//char*** clusterNames = mstr->clusterNames;
	nw_alignment* nw_struct = mstr->nw_struct;
	//nw_struct = initialize_nw(fasta_specs[3]);
	char*** clusterSeqs = mstr->clusterSeqs;
	double** distMat2;
	distMat2 = (double**)malloc((clusterSize[largest_cluster]+1)*sizeof(double *));
	for(i=0; i<clusterSize[largest_cluster]+1; i++){
		distMat2[i] = (double*)malloc(sizeof(double));
	}
	int** DATA;
	int* mult;
	DATA = (int **)malloc(2*sizeof(int *));
	for(i=0; i<2; i++){
		DATA[i] = (int *)malloc(2*fasta_specs[1]*sizeof(int)); //MAX alignment length (2 times the longest sequence)
	}
	mult = (int *)malloc(2*fasta_specs[1]*sizeof(int)); //MAX alignment length (2 times the longest sequence)
	// OPT4: Create WFA aligner once per thread, reuse across all sequences+clusters
	wavefront_aligner_attr_t wfa_attributes = wavefront_aligner_attr_default;
	wfa_attributes.distance_metric = gap_affine;
	wfa_attributes.affine_penalties.mismatch = 4;
	wfa_attributes.affine_penalties.gap_opening = 6;
	wfa_attributes.affine_penalties.gap_extension = 2;
	wfa_attributes.alignment_form.span = alignment_endsfree;
	wavefront_aligner_t* thread_wf_aligner = wavefront_aligner_new(&wfa_attributes);
	//allocateMemForDistMat(clusterSize,largest_cluster,&distMat2);
	//allocateMemForAlign(&DATA,fasta_specs[1],&mult);
	//for(i=start; i<end; i++){
	for(i=start; i<end; i++){
		shortest_distance=INFINITY;
		int query_len = strlen(readsStruct->sequence[i]); // OPT6: Compute query length once per sequence
			for(j=1; j<number_of_clusters; j++){
				if (mstr->use_nw==0){
					// OPT4: Reuse thread-local aligner instead of creating/destroying per call
					// OPT6: Pass pre-computed query length
					distance=findShortestDist_WFA_reuse(j-1,readsStruct->sequence[i],thread_wf_aligner,query_len);
				}else{
					distance=findShortestDist(j-1,readsStruct->sequence[i],1,nw_struct,distMat2,DATA,mult);
				}
				//pthread_mutex_unlock(&lock);
				if (distance < shortest_distance){
					shortest_distance = distance;
					closestCluster=j;
					if (distance == 0.0) break; // OPT7: Early-exit on exact match
				}
			}
			//printf("thread %d\t%s\t%d\t%lf\t%s\n",mstr->threadnumber,seqNames[i],closestCluster,shortest_distance,taxonomy[i]);
			if (fmin(shortest_distance,1) > average){
				//printf("making new cluster for %s number of clusters now %d\n",seqNames[i],number_of_clusters);
				//if (num_threads==1){
				/*
				makeNewCluster(clusterSeqs,number_of_clusters,sequences[i],number_of_kseqs);
				addToCluster(seqNames[i],number_of_clusters,results,sizeOfChunk);
				clusterSize[number_of_clusters]=1;	
				number_of_clusters++;
				number_of_kseqs++;
				//newClusterSizes[numberOfNodesToCut]=1;
				//clusterSize[numberOfNodesToCut]=1;
				//update_initial_cluster++;
				//numberOfNodesToCut++;
				results->number_of_clusters++;
				numAssigned++;*/
				//}
				saveForLater(i,results,sizeOfChunk,mstr->iteration,mstr->chooseK,fasta_specs,number_of_kseqs,mstr->skipped);
				results->numunassigned++;
			}else{
				//for(j=sizeOfChunk-1; j>=0; j--){
				//	if(results->assigned[j][0]=='\0'){
				//		break;
				//	}
				//}
				//strcpy(results->assigned[j],seqNames[i]);
				addToCluster(i,closestCluster,results,sizeOfChunk);
				numAssigned++;
				results->numassigned++;
				//newClusterSizes[closestCluster]++;
			}
		//}
		//next=0;
	}
	// OPT4: Destroy thread-local aligner
	wavefront_aligner_delete(thread_wf_aligner);
	free(DATA[0]);
	free(DATA[1]);
	free(DATA);
	free(mult);
	//free_nw(nw_struct);
	for(i=0; i<clusterSize[largest_cluster];i++){
		free(distMat2[i]);
	}
	free(distMat2);
	//freeSeqsInCluster(seqsInCluster,number_of_kseqs);
	mstr->numAssigned = numAssigned;
	pthread_exit(NULL);
}
int countNumUnassigned(int* sequencesToClusterLater, int* fasta_specs, int kseqs){
	int i;
	for(i=0; i<fasta_specs[0]-kseqs; i++){
		if (sequencesToClusterLater[i]==-1){
			break;
		}
	}
	return i;
}
void clearSequencesToAssignLater(char** sequencesToClusterLater, int* fasta_specs){
	int i;
	for(i=0; i<fasta_specs[0]; i++){
		strcpy(sequencesToClusterLater[i],"\0");
	}
}
int findNewClusterSizes(int* newClusterSizes, int* fasta_specs){
	int i,j;
	int number_of_clusters=0;
	for(i=0; i<fasta_specs[4]+1; i++){
		if (clusters[i][0][0]=='\0'){
			number_of_clusters=i;
			break;
		}
		for(j=0; j<fasta_specs[0]; j++){
			if (clusters[i][j][0]=='\0'){
				newClusterSizes[i]=j;
				break;
			}
		}
	}
	return number_of_clusters;
}
/*void makeNewClusters(int numberOfUnAssigned, char** sequencesToClusterLater){
	int i,j;
	for(i=0; i<fasta_specs[3]+1; i++){
		if (clusters[i][0][0]=='\0'){
			break;
		}
	}
	for(j=0; j<numberOfUnAssigned; j++){
		strcpy(clusters[i][0],sequencesToClusterLater[j]);
		i++;
	}
}*/
/*int readInFastaClusters(Options opt, char** readInFiles, struct hashmap hash_for_files){
	struct dirent *de, *de2;
	DIR *dr = opendir(opt.output_directory);
	regex_t regex1;
	int reti;
	char msgbuf[100];
	int i, j;
	i=0;
	reti = regcomp(&regex1, "[0-9]*\.fasta$",0);
	if (reti){
		printf(stderr, "Could not compile regex\n");
		exit(1);
	}
	if (dr==NULL){
		printf("Could not open directory for reads");
		return 0;
	}
	while((de=readdir(dr))!=NULL){
		reti = regexec(&regex1, de->d_name, 0, NULL, 0);
		if (!reti){
			strcpy(readInFiles[i],opt.output_directory);
			strcat(readInFiles[i],"/");
			strcat(readInFiles[i],de->d_name);
			printf("file: %s\n",readInFiles[i]);
			hashmap_put(&hash_for_files,de->d_name,i);
			i++;
		}else if (reti == REG_NOMATCH){
		}else{
			regerror(reti, &regex1, msgbuf, sizeof(msgbuf));
			printf(stderr, "Regex match failed: %s\n", msgbuf);
			exit(1);
		}
	}
	closedir(dr);
	return i;
}*/
void printInitialClusters(int starting_number_of_clusters,int number_of_clusters, int* clusterSizes, Options opt, int total_number_of_sequences, struct hashmap taxMap, int hasTaxFile, char*** seqNames, char*** sequences){
	FILE *fasta;
	FILE *tax;
	char fileName[FASTA_MAXLINE];
	//check to see if directory exitsts;
	struct stat st = {0};
	if ( stat(opt.output_directory, &st) == -1){
		mkdir(opt.output_directory, 0700);
	}
	char *directory = strdup(opt.output_directory);
	int i,j,k;
	for(i=1; i<number_of_clusters; i++){
		if (opt.slash==0 && opt.default_directory==0){
			snprintf(fileName,FASTA_MAXLINE,"%s/%d.fasta",directory,i+starting_number_of_clusters-2);
		}else if (opt.slash==1){
			snprintf(fileName,FASTA_MAXLINE,"%s%d.fasta",directory,i+starting_number_of_clusters-2);
		}else if (opt.default_directory==1){
			snprintf(fileName,FASTA_MAXLINE,"%d.fasta",i+starting_number_of_clusters-2);
		}
		fasta = fopen(fileName, "w");
		if (fasta == NULL){ printf("Error opening fasta file!"); exit(1); }
		if (hasTaxFile==1){
		if (opt.slash==0 && opt.default_directory==0){
			snprintf(fileName,FASTA_MAXLINE, "%s/%d_taxonomy.txt",directory,i+starting_number_of_clusters-2);
		}else if (opt.slash==1){
			snprintf(fileName,FASTA_MAXLINE, "%s%d_taxonomy.txt",directory,i+starting_number_of_clusters-2);
		}else if (opt.default_directory==1){
			snprintf(fileName,FASTA_MAXLINE, "%d_taxonomy.txt",i+starting_number_of_clusters-2);
		}
		tax = fopen(fileName, "w");
		if (tax==NULL){ printf("Error opening taxonomy file!"); exit(1); }
		}
		for(j=0; j<clusterSizes[i]; j++){
			fprintf(fasta,">%s\n",clusters[i][j]);
			for(k=0; k<total_number_of_sequences; k++){
				if (strcmp(seqNames[0][k],seqNames[i][j])==0 ){
					break;
				}
			}
			fprintf(fasta,"%s\n",sequences[0][k]);
			//fprintf(fasta,"%s\n",(char *)hashmap_get(&map,clusters[i][j]));
			if (hasTaxFile==1){
				fprintf(tax,"%s\t%s\n",seqNames[i][j],(char *)hashmap_get(&taxMap,seqNames[i][j]));
			}
		}
		fclose(fasta);
		if (hasTaxFile==1){
			fclose(tax);
		}
	}
}
void printInitialClusters_CLSTR( int starting_number_of_clusters, int number_of_clusters, int* clusterSizes, Options opt, int total_number_of_sequences, int max_length, char*** clstr, int** clstr_lengths, char*** sequences){
	//FILE *clstr;
	//char fileName[FASTA_MAXLINE];
	//char *directory = strdup(opt.output_directory);
	int i,j,k, l;
	//if (opt.slash==0 && opt.default_directory==0){
	//	snprintf(fileName,FASTA_MAXLINE,"%s/output.clstr",directory);
	//}else if (opt.slash==1){
	//	snprintf(fileName,FASTA_MAXLINE,"%soutput.clstr",directory);
	//}else if (opt.default_directory==1){
	//	snprintf(fileName,FASTA_MAXLINE,"output.clstr");
	//}
	//clstr = fopen(fileName, "a");
	//if (clstr == NULL ){ printf("Error opening cluster file!"); exit(1); }
	for(i=1; i<number_of_clusters; i++){
		//	fprintf(clstr,">Cluster %d\n",i+starting_number_of_clusters-2);
		for(j=0; j<clusterSizes[i]; j++){
			int length=0;
			for(k=0; k<total_number_of_sequences; k++){
				if (strcmp(clusters[0][k],clusters[i][j])==0 ){
					break;
				}
			}
			for(l=0; l<max_length; l++){
				if(sequences[0][k][l]=='\0'){
					length=l;
					break;
				}
			}
			strcpy(clstr[starting_number_of_clusters+i-2][j],clusters[0][k]);
			clstr_lengths[starting_number_of_clusters+i-2][j] = length;
		//		fprintf(clstr,"%d\t%dnt, >%s...\n",j,length,clusters[0][k]);
		}
	}
}
void printCLSTR(Options opt, char*** clstr, int ** clstr_lengths, int total_number_of_seqs, int number_of_clusters){
	FILE *clstrFile;
	char fileName[MAX_FILENAME];
	char *directory = strdup(opt.output_directory);
	int i,j,k;
	struct stat st = {0};
	if ( stat(opt.output_directory, &st) == -1){
		mkdir(opt.output_directory, 0700);
	}
	if ( opt.output_file[0] == '\0' ){
		strcpy(opt.output_file,"output.clstr");
	}
	if (opt.slash==0 && opt.default_directory==0){
		snprintf(fileName,MAX_FILENAME,"%s/%s",directory,opt.output_file);
	}else if (opt.slash==1){
		snprintf(fileName,MAX_FILENAME,"%s%s",directory,opt.output_file);
	}else if (opt.default_directory==1){
		snprintf(fileName,MAX_FILENAME,"%s",opt.output_file);
	}
	{
		/* Defensive: whatever branch above ran, fileName must not resolve to
		 * a bare directory (trailing '/') -- that produces
		 * fopen(..., "w") -> EISDIR, which used to segfault (see the
		 * clstrFile NULL-check fix below). Seen in production with
		 * opt.output_file empty despite the default-fill above. */
		size_t len = strlen(fileName);
		if (len == 0 || fileName[len-1] == '/'){
			snprintf(fileName+len,MAX_FILENAME-len,"output.clstr");
		}
	}
	clstrFile = fopen(fileName, "w");
	if (clstrFile == NULL ){
		/* BUG (fixed): this used to check `clstr` (the cluster data array,
		 * always non-NULL) instead of `clstrFile` (the actual fopen result),
		 * so a failed fopen() went undetected and the first fprintf() into
		 * the NULL FILE* segfaulted -- the crash this codebase has been
		 * hitting on long/large clustering runs. */
		fprintf(stderr,"FATAL printCLSTR: fopen(\"%s\", \"w\") failed: %s\n",
			fileName, strerror(errno));
		exit(1);
	}
	for(i=0; i<MAXNUMBEROFCLUSTERS; i++){
		if (clstr[i][0][0] == '\0'){ break; }
		if (clstr[i][0][0] != '\0'){
			fprintf(clstrFile,">Cluster %d\n",i);
		}
		for(j=0; j<total_number_of_seqs; j++){
			if ( clstr[i][j][0] != '\0'){
				fprintf(clstrFile,"%d\t%dnt, >%s...\n",j,clstr_lengths[i][j],clstr[i][j]);
			}
		}
	}
	fclose(clstrFile);
}
void makeClustersFromNodeCuts(node** tree, int node, int whichTree, int clusterNumber, int kseqs){
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	int i;
	//if (node==-1){ return;}
	if ( tree[whichTree][node].nodeToCut==1 ){
		makeClustersFromNodeCuts(tree,child1,whichTree,clusterNumber+1,kseqs);
		makeClustersFromNodeCuts(tree,child2,whichTree,clusterNumber+2,kseqs);
		return;
	}
	if (tree[whichTree][node].up[0]==-1 && tree[whichTree][node].up[1]==-1){
		printf("clusterNumber: %d name: %s node: %d\n",clusterNumber,tree[whichTree][node].name,node);
		int count=0;
		for(i=kseqs-1; i>=0; i--){
			if (clusters[clusterNumber][i][0]=='\0'){
				count=i;
			}
		}
		strcpy(clusters[clusterNumber][count],tree[whichTree][node].name);
		return;
	}
	//if ( child1 == -1) { return; }
	//if ( child2 == -1) { return; }
	makeClustersFromNodeCuts(tree,child1,whichTree,clusterNumber,kseqs);
	makeClustersFromNodeCuts(tree,child2,whichTree,clusterNumber,kseqs);
	//return;
}
void findFirstNodeCut(node** tree, int node, int whichTree, int* answer){
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	if ( tree[whichTree][node].nodeToCut==1 && node != -1){
		printf("returning node %d depth %d\n",node,tree[whichTree][node].depth);	
		if ( answer[0] == -1){
			answer[0]=node;
			answer[1]=tree[whichTree][node].depth;
		}else{
			//if ( answer[1] == tree[whichTree][node].depth ){
			//	answer[0]=-1;
			//}
			if ( answer[1] > tree[whichTree][node].depth ){
				answer[0]=node;
				answer[1]=tree[whichTree][node].depth;
			}
		}
	}
	if ( tree[whichTree][node].up[0]!=-1 && tree[whichTree][node].up[1]!=-1){
		findFirstNodeCut(tree,child1,whichTree,answer);
		findFirstNodeCut(tree,child2,whichTree,answer);
	}
}
int findMaxClade(node** tree, int number_of_leaves, double** distMat2){
	int i,j;
	int numberOfNodesToCut = 0;
	for(i=0; i<number_of_leaves; i++){
		for(j=i+1; j<number_of_leaves; j++){
			int lca = findLCA(tree,i,j);
			//printf("LCA is %d\n",lca);
			//double* distance = (double *)malloc(1*sizeof(double));
			//distance[0]=0;
			//calculateDistance(tree,i,lca,distance);
			//calculateDistance(tree,j,lca,distance);
			//printf("distance between %d and %d is %lf\n",i,j,distance[0]);
			//if (distance[0] > 0.55 && tree[0][tree[0][lca].up[0]].nodeToCut != 1){
			if ( distMat2[i][j] > 0.57 && tree[0][tree[0][lca].up[0]].nodeToCut != 1){
				tree[0][tree[0][lca].up[0]].nodeToCut = 1;
				tree[0][tree[0][lca].up[0]].nodeToCut = 1;
				//tree[0][tree[0][lca].down].nodeToCut=1;
				//tree[0][lca].nodeToCut = 1;
				numberOfNodesToCut++;
			}
		}
	}
	return numberOfNodesToCut;
}
double findLengthToLCA(node** tree, int tip, int lca, double length, int whichTree){
	if (tip == lca){
		return length;
	}else{
		length = length + tree[whichTree][tip].bl;
		findLengthToLCA(tree,tree[whichTree][tip].down,lca,length,whichTree);
	}
}
void reRoot(node** tree, int node, int childToRestructure, int whichTree, int clusterSize, int number_of_rotations){
	int end=0;
	if (tree[whichTree][tree[whichTree][node].down].down == -1){
		//tree[whichTree][tree[whichTree][node].down].down = node;	
		//return;
		end=1;
	}
	int orig_parent = tree[whichTree][node].down;
	int orig_grandparent;
	int childToRestructureNext;
	if (end==0){
		orig_grandparent= tree[whichTree][tree[whichTree][node].down].down;
	}
	if ( tree[whichTree][orig_parent].up[0] == node ){
		tree[whichTree][orig_parent].up[0] = childToRestructure;
		if ( tree[whichTree][orig_parent].down != -1 ){
			childToRestructureNext=tree[whichTree][orig_parent].up[1];
			tree[whichTree][orig_parent].up[1] = tree[whichTree][orig_parent].down;
		}
	}else{
		tree[whichTree][orig_parent].up[1] = childToRestructure;
		if ( tree[whichTree][orig_parent].down != -1 ){
			childToRestructureNext = tree[whichTree][orig_parent].up[0];
			tree[whichTree][orig_parent].up[0] = tree[whichTree][orig_parent].down;
		}
	}
	tree[whichTree][childToRestructure].down = tree[whichTree][node].down;
	if ( tree[whichTree][node].up[0] == childToRestructure ){
		//tree[whichTree][node].up[0] = tree[whichTree][node].down;
		tree[whichTree][orig_parent].down = node;
		if ( tree[whichTree][node].down != -1 ){
			tree[whichTree][node].up[0] = tree[whichTree][node].down;
		}
	}else{
		//tree[whichTree][node].up[1] = tree[whichTree][node].down;
		tree[whichTree][orig_parent].down = node;
		if ( tree[whichTree][node].down != -1 ){
			tree[whichTree][node].up[1] = tree[whichTree][node].down;
		}
	}
	printtree(treeArr, whichTree, clusterSize);
	if (end==1){
		return;
	}
	if ( tree[whichTree][orig_parent].up[0] == childToRestructure){
		//reRoot(tree,orig_grandparent,childToRestructureNext,whichTree,clusterSize);
	}else{
		//reRoot(tree,orig_grandparent,childToRestructureNext,whichTree,clusterSize);
	}
	if (end==0){
		tree[whichTree][orig_grandparent].down = orig_parent;
	}
	//if ( tree[whichTree][node].down ==-1 ){
	//	tree[whichTree][node].down = new_parent;
	//	tree[whichTree][node].bl = tree[whichTree][new_parent].bl;
	//	return;
	//}else{
	//	tree[whichTree][node].down = new_parent;
	//	tree[whichTree][node].bl = tree[whichTree][new_parent].bl;
	//	reRoot(tree, node, tree[whichTree][node].down, whichTree);
	//}
}
/*void rotateTree(node** tree, int whichTree, int node, int childToRestructure, int number_of_rotations, int clusterSize){
	int rotations = 0;
	int grandparent = -1;
	int prev_parent = -1;
	int childToRestructureNext = -1;
	int parent = tree[whichTree][node].down;
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	while(rotations < number_of_rotations-1){
		parent = tree[whichTree][node].down;
		child1 = tree[whichTree][node].up[0];
		child2 = tree[whichTree][node].up[1];
		if ( number_of_rotations - rotations > 1 ){
			grandparent = tree[whichTree][parent].down;
		}else{
			grandparent = -1;
		}
		if ( tree[whichTree][parent].up[0] == node ){
			childToRestructureNext = tree[whichTree][parent].up[1];
			if ( tree[whichTree][parent].down != -1 ){
				tree[whichTree][parent].up[1] = tree[whichTree][parent].down;
				//if ( grandparent != -1 ){
				//	tree[whichTree][grandparent].down = tree[whichTree][parent].up[1];
				//}
			}
			tree[whichTree][parent].up[0] = childToRestructure;
		}else{
			childToRestructureNext = tree[whichTree][parent].up[0];
			if ( tree[whichTree][parent].down != -1 ){
				tree[whichTree][parent].up[0] = tree[whichTree][parent].down;
				//if ( grandparent != -1 ){
				//	tree[whichTree][grandparent].down = tree[whichTree][parent].up[0];
				//}
			}
			tree[whichTree][parent].up[1] = childToRestructure;
		}
		if ( tree[whichTree][node].up[0] == childToRestructure ){
			tree[whichTree][node].up[0] = tree[whichTree][node].down;
			if (rotations == 0 ){
				tree[whichTree][node].up[0] = parent;
			}
		}else{
			tree[whichTree][node].up[1] = tree[whichTree][node].down;
			if (rotations == 0 ){
				tree[whichTree][node].up[1] = parent;
			}
		}
		tree[whichTree][childToRestructure].down = tree[whichTree][node].down;
		tree[whichTree][parent].down = node;
		if ( tree[whichTree][parent].up[0] == node && grandparent == -1 ){
			tree[whichTree][grandparent].down = tree[whichTree][parent].up[1];
		}
		if ( tree[whichTree][parent].up[1] == node && grandparent == -1 ){
			tree[whichTree][grandparent].down = tree[whichTree][parent].up[0];
		}
		tree[whichTree][node].down = prev_parent;
		prev_parent = parent;
		node = grandparent;
		childToRestructure = childToRestructureNext;
		rotations = rotations +2;
		printtree(treeArr, whichTree, clusterSize);
	}
	if ( grandparent != -1 ){
		tree[whichTree][node].down = parent;
		if (parent == tree[whichTree][node].up[0] ){
			tree[whichTree][node].up[0] = childToRestructureNext;
		}else{
			tree[whichTree][node].up[1] = childToRestructureNext;
		}
		tree[whichTree][childToRestructureNext].down = node;
		tree[whichTree][grandparent].down = node;
		if ( node == tree[whichTree][grandparent].up[0] ){
			tree[whichTree][grandparent].up[0] = childToRestructure;
		}else{
			tree[whichTree][grandparent].up[1] = childToRestructure;
		}
		if ( childToRestructure == tree[whichTree][node].up[0]){
			tree[whichTree][node].up[0] = grandparent;
		}else{
			tree[whichTree][node].up[1] = grandparent;
		}
	}else{
		tree[whichTree][parent].down = node;
		if ( tree[whichTree][parent].up[0] == node){
			tree[whichTree][parent].up[0] = childToRestructure;
		}else{
			tree[whichTree][parent].up[1] = childToRestructure;
		}
		if ( tree[whichTree][node].up[0] == childToRestructure){
			tree[whichTree][node].up[0] = parent;
		}else{
			tree[whichTree][node].up[1] = parent;
		}
	}
	printtree(treeArr, whichTree, clusterSize);
}*/
int rotateTree(node** tree, int whichTree, int new_root, int node, int number_of_nodes, int prev, double distance, int tipA, int tipB, int firstiter){
	if (node==new_root){
		return prev;
	}
	int child0 = tree[whichTree][node].up[0];
	int child1 = tree[whichTree][node].up[1];
	int parent = tree[whichTree][node].down;
	int leftOrRight = -1;
	leftOrRight = findLeftOrRight(tree,whichTree,new_root,child0);
	if (leftOrRight == 1){
		int leftOrRight2 = -1;
		leftOrRight2 = findLeftOrRight(tree,whichTree,new_root,tree[whichTree][child0].up[1]);
		tree[whichTree][node].down = child0;
		if (leftOrRight2 == 1){
			if ( tree[whichTree][node].up[1] == child0){
				tree[whichTree][node].up[1] = tree[whichTree][child0].up[0];
			}
			if ( tree[whichTree][node].up[0] == child0){
				tree[whichTree][node].up[0] = tree[whichTree][child0].up[0];
			}
			if ( firstiter==0 ){
				//tree[whichTree][node].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][child1].bl = 0;
				tree[whichTree][child1].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][tree[whichTree][child0].up[0]].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				tree[whichTree][node].bl = tree[whichTree][tree[whichTree][child0].up[1]].bl;
				tree[whichTree][tree[whichTree][child0].up[1]].bl=0;
				if ( tree[whichTree][tree[whichTree][tree[whichTree][child0].up[1]].up[1]].up[1] != -1){
					double temp = tree[whichTree][tree[whichTree][tree[whichTree][child0].up[1]].up[1]].bl;
					tree[whichTree][tree[whichTree][tree[whichTree][child0].up[1]].up[1]].bl = tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child0].up[1]].up[1]].up[1]].bl;
					tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child0].up[1]].up[1]].up[1]].bl=temp;
				}
			}else{
				//tree[whichTree][tree[whichTree][child0].up[0]].bl = tree[whichTree][child0].bl;
				tree[whichTree][node].bl = tree[whichTree][child0].bl;
				tree[whichTree][child0].bl = 0;
			}
			tree[whichTree][tree[whichTree][child0].up[0]].down = node;
			tree[whichTree][child0].up[0] = node;
		}else{
			if ( tree[whichTree][node].up[1] == child0){
				tree[whichTree][node].up[1] = tree[whichTree][child0].up[1];
			}
			if ( tree[whichTree][node].up[0] == child0){
				tree[whichTree][node].up[0] = tree[whichTree][child0].up[1];
			}
			if ( firstiter == 0 ){
				//tree[whichTree][tree[whichTree][child0].up[1]].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][node].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][child1].bl = 0;
				tree[whichTree][child1].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				tree[whichTree][node].bl = tree[whichTree][tree[whichTree][child0].up[0]].bl;
				tree[whichTree][tree[whichTree][child0].up[0]].bl=0;
				if ( tree[whichTree][tree[whichTree][tree[whichTree][child0].up[0]].up[0]].up[0] != -1){
				double temp = tree[whichTree][tree[whichTree][tree[whichTree][child0].up[0]].up[0]].bl;
                                tree[whichTree][tree[whichTree][tree[whichTree][child0].up[0]].up[0]].bl = tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child0].up[0]].up[0]].up[0]].bl;
                                tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child0].up[0]].up[0]].up[0]].bl=temp;
				}
			}else{
				tree[whichTree][node].bl = tree[whichTree][child0].bl;
				tree[whichTree][child0].bl = 0;
				//tree[whichTree][tree[whichTree][child0].up[1]].bl = tree[whichTree][child0].bl;
			}
			tree[whichTree][tree[whichTree][child0].up[1]].down = node;
			tree[whichTree][child0].up[1] = node;
		}
		//tree[whichTree][node].up[0] = tree[whichTree][child1].up[1];
		tree[whichTree][child1].down = node;
		tree[whichTree][child0].down = -1;
		assignDepth(tree,tree[whichTree][child0].up[0],tree[whichTree][child0].up[1],1,whichTree);
		calculateTotalDistanceFromRoot(child0,0.0,whichTree);
		if ( tree[whichTree][tipA].distanceFromRoot + tree[whichTree][tipB].distanceFromRoot == distance){
			return node;
		}
		prev=node;
		//tree[whichTree][node].bl = tree[whichTree][child0].bl;
		//tree[whichTree][child0].bl=0;
	}else{
		int leftOrRight2 = -1;
		leftOrRight2 = findLeftOrRight(tree,whichTree,new_root,tree[whichTree][child1].up[1]);
		tree[whichTree][node].down = child1;
		if (leftOrRight2 == 1){
			if ( tree[whichTree][node].up[1] == child1){
				tree[whichTree][node].up[1] = tree[whichTree][child1].up[0];
			}
			if ( tree[whichTree][node].up[0] == child1){
				tree[whichTree][node].up[0] = tree[whichTree][child1].up[0];
			}
			if ( firstiter == 0 ){
				//tree[whichTree][tree[whichTree][child1].up[0]].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][node].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][child1].bl = 0;
				tree[whichTree][child0].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				tree[whichTree][node].bl = tree[whichTree][tree[whichTree][child1].up[1]].bl;
				tree[whichTree][tree[whichTree][child1].up[1]].bl=0;
				if ( tree[whichTree][tree[whichTree][tree[whichTree][child1].up[1]].up[1]].up[1] != -1){
				double temp = tree[whichTree][tree[whichTree][tree[whichTree][child1].up[1]].up[1]].bl;
                                tree[whichTree][tree[whichTree][tree[whichTree][child1].up[1]].up[1]].bl = tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child1].up[1]].up[1]].up[1]].bl;
                                tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child1].up[1]].up[1]].up[1]].bl=temp;
				}
			}else{
				//tree[whichTree][tree[whichTree][child1].up[0]].bl = tree[whichTree][child1].bl;
				//tree[whichTree][node].bl = tree[whichTree][child1].bl;
				//tree[whichTree][child1].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				tree[whichTree][node].bl = tree[whichTree][child1].bl;
				tree[whichTree][child1].bl = 0;
			}
			tree[whichTree][tree[whichTree][child1].up[0]].down = node;
			tree[whichTree][child1].up[0] = node;
		}else{
			if ( tree[whichTree][node].up[1] == child1){
				tree[whichTree][node].up[1] = tree[whichTree][child1].up[1];
			}
			if ( tree[whichTree][node].up[0] == child1){
				tree[whichTree][node].up[0] = tree[whichTree][child1].up[1];
			}
			if ( firstiter == 0 ){
				//tree[whichTree][node].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				//tree[whichTree][child1].bl = 0; 
				//tree[whichTree][tree[whichTree][child1].up[1]].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				tree[whichTree][child0].bl = tree[whichTree][child0].bl + tree[whichTree][child1].bl;
				tree[whichTree][node].bl = tree[whichTree][tree[whichTree][child1].up[0]].bl;
				tree[whichTree][tree[whichTree][child1].up[0]].bl=0;
				if ( tree[whichTree][tree[whichTree][tree[whichTree][child1].up[0]].up[0]].up[0] != -1){
				double temp = tree[whichTree][tree[whichTree][tree[whichTree][child1].up[0]].up[0]].bl;
                                tree[whichTree][tree[whichTree][tree[whichTree][child1].up[0]].up[0]].bl = tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child1].up[0]].up[0]].up[0]].bl;
                                tree[whichTree][tree[whichTree][tree[whichTree][tree[whichTree][child1].up[0]].up[0]].up[0]].bl=temp;
				}
			}else{
				//tree[whichTree][tree[whichTree][child1].up[1]].bl = tree[whichTree][child1].bl;
				tree[whichTree][node].bl = tree[whichTree][child1].bl;
				tree[whichTree][child1].bl = 0;
			}
			tree[whichTree][tree[whichTree][child1].up[1]].down = node;
			tree[whichTree][child1].up[1] = node;
			
		}
		tree[whichTree][child0].down = node;
		tree[whichTree][child1].down = -1;
		tree[whichTree][child1].depth = 0;
		assignDepth(tree,tree[whichTree][child1].up[0],tree[whichTree][child1].up[1],1,whichTree);
		calculateTotalDistanceFromRoot(child1,0.0,whichTree);
		if ( tree[whichTree][tipA].distanceFromRoot + tree[whichTree][tipB].distanceFromRoot == distance){
			return node;
		}
		prev=node;
		//tree[whichTree][node].bl = tree[whichTree][child1].bl;
		//tree[whichTree][child1].bl=0;
	}
	printtree(tree,whichTree,number_of_nodes);
	firstiter=1;
	if ( leftOrRight == 1 && child0 ==new_root){
		return prev;
	}else if ( leftOrRight == 0 && child1==new_root){
		return prev;
	}
		if (leftOrRight == 1){
			rotateTree(tree,whichTree,new_root,child0,number_of_nodes,prev,distance,tipA,tipB,firstiter);
		}else {
			rotateTree(tree,whichTree,new_root,child1,number_of_nodes,prev,distance,tipA,tipB,firstiter);
		}
}
/*int findLeftOrRight(node** tree, int whichTree, int node, int findNode){
	if ( node == findNode){ return 1; }
	if ( tree[whichTree][node].up[0] == -1 ){
		return 0;
	}else{
		findLeftOrRight(tree,whichTree,tree[whichTree][node].up[0],findNode);
		findLeftOrRight(tree,whichTree,tree[whichTree][node].up[1],findNode);
	}
}*/
int findLeftOrRight(node** tree, int whichTree, int node, int findNode){
	if ( node == findNode ){ return 1; }
	if ( node == -1 ){ return 0; }
	findLeftOrRight(tree,whichTree,tree[whichTree][node].down,findNode);
}
int isParent(node** tree, int whichTree, int node, int findNode){
	if ( node == -1 ){
		return 0;
	}else if ( node == findNode ){
		return 1;
	}else{
		isParent(tree,whichTree,tree[whichTree][node].down,findNode);
	}
}
void findPathToTipB(node** tree, int node, int endpoint, int whichTree, int lca, int* path, int number_of_nodes, int passed_lca){
	int i;
	int placement=0;
	for(i=number_of_nodes-1; i>=0; i--){
		if (path[i]==-1){ placement=i; }
	}
	if (node == endpoint ){
		path[placement] = node;
		return;
	}
	if (node==lca){
		passed_lca=1;
	}
	//if (node != lca){ path[placement] = node; }
	//if ( tree[whichTree][node].down != -1){ 
	if (node != -1){ path[placement] = node;
	}
	if ( isParent(tree,whichTree,node,lca) == 1 && node != lca && passed_lca != 1){
		findPathToTipB(tree,tree[whichTree][node].down,endpoint,whichTree,lca,path,number_of_nodes,passed_lca);
	}else if ( findLeftOrRight(tree,whichTree,endpoint,tree[whichTree][node].up[0]) == 1 ){
		findPathToTipB(tree,tree[whichTree][node].up[0],endpoint,whichTree,lca,path,number_of_nodes,passed_lca);
	}else{
		findPathToTipB(tree,tree[whichTree][node].up[1],endpoint,whichTree,lca,path,number_of_nodes,passed_lca);
	}
}
int rebuildTree(node** tree, int whichTree, int old_root, int* path, double midpoint, int stop){
	int i,j,k;
	int number_of_nodes = old_root;
	old_root--;
	int orig_child0 = tree[whichTree][old_root].up[0];
	int orig_child1 = tree[whichTree][old_root].up[1];
	double branch_to_split = tree[whichTree][stop].bl;
	for(i=0; i<number_of_nodes; i++){
		if ( path[i] == stop ){
			if ( i > 0 && tree[whichTree][path[i-1]].bl > midpoint ){
				path[i+1]=path[i-1];
			}
			int* path_to_old_root = (int *)malloc(number_of_nodes*sizeof(int));
			int prev_child = -1;
			int prev_child_index = 0;
			for(j=0; j<number_of_nodes; j++){
				path_to_old_root[j] = -1;
			}
			int leftOrRight2 = findLeftOrRight(tree,whichTree,path[i],tree[whichTree][old_root].up[0]);
			if ( tree[whichTree][path[i]].depth < tree[whichTree][path[i+1]].depth /*&& tree[whichTree][path[i]].down != old_root*/){
				findPathToTipB(tree,tree[whichTree][path[i]].down,old_root,whichTree,old_root,path_to_old_root,number_of_nodes,0);
			}else if ( path[i+1] != old_root){
				findPathToTipB(tree,tree[whichTree][path[i+1]].down,old_root,whichTree,old_root,path_to_old_root,number_of_nodes,0);
			}else if ( path[i+1] == old_root){
				path_to_old_root[0] = path[i];
				path_to_old_root[1] = path[i+1];
			}
			/*for(j=0; j<number_of_nodes; j++){
				if (old_root == path_to_old_root[j]){
					path_to_old_root[j]=-1;
				}
			}*/
			if (leftOrRight2==0){
				tree[whichTree][tree[whichTree][old_root].up[0]].down = tree[whichTree][old_root].up[1];
				tree[whichTree][tree[whichTree][old_root].up[0]].bl = tree[whichTree][tree[whichTree][old_root].up[0]].bl + tree[whichTree][tree[whichTree][old_root].up[1]].bl;
				int leftOrRight3 = findLeftOrRight(tree,whichTree,path[i],tree[whichTree][tree[whichTree][old_root].up[1]].up[0]);
				if (leftOrRight3 == 1 && path_to_old_root[1] == -1){
					prev_child = tree[whichTree][tree[whichTree][old_root].up[1]].up[0];
					prev_child_index = 0;
					tree[whichTree][tree[whichTree][old_root].up[1]].up[0] = tree[whichTree][old_root].up[0];
					//tree[whichTree][tree[whichTree][old_root].up[1]].down = path[i+1];
					//tree[whichTree][tree[whichTree][old_root].up[1]].bl = tree[whichTree][path[i+1]].bl;
					//if ( 
				}else if ( path_to_old_root[1] == -1){
					prev_child_index = 1;
					prev_child = tree[whichTree][tree[whichTree][old_root].up[1]].up[1];
					tree[whichTree][tree[whichTree][old_root].up[1]].up[1] = tree[whichTree][old_root].up[0];
				}
			}else{
				tree[whichTree][tree[whichTree][old_root].up[1]].down = tree[whichTree][old_root].up[0];
				tree[whichTree][tree[whichTree][old_root].up[1]].bl = tree[whichTree][tree[whichTree][old_root].up[0]].bl + tree[whichTree][tree[whichTree][old_root].up[1]].bl;
				int leftOrRight3 = findLeftOrRight(tree,whichTree,path[i],tree[whichTree][tree[whichTree][old_root].up[0]].up[0]);
				if (leftOrRight3 == 1 && path_to_old_root[1] == -1){
					prev_child = tree[whichTree][tree[whichTree][old_root].up[0]].up[0];
					prev_child_index = 0;
					tree[whichTree][tree[whichTree][old_root].up[0]].up[0] = tree[whichTree][old_root].up[1];
				}else if (path_to_old_root[1] == -1){
					prev_child_index = 1;
					prev_child = tree[whichTree][tree[whichTree][old_root].up[0]].up[1];
					tree[whichTree][tree[whichTree][old_root].up[0]].up[1] = tree[whichTree][old_root].up[1];
				}
			}
			for(j=number_of_nodes-1; j>=0; j--){
				if (path_to_old_root[j] != -1){
					break;
				}
			}
			j--;
			while(/*tree[whichTree][tree[whichTree][path_to_old_root[j]].down].down !=-1 && tree[whichTree][path_to_old_root[j]].down*/j>=0){
				int child0 = tree[whichTree][path_to_old_root[j]].up[0];
				int child1 = tree[whichTree][path_to_old_root[j]].up[1];
				int parent = tree[whichTree][path_to_old_root[j]].down;
				if (j==0 && prev_child_index==0 && path_to_old_root[1]==-1){
					child0 = prev_child;
				}
				if (j==0 && prev_child_index==1 && path_to_old_root[1]==-1){
					child1 = prev_child;
				}
				//tree[whichTree][path_to_old_root[j+1]].down = path_to_old_root[j];
				//tree[whichTree][path_to_old_root[j+1]].bl = tree[whichTree][path_to_old_root[j]].bl;
				int found=0;
				for(k=0; k<number_of_nodes; k++){
					if ( tree[whichTree][path_to_old_root[j]].up[0]==path_to_old_root[k] || tree[whichTree][path_to_old_root[j]].up[0]==path[i+1]){
						found=1;
						//tree[whichTree][path_to_old_root[j]].up[0]=path_to_old_root[j+1];
						if (path_to_old_root[j] != orig_child0 && path_to_old_root[j] != orig_child1){
							tree[whichTree][path_to_old_root[j]].up[0]=parent;
							tree[whichTree][parent].down = path_to_old_root[j];
						}
						if ( path_to_old_root[j] == orig_child0 ){
							tree[whichTree][path_to_old_root[j]].up[0]=orig_child1;
						}
						if (path_to_old_root[j] == orig_child1 ){
							tree[whichTree][path_to_old_root[j]].up[0]=orig_child0;
						}
						tree[whichTree][path_to_old_root[j]].down=child0;
						tree[whichTree][path_to_old_root[j]].bl = tree[whichTree][child0].bl;
					}
				}
				if ( found==0 ){
					//tree[whichTree][path_to_old_root[j]].up[1]=path_to_old_root[j+1];
					if (path_to_old_root[j] != orig_child0 && path_to_old_root[j] != orig_child1){
						tree[whichTree][path_to_old_root[j]].up[1]=parent;
						tree[whichTree][parent].down = path_to_old_root[j];
					}
					if ( path_to_old_root[j] == orig_child0 ){
						tree[whichTree][path_to_old_root[j]].up[1]=orig_child1;
					}
					if (path_to_old_root[j] == orig_child1 ){
						tree[whichTree][path_to_old_root[j]].up[1]=orig_child0;
					}
					tree[whichTree][path_to_old_root[j]].down = child1;
					tree[whichTree][path_to_old_root[j]].bl = tree[whichTree][child1].bl;
				}
				//printtree(tree,whichTree,(old_root+2)/2);
				j--;
			}
			tree[whichTree][old_root].down = -1;
			tree[whichTree][old_root].up[0] = path[i];
			tree[whichTree][old_root].up[1] = path[i+1];
			tree[whichTree][tree[whichTree][old_root].up[0]].bl = 0;
			//tree[whichTree][tree[whichTree][old_root].up[0]].bl = branch_to_split;
			//tree[whichTree][tree[whichTree][old_root].up[0]].bl = branch_to_split - reposition;
			tree[whichTree][tree[whichTree][old_root].up[1]].bl = 0;
			//tree[whichTree][tree[whichTree][old_root].up[1]].bl = branch_to_split - (branch_to_split - reposition);
			if ( path[i+1] == tree[whichTree][path[i]].down && path_to_old_root[1] != -1){
				if (path[i] == tree[whichTree][path[i+1]].up[1]){
					tree[whichTree][path[i+1]].up[1] = tree[whichTree][path[i+1]].down;
				}else if ( path[i] == tree[whichTree][path[i+1]].up[0]){
					tree[whichTree][path[i+1]].up[0] = tree[whichTree][path[i+1]].down;
				}
			}
			if ( path[i] == tree[whichTree][path[i+1]].down && path_to_old_root[1] != -1){
				if ( path[i] == tree[whichTree][path[i+1]].down ){
					if (path[i+1] == tree[whichTree][path[i]].up[1]){
						tree[whichTree][path[i]].up[1] = tree[whichTree][path[i]].down;
					}else if ( path[i+1] == tree[whichTree][path[i]].up[0]){
						tree[whichTree][path[i]].up[0] = tree[whichTree][path[i]].down;
					}
				}
			}
			tree[whichTree][path[i]].down = old_root;
			tree[whichTree][path[i+1]].down = old_root;
			free(path_to_old_root);
			break;
		}
	}
	/*for(i=0; i<number_of_nodes-1; i++){
		if (tree[whichTree][i].up[0] == path[i]){
			
		}
	}
	int leftOrRight = findLeftOrRight(tree,whichTree,path[i],child1);
	if (leftOrRight == 1){
		tree[whichTree][child1].bl = tree[whichTree][child1].bl + tree[whichTree][child2].bl;
		tree[whichTree][child2].bl = 0;
		tree[whichTree][child1].down = child2;
	}else{
		tree[whichTree][child2].bl = tree[whichTree][child1].bl + tree[whichTree][child2].bl;
		tree[whichTree][child1].bl = 0;
		tree[whichTree][child2].down = child1;
	}*/
	return old_root;
}
int findMidpoint(node** tree, int node, double midpoint, int whichTree, int number_of_nodes, int currentRoot, int lca, int tipB, double reposition_difference){
	double start_point =0;
	int tipA = node;
	int prev = node;
	int* path = (int *)malloc((2*number_of_nodes-1)*sizeof(int));
	int i;
	for(i=0; i<2*number_of_nodes-1; i++){
		path[i]=-1;
	}
	findPathToTipB(tree,tipA,tipB,whichTree,lca,path,2*number_of_nodes-1,0);
	//for(i=0; i<2*number_of_nodes-1; i++){
	//	printf("path[%d]=%d\n",i,path[i]);
	//}
	i=0;
	node = path[i];
	while(start_point < midpoint ){
		start_point = start_point + tree[whichTree][path[i]].bl;
		prev = node;
		node = path[i];
		i++;
	}
	if (tree[whichTree][node].down == currentRoot){
		node = currentRoot;
	}
	//printf("node is %d\n",node);
	/*if (node == -1 ){
		node = prev;
	}
	if (tree[whichTree][node].down == -1){
		if (prev == tree[whichTree][node].up[0]){
			node = tree[whichTree][node].up[1];
		}
	}else{
		node = tree[whichTree][node].down;
	}*/
	/*double length_to_be_added = midpoint - (tree[whichTree][tipA].distanceFromRoot - tree[whichTree][prev].distanceFromRoot);
	if ( length_to_be_added < 0.0 ){ 
		length_to_be_added = length_to_be_added*-1.0; 
	}
	double temp = tree[whichTree][prev].bl;
	tree[whichTree][prev].bl = length_to_be_added;
	tree[whichTree][node].bl = tree[whichTree][node].bl + (temp-length_to_be_added);
	if ( tree[whichTree][node].down == -1 ){
		if ( tree[whichTree][node].up[0] == prev ){
			tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl + (temp-length_to_be_added);
		}else{
			tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl + (temp-length_to_be_added);
		}
	}else{
		//tree[whichTree][node].bl = tree[whichTree][node].bl + length_to_be_added;
	}*/
	if ( currentRoot == node ){
		tree[whichTree][tree[whichTree][currentRoot].up[0]].bl = 0;
		tree[whichTree][tree[whichTree][currentRoot].up[1]].bl = 0;
	}else{
		node=rebuildTree(tree,whichTree,2*number_of_nodes-1,path,midpoint,node);
	}
	free(path);
	/*node = rotateTree(tree,whichTree,node,currentRoot,number_of_nodes,-1,midpoint*2.0,tipA,tipB,0);
	for(i=0; i<2*number_of_nodes-1; i++){
		if (tree[whichTree][i].down==-1){
			node = i;
		}
	}
	if ( tree[whichTree][tree[whichTree][node].up[0]].bl == 0 ){
		tree[whichTree][tree[whichTree][node].up[0]].bl = reposition_difference;
		tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl - reposition_difference;
	}else{
		tree[whichTree][tree[whichTree][node].up[1]].bl = reposition_difference;
		tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl - reposition_difference;
	}*/
	//node = rotateTree(tree,whichTree,lca,currentRoot,number_of_nodes);
	//tree[whichTree][node].depth =0;
	//tree[whichTree][node].bl = 0;
	assignDepth(tree,tree[whichTree][node].up[0],tree[whichTree][node].up[1],1,whichTree);
	calculateTotalDistanceFromRoot(node,0.0,whichTree);
	if ( tree[whichTree][tipA].distanceFromRoot > tree[whichTree][tipB].distanceFromRoot ){
		//reposition_difference = midpoint - tree[whichTree][tipB].distanceFromRoot;
		int leftOrRight = findLeftOrRight(tree,whichTree,tipB,tree[whichTree][node].up[0]);
		if (leftOrRight == 1){
			tree[whichTree][tree[whichTree][node].up[0]].bl = midpoint - tree[whichTree][tipB].distanceFromRoot;
			//tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tipA].distanceFromRoot - midpoint;
			tree[whichTree][tree[whichTree][node].up[1]].bl = midpoint - tree[whichTree][tipA].distanceFromRoot;
		}else{
			tree[whichTree][tree[whichTree][node].up[1]].bl = midpoint - tree[whichTree][tipB].distanceFromRoot;
			tree[whichTree][tree[whichTree][node].up[0]].bl = midpoint - tree[whichTree][tipA].distanceFromRoot;
		}
	}else{
		int leftOrRight = findLeftOrRight(tree,whichTree,tipA,tree[whichTree][node].up[0]);
		if (leftOrRight == 1){
			tree[whichTree][tree[whichTree][node].up[0]].bl = midpoint - tree[whichTree][tipA].distanceFromRoot;
			tree[whichTree][tree[whichTree][node].up[1]].bl = midpoint - tree[whichTree][tipB].distanceFromRoot;
		}else{
			tree[whichTree][tree[whichTree][node].up[1]].bl = midpoint - tree[whichTree][tipA].distanceFromRoot;
			tree[whichTree][tree[whichTree][node].up[0]].bl = midpoint - tree[whichTree][tipB].distanceFromRoot;
		}
	}
	calculateTotalDistanceFromRoot(node,0.0,whichTree);
	//int max_lca = -1;
	//max_lca = findLCA(tree,tipA,tipB,whichTree);
	/*if (max_lca != node){
		node = rotateTree(tree,whichTree,max_lca,node,number_of_nodes);
		tree[whichTree][node].depth =0;
		tree[whichTree][node].bl = 0.0;
		assignDepth(tree,tree[whichTree][node].up[0],tree[whichTree][node].up[1],1,whichTree);
		calculateTotalDistanceFromRoot(node,0.0,whichTree);
	}*/
	/*if ( tree[whichTree][tipA].distanceFromRoot > tree[whichTree][tipB].distanceFromRoot){
		int leftOrRight =-1;
		leftOrRight = findLeftOrRight(tree,whichTree,tipA,tree[whichTree][node].up[0]);
		double length_to_be_added = 0;
		if (leftOrRight == 1){
			length_to_be_added = tree[whichTree][tipA].distanceFromRoot - midpoint;
			int stop = 0;
			int start_node = tree[whichTree][node].up[0];
			while(stop==0){
				if ( tree[whichTree][start_node].bl - length_to_be_added < 0 ){
					length_to_be_added = length_to_be_added - tree[whichTree][start_node].bl;
					int leftOrRight2 = -1;
					leftOrRight2 = findLeftOrRight(tree,whichTree,tipA,tree[whichTree][start_node].up[0]);
					if (leftOrRight2 == 1){
						start_node = tree[whichTree][start_node].up[0];
					}else{
						start_node = tree[whichTree][start_node].up[1];
					}
				}else{
					stop=1;
				}
			}
			if ( start_node == tree[whichTree][node].up[0] ){
				tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl - length_to_be_added;
				tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl + length_to_be_added;
			}else{
				node = rotateTree(tree,whichTree,start_node,node,number_of_nodes);
				tree[whichTree][node].bl = 0.0;
				int leftOrRight2 = -1;
				leftOrRight2 = findLeftOrRight(tree,whichTree,tipA,tree[whichTree][node].up[0]);
				if (leftOrRight2 == 1){
					tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl - length_to_be_added;
					tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl + length_to_be_added;
				}else{
					tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl - length_to_be_added;
					tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl + length_to_be_added;
				}
			}
		}else{
			length_to_be_added = tree[whichTree][tipA].distanceFromRoot - midpoint;
			int stop = 0;
			int start_node = tree[whichTree][node].up[1];
			while(stop==0){
				if ( tree[whichTree][start_node].bl - length_to_be_added < 0 ){
					length_to_be_added = length_to_be_added - tree[whichTree][start_node].bl;
					int leftOrRight2 = -1;
					leftOrRight2 = findLeftOrRight(tree,whichTree,tipA,tree[whichTree][start_node].up[0]);
					if (leftOrRight2 == 1){
						start_node = tree[whichTree][start_node].up[0];
					}else{
						start_node = tree[whichTree][start_node].up[1];
					}
				}else{
					stop=1;
				}
			}
			if ( start_node == tree[whichTree][node].up[1] ){
				tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl - length_to_be_added;
				tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl + length_to_be_added;
			}else{
				node = rotateTree(tree,whichTree,start_node,node,number_of_nodes);
				tree[whichTree][node].bl = 0.0;
				int leftOrRight2 = -1;
				leftOrRight2 = findLeftOrRight(tree,whichTree,tipA,tree[whichTree][node].up[0]);
				if (leftOrRight2 == 1){
					tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl - length_to_be_added;
					tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl + length_to_be_added;
				}else{
					tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl - length_to_be_added;
					tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl + length_to_be_added;
				}
			}
		}
	}else{
		int leftOrRight =-1;
		leftOrRight = findLeftOrRight(tree,whichTree,tipB,tree[whichTree][node].up[0]);
		double length_to_be_added = 0;
		if (leftOrRight == 1){
			length_to_be_added = tree[whichTree][tipB].distanceFromRoot - midpoint;
			tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl - length_to_be_added;
			tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl + length_to_be_added;
		}else{
			length_to_be_added = tree[whichTree][tipB].distanceFromRoot - midpoint;
			tree[whichTree][tree[whichTree][node].up[1]].bl = tree[whichTree][tree[whichTree][node].up[1]].bl - length_to_be_added;
			tree[whichTree][tree[whichTree][node].up[0]].bl = tree[whichTree][tree[whichTree][node].up[0]].bl + length_to_be_added;
		}
	}
	calculateTotalDistanceFromRoot(node,0.0,whichTree);*/
	//if ( tree[whichTree][node].up[0] == prev ){
		//reRoot(tree,node,tree[whichTree][node].up[1],whichTree,number_of_nodes,tree[whichTree][node].depth);
		//rotateTree(tree,whichTree,node,tree[whichTree][node].up[1],tree[whichTree][node].depth,number_of_nodes);
		
	//}else {
		//rotateTree(tree,whichTree,node,tree[whichTree][node].up[0],tree[whichTree][node].depth,number_of_nodes);
		//reRoot(tree,node,tree[whichTree][node].up[0],whichTree,number_of_nodes,tree[whichTree][node].depth);
	//}
	//tree[whichTree][node].down =-1;
	return node;
}
/*
 * O(N) tree diameter via single post-order DFS.
 * For each internal node, tracks the deepest leaf in each subtree.
 * The diameter through a node = deepest_left + deepest_right - 2*distanceFromRoot(node).
 * Replaces the O(N^2 * D) all-pairs LCA approach.
 */
typedef struct { double dist; int leaf; } deepest_t;
int findLongestTipToTip(node** tree, int number_of_leaves, int whichTree, int root){
	int num_nodes = 2 * number_of_leaves - 1;
	deepest_t *best_leaf = (deepest_t *)malloc(num_nodes * sizeof(deepest_t));
	int *stack = (int *)malloc(num_nodes * sizeof(int));
	int *state = (int *)calloc(num_nodes, sizeof(int)); /* 0=fresh, 1=children pushed */

	double max_distance = 0;
	int tipA = -1, tipB = -2, lca_max = -1;

	/* Iterative post-order DFS */
	int sp = 0;
	stack[sp++] = root;
	while (sp > 0) {
		int nd = stack[sp - 1];
		int c0 = tree[whichTree][nd].up[0];
		int c1 = tree[whichTree][nd].up[1];
		if (c0 == -1 && c1 == -1) {
			/* Leaf */
			best_leaf[nd] = (deepest_t){ tree[whichTree][nd].distanceFromRoot, nd };
			sp--;
		} else if (state[nd] == 0) {
			/* First visit: push children */
			state[nd] = 1;
			if (c1 != -1) stack[sp++] = c1;
			if (c0 != -1) stack[sp++] = c0;
		} else {
			/* Children processed: compute diameter through this node */
			deepest_t left = best_leaf[c0];
			deepest_t right = best_leaf[c1];
			double through_here = left.dist + right.dist - 2.0 * tree[whichTree][nd].distanceFromRoot;
			if (through_here > max_distance) {
				max_distance = through_here;
				tipA = left.leaf;
				tipB = right.leaf;
				lca_max = nd;
			}
			best_leaf[nd] = (left.dist > right.dist) ? left : right;
			sp--;
		}
	}
	free(stack);
	free(state);
	free(best_leaf);

	/* Midpoint rooting (unchanged) */
	double midpoint = max_distance / 2;
	int new_root = -1;
	if ( tree[whichTree][tipA].distanceFromRoot - tree[whichTree][lca_max].distanceFromRoot > tree[whichTree][tipB].distanceFromRoot -tree[whichTree][lca_max].distanceFromRoot){
		new_root=findMidpoint(tree,tipA,midpoint,whichTree,number_of_leaves,root,lca_max,tipB,(tree[whichTree][tipA].distanceFromRoot -tree[whichTree][lca_max].distanceFromRoot)-midpoint);
	}else{
		new_root=findMidpoint(tree,tipB,midpoint,whichTree,number_of_leaves,root,lca_max,tipA,(tree[whichTree][tipB].distanceFromRoot - tree[whichTree][lca_max].distanceFromRoot)-midpoint);
	}
	assert(tree[whichTree][tipB].distanceFromRoot-tree[whichTree][tipA].distanceFromRoot < 0.001 && tree[whichTree][tipB].distanceFromRoot-tree[whichTree][tipA].distanceFromRoot > -0.001);
	return new_root;
}
void calculateDistance(node** tree, int leaf, int LCA,double* distance){
	if (leaf==LCA){ return;
	}else{
		if ( tree[0][leaf].bl > 0 ){
			distance[0] = tree[0][leaf].bl + distance[0];
		}
		calculateDistance(tree,tree[0][leaf].down,LCA,distance);
	}
}
int findLCA(node** tree, int nodeA, int nodeB, int whichTree){
	if (nodeA == nodeB){ return nodeA; }
	if (tree[whichTree][nodeA].depth > tree[whichTree][nodeB].depth){
		int tmp = nodeA;
		nodeA = nodeB;
		nodeB = tmp;
	}
	if ( tree[whichTree][nodeB].down == -1 ){ return nodeB; }
	nodeB = tree[whichTree][nodeB].down;
	return findLCA(tree,nodeA,nodeB,whichTree);
}
void findLeaves(node** tree, int node, int whichTree, int* parentCuts, /*int** clusterarr,*/ char*** cluster_seqs, int number_of_sequences){
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	if (tree[whichTree][node].up[0]==-1 && tree[whichTree][node].up[1]==-1){
		//printf("finding node to cut parent of %d %s\n",node,tree[whichTree][node].name);
		int parentCut = findParentCut(tree,node,whichTree);
		if (parentCut==-1){ return; }
		//int *nodesInCluster = (int *)malloc(100*sizeof(int));
		//nodesInCluster = (int *)hashmap_get(&clusterhash,parentCut);
		int i=0;
		int index=-1;
		for(i=0; i<2*number_of_sequences-1; i++){
			if ( parentCuts[i]==parentCut){
				index=i;
			}
		}
		if (index==-1){
			for(i=2*number_of_sequences-2; i>=0; i--){
				if (parentCuts[i]==-1){
					index=i;
				}
			}
		}
		if (index==-1){
			/* parentCuts (size 2*number_of_sequences-1) has no free slot and no
			 * existing entry for this parentCut -- writing parentCuts[-1] would
			 * silently corrupt adjacent heap memory instead of crashing here. */
			fprintf(stderr,"FATAL findLeaves: parentCuts exhausted (no free slot) "
				"parentCut=%d number_of_sequences=%d node=%d name=%s\n",
				parentCut, number_of_sequences, node, tree[whichTree][node].name);
			exit(1);
		}
		parentCuts[index]=parentCut;
		int placement=-1;
		/*for(i=number_of_sequences-1; i>=0; i--){
			if (clusterarr[index][i]==-1){
				placement=i;
			}
		}
		clusterarr[index][placement]=node;*/
		for(i=0; i<number_of_sequences; i++){
			if (clusters[index+1][i][0]=='\0'){
				placement=i;
				break;
			}
		}
		if (placement==-1){
			/* clusters[index+1] (capacity number_of_sequences) is completely
			 * full -- writing clusters[index+1][-1] would strcpy into
			 * whatever garbage/NULL pointer sits one slot before the array,
			 * which is the documented cause of this tool's layout-sensitive
			 * segfaults. Fail loudly instead of corrupting memory or
			 * silently dropping this sequence from its cluster. */
			fprintf(stderr,"FATAL findLeaves: clusters[%d] exhausted (capacity=%d) "
				"parentCut=%d node=%d name=%s\n",
				index+1, number_of_sequences, parentCut, node, tree[whichTree][node].name);
			exit(1);
		}
		strcpy(clusters[index+1][placement],tree[whichTree][node].name);
		tree[whichTree][node].clusterNumber = index+1;
		for(i=0; i<number_of_sequences; i++){
			if (strcmp(clusters[0][i],tree[whichTree][node].name)==0){
				break;
			}
		}
		strcpy(cluster_seqs[index+1][placement],cluster_seqs[0][i]);
		//if (nodesInCluster==NULL){
		//	nodesInCluster[0] = node;
		//	int i=1;
		//	for(i=1; i<100; i++){
		//		nodesInCluster[i]=-1;
		//	}
		//}else{
		//	int count = 0;
		//	int i;
		//	for(i=100-1; i>=0; i--){
		//		if (nodesInCluster[i]==-1){
		//			count=i;
		//		}
		//	}
		//	nodesInCluster[count]=node;
		//}		
		//hashmap_put(&clusterhash,parentCut,nodesInCluster);
	}else{
		findLeaves(tree,child1,whichTree,parentCuts,cluster_seqs,number_of_sequences);
		findLeaves(tree,child2,whichTree,parentCuts,cluster_seqs,number_of_sequences);
	}
}
int findParentCut(node** tree, int node, int whichTree){
	if ( tree[whichTree][node].down == -1 ){ return -1; }
	int parent = tree[whichTree][node].down;
	if ( tree[whichTree][node].nodeToCut == 1){
		//printf("We have node %d\n",node);
		return node;
	}else{
		findParentCut(tree,parent,whichTree);
	}
}
void addFirstCluster(node** tree, int node, int whichTree, int* parentCuts, int number_of_sequences, int max_num_clusters, char*** cluster_seqs, int index){
	int i=0;
	/*int index = -1;
	for(i=number_of_sequences; i>=0; i--){
		if (parentCuts[i]==-1){
			index=i;
		}
	}*/
	int placement=-1;
	/*for(i=1; i<max_num_clusters; i++){
		if ( clusters[i][0][0] == '\0' ){
			index=i;
			break;
		}
	}*/
	for(i=number_of_sequences; i>=0; i--){
		if ( clusters[index][i][0]=='\0' ){
			placement=i;
		}
	}
	if (placement==-1){
		/* Same class of bug as findLeaves(): clusters[index] full means
		 * writing clusters[index][-1], an out-of-bounds strcpy. Fail loudly. */
		fprintf(stderr,"FATAL addFirstCluster: clusters[%d] exhausted (capacity=%d) "
			"node=%d name=%s\n", index, number_of_sequences, node, tree[whichTree][node].name);
		exit(1);
	}
	strcpy(clusters[index][placement],tree[whichTree][node].name);
	tree[whichTree][node].clusterNumber = index;
	for(i=0; i<number_of_sequences+1; i++){
		if (strcmp(clusters[0][i],clusters[index][placement])==0){
			strcpy(cluster_seqs[index][placement],cluster_seqs[0][i]);
		}
	}
}
void findPathToRoot(node** tree, int node, int whichTree, int* foundPath){
	int parent = tree[whichTree][node].down;
	if (parent==-1){ return; }
	if (tree[whichTree][node].nodeToCut==1){
		foundPath[0]=1;
	}
	findPathToRoot(tree,parent,whichTree,foundPath);
}
void findLeavesOfNodeCut(node** tree, int node, int whichTree, int clusterNumber, int kseqs, int firstiter){
	int child1 = tree[whichTree][node].up[0];
	int child2 = tree[whichTree][node].up[1];
	int i;
	if (firstiter>0 && tree[whichTree][node].nodeToCut==1){
		return;
	}
	firstiter++;
	tree[whichTree][node].nodeToCut=1;
	if (tree[whichTree][node].up[0]==-1 && tree[whichTree][node].up[1]==-1){
		printf("clusterNumber: %d name: %s node: %d\n",clusterNumber,tree[whichTree][node].name,node);
		int count=0;
		for(i=kseqs-1; i>=0; i--){
			if (clusters[clusterNumber][i][0]=='\0'){
				count=i;
			}
		}
		strcpy(clusters[clusterNumber][count],tree[whichTree][node].name);
		return;
	}else{
		findLeavesOfNodeCut(tree,child1,whichTree,clusterNumber,kseqs,firstiter);
		findLeavesOfNodeCut(tree,child2,whichTree,clusterNumber,kseqs,firstiter);
	}
}
int findNumberOfClusters(int number_of_possible_clusters){
	int i;
	for(i=0; i<number_of_possible_clusters; i++){
		if (clusters[i][0][0]=='\0'){
			return i;
		}
	}
	return number_of_possible_clusters;
}
void shiftColumns(int kseqs){
	int i,j,k;
	char **tmp = (char**)malloc(kseqs*sizeof(char *));
	for(i=0; i<kseqs; i++){
		tmp[i] = (char *)malloc(MAXNAME*sizeof(char));
	}
	for(i=0; i<MAXNUMBEROFCLUSTERS; i++){
		if (clusters[i][0][0]=='\0'){
			for(j=i; j<MAXNUMBEROFCLUSTERS-1; j++){
				for(k=0; k<kseqs; k++){
					strcpy(tmp[k],clusters[j+1][k]);
					strcpy(clusters[j][k],tmp[k]);
					//strcpy(clusters[j+1][k],'\0');
					memset(clusters[j+1][k],'\0',MAXNAME);
				}
			}
		}
	}
	for(i=0; i<kseqs; i++){
		free(tmp[i]);
	}
	free(tmp);
}
void createTreesForClusters(node** treeArr, int number_of_clusters, int* clusterSize, char*** cluster_seqs, int* rootArr, int threads){
	//int rootArr[number_of_clusters];
	int i=0;
	int j=0;
	int k=0;
	for(i=1; i<number_of_clusters; i++){
		if (clusterSize[i] > 3){
		/* Flat contiguous allocation for cache-friendly row-major access */
		{
			int dim = clusterSize[i]+1;
			double *distMat_flat = (double *)calloc((size_t)dim * dim, sizeof(double));
			distMat = (double **)malloc(dim * sizeof(double *));
			for(j=0; j<dim; j++){
				distMat[j] = distMat_flat + (size_t)j * dim;
			}
		}
		createDistMat_WFA(cluster_seqs[i],distMat,clusterSize[i],threads);
			rootArr[i-1] = NJ(treeArr,distMat,clusterSize[i],i-1,i);
			treeArr[i-1][rootArr[i-1]].bl = 0;
			treeArr[i-1][rootArr[i-1]].depth = 0;
			assignDepth(treeArr,treeArr[i-1][rootArr[i-1]].up[0],treeArr[i-1][rootArr[i-1]].up[1],1,i-1);
			calculateTotalDistanceFromRoot(rootArr[i-1],0.0,i-1);
			rootArr[i-1]=findLongestTipToTip(treeArr,clusterSize[i],i-1,rootArr[i-1]);
		}else{
			rootArr[i-1]=0;
		}
		if (clusterSize[i] > 3){
			free(distMat[0]); /* free contiguous block */
			free(distMat);
		}
	}
}
void clearGlobals(){
	int i,j, k;
	for(i=0;i<STATESPACE;i++){
		RRVAL[i]=0;
		for(j=0; j<STATESPACE;j++){
			LRVEC[i][j]=0;
			RRVEC[i][j]=0;
			PMAT1[i][j]=0;
			PMAT2[i][j]=0;
		}
	}
	for(i=4;i<4;i++){
		RRVALnc[i]=0;
		for(i=4;i<4;i++){
			LRVECnc[i][j]=0;
			RRVECnc[i][j]=0;
		}
	}
	for (i=0;i<4;i++){
		PMATnc[0][i][4]=1.0;//missing data
		PMATnc[1][i][4]=1.0;//missing data
	}
	parameters[0]=0.0;
	for(i=1;i<10;i++){
		parameters[i]=1.0;
	}
}
void inittransitionmatrixnc(double pi[4]){
	int i, j;
	double sum, piT, RIVAL[4], RIVEC[4][4],  A[4][4], workspace[8];
	for (i=0; i<8; i++){
		workspace[i]=0;
	}
	A[0][1]=pi[1]*parameters[4];
	A[0][2]=pi[2]*parameters[5];
	A[0][3]=pi[3]*parameters[6];
	A[1][0]=pi[0]*parameters[4];
	A[1][2]=pi[2]*parameters[7];
	A[1][3]=pi[3]*parameters[8];
	A[2][0]=pi[0]*parameters[5];
	A[2][1]=pi[1]*parameters[7];
	A[2][3]=pi[3]; //unscaled rate of GT = 1.0
	A[3][0]=pi[0]*parameters[6];
	A[3][1]=pi[1]*parameters[8];
	A[3][2]=pi[2]; //unscaled rate of GT = 1.0
	for (i=0; i<4; i++){
		A[i][i]=0.0;
		sum=0.0;
		for (j=0; j<4; j++){
			sum = sum + A[i][j];
		}
		A[i][i] = -sum;
	}
	if (eigen(1, A[0], 4, RRVALnc, RIVAL, RRVECnc[0], RIVEC[0], workspace) != 0){
		printf("Transitions matrix did not converge or contained non-real values!\n");
		exit(-1);
	}
	for (i=0; i<4; i++){
		for (j=0; j<4; j++){
			LRVECnc[i][j] = RRVECnc[i][j];
		}
	}
	if (matinv(RRVECnc[0],4, 4, workspace) != 0){
		printf("Could not invert matrix!\nResults may not be reliable!\n");
	}
}
void maketransitionmatrixnc(int n, double t, int whichRoot){
	int i, j, k;
	double EXPOS[4];
	for (k=0; k<4; k++){
		EXPOS[k] = exp(t*RRVALnc[k]);
		if ( EXPOS[k] < 0.000000 ){
			printf("EXPOS[k]=%e\n",EXPOS[k]);
		}
	}
	for (i=0; i<4; i++){
		for (j=0; j<4; j++){
			PMATnc[n][i][j] = 0.0;
			for (k=0; k<4; k++){
				PMATnc[n][i][j] =  PMATnc[n][i][j] + RRVECnc[k][j]*LRVECnc[i][k]*EXPOS[k];
			}
		}
	}
}
static unsigned long small_max_count = 0, zero_max_count = 0;
void makeconnc(int node, double lambda, int whichRoot, int numbase, int numspec, int** seqArr, int root){
	int i, j, child, seqn, site;
	double L, max;
	child = treeArr[whichRoot][node].up[0];
	if (treeArr[whichRoot][child].up[0]==-1){
		maketransitionmatrixnc(0, lambda*treeArr[whichRoot][child].bl,whichRoot);
		//seqn=child-numspec+1;
		seqn=child;
		for (site=0; site<numbase; site++){
			for (i=0; i<4; i++){
				treeArr[whichRoot][node].likenc[site][i] = PMATnc[0][i][seqArr[seqn][site]];
			}
			//if (site==0 && node ==root) printf("node 10 (b=%i): %lf %lf %lf %lf\n",seqArr[whichRoot][seqn][site],PMATnc[0][0][seqArr[whichRoot][seqn][site]],PMATnc[0][1][seqArr[whichRoot][seqn][site]],PMATnc[0][2][seqArr[whichRoot][seqn][site]],PMATnc[0][3][seqArr[whichRoot][seqn][site]]);
		}
	}else{
		makeconnc(child, lambda, whichRoot, numbase, numspec, seqArr, root);
		maketransitionmatrixnc(0, lambda*treeArr[whichRoot][child].bl,whichRoot);
		for (site=0; site<numbase; site++){
			for (i=0; i<4; i++){
				treeArr[whichRoot][node].likenc[site][i]=0.0;
				for (j=0; j<4; j++){
					treeArr[whichRoot][node].likenc[site][i] += PMATnc[0][i][j]*treeArr[whichRoot][child].likenc[site][j];
				}
			}
		}

	}
	child = treeArr[whichRoot][node].up[1];
	if (treeArr[whichRoot][child].up[1]==-1){
		maketransitionmatrixnc(0,lambda*treeArr[whichRoot][child].bl,whichRoot);
		//seqn=child-numspec+1;
		seqn=child;
		for (site=0; site<numbase; site++){
			for (i=0; i<4; i++){
				treeArr[whichRoot][node].likenc[site][i] = treeArr[whichRoot][node].likenc[site][i]*PMATnc[0][i][seqArr[seqn][site]];
			}
		}
	}else{
		makeconnc(child, lambda,whichRoot, numbase, numspec, seqArr, root);
		maketransitionmatrixnc(0,lambda*treeArr[whichRoot][child].bl,whichRoot);
		for (site=0; site<numbase; site++){
			max=0.0;
			for (i=0; i<4; i++){
				L=0.0;
				for (j=0; j<4; j++){
					L += PMATnc[0][i][j]*treeArr[whichRoot][child].likenc[site][j];
				}
				if ((treeArr[whichRoot][node].likenc[site][i] = treeArr[whichRoot][node].likenc[site][i]*L)>max){
					max = treeArr[whichRoot][node].likenc[site][i];
				}
			}
			// counted, not printed: on a large marker this fires for every site of
			// every big cluster and floods the output; main prints the totals
			if (max<0.00000000001){
				__atomic_add_fetch(&small_max_count, 1, __ATOMIC_RELAXED);
				if (max==0.0) __atomic_add_fetch(&zero_max_count, 1, __ATOMIC_RELAXED);
			}
			for (i=0; i<4; i++){
				treeArr[whichRoot][node].likenc[site][i]=treeArr[whichRoot][node].likenc[site][i]/max;
			}
			UFCnc[site] = UFCnc[site] + log(max);
		}
	}
}
double getlike_gamma(double par[],int whichRoot, int numbase, int root, int numspec, int** seqArr){
	double stand, L, loclike, max, pi[4], gampar[2], d, like = 0.0;
	int i, j, k;
	COUNT2++;
	stand = 1.0+par[1]+par[2]+par[3];
	pi[0]=par[1]/stand;
	pi[1]=par[2]/stand;
	pi[2]=par[3]/stand;
	pi[3]=1.0-pi[0]-pi[1]-pi[2];
	gampar[0]=gampar[1]=par[9];
	/* UFCnc and statevector are pre-allocated by the caller (estimatenucparameters/getposterior_nc).
	 * locloglike flattened to 1D since NUMCAT==1. */
	int own_buffers = 0;
	double *locloglike_flat;
	if (UFCnc == NULL) {
		/* Fallback for standalone calls */
		UFCnc = malloc(numbase*(sizeof(double)));
		statevector = malloc(NUMCAT*(sizeof(double)));
		own_buffers = 1;
	}
	locloglike_flat = (double *)malloc(numbase * sizeof(double));
	definegammaquantiles(NUMCAT, gampar);
	statevector[0]=1.0;
	inittransitionmatrixnc(pi);
	for (j=0; j<NUMCAT; j++){
		for (i=0; i<numbase; i++){
			UFCnc[i]=0.0;
		}
		makeconnc(root, statevector[j],whichRoot,numbase,numspec,seqArr,root);
		for (i=0; i<numbase; i++){
			L=0.0;
			for (k=0;k<4;k++){
				L += treeArr[whichRoot][root].likenc[i][k]*pi[k];
			}
			if (L>0.0) locloglike_flat[i] = log(L) + UFCnc[i];
		}
	}
	for (i=0; i<numbase; i++){
		loclike=0.0;
		max = locloglike_flat[i]; /* NUMCAT==1: single category, no inner loop needed */
		d=0.0; /* locloglike_flat[i] - max == 0 */
		loclike = 1.0; /* exp(0) */
		like = like + log(loclike) + max;
	}
	free(locloglike_flat);
	if (own_buffers) {
		free(statevector); statevector = NULL;
		free(UFCnc); UFCnc = NULL;
	}
	return -like + (double)numbase*log((double)NUMCAT);
}
double like_bl_Arr(double par[2], int whichRoot, int numbase, int root, int numspec, int** seqArr){
	int i, j, s, base;
	double b, p, L=0.0;
	maketransitionmatrixnc(0,par[1],whichRoot);
	for (s=0; s<numbase; s++){
		p=0.0;
		if (treeArr[whichRoot][localnode].up[0]==-1){
			//base = seqArr[whichRoot][localnode-numspecArr[whichRoot]+1][s];
			base = seqArr[localnode][s];
			assert(base >= 0 && base <= 4);
			if (base<4){
				for (j=0; j<4; j++){
					p += localpi[base]*PMATnc[0][base][j]*templike_nc[s][j];
				}
			}else{
				p=1.0;
			}
		}else{
			for (i=0; i<4; i++){
				b=0;
				for (j=0; j<4; j++){
					b += PMATnc[0][i][j]*templike_nc[s][j];
				}
				p += b*localpi[i]*treeArr[whichRoot][localnode].likenc[s][i];
			}
		}
		L += log(p);
	} COUNT++;
	return -L;
}
void maxbl_nc(int node, int parent, double pi[4], int precision, int whichRoot, int numbase, int** seqArr, int root, int numspec){
	double par[2], minpar[2], maxpar[2], L;
	par[1]=treeArr[whichRoot][node].bl; /*This stuff should probably be cleaned up*/
	minpar[1]=MINBL;
	maxpar[1]=MAXBL;
	localpi=pi;
	localnode=node;
	L = findmax_Arr(par, minpar, maxpar, 1, like_bl_Arr, precision, whichRoot, numbase, root, numspec, seqArr);
	treeArr[whichRoot][node].bl = par[1];
}
void recurse_estimatebranchlengths(int node, double pi[4], int precision, int whichRoot, int numbase, int** seqArr, int root, int numspec){
	int i,j, s, parent, otherb, child1, child2;
	double max, bl;
	child1 = treeArr[whichRoot][node].up[0];
	parent = treeArr[whichRoot][node].down;
	bl = treeArr[whichRoot][node].bl;
	if ((otherb = treeArr[whichRoot][parent].up[0])==node){
		otherb = treeArr[whichRoot][parent].up[1];
	}
	maketransitionmatrixnc(1, treeArr[whichRoot][otherb].bl,whichRoot);
	for (s=0; s<numbase; s++){
		for (i=0; i<4; i++){
			max=0.0;
			if (treeArr[whichRoot][otherb].up[0]==-1){
				//templike_nc[s][i] = PMATnc[1][i][seqArr[whichRoot][otherb-numspec+1][s]]; /*if(s==0) printf("temp[s][%i]: %lf (b=%i, %lf), ",i,templike_nc[s][i],seq[otherb-numspec+1][s], PMATnc[1][i][seq[otherb-numspec+1][s]]);*/
				templike_nc[s][i] = PMATnc[1][i][seqArr[otherb][s]]; /*if(s==0) printf("temp[s][%i]: %lf (b=%i, %lf), ",i,templike_nc[s][i],seq[otherb-numspec+1][s], PMATnc[1][i][seq[otherb-numspec+1][s]]);*/
			}else{
				templike_nc[s][i]=0.0;
				for (j=0; j<4; j++){
					templike_nc[s][i]=templike_nc[s][i]+treeArr[whichRoot][otherb].likenc[s][j]*PMATnc[1][i][j];
				}
			}
			if ((templike_nc[s][i]=templike_nc[s][i]*treeArr[whichRoot][parent].posteriornc[s][i])>max){
				max=templike_nc[s][i];
			}
		}
	}
	maxbl_nc(node,  parent, pi,precision,whichRoot, numbase, seqArr, root, numspec);
	maketransitionmatrixnc(0, treeArr[whichRoot][node].bl,whichRoot);
	for (s=0; s<numbase; s++){
		max=0.0;
		for (i=0; i<4; i++){
			treeArr[whichRoot][node].posteriornc[s][i]=0.0;
			for (j=0; j<4; j++){
				treeArr[whichRoot][node].posteriornc[s][i] = treeArr[whichRoot][node].posteriornc[s][i] + PMATnc[0][i][j]*templike_nc[s][j];
			}
			if (treeArr[whichRoot][node].posteriornc[s][i]>max){//more hysterical underflow protection
				max=treeArr[whichRoot][node].posteriornc[s][i];
			}
		}
		for (i=0; i<4; i++){
			treeArr[whichRoot][node].posteriornc[s][i]=treeArr[whichRoot][node].posteriornc[s][i]/max;
		}
	}
	if (child1>-1){
		child2 = treeArr[whichRoot][node].up[1];
		recurse_estimatebranchlengths(child1, pi, precision, whichRoot, numbase, seqArr, root, numspec);
		recurse_estimatebranchlengths(child2, pi, precision, whichRoot, numbase, seqArr, root, numspec);
	}
}
void estimatebranchlengths(double par[10], int precision, int whichRoot, int numbase, int root, int numspec, int** seqArr){
	int i, j, s, child1, child2;
	double stand, pi[4];
	for (i=0; i<10; i++){
		currentestimate[i]=par[i];
	}
	doNRinits(1);
	stand = 1.0+par[1]+par[2]+par[3];
	pi[0]=par[1]/stand;
	pi[1]=par[2]/stand;
	pi[2]=par[3]/stand;
	pi[3]=1.0-pi[0]-pi[1]-pi[2];
	child1 = treeArr[whichRoot][root].up[0];
	child2 = treeArr[whichRoot][root].up[1];
	/* templike_nc is pre-allocated by estimatenucparameters/getposterior_nc */
	if ((treeArr[whichRoot][child2].bl=treeArr[whichRoot][child2].bl+treeArr[whichRoot][child1].bl-MINBL)<MINBL){
		treeArr[whichRoot][child2].bl=MINBL;
	}
	treeArr[whichRoot][child1].bl=MINBL;
	getlike_gamma(par,whichRoot,numbase,root,numspec,seqArr); /*this is not necessary if the likelihood fucntion has already been called*/
	maketransitionmatrixnc(0, treeArr[whichRoot][child2].bl+treeArr[whichRoot][child1].bl,whichRoot);
	for (s=0; s<numbase; s++){
		for (i=0; i<4; i++){
			treeArr[whichRoot][root].posteriornc[s][i] = 1.0;/*tree[child1].likenc[s][i];*/
			if (treeArr[whichRoot][child2].up[0]>-1){
				treeArr[whichRoot][child1].posteriornc[s][i]=0.0;
				for (j=0; j<4; j++){
					treeArr[whichRoot][child1].posteriornc[s][i] += treeArr[whichRoot][child2].likenc[s][j]*PMATnc[0][i][j];
				}
			}else{
				//treeArr[whichRoot][child1].posteriornc[s][i] = PMATnc[0][i][seqArr[whichRoot][child2-numspec+1][s]];
				treeArr[whichRoot][child1].posteriornc[s][i] = PMATnc[0][i][seqArr[child2][s]];
			}
		}
		if (s==0){
			//printf("node %d initialization: %lf %lf %lf %lf\n",root,treeArr[whichRoot][root].posteriornc[s][0],treeArr[whichRoot][root].posteriornc[s][1],treeArr[whichRoot][root].posteriornc[s][2],treeArr[whichRoot][root].posteriornc[s][3]);
			//printf("Initial child 1 like: %lf %lf %lf %lf\n",treeArr[whichRoot][child1].likenc[s][0],treeArr[whichRoot][child1].likenc[s][1],treeArr[whichRoot][child1].likenc[s][2],treeArr[whichRoot][child1].likenc[s][3]);
		}
	}
	if (treeArr[whichRoot][child1].up[0]>-1){
		recurse_estimatebranchlengths(treeArr[whichRoot][child1].up[0], pi, precision, whichRoot, numbase, seqArr, root, numspec);
	}
	if (treeArr[whichRoot][child1].up[1]>-1){
		recurse_estimatebranchlengths(treeArr[whichRoot][child1].up[1], pi, precision, whichRoot, numbase, seqArr, root, numspec);
	}
	recurse_estimatebranchlengths(child2, pi, precision,whichRoot, numbase, seqArr, root, numspec);
	/* templike_nc freed by caller (estimatenucparameters/getposterior_nc) */
	freeNRinits(1);
}
double maximizelikelihoodnc_globals(double parameters[10], int precision, int whichRoot, int numbase, int** seqArr, int root, int numspec){
	//optimization function starts counting at 1 so arrays have dimensionality n+1
	int i;
	double L, lowbound[10], upbound[10];
	doNRinits(10);
	for (i=1; i<10; i++){
		lowbound[i]=0.05;
		upbound[i]=20.0;
	}
	lowbound[9]=0.3;
	L=findmax_Arr(parameters, lowbound, upbound, 9, getlike_gamma, precision, whichRoot, numbase, root, numspec, seqArr);
	freeNRinits(10);
	return L;
}
void print_branch_lengths(node** treeArr, int node, int whichRoot){
	printf("NODE: %d BL: %lf\n",node,treeArr[whichRoot][node].bl);
	if ( treeArr[whichRoot][node].up[0] != -1){
		print_branch_lengths(treeArr,treeArr[whichRoot][node].up[0],whichRoot);
		print_branch_lengths(treeArr,treeArr[whichRoot][node].up[1],whichRoot);
	}
}
void estimatenucparameters(int whichRoot, int numbase, int root, int numspec, int** seqArr){
	double L;
	int i;
	COUNT=COUNT2=0;
	clearGlobals();
	/* Pre-allocate scratch buffers once for all ML iterations.
	 * These globals are used by estimatebranchlengths and getlike_gamma. */
	templike_nc = malloc(numbase*(sizeof(double *)));
	for (i=0; i<numbase; i++){
		templike_nc[i]=malloc(4*(sizeof(double)));
	}
	UFCnc = malloc(numbase*(sizeof(double)));
	statevector = malloc(NUMCAT*(sizeof(double)));

	estimatebranchlengths(parameters,0, whichRoot, numbase, root, numspec,seqArr);
	L=maximizelikelihoodnc_globals(parameters,0,whichRoot,numbase,seqArr,root,numspec);
	estimatebranchlengths(parameters,0, whichRoot, numbase, root, numspec,seqArr);
	L=maximizelikelihoodnc_globals(parameters,0,whichRoot,numbase,seqArr,root,numspec);
	estimatebranchlengths(parameters,1, whichRoot, numbase, root, numspec,seqArr);
	L=maximizelikelihoodnc_globals(parameters,0,whichRoot,numbase,seqArr,root,numspec);
	estimatebranchlengths(parameters,2, whichRoot, numbase, root, numspec,seqArr);
	L=maximizelikelihoodnc_globals(parameters,2,whichRoot,numbase,seqArr,root,numspec);
	estimatebranchlengths(parameters,2, whichRoot, numbase, root, numspec,seqArr);
	estimatebranchlengths(parameters,2, whichRoot, numbase, root, numspec,seqArr);

	/* Free scratch buffers */
	for (i=0; i<numbase; i++){
		free(templike_nc[i]);
	}
	free(templike_nc); templike_nc = NULL;
	free(UFCnc); UFCnc = NULL;
	free(statevector); statevector = NULL;
}
void makeposterior_nc(int node, int whichRoot, int numbase, int** seqArr){
	int i,j, s, parent, otherb, child1, child2, b;
	double bl, max;
	child1 = treeArr[whichRoot][node].up[0];
	child2 = treeArr[whichRoot][node].up[1];
	parent = treeArr[whichRoot][node].down;
	bl = treeArr[whichRoot][node].bl;
	maketransitionmatrixnc(0, bl,whichRoot);
	if ((otherb = treeArr[whichRoot][parent].up[0])==node){
		otherb = treeArr[whichRoot][parent].up[1];
	}
	maketransitionmatrixnc(1, treeArr[whichRoot][otherb].bl,whichRoot);
	for (s=0; s<numbase; s++){
		if (treeArr[whichRoot][otherb].up[0]>-1){
			for (i=0; i<4; i++){
				templike_nc[s][i]=0;
				for (j=0; j<4; j++){
					templike_nc[s][i] += treeArr[whichRoot][otherb].likenc[s][j]*PMATnc[1][i][j];
				}
				templike_nc[s][i]=templike_nc[s][i]*treeArr[whichRoot][parent].posteriornc[s][i];
			}
		}else{
			b=seqArr[otherb][s];
			for (i=0; i<4; i++){
				templike_nc[s][i] = PMATnc[1][i][b]*treeArr[whichRoot][parent].posteriornc[s][i];
			}
		}
		for (i=0; i<4; i++){
			treeArr[whichRoot][node].posteriornc[s][i]=0.0;
			max=0.0;
			for (j=0; j<4; j++){
				if ((treeArr[whichRoot][node].posteriornc[s][i] = treeArr[whichRoot][node].posteriornc[s][i] + PMATnc[0][i][j]*templike_nc[s][j])>max){
					max=treeArr[whichRoot][node].posteriornc[s][i];//more underflow protection
				}
			}
		}
		for (i=0; i<4; i++){
			treeArr[whichRoot][node].posteriornc[s][i]=treeArr[whichRoot][node].posteriornc[s][i]/max;
		}
	}
		if (treeArr[whichRoot][child1].up[0]>-1){
			makeposterior_nc(child1,whichRoot,numbase,seqArr);
		}
		if (treeArr[whichRoot][child2].up[0]>-1){
			makeposterior_nc(child2,whichRoot,numbase,seqArr);
		}
}
void getposterior_nc(int whichRoot, int numbase, int root, int numspec, int** seqArr){
	int i, j, s, k, parent, b, notdonebefore;
	double p, sum, pi[4], stand, **templike;
	/* Pre-allocate scratch buffers for getlike_gamma and makeposterior_nc */
	templike_nc = malloc(numbase*(sizeof(double *)));
	for (i=0; i<numbase; i++){
		templike_nc[i]=malloc(4*(sizeof(double)));
	}
	UFCnc = malloc(numbase*(sizeof(double)));
	statevector = malloc(NUMCAT*(sizeof(double)));
	getlike_gamma(parameters,whichRoot,numbase,root,numspec,seqArr); /*need to call likelihood again*/
	stand = 1.0+parameters[1]+parameters[2]+parameters[3];
	pi[0]=parameters[1]/stand;
	pi[1]=parameters[2]/stand;
	pi[2]=parameters[3]/stand;
	pi[3]=1.0-pi[0]-pi[1]-pi[2];
	for (s=0; s<numbase; s++){
		for (i=0; i<4; i++){
			treeArr[whichRoot][root].posteriornc[s][i] = 1.0;
		}
	}
	if (treeArr[whichRoot][treeArr[whichRoot][root].up[0]].up[0]>-1){
		makeposterior_nc(treeArr[whichRoot][root].up[0],whichRoot,numbase,seqArr);
	}
	if (treeArr[whichRoot][treeArr[whichRoot][root].up[1]].up[0]>-1){
		makeposterior_nc(treeArr[whichRoot][root].up[1],whichRoot,numbase,seqArr);
	}
	for (j=0; j<2*numspec-1; j++){
		if (treeArr[whichRoot][j].up[0]>-1){
			for (s=0; s<numbase; s++) {
				sum = 0.0;
				for (i=0; i<4; i++){
					sum = sum + (treeArr[whichRoot][j].posteriornc[s][i]=treeArr[whichRoot][j].likenc[s][i]*treeArr[whichRoot][j].posteriornc[s][i]*pi[i]);
				}
				for (i=0; i<4; i++){
					treeArr[whichRoot][j].posteriornc[s][i] = treeArr[whichRoot][j].posteriornc[s][i]/sum;
				}
			}
		}else{
			for (s=0; s<numbase; s++) {
				notdonebefore=1;
				b=seqArr[j][s];
				if (b==4){
					if (notdonebefore==1) {
						maketransitionmatrixnc(0, treeArr[whichRoot][j].bl,whichRoot);
						notdonebefore=0;
					}
					parent=treeArr[whichRoot][j].down;
					sum = 0.0;
					for (i=0; i<4; i++){
						treeArr[whichRoot][j].posteriornc[s][i]=0.0;
						for (k=0; k<4; k++){
							treeArr[whichRoot][j].posteriornc[s][i] += treeArr[whichRoot][parent].posteriornc[s][k]*PMATnc[0][i][k];
						}
						sum = sum + (treeArr[whichRoot][j].posteriornc[s][i]=treeArr[whichRoot][j].posteriornc[s][i]*pi[i]);
					}
					for (i=0; i<4; i++){
						treeArr[whichRoot][j].posteriornc[s][i] = treeArr[whichRoot][j].posteriornc[s][i]/sum;
					}
				}else{
					for (i=0; i<4; i++){
						if (i==b){
							treeArr[whichRoot][j].posteriornc[s][i]=1.0;
						}else{
							treeArr[whichRoot][j].posteriornc[s][i]=0.0;
						}
					}
				}
			}
		}
	}
	for (i=0; i<numbase; i++){
		free(templike_nc[i]);
	}
	free(templike_nc); templike_nc = NULL;
	free(UFCnc); UFCnc = NULL;
	free(statevector); statevector = NULL;
}
void initialize_assignment_mem(type_of_PP**** PP, int numberOfRoots,int* numspec, int* numbase){
	int i, j, k;
	PP = (type_of_PP ****)malloc(numberOfRoots*sizeof(type_of_PP ***));
		for(i=0; i<numberOfRoots;i++){
			PP[i] = (type_of_PP ***)malloc((2*numspec[i+1]-1)*sizeof(type_of_PP **));
			for(j=0; j<2*numspec[i+1]-1; j++){
				PP[i][j] = (type_of_PP **)malloc((numbase[j])*sizeof(type_of_PP *));
				for(k=0; k<numbase[j];k++){
					PP[i][j][k] = (type_of_PP *)malloc(4*(sizeof(type_of_PP)));
				}
			}
		}
}
void store_PPs(type_of_PP**** PP, int numberOfRoots,int* numspec, int* numbase){
	int i, j, k, l;
	for(i=0; i<numberOfRoots; i++){
		if ( numspec[i+1] > 3){
		for (j=0; j<2*numspec[i+1]-1; j++){
			for (k=0; k<numbase[i]; k++){
				for (l=0; l<4; l++){
					//if ( treeArr[i][j].posteriornc[k][l] == -1 ){
					//	PP[i][j][k][l] = -1;
					//}else{
						PP[i][j][k][l] = (type_of_PP)(1.0-treeArr[i][j].posteriornc[k][l]);//This need to change if we change type for this variable
					//}
				}
			}
		}
		}
	}
}
int printRootSeqs(char** rootSeqs, node** treeArr, int numbase, int root, int whichRoot, int* gapped, int first_time, Options opt){
	type_of_PP minimum;
	int index,i,j,k;
	int counter=0;
	//for(i=0; i<numberOfRoots;i++){
	//printf("NUMBASE: %d\n",numbase);
	//if ( clusterSize[i+1] > 3){
	for(j=0;j<numbase;j++){
		//minimum=PP[i][rootArr[i]][j][0];
		if ( gapped [j] != 1){
		minimum=1.0-treeArr[whichRoot][root].posteriornc[j][0];
		index=0;
		for(k=0;k<4;k++){
			if (minimum > 1.0-treeArr[whichRoot][root].posteriornc[j][k]){
				minimum=1.0-treeArr[whichRoot][root].posteriornc[j][k];
				index=k;
			}
				//if( PP[i][rootArr[i]][j][k] == -1){
				//	index=-1;
				//}
		}
		char base;
		if (index==0){ base='A'; }
		else if (index ==1 ){ base='C'; }
		else if (index==2 ){ base='G'; }
		else if (index==3 ){base='T'; }
		rootSeqs[whichRoot][counter]=base;
		counter++;
		}
	}
	rootSeqs[whichRoot][counter]='\0';
	//}else{
	//	strcpy(rootSeqs[i],cluster_seqs[i+1][0]);
	//}
	//}
	//for(i=0;i<numberOfRoots;i++){
	if (opt.root[0] != '\0' ){
		FILE* root_sequences_file;
		if ( first_time == 1){
			if (( root_sequences_file = fopen(opt.root,"w")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
		}
		if ( first_time == 0 ){
			if (( root_sequences_file = fopen(opt.root,"a")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
		}
		fprintf(root_sequences_file,">%d\n",whichRoot);
		for(j=0;j<counter;j++){
			//if ( gapped[j] != 1 ){
				fprintf(root_sequences_file,"%c",rootSeqs[whichRoot][j]);
			//}
		}
		fprintf(root_sequences_file,"\n");
		fclose(root_sequences_file);
	}
	//}
	return counter;
}
void swap(int* xp, int* yp){
	int temp = *xp;
	*xp = *yp;
	*yp = temp;
}
void selectionSort( int* arr, int n){
	int i, j, min_idx;
	for (i = 0; i < n - 1; i++) {
		min_idx = i;
		for (j = i + 1; j < n; j++){
			if (arr[j] < arr[min_idx]){
				min_idx = j;
			}
		}
		swap(&arr[min_idx], &arr[i]);
	}
}
void saveChooseKSeq( FILE* fasta, int* chooseK, char*** clusters, char*** cluster_seqs, int maximum_seq, int kseqs){
	char buffer[maximum_seq];
	int i=0;
	int j=0;
	int k=0;
	char *s;
	int size;
	int last_size=0;
	int save_on=0;
	while( fgets(buffer,maximum_seq,fasta) != NULL ){
		s = strtok(buffer,"\n");
		if (s != NULL){
		size=strlen(s);
		if ( buffer[0] == '>' && k < kseqs && i==chooseK[k] ){
			if (k != 0){
				last_size=strlen(cluster_seqs[0][k-1]);
				cluster_seqs[0][k-1][last_size]='\0';
			}
			for(j=1;j<size;j++){
				clusters[0][k][j-1]=buffer[j];
			}
			clusters[0][k][j-1] = '\0';
			i++;
			k++;
			save_on=1;
		}else if ( buffer[0] == '>' ){
			i++;
			save_on=0;
		}else if ( save_on == 1 ){
			last_size=strlen(cluster_seqs[0][k-1]);
			int buffer_index=0;
			for(j=last_size;j<last_size+size;j++){
				cluster_seqs[0][k-1][j]=buffer[buffer_index];
				buffer_index++;
			}
		}
		}
	}
}
int readInTaxonomy(int numberOfLinesToRead, FILE* taxonomy_file, int* assignedReads){
	char* buffer;
	char* accession;
	char* lineTaxonomy;
	int i=0;
	int j=0;
	buffer = (char *)malloc(sizeof(char)*FASTA_MAXLINE);
	char *s;
	int lineNumber=0;
	while(fgets(buffer,FASTA_MAXLINE,taxonomy_file)!=NULL){
		accession = strtok(buffer,"\t");
		lineTaxonomy = strtok(NULL,"\n");
		assert(strlen(accession) <= MAXNAME);
		if ( assignedReads[i] != lineNumber ){
			strcpy(readsStruct->taxonomy[j],lineTaxonomy);
			j++;
			if (j==numberOfLinesToRead){
				break;
			}
		}else{
			i++;
		}
		lineNumber++;
	}
	free(buffer);
}
int readInXNumberOfLines(int numberOfLinesToRead, gzFile query_reads, int* assignedReads, int max_read_name, int max_read_length, int iter, int kseqs, int* skipped, int* assignedSeqs, int* fasta_specs, FILE* taxonomy_file, Options opt){
	char* buffer;
	char* query;
	buffer = (char *)malloc(sizeof(char)*max_read_length);
	char seqname[max_read_name+1];
	int size;
	char *s;
	int i;
	int refresh=0;
	query = (char *)malloc(sizeof(char)*max_read_length);
	int k;
	int finished=0;
	for(i=0; i<fasta_specs[0]; i++){
		if (assignedSeqs[i]==-1){
			finished=-1;
		}
	}
	if ( finished==0 ){
		return 0;
	}
	/* Position k at the first seed at or after iter. k==kseqs simply means no
	 * seed remains ahead of us -- it does NOT mean there is no data left. The
	 * `finished` scan above is the only valid end-of-data test.
	 *
	 * This used to `return 0` here, which silently abandoned every unassigned
	 * record positioned after the highest seed index. Those records were then
	 * marked assigned wholesale at end of round, so they never reached any
	 * cluster: a silent truncation of the tail of the input, whose length
	 * depended on where the last random seed happened to land (63,298 seqs at
	 * -r 2000 lost exactly the last 38; 705,019 at -r 2130 lost 1,027).
	 *
	 * Note this is NOT a revert to the pre-ca8336b `k <= kseqs`, which papered
	 * over the same problem by reading assignedReads[kseqs] out of bounds and
	 * comparing against heap garbage. k stays strictly bounded below. */
	for(k=0; k<kseqs; k++){
		if ( iter <= assignedReads[k] ){
			break;
		}
	}
	int m=0;
	int countLines=0;
	int n=k;
	int lineNumber=iter;
	char* accession;
	char* lineTaxonomy;
	int j=0;
	if ( opt.hasTaxFile==1){
	while(fgets(buffer,FASTA_MAXLINE,taxonomy_file)!=NULL){
		accession = strtok(buffer,"\t");
		lineTaxonomy = strtok(NULL,"\n");
		assert(strlen(accession) <= max_read_name);
		if ( n < kseqs && assignedReads[n] != lineNumber && assignedSeqs[lineNumber] == -1){
			strcpy(readsStruct->taxonomy[j],lineTaxonomy);
			j++;
			if (j==numberOfLinesToRead){
				break;
			}
		/*}else if (assignedSeqs[lineNumber] == -1){
			strcpy(readsStruct->taxonomy[j],lineTaxonomy);
			j++;
			if (j==numberOfLinesToRead){
				break;
			}*/
		}else if ( n < kseqs && assignedReads[n] == lineNumber  ){
			n++;
		}
		lineNumber++;
	}
	}
	int save_seq=0;
	while(gzgets(query_reads,buffer,max_read_length)!=NULL){
		s = strtok(buffer,"\n");
		countLines++;
		if ( s != NULL ){
			size = strlen(s);
			/* Admit any unassigned record that is not the next seed. Once the
			 * seeds are exhausted (k==kseqs) nothing ahead can be a seed, so
			 * every remaining unassigned record is admissible -- previously
			 * they all fell through to the silent `else if (buffer[0]=='>')`
			 * below and were dropped. The k>=kseqs test short-circuits before
			 * assignedReads[k], so the out-of-bounds read stays fixed.
			 *
			 * buffer[0] is tested first: on the last record's sequence line iter
			 * equals the number of sequences, one past the end of assignedSeqs. */
			if ( buffer[0] == '>' && (k >= kseqs || iter != assignedReads[k]) && assignedSeqs[iter] == -1 ){
				if (refresh >= numberOfLinesToRead){
					break;
				}
				for(i=1; i<size; i++){
					seqname[i-1]=buffer[i];
				}
				seqname[i-1] = '\0';
				strcpy(readsStruct->name[refresh],seqname);
				for (i=0; i<max_read_name+1; i++){
					seqname[i]='\0';
				}
				iter++;
				refresh++;
				save_seq=1;
				skipped[m]=1;
				m++;
			}else if ( save_seq == 1 && buffer[0] != '>' && assignedSeqs[iter-1] == -1){
				for(i=0; i<size; i++){
					query[i]=toupper(buffer[i]);
				}
				query[size]='\0';
				int last_size=0;
				if ( readsStruct->sequence[refresh-1][0] != '\0' ){
					last_size=strlen(readsStruct->sequence[refresh-1]);
				}
				int buffer_index=0;
				for(i=last_size; i<last_size+size; i++){
					readsStruct->sequence[refresh-1][i] = query[buffer_index];
					buffer_index++;
				}
				/* Chunk is full and this record's sequence is complete -- stop here,
				 * with the stream positioned exactly on the next header.
				 *
				 * last_size==0 means this was the record's first sequence line, so
				 * for the single-line FASTA this tool requires ("expects sequence
				 * in 1 line") the record is now complete regardless of its length.
				 * That last clause used to be `size >= MIN_SEQ`, which left a gap:
				 * a FIRST line shorter than MIN_SEQ (100bp) matched neither break,
				 * so the loop ran on and consumed the NEXT header, which then hit
				 * the `refresh >= numberOfLinesToRead` guard and broke *without*
				 * advancing iter. That desynced iter from the true file position
				 * for the rest of the round: seeds stopped matching and were
				 * emitted twice, and saveForLater recorded shifted absolute
				 * indices, so already-printed records were re-read next round.
				 * Net effect was an exact one-for-one swap -- 6,969 accessions
				 * duplicated and 6,969 dropped on a 63,298-sequence input whose
				 * sequences are 52% shorter than MIN_SEQ.
				 *
				 * last_size!=0 keeps the original behaviour: a continuation line
				 * shorter than MIN_SEQ ends a multi-line record, while a long one
				 * means more lines may follow. */
				if( refresh==numberOfLinesToRead && ( last_size == 0 || size < MIN_SEQ ) ){
					break;
				}
			}else if ( k < kseqs && iter == assignedReads[k] && buffer[0] == '>'){
				save_seq=0;
				k++;
				iter++;
				skipped[m]=-1;
				m++;
			}else if ( buffer[0] == '>' && assignedSeqs[iter]==1 ){
				save_seq=0;
				iter++;
				skipped[m]=-1;
				m++;
			}else if ( buffer[0] == '>'){
				iter++;
				save_seq=0;	
			}else{
				save_seq=0;
			}
		}
	}
	free(buffer);
	free(query);
	/* A full pass that admitted nothing means this round has no work left, so
	 * tell the caller's chunk loop to stop. That loop terminates on a 0 return,
	 * and until now the seed-exhaustion early return above was what produced it
	 * -- which is precisely why removing that return (to stop discarding the
	 * tail) would otherwise spin forever: at EOF the function kept returning a
	 * non-zero iter and the caller called it again unchanged. */
	if ( refresh == 0 ){
		return 0;
	}
	return iter;
}
void calculateTotalDistanceFromRoot(int node, double distance,int whichTree){
	int child1 = treeArr[whichTree][node].up[0];
	int child2 = treeArr[whichTree][node].up[1];
	treeArr[whichTree][node].distanceFromRoot = distance + treeArr[whichTree][node].bl;
	if ( child1 != -1 && child2 != -1){
		calculateTotalDistanceFromRoot(child1,distance + treeArr[whichTree][node].bl,whichTree);
		calculateTotalDistanceFromRoot(child2,distance + treeArr[whichTree][node].bl,whichTree);
	}
}
double calculateAverageDistanceBetweenClusters(node** tree, int number_of_leaves, int number_of_clusters, double** distMatForAVG){
	int i,j,k,l;
	int m=0;
	int numPairs=0;
	double totalDistance1=0;
	unsigned long n = number_of_clusters;
	//unsigned long number_of_combinations = factorial(n-1)/(factorial(2)*factorial(n-3));
	unsigned long number_of_combinations = binomialCoeff(n,2);
	//printf("number_of_combinations is %d\n",number_of_combinations);
	//double* distances = (double*)malloc(number_of_combinations*sizeof(double));
	//double distances[number_of_combinations];
	//need to fix this
	double distances[2*number_of_combinations];
	/* number_of_clusters is one past the last cluster. These loops stopped one
	 * short of it, so the last cluster was left out, and two clusters gave 0/0. */
	for(i=1; i<number_of_clusters; i++){
		for(j=i+1; j<number_of_clusters; j++){
			totalDistance1=0;
			numPairs=0;
			for(k=0; k<number_of_leaves; k++){
				for(l=0; l<number_of_leaves; l++){
					if ( tree[0][k].clusterNumber == i && tree[0][l].clusterNumber == j ){
						/*int lca = findLCA(tree,k,l);
						double* distance = (double *)malloc(1*sizeof(double));
						distance[0]=0;
						calculateDistance(tree,k,lca,distance);
						calculateDistance(tree,l,lca,distance);
						totalDistance1 = totalDistance1 + distance[0];*/
						/*int index1=0;
						int index2=0;
						int m=0;
						for(m=0; m<number_of_leaves; m++){
							if (strcmp(clusters[0][m],tree[0][k].name)==0){
								index1=m;
							}
							if (strcmp(clusters[0][m],tree[0][l].name)==0){
								index2=m;
							}
						}*/
						totalDistance1 = totalDistance1 + distMatForAVG[l][k];
						numPairs++;
						//free(distance);
					}
				}
			}
			distances[m] = totalDistance1/numPairs;
			m++;
		}
		//distances[i] = totalDistance1/numPairs;
	}
	double avg = 0;
	for(i=0; i<m; i++){
		//printf("AVG[%d]: %lf\n",i,distances[i]);
		avg = avg + distances[i];
	}
	//free(distances);
	return avg/m;
}
void assignClusters(int number_of_clusters, node** tree, int node){
	int child1 = tree[0][node].up[0];
	int child2 = tree[0][node].up[1];
	if ( child1 == -1 && child2 == -1 ){
		if ( tree[0][node].clusterNumber==0 ){
			tree[0][node].clusterNumber = number_of_clusters+1;
		}
	}else{
		assignClusters(number_of_clusters,tree,child1);
		assignClusters(number_of_clusters,tree,child2);
	}
}
void findGappedSites(int* gapped, int numbase, int numseqs, int** seqArr){
	int i,j;
	int gap=0;
	for(i=0; i<numbase; i++){
		gap=0;
		for(j=0; j<numseqs; j++){
			if (seqArr[j][i]==4){
				gap++;
			}
		}
		if ( gap > numseqs/2 ){
			gapped[i]=1;
		}
	}
}
int main(int argc, char **argv){
	Options opt;
	opt.number_of_clusters = -1;
	opt.number_of_kseqs=-1;
	opt.slash=0;
	opt.default_directory=1;
	opt.numthreads=1;
	opt.hasTaxFile=0;
	opt.output_fasta=0;
	opt.clstr_format=1;
	opt.use_nw=0;
	opt.number_of_desc=10;
	opt.numberOfLinesToRead=0; // 0 = read all sequences in one pass (overridden by -l)
	opt.average=-1.0;
	opt.min_cluster_size=0;
	opt.max_cluster_size=0;
	strcpy(opt.output_directory,"");
	memset(opt.output_file,'\0',2000);
	memset(opt.root,'\0',1000);
	parse_options(argc, argv, &opt);
	if ( opt.number_of_clusters == -1 ){
		fprintf(stderr,"Number of desired clusters is a required argument please supply the number with -b\n");
		exit(1);
	}
	if (opt.number_of_kseqs == -1 ){
		fprintf(stderr,"Number of r sequences to be chosen at random for initial clusters is a required argument please supply the number with -r\n");
		exit(1);
	}
	FILE* fasta_for_clustering;
	if (( fasta_for_clustering = fopen(opt.fasta,"r")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
	int number_of_sequences = 0;
	int* fasta_specs = (int *)malloc(5*sizeof(int));
	setNumSeq(fasta_for_clustering,fasta_specs);
	printf("Number of sequences: %d\n",fasta_specs[0]);
	//printf("Longest sequence: %d\n",fasta_specs[1]);
	//printf("Longest name: %d\n",fasta_specs[2]);
	/* Pre-adjustment for -m/-x cluster size enforcement */
	int max_possible_clusters = opt.number_of_clusters;
	if (opt.max_cluster_size > 0) {
		int min_clusters_needed = (fasta_specs[0] + opt.max_cluster_size - 1) / opt.max_cluster_size;
		if (min_clusters_needed > opt.number_of_clusters) {
			printf("Adjusting -b from %d to %d for -x %d constraint\n",
				   opt.number_of_clusters, min_clusters_needed, opt.max_cluster_size);
			opt.number_of_clusters = min_clusters_needed;
		}
		max_possible_clusters = min_clusters_needed * 2; /* headroom for subdivision */
		if (max_possible_clusters < opt.number_of_clusters) {
			max_possible_clusters = opt.number_of_clusters;
		}
	}
	/* Auto-increase kseqs if needed to satisfy clusters <= kseqs */
	if (opt.number_of_kseqs < opt.number_of_clusters) {
		printf("Warning: adjusting -r from %d to %d (must be >= -b)\n",
			   opt.number_of_kseqs, opt.number_of_clusters);
		opt.number_of_kseqs = opt.number_of_clusters;
	}
	if (opt.number_of_clusters > fasta_specs[0] || opt.number_of_clusters < 2){
		printf("please enter a number of clusters > 1 and less than the number of sequences provided\n");
	//	exit(1);
	}
	if (opt.number_of_clusters > opt.number_of_kseqs){
		printf("the number of clusters is > the number of random sequences, please choose -r and -b so that -r < -b\n");
		exit(1);
	}
	if (opt.number_of_kseqs > fasta_specs[0] ){
		printf("the number of random sequences for initial clusters is > the number of sequences supplied in the input FASTA file. Please choose -r so that it is less than or equal to the number of sequences in the input FASTA file\n");
		exit(1);
	}
	fasta_specs[4] = (max_possible_clusters > opt.number_of_clusters
					  ? max_possible_clusters : opt.number_of_clusters) + 1;
	// Default -l to total sequence count (read all in one pass)
	if (opt.numberOfLinesToRead <= 0 || opt.numberOfLinesToRead > fasta_specs[0]){
		opt.numberOfLinesToRead = fasta_specs[0];
	}
	printf("Number of clusters: %d\n",fasta_specs[4]-1);
	fclose(fasta_for_clustering);
	printf("Number of threads: %d\n",opt.numthreads);
	int i,j;
	//char** seqNames = (char **)malloc(fasta_specs[0]*sizeof(char *));
	//char** sequences = (char **)malloc(fasta_specs[0]*sizeof(char *));
	//for(i=0; i<fasta_specs[0]; i++){
	//	seqNames[i]=(char *)malloc((fasta_specs[2]+1)*sizeof(char));
	//	sequences[i]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
	//}
	//hashmap_init(&map, hashmap_hash_string, hashmap_compare_string, fasta_specs[0]);
	//if (( fasta_for_clustering = fopen(opt.fasta,"r")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
	//readInFasta(fasta_for_clustering,seqNames,sequences);
	//fclose(fasta_for_clustering);
	int kseqs = opt.number_of_kseqs;
	char** taxonomy;
	FILE* taxonomyFile;
	struct hashmap taxMap;
	if (opt.hasTaxFile==1){
		taxonomy = (char **)malloc(fasta_specs[0]*sizeof(char *));
		for(i=0; i<fasta_specs[0]; i++){
			taxonomy[i]=(char *)malloc(FASTA_MAXLINE*sizeof(char));
		}
		hashmap_init(&taxMap, hashmap_hash_string, hashmap_compare_string, 4*fasta_specs[0]);
		if (( taxonomyFile = fopen(opt.taxonomy,"r")) == (FILE *) NULL ) fprintf(stderr,"TAXONOMY file could not be opened.\n");
		readInTaxFile(taxonomyFile,taxonomy,taxMap);
		fclose(taxonomyFile);
	}
	int* assignedSeqs;
	int* chooseK = (int *)malloc(kseqs*sizeof(int));
	int numberOfUnAssigned=fasta_specs[0];
	//clusters = (char***)malloc((fasta_specs[3]+1)*sizeof(char **));
	clusters = (char***)malloc((fasta_specs[4]+1)*sizeof(char **));
	//char*** cluster_seqs = (char***)malloc((fasta_specs[3]+1)*sizeof(char **));
	char*** cluster_seqs = (char***)malloc((fasta_specs[4]+1)*sizeof(char **));
	
	for(i=0; i<fasta_specs[4]+1; i++){
		clusters[i]=(char **)malloc(kseqs*sizeof(char *));
		cluster_seqs[i]=(char **)malloc(kseqs*sizeof(char *));
		for(j=0; j<kseqs; j++){
			clusters[i][j]=(char *)malloc((fasta_specs[2]+1)*sizeof(char));
			//clusters[i][j][0]='\0';
			memset(clusters[i][j],'\0',fasta_specs[2]+1);
			cluster_seqs[i][j]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
			//cluster_seqs[i][j][0]='\0';
			memset(cluster_seqs[i][j],'\0',fasta_specs[1]+1);
		}
	}
	int numberOfNodesToCut=0;
	int numberOfSequencesLeft=fasta_specs[0];
	int starting_number_of_clusters=1;
	char*** clstr;
	int** clstr_lengths;
	//struct hashmap assignedSeqs;
	//hashmap_init(&assignedSeqs, hashmap_hash_string, hashmap_compare_string, 4*fasta_specs[0]);
	//char** assigned = (char **)malloc(fasta_specs[0]*sizeof(char **));
	//for(i=0; i<fasta_specs[0]; i++){
	//	assigned[i] = (char *)malloc(MAXNAME*sizeof(char));
	//	assigned[i][0]='\0';
	//}
	//START THE LOOP
	//numberOfUnAssigned=0;
	int* sequencesToClusterLater = (int *)malloc((fasta_specs[0]-kseqs)*sizeof(int));
	double lastTime=0;
	double average_of_cut_branch_lengths=0;
	while(numberOfUnAssigned>3){
	//printf("starting number of clusters: %d\n",starting_number_of_clusters);
	//struct hashmap seqsToCompare;
	//hashmap_init(&seqsToCompare, hashmap_hash_string, hashmap_compare_string, numberOfSequencesLeft);
	//char*** cluster_seqs = (char***)malloc(fasta_specs[3]*sizeof(char **));
	if ( numberOfUnAssigned < fasta_specs[0] ){
	for(i=0; i<fasta_specs[4]+1; i++){
		//cluster_seqs[i]=(char **)malloc(kseqs*sizeof(char *));
		for(j=0; j<kseqs; j++){
			//cluster_seqs[i][j]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
			memset(cluster_seqs[i][j],'\0',fasta_specs[1]+1);
			memset(clusters[i][j],'\0',fasta_specs[2]+1);
		}
	}
	}
	//clearSequencesToAssignLater(sequencesToClusterLater,fasta_specs);
	numberOfNodesToCut=0;
	for(i=0; i<kseqs; i++){
		chooseK[i]=-1;
	}
	if (numberOfUnAssigned < fasta_specs[0] ){
		//kseqs = (numberOfUnAssigned + (4-1))/4;
		//opt.number_of_clusters = (numberOfUnAssigned + (2-1))/2;
		if (kseqs > numberOfUnAssigned){
			kseqs=numberOfUnAssigned;
		}
		//opt.number_of_clusters = numberOfUnAssigned - 1;
		//opt.number_of_clusters = kseqs-1;
	}
	printf("kseq is %d\n",kseqs);
	printf("number_of_clusters is %d\n",opt.number_of_clusters);
	struct timespec tstart={0,0}, tend={0,0};
	clock_gettime(CLOCK_MONOTONIC, &tstart);
	printf("Choosing %d sequences at random...\n",kseqs);
	int choosing=0;
		srand(42);
	while(choosing==0){
		int random_number = generateRandom(numberOfSequencesLeft-1);
		int index=0;
		for(i=kseqs-1; i>=0; i--){
			if (chooseK[i]==-1){
				index=i;
			}
		}
		int dontadd =0;
		for(i=0; i<index; i++){
			if (chooseK[i]==random_number){
				dontadd = 1;
			}
		}
		if (dontadd==0){
			chooseK[index] = random_number;
			//hashmap_put(&seqsToCompare,seqNames[random_number],1);
			//hashmap_put(&assignedSeqs,seqNames[random_number],1);
			//int place=-1;
			//for(j=fasta_specs[0]-1; j>=0; j--){
			//	if ( assigned[j][0]=='\0' ){
			//		place=j;
			//	}
			//}
			//strcpy(assigned[place],seqNames[random_number]);
		}
		if (chooseK[kseqs-1]!=-1){
			choosing=1;
		}
	}
	selectionSort(chooseK,kseqs);
	if ( numberOfUnAssigned < fasta_specs[0] ){
		j=0;
		for(i=0; i<numberOfUnAssigned; i++){
			if ( chooseK[j] == i ){
				chooseK[j] = sequencesToClusterLater[i];
				j++;
			}
		}
	}
	if (( fasta_for_clustering = fopen(opt.fasta,"r")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
	saveChooseKSeq(fasta_for_clustering,chooseK,clusters,cluster_seqs,fasta_specs[1]+1,kseqs);
	fclose(fasta_for_clustering);
	//for(i=0; i<kseqs; i++){
	//	strcpy(clusters[numberOfNodesToCut][i],seqNames[chooseK[i]]);
	//	strcpy(cluster_seqs[numberOfNodesToCut][i],sequences[chooseK[i]]);
	//}
	clock_gettime(CLOCK_MONOTONIC, &tend);
	printf("Took %lf seconds\n",((double)tend.tv_sec + 1.0e-9*tend.tv_nsec) - ((double)tstart.tv_sec + 1.0e-9*tstart.tv_nsec));
	/* Flat contiguous allocation for cache-friendly row-major access */
	{
		int dim = kseqs + 1;
		double *distMat_flat = (double *)calloc((size_t)dim * dim, sizeof(double));
		distMat = (double **)malloc(dim * sizeof(double *));
		for(i=0; i<dim; i++){
			distMat[i] = distMat_flat + (size_t)i * dim;
		}
	}
	//char** seqsInCluster = (char **)malloc(MAXNUMBEROFKSEQS*sizeof(char *));
	//for(i=0; i<MAXNUMBEROFKSEQS; i++){
	//	seqsInCluster[i] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
		//printf("seqsInCluster[%d]: %s\n",i,seqsInCluster[i]);
	//}
	//for(i=0; i<kseqs; i++){
	//	strcpy(seqsInCluster[i],sequences[chooseK[i]]);
	//}
	printf("Creating distance matrix...\n");
	clock_gettime(CLOCK_MONOTONIC, &tstart);
	if ( opt.use_nw ==0 ){
		createDistMat_WFA(cluster_seqs[0],distMat,kseqs,opt.numthreads);
	}else{
		createDistMat(cluster_seqs[0],distMat,kseqs,fasta_specs);
	}
	//for(i=0; i<MAXNUMBEROFKSEQS; i++){
	//	free(seqsInCluster[i]);
	//}
	//free(seqsInCluster);
	double** distMatForAVG = (double **)malloc((kseqs)*sizeof(double *));
	for(i=0; i<kseqs; i++){
		distMatForAVG[i] = (double *)malloc((kseqs)*sizeof(double));
	}
	for(i=0; i<kseqs; i++){
		for(j=0; j<kseqs; j++){
			if ( distMat[i][j] == 0 && i != j){
				distMatForAVG[i][j] = distMat[j][i];
			}else{
				distMatForAVG[i][j] = distMat[i][j];
			}
		}
	}
	//for(i=0; i<300; i++){
	//	for(j=0; j<300; j++){
	//		if (distMat[i][j]==0 && i !=j){
	//			printf("distMat[%d][%d]=0\n",i,j);
	//		}
	//	}
	//}
	clock_gettime(CLOCK_MONOTONIC, &tend);
	printf("Took %lf seconds\n",((double)tend.tv_sec + 1.0e-9*tend.tv_nsec) - ((double)tstart.tv_sec + 1.0e-9*tstart.tv_nsec));
	//int* clusterSize = (int *)malloc((fasta_specs[3]+1)*sizeof(int));
	int* clusterSize = (int *)malloc((fasta_specs[4]+1)*sizeof(int));
	clusterSize[0]=kseqs;
	//print_distance_matrix(distMat,clusters,0,opt.number_of_kseqs);
	//node **tree = malloc((fasta_specs[3]+1)*sizeof(node *));
	node **tree = malloc(sizeof(node *));
	for(i=0; i<1; i++){
		tree[i]=(node *)malloc((2*kseqs-1)*sizeof(node));
		for(j=0; j<kseqs; j++){
			tree[i][j].name=(char *)malloc((fasta_specs[2]+1)*sizeof(char));
			tree[i][j].nodeToCut=0;
			tree[i][j].nodeToCut=0;
			tree[i][j].clusterNumber=0;
		}
		for(j=kseqs; j<2*kseqs-1; j++){
			tree[i][j].nodeToCut=0;
			tree[i][j].clusterNumber=0;
		}
	}
	int root = NJ(tree,distMat,kseqs,0,0);
	free(distMat[0]); /* free contiguous block */
	free(distMat);
	tree[0][root].bl=0;
	get_number_descendants(tree,root,0);
	assignDepth(tree,tree[0][root].up[0],tree[0][root].up[1],1,0);
	//calculateTotalDistanceFromRoot(tree,root,0,0);
	double* branchLengths = (double *)malloc((2*kseqs-1)*sizeof(double));
	for(i=0; i<2*kseqs-1; i++){
		branchLengths[i] = tree[0][i].bl;
	}
	int* indexArray = (int *)malloc((2*kseqs-1)*sizeof(int));
	sortArray(branchLengths,indexArray,kseqs);
	printf("Longest Branch: %lf node: %d\n",branchLengths[0],indexArray[0]);
	free(branchLengths);
	//numberOfNodesToCut = findMaxClade(tree,kseqs,distMatForAVG);
	//if ( numberOfUnAssigned == fasta_specs[0] ){
	for(i=0; i<2*kseqs-1; i++){
		//if (tree[0][indexArray[i]].nd > 1 && numberOfNodesToCut < opt.number_of_clusters-1){
		if ( numberOfNodesToCut < opt.number_of_clusters-1 && tree[0][indexArray[i]].nd > opt.number_of_desc){
		//if ( tree[0][indexArray[i]].bl > 0.03 && tree[0][indexArray[i]].nd > 1){
			//printf("cutting at node %d\n",indexArray[i]);
			numberOfNodesToCut++;
			//printdescendants(tree,indexArray[i],numberOfNodesToCut,0,kseqs);
			tree[0][indexArray[i]].nodeToCut=1;
			if ( numberOfUnAssigned == fasta_specs[0] ){
				average_of_cut_branch_lengths = average_of_cut_branch_lengths + tree[0][indexArray[i]].bl;
			}else if ( numberOfUnAssigned < fasta_specs[0] && tree[0][indexArray[i]].bl < average_of_cut_branch_lengths ){
				numberOfNodesToCut--;
				tree[0][indexArray[i]].nodeToCut=0;
			}
			//clearDescendants(tree,tree[0][indexArray[i]].up[0],0);
			//clearDescendants(tree,tree[0][indexArray[i]].up[1],0);
			//updateNumberOfDescendants(tree,indexArray[i],tree[0][indexArray[i]].nd,0);
			//findLeavesOfNodeCut(tree,indexArray[i],0,numberOfNodesToCut,kseqs,0);	
			//printf("updating tree\n");
		}
	}
	if ( numberOfUnAssigned == fasta_specs[0] ){
		average_of_cut_branch_lengths = average_of_cut_branch_lengths/numberOfNodesToCut;
	}
	printf("Average of cut branch lengths: %lf\n",average_of_cut_branch_lengths);
	//}
	/*if ( numberOfUnAssigned <fasta_specs[0]){
		for(i=0; i<2*kseqs-1; i++){
			if ( numberOfNodesToCut < opt.number_of_clusters-1 *//*&& tree[0][indexArray[i]].nd > 1*//*){
				if ( tree[0][tree[0][indexArray[i]].up[0]].nodeToCut != 1 && tree[0][tree[0][indexArray[i]].up[1]].nodeToCut != 1 && indexArray[i] != root){
				tree[0][indexArray[i]].nodeToCut=1;
				assignClusters(numberOfNodesToCut,tree,indexArray[i]);
				numberOfNodesToCut=0;
				for(j=0; j<kseqs; j++){
					if (tree[0][j].clusterNumber > numberOfNodesToCut){
						numberOfNodesToCut = tree[0][j].clusterNumber;
					}
				}
				double thisTime = calculateAverageDistanceBetweenClusters(tree,kseqs,numberOfNodesToCut+2,distMatForAVG);
				if ( thisTime <= lastTime ){
					break;
				}else{
					for(j=0; j<kseqs; j++){
						if ( tree[0][j].clusterNumber == numberOfNodesToCut ){
							tree[0][j].clusterNumber--;
						}
					}
					numberOfNodesToCut--;
				}
				tree[0][indexArray[i]].nodeToCut=0;
				}
			}
		}
	}*/
	int how_many_cuts = numberOfNodesToCut;
	printf("made %d cuts\n",numberOfNodesToCut);
	/* indexArray freed after cluster size enforcement (below) */
	//struct hashmap clusterhash;
	//hashmap_init(&clusterhash, hashmap_hash_string, hashmap_compare_string, fasta_specs[0]);
	int* parentcuts = (int *)malloc((2*kseqs-1)*sizeof(int));
	for(i=0; i<2*kseqs-1; i++){
		parentcuts[i]=-1;
	}
	//int** clusterarr = (int **)malloc(kseqs*sizeof(int *));
	//for(i=0; i<kseqs; i++){
	//	clusterarr[i] = (int *)malloc(kseqs*sizeof(int));
	//	for(j=0; j<kseqs; j++){
	//		clusterarr[i][j]=-1;
	//	}
	//}
	findLeaves(tree,root,0,parentcuts,cluster_seqs,kseqs);
	free(parentcuts);
	//int* nodeArrays = (int *)malloc(100*sizeof(int));
	//int key;
	//hashmap_iter(&clusterhash);
		//int i=0;
		//for(i=0; i<100; i++){
		//	printf("key %d: %d\n",key,nodeArrays[i]);
		//}
	//}
	//int* firstNodeCut=(int *)malloc(1*sizeof(int));
	//firstNodeCut[0]=-1;
	//findFirstNodeCut(tree,root,0,firstNodeCut);
	//printf("first node cut is %d\n",firstNodeCut[0]);
	//if ( firstNodeCut[0] != -1){
		//addFirstCluster(tree,root,firstNodeCut[0],0,parentcuts);
	//}
	//makeClustersFromNodeCuts(tree,root,0,1,kseqs);
	int* foundPath = malloc(1*sizeof(int));
	foundPath[0]=0;
	int index;
	for(i=1; i<fasta_specs[4]+1; i++){
		if ( clusters[i][0][0] == '\0' ){
			index=i;
			break;
		}
	}
	for(i=0; i<kseqs; i++){
		foundPath[0]=0;
		findPathToRoot(tree,i,0,foundPath);
		//printf("found path node %d: %d\n",i,foundPath[0]);
		if (foundPath[0]==0){
			addFirstCluster(tree,i,0,parentcuts,kseqs-1,fasta_specs[4]+1,cluster_seqs,index);
		}
	}
	//for(i=0; i<kseqs; i++){
	//	free(clusterarr[i]);
	//}
	//free(clusterarr);
	free(foundPath);
	//printtree(tree,0,kseqs);
	//shiftColumns(kseqs);
	//numberOfNodesToCut++;
	//if ( tree[0][root].nodeToCut != 1 ){
	//	printf("root is not 1\n");
	//	printdescendants(tree,root,numberOfNodesToCut,0,kseqs);
	//	numberOfNodesToCut++;
	//}
	numberOfNodesToCut=findNumberOfClusters(fasta_specs[4]+1);
	int largestCluster=0;
	int sum_kseq=0;
	for(i=1; i<numberOfNodesToCut; i++){
		clusterSize[i]=countNumInCluster(i,kseqs);
		printf("number in cluster%d: %d\n",i,clusterSize[i]);
		if (clusterSize[i] > largestCluster){
			largestCluster = clusterSize[i];
		}
		sum_kseq = sum_kseq + clusterSize[i];
	}
	printf("largest cluster is %d\n",largestCluster);
	printf("sum of clusters is %d\n",sum_kseq);
	/* ================================================================
	 * MAX cluster size enforcement: additional cuts for oversized clusters
	 * ================================================================ */
	if (opt.max_cluster_size > 0 && numberOfUnAssigned > opt.max_cluster_size) {
		int seqs_for_predict = numberOfUnAssigned;
		int max_enforce_rounds = 50;
		int target_cuts = how_many_cuts;
		int enforce_round;
		for (enforce_round = 0; enforce_round < max_enforce_rounds; enforce_round++) {
			/* Check if any cluster exceeds max predicted final size */
			int any_oversized = 0;
			for (i = 1; i < numberOfNodesToCut; i++) {
				int predicted = (int)((double)clusterSize[i] * seqs_for_predict / kseqs);
				if (predicted > opt.max_cluster_size) {
					any_oversized = 1;
					printf("  Cluster %d: %d seeds, predicted %d > max %d\n",
						   i, clusterSize[i], predicted, opt.max_cluster_size);
				}
			}
			if (!any_oversized) break;

			/* Increase target cuts and redo from scratch */
			target_cuts += 2;
			printf("MAX enforcement round %d: increasing to %d cuts\n",
				   enforce_round + 1, target_cuts);

			/* Reset nodeToCut on all nodes */
			for (i = 0; i < 2*kseqs-1; i++) {
				tree[0][i].nodeToCut = 0;
			}
			/* Reset cluster assignments */
			for (i = 1; i < fasta_specs[4]+1; i++) {
				for (j = 0; j < kseqs; j++) {
					memset(clusters[i][j], '\0', fasta_specs[2]+1);
					memset(cluster_seqs[i][j], '\0', fasta_specs[1]+1);
				}
			}
			for (i = 0; i < kseqs; i++) {
				tree[0][i].clusterNumber = 0;
			}

			/* Redo cutting with more cuts (progressively lower threshold) */
			int newCuts = 0;
			int enforce_min_desc = opt.number_of_desc;
			/* First pass: normal threshold */
			for (i = 0; i < 2*kseqs-1; i++) {
				if (newCuts < target_cuts && tree[0][indexArray[i]].nd > enforce_min_desc) {
					newCuts++;
					tree[0][indexArray[i]].nodeToCut = 1;
				}
			}
			/* If not enough cuts, progressively lower threshold down to 2 */
			while (newCuts < target_cuts && enforce_min_desc > 2) {
				enforce_min_desc = enforce_min_desc / 2;
				if (enforce_min_desc < 2) enforce_min_desc = 2;
				for (i = 0; i < 2*kseqs-1; i++) {
					if (newCuts < target_cuts && tree[0][indexArray[i]].nd > enforce_min_desc
						&& tree[0][indexArray[i]].nodeToCut == 0) {
						newCuts++;
						tree[0][indexArray[i]].nodeToCut = 1;
					}
				}
			}
			if (newCuts <= how_many_cuts) break; /* No new cuts possible */

			/* Redo cluster assignment */
			int* pc_enforce = (int *)malloc((2*kseqs-1)*sizeof(int));
			for (i = 0; i < 2*kseqs-1; i++) pc_enforce[i] = -1;
			findLeaves(tree, root, 0, pc_enforce, cluster_seqs, kseqs);
			free(pc_enforce);

			int enforce_idx;
			for (i = 1; i < fasta_specs[4]+1; i++) {
				if (clusters[i][0][0] == '\0') { enforce_idx = i; break; }
			}
			int* fp_enforce = malloc(sizeof(int));
			for (i = 0; i < kseqs; i++) {
				fp_enforce[0] = 0;
				findPathToRoot(tree, i, 0, fp_enforce);
				if (fp_enforce[0] == 0) {
					addFirstCluster(tree, i, 0, NULL, kseqs-1,
									fasta_specs[4]+1, cluster_seqs, enforce_idx);
				}
			}
			free(fp_enforce);

			/* Recount */
			numberOfNodesToCut = findNumberOfClusters(fasta_specs[4]+1);
			largestCluster = 0;
			sum_kseq = 0;
			for (i = 1; i < numberOfNodesToCut; i++) {
				clusterSize[i] = countNumInCluster(i, kseqs);
				if (clusterSize[i] > largestCluster) largestCluster = clusterSize[i];
				sum_kseq += clusterSize[i];
			}
		}
		if (enforce_round > 0) {
			/* Recompute average_of_cut_branch_lengths */
			average_of_cut_branch_lengths = 0;
			int nc = 0;
			for (i = 0; i < 2*kseqs-1; i++) {
				if (tree[0][i].nodeToCut == 1) {
					average_of_cut_branch_lengths += tree[0][i].bl;
					nc++;
				}
			}
			if (nc > 0) average_of_cut_branch_lengths /= nc;
			how_many_cuts = target_cuts;
			printf("MAX enforcement complete: %d clusters after %d rounds\n",
				   numberOfNodesToCut - 1, enforce_round);
		}
	}
	/* ================================================================
	 * MIN cluster size enforcement: merge undersized clusters
	 * ================================================================ */
	if (opt.min_cluster_size > 0 && numberOfNodesToCut > 2) {
		int seqs_for_min = numberOfUnAssigned;
		int merge_rounds = 0;
		int max_merge_rounds = 200;
		while (merge_rounds < max_merge_rounds) {
			int smallest = -1;
			int smallest_pred = 2147483647;
			for (i = 1; i < numberOfNodesToCut; i++) {
				if (clusterSize[i] == 0) continue;
				int predicted = (int)((double)clusterSize[i] * seqs_for_min / kseqs);
				if (predicted < opt.min_cluster_size && predicted < smallest_pred) {
					smallest_pred = predicted;
					smallest = i;
				}
			}
			if (smallest == -1) break;

			/* Don't merge if only one active cluster */
			int active = 0;
			for (i = 1; i < numberOfNodesToCut; i++) {
				if (clusterSize[i] > 0) active++;
			}
			if (active <= 1) break;

			/* Find nearest non-empty cluster (by index proximity) */
			int merge_target = -1;
			int offset;
			for (offset = 1; offset < numberOfNodesToCut; offset++) {
				if (smallest + offset < numberOfNodesToCut &&
					clusterSize[smallest + offset] > 0) {
					merge_target = smallest + offset;
					break;
				}
				if (smallest - offset >= 1 &&
					clusterSize[smallest - offset] > 0) {
					merge_target = smallest - offset;
					break;
				}
			}
			if (merge_target == -1) break;

			int target_pred = (int)((double)clusterSize[merge_target] * seqs_for_min / kseqs);
			printf("Merging cluster %d (%d seeds, ~%d final) into cluster %d (%d seeds, ~%d final)\n",
				   smallest, clusterSize[smallest], smallest_pred,
				   merge_target, clusterSize[merge_target], target_pred);

			/* Move sequences from smallest cluster to merge_target */
			int tgt_end = clusterSize[merge_target];
			if (tgt_end + clusterSize[smallest] > kseqs) {
				printf("WARNING: merge of cluster %d into %d would exceed array bounds (%d + %d > %d), skipping\n",
					   smallest, merge_target, tgt_end, clusterSize[smallest], kseqs);
				break;
			}
			for (j = 0; j < clusterSize[smallest]; j++) {
				strcpy(clusters[merge_target][tgt_end + j], clusters[smallest][j]);
				strcpy(cluster_seqs[merge_target][tgt_end + j], cluster_seqs[smallest][j]);
				memset(clusters[smallest][j], '\0', fasta_specs[2]+1);
				memset(cluster_seqs[smallest][j], '\0', fasta_specs[1]+1);
			}
			clusterSize[merge_target] += clusterSize[smallest];
			clusterSize[smallest] = 0;
			merge_rounds++;
		}
		if (merge_rounds > 0) {
			/* Renumber to remove gaps */
			int new_idx = 1;
			for (i = 1; i < numberOfNodesToCut; i++) {
				if (clusterSize[i] > 0) {
					if (new_idx != i) {
						for (j = 0; j < clusterSize[i]; j++) {
							strcpy(clusters[new_idx][j], clusters[i][j]);
							strcpy(cluster_seqs[new_idx][j], cluster_seqs[i][j]);
							memset(clusters[i][j], '\0', fasta_specs[2]+1);
							memset(cluster_seqs[i][j], '\0', fasta_specs[1]+1);
						}
						clusterSize[new_idx] = clusterSize[i];
						clusterSize[i] = 0;
					}
					new_idx++;
				}
			}
			numberOfNodesToCut = new_idx;
			/* Recompute largestCluster */
			largestCluster = 0;
			sum_kseq = 0;
			for (i = 1; i < numberOfNodesToCut; i++) {
				if (clusterSize[i] > largestCluster) largestCluster = clusterSize[i];
				sum_kseq += clusterSize[i];
			}
			printf("MIN enforcement complete: %d clusters after %d merges\n",
				   numberOfNodesToCut - 1, merge_rounds);
		}
	}
	/* Free indexArray (deferred from after initial cutting) */
	free(indexArray);
	/* Print final cluster summary after enforcement */
	if (opt.max_cluster_size > 0 || opt.min_cluster_size > 0) {
		printf("Final clusters after enforcement:\n");
		for (i = 1; i < numberOfNodesToCut; i++) {
			int predicted = (int)((double)clusterSize[i] * numberOfUnAssigned / kseqs);
			printf("  cluster %d: %d seeds, predicted final %d\n", i, clusterSize[i], predicted);
		}
	}
	//for(i=0; i<clusterSize[numberOfNodesToCut-1]; i++){
	//	for(j=0; j<kseqs; j++){
	//		if (strcmp(clusters[0][j],clusters[numberOfNodesToCut-1][i])==0){
	//			break;
	//		}
	//	}
	//	strcpy(cluster_seqs[numberOfNodesToCut-1][i],cluster_seqs[0][j]);
	//}
	double average_distance=0;
	if ( numberOfNodesToCut > 2 && how_many_cuts > 1 ){
		average_distance = calculateAverageDistanceBetweenClusters(tree,kseqs,numberOfNodesToCut,distMatForAVG);
	}else{
		average_distance = 1;
	}
	printf("average is %lf\n",average_distance);
	for(i=0; i<kseqs; i++){
		free(distMatForAVG[i]);
	}
	free(distMatForAVG);
	printf("printing initial clusters...\n");
	if ( opt.output_fasta==1 ){
		printInitialClusters(starting_number_of_clusters,numberOfNodesToCut,clusterSize,opt,kseqs,taxMap,opt.hasTaxFile,clusters,cluster_seqs);
	}
	if ( opt.clstr_format==1 ){
		if (numberOfNodesToCut > MAXNUMBEROFCLUSTERS) {
			printf("Warning: skipping .clstr format (%d clusters > MAXNUMBEROFCLUSTERS=%d)\n",
				   numberOfNodesToCut - 1, MAXNUMBEROFCLUSTERS);
		} else {
		printf("saving clustr format...\n");
		if (numberOfUnAssigned == fasta_specs[0]){
			clstr = (char ***)malloc(MAXNUMBEROFCLUSTERS*sizeof(char **));
			clstr_lengths = (int **)malloc(MAXNUMBEROFCLUSTERS*sizeof(int *));
			for(i=0; i<MAXNUMBEROFCLUSTERS; i++){
				clstr[i] = (char **)malloc(fasta_specs[0]*sizeof(char *));
				clstr_lengths[i] = (int *)malloc(fasta_specs[0]*sizeof(int));
				for(j=0; j<fasta_specs[0]; j++){
					clstr_lengths[i][j] = -1;
					clstr[i][j] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
					memset(clstr[i][j],'\0',fasta_specs[2]+1);
				}
			}
		}
		printInitialClusters_CLSTR(starting_number_of_clusters,numberOfNodesToCut,clusterSize,opt,kseqs,fasta_specs[1],clstr,clstr_lengths,cluster_seqs);
		} /* end else (clusters fit in MAXNUMBEROFCLUSTERS) */
	}
	//if (numberOfUnAssigned == kseqs){ break;}
	if ( numberOfNodesToCut > 0 ){
		lastTime = average_distance;
	}
	printf("new average: %lf\n",average_distance);
	printf("number of nodes to cut: %d\n",numberOfNodesToCut);
	//printtree(tree,0,kseqs);
	/*clock_gettime(CLOCK_MONOTONIC, &tstart);
	printf("Calculating pairwise average...\n");
	double average_distance = 0;
	average_distance = calculateAverageDist_WFA(cluster_seqs,clusterSize,opt.numthreads,numberOfNodesToCut);
	printf("Average distance: %lf\n",average_distance);*/
	//printtree(tree,0,kseqs);
	for(j=0; j<kseqs; j++){
		free(tree[0][j].name);
	}
	free(tree[0]);
	free(tree);
	int count=0;
	treeArr = (node **)malloc((numberOfNodesToCut-1)*sizeof(node *));
	for(i=0; i<numberOfNodesToCut-1; i++){
		if (clusterSize[i+1] > 3){
			treeArr[i]=malloc((2*clusterSize[i+1]-1)*sizeof(node));
			for(j=0; j<clusterSize[i+1]; j++){
				treeArr[i][j].name = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
			//treeArr[i][j].likenc = malloc(FASTA_MAXLINE*sizeof(double *));
			//treeArr[i][j].posteriornc = malloc(FASTA_MAXLINE*sizeof(double *));
			//int n;
			//for(n=0; n<FASTA_MAXLINE; n++){
			//	treeArr[i][j].likenc[n] = malloc(4*sizeof(double));
			//	treeArr[i][j].posteriornc[n] = malloc(4*sizeof(double));
			//}
			}
		//for(j=clusterSize[i+1]; j<2*clusterSize[i+1]-1; j++){
		//	treeArr[i][j].likenc = malloc(FASTA_MAXLINE*sizeof(double *));
		//	treeArr[i][j].posteriornc = malloc(FASTA_MAXLINE*sizeof(double *));
		//	int n;
		//	for(n=0; n<FASTA_MAXLINE; n++){
		//		treeArr[i][j].likenc[n] = malloc(4*sizeof(double));
		//		treeArr[i][j].posteriornc[n] = malloc(4*sizeof(double));
		//	}
		//}
			}
	}
	for(i=0; i<4; i++){
		PMATnc[0][i][4]=1.0;
		PMATnc[0][i][4]=1.0;
	}
	//allocateMemForTreeArr(numberOfNodesToCut-1,clusterSize,treeArr,kseqs);
	int* rootArr = (int *)malloc(numberOfNodesToCut*sizeof(int));
	createTreesForClusters(treeArr,numberOfNodesToCut,clusterSize,cluster_seqs,rootArr,opt.numthreads);
	for(i=0; i<numberOfNodesToCut-1; i++){
		if (clusterSize[i+1] > 3){
			for(j=0; j<clusterSize[i+1]; j++){
				free(treeArr[i][j].name);
			}
		}
	}
	//char** kalign_args = (char **)malloc(2*sizeof(char *));
	//kalign_args[0] = (char*)malloc(100*sizeof(char));
	//kalign_args[1] = (char*)malloc(100*sizeof(char));
	//strcpy(kalign_args[0],"test_CO1.1000.fasta");
	//strcpy(kalign_args[1],"test_dbug/test_kalign_MSA.fasta");
	int k,l,m;
	int *numbase = (int *)malloc((numberOfNodesToCut-1)*sizeof(int));
	rootSeqs = (char **)malloc((numberOfNodesToCut-1)*(sizeof(char *)));
	rootSeqLens = (int *)malloc((numberOfNodesToCut-1)*sizeof(int)); // OPT6: Allocate length cache
	for(i=0; i<numberOfNodesToCut-1; i++){
		//seqArr[i] = (int **)malloc(clusterSize[i+1]*sizeof(int *));
		//for(j=0; j<clusterSize[i+1]; j++){
		//	seqArr[i][j] = (int *)malloc((FASTA_MAXLINE)*sizeof(int));
		//		for(k=0; k<(FASTA_MAXLINE); k++){
		//			seqArr[i][j][k]=0;
		//		}
		//}
		numbase[i] = 0;
		int first_time = 0;
		if (numberOfUnAssigned == fasta_specs[0] && i==0){
			first_time=1;
		}
		if (clusterSize[i+1] > 3){
			int** seqArr= (int **)malloc(clusterSize[i+1]*sizeof(int *));
			//main_kalign(1,kalign_args,clusterSize[i+1],clusters[i+1],cluster_seqs[i+1],seqArr,numbase,i);
			main_kalign(clusterSize[i+1],clusters[i+1],cluster_seqs[i+1],seqArr,numbase,i,opt.numthreads);
			int* gapped = (int*)malloc(numbase[i]*sizeof(int));
			for(j=0; j<numbase[i]; j++){
				gapped[j]=0;
			}
			findGappedSites(gapped,numbase[i],clusterSize[i+1],seqArr);
			for(j=0; j<2*clusterSize[i+1]-1; j++){
				treeArr[i][j].likenc = malloc(numbase[i]*sizeof(double *));
				treeArr[i][j].posteriornc = malloc(numbase[i]*sizeof(double *));
				int n;
				for(n=0; n<numbase[i]; n++){
					treeArr[i][j].likenc[n] = malloc(4*sizeof(double));
					treeArr[i][j].posteriornc[n] = malloc(4*sizeof(double));
				}
			}
			estimatenucparameters(i,numbase[i],rootArr[i],clusterSize[i+1],seqArr);
			getposterior_nc(i,numbase[i],rootArr[i],clusterSize[i+1],seqArr);
			for(j=0; j<clusterSize[i+1]; j++){
				free(seqArr[j]);
			}
			free(seqArr);
			for(j=0; j<2*clusterSize[i+1]-1; j++){
				if (j != rootArr[i]){
					for(k=0; k<numbase[i]; k++){
						free(treeArr[i][j].likenc[k]);
						free(treeArr[i][j].posteriornc[k]);
					}
					free(treeArr[i][j].likenc);
					free(treeArr[i][j].posteriornc);
				}
			}
			rootSeqs[i]=(char *)malloc((numbase[i]+1)*(sizeof(char)));
			for(j=0; j<numbase[i]+1; j++){
				rootSeqs[i][j]='\0';
			}
			int new_numbase=printRootSeqs(rootSeqs,treeArr,numbase[i],rootArr[i],i,gapped,first_time,opt);
			for(j=0; j<numbase[i]; j++){
				free(treeArr[i][rootArr[i]].likenc[j]);
				free(treeArr[i][rootArr[i]].posteriornc[j]);
			}
			free(treeArr[i][rootArr[i]].likenc);
			free(treeArr[i][rootArr[i]].posteriornc);
			free(treeArr[i]);
			numbase[i] = new_numbase;
		}else{
			int random_number = generateRandom(clusterSize[i+1]-1);
			//printf("random: %d clusterSize: %d\n",random_number,clusterSize[i+1]);
			numbase[i] = strlen(cluster_seqs[i+1][random_number]);
			rootSeqs[i]=(char *)malloc((numbase[i]+1)*(sizeof(char)));
			strcpy(rootSeqs[i],cluster_seqs[i+1][random_number]);
			if ( opt.root[0] != '\0' ){
				FILE* root_sequences_file;
				if ( first_time == 1 ){
					if (( root_sequences_file = fopen(opt.root,"w")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
				}
				if ( first_time ==0 ){
					if (( root_sequences_file = fopen(opt.root,"a")) == (FILE *) NULL ) fprintf(stderr,"FASTA file could not be opened.\n");
				}
				fprintf(root_sequences_file,">random%d\n",i);
				fprintf(root_sequences_file,"%s\n",rootSeqs[i]);
				fclose(root_sequences_file);
			}
		}
	}
	// OPT6: Populate root sequence length cache from numbase
	for(i=0; i<numberOfNodesToCut-1; i++){
		rootSeqLens[i] = numbase[i];
	}
	free(rootArr);
	//free(kalign_args[0]);
	//free(kalign_args[1]);
	//free(kalign_args);
	//for(i=0; i<numberOfNodesToCut-1; i++){
	//	for(j=0; j<clusterSize[i+1]; j++){
	//		free(seqArr[i][j]);
	//	}
	//	free(seqArr[i]);
	//}
	//free(seqArr);
	//for(i=0; i<numberOfNodesToCut-1;i++){
	//	rootSeqs[i]=(char *)malloc((numbase[i]+1)*(sizeof(char)));
	//}
	//printRootSeqs(rootSeqs,treeArr,numberOfNodesToCut-1,numbase,rootArr,clusterSize,cluster_seqs);
	//for(i=0; i<numberOfNodesToCut-1;i++){
	//	PP[i] = (type_of_PP ***)malloc((2*clusterSize[i+1]-1)*sizeof(type_of_PP **));
	//	for(j=0; j<2*clusterSize[i+1]-1; j++){
	//		PP[i][j] = (type_of_PP **)malloc((numbase[i])*sizeof(type_of_PP *));
	//		for(k=0; k<numbase[i];k++){
	//			PP[i][j][k] = (type_of_PP *)malloc(4*(sizeof(type_of_PP)));
	//		}
	//	}
	//}
	//initialize_assignment_mem(PP,numberOfNodesToCut-1,clusterSize,numbase);
	//store_PPs(PP,numberOfNodesToCut-1,clusterSize,numbase);
	//for(i=0; i<numberOfNodesToCut-1; i++){
	//	if ( clusterSize[i+1] > 3 ){
	//		for(j=0; j<2*clusterSize[i+1]-1; j++){
	//			for(k=0; k<numbase[i]; k++){
	//				free(treeArr[i][j].likenc[k]);
	//				free(treeArr[i][j].posteriornc[k]);
	//			}
	//			free(treeArr[i][j].likenc);
	//			free(treeArr[i][j].posteriornc);
			//if (j < clusterSize[i+1] ){
			//	free(treeArr[i][j].name);
			//}
			//free(treeArr[i][j]);
	//	}
	//	free(treeArr[i]);
	//	}
	//}
	free(treeArr);
	//for(i=0; i<numberOfNodesToCut-1;i++){
	//	for(j=0; j<2*clusterSize[i+1]-1; j++){
	//		free(PP[i][j]);
	//	}
	//	free(PP[i]);
	//}
	//free(PP);
	count=0;
	//double averageDist;
	//char*** seqsInClusterAvg = (char ***)malloc((opt.number_of_clusters-1)*sizeof(char **));
	//for(i=0; i<opt.number_of_clusters-1; i++){
	//	seqsInClusterAvg[i] = (char **)malloc(opt.number_of_kseqs*sizeof(char *));
	//	for(j=0; j<opt.number_of_kseqs; j++){
	//		seqsInClusterAvg[i][j] = (char *)malloc(fasta_specs[1]*sizeof(char));
	//	}
	//}
	//double* calculateAvg = (double *)malloc(2*sizeof(double));
	//calculateAvg[0]=0;
	//calculateAvg[1]=0;
	//double*** distMatAvg = (double ***)malloc(numberOfNodesToCut*sizeof(double **));
	//printf("printing taxonomy...\n");
	//for(i=1; i<numberOfNodesToCut; i++){
		//for(j=0; j<clusterSize[i]; j++){
			//for(k=0; k<kseqs; k++){
			//	if (strcmp(clusters[i][j],clusters[0][k])==0){
			//		strcpy(seqsInCluster[j],sequences[chooseK[k]]);
					//strcpy(seqsInClusterAvg[i-1][j],sequences[chooseK[k]]);
			//	}
			//}
		//}
		//for(l=0; l<kseqs+1; l++){
		//	for(m=0; m<kseqs+1; m++){
		//		distMat[l][m]=0;
		//	}
		//}
		//if (i>1){
		//	distMatAvg[count] = (double **)malloc(clusterSize[i-1]*sizeof(double *));
		//	for(l=0; l<clusterSize[i-1]; l++){
		//		distMatAvg[count][l] = (double *)malloc(clusterSize[i]*sizeof(double));
		//	}
		//	averageDist = calculateAverageDist(seqsInClusterAvg[i-2],seqsInClusterAvg[i-1],clusterSize[i-1],clusterSize[i],fasta_specs[1],distMatAvg,count,calculateAvg);
		//	count++;
		//}
		//createDistMat(seqsInCluster,distMat,clusterSize[i],fasta_specs);
		//print_distance_matrix(distMat,clusters,i,clusterSize[i]);
		//root = NJ(tree,distMat,clusterSize[i],i);
		//get_number_descendants(tree,root,i);
		//printf("cluster %d tree\n",i);
		//printtree(tree,i,clusterSize[i]);
		//print_taxonomy(i,clusterSize[i],chooseK,kseqs,taxMap,opt.hasTaxFile);
	//}
	//freeSeqsInClusterAvg(seqsInClusterAvg,opt);
	//double* averageDistances;
	//averageDistances = malloc(1000*sizeof(double));
	//char** seqsInClusterA = (char **)malloc(largestCluster*sizeof(char *));
	//char** seqsInClusterB = (char **)malloc(largestCluster*sizeof(char *));
	//for(i=0; i<largestCluster; i++){
	//	seqsInClusterA[i] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
	//	seqsInClusterB[i] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
	//}
	//for(i=1; i<numberOfNodesToCut-1; i++){
		//for(j=0; j<clusterSize[i]; j++){
			//strcpy(seqsInClusterA[j],(char *)hashmap_get(&map,clusters[i][j]));
			//strcpy(seqsInClusterA[j],cluster_seqs[i][j]);
			//for(k=0; k<opt.number_of_kseqs; k++){
			//	if (strcmp(clusters[i][j],clusters[0][k])==0){
			//		strcpy(seqsInClusterA[j],sequences[chooseK[k]]);
			//	}
			//}
		//}
		//for(j=i+1; j<numberOfNodesToCut-1; j++){
			//for(k=0; k<clusterSize[j]; k++){
				//strcpy(seqsInClusterB[k],(char *)hashmap_get(&map,clusters[j][k]));
			//	strcpy(seqsInClusterB[k],cluster_seqs[j][k]);
				//for(l=0; l<opt.number_of_kseqs; l++){
				//	if (strcmp(clusters[j][k],clusters[0][l])==0){
				//		strcpy(seqsInClusterB[k],sequences[chooseK[l]]);
				//	}
				//}
			//}
			//for(l=0; l<kseqs+1; l++){
			//	for(m=0; m<kseqs+1; m++){
			//		distMat[l][m]=0;
			//	}
			//}
		//for(j=0; j<clusterSize[i]; j++){
			//for(k=0; k<clusterSize[i+1]; k++){
			//if ( opt.use_nw==0 ){
				//calculateAverageDist_WFA(seqsInClusterA,seqsInClusterB,clusterSize[i],clusterSize[j],2*fasta_specs[1],distMat,calculateAvg,opt.numthreads);
				//calculateAverageDist_WFA(cluster_seqs,i,j,clusterSize[i],clusterSize[j],2*fasta_specs[1],distMat,calculateAvg,opt.numthreads);
			//}else{
			//	calculateAverageDist(seqsInClusterA,seqsInClusterB,clusterSize[i],clusterSize[j],2*fasta_specs[1],distMat,calculateAvg);
			//}
			//}
		//}
			//averageDistances[count]=calculateAvg[0]/calculateAvg[1];
			//count++;
			//calculateAvg[0]=0;
			//calculateAvg[1]=0;
		//}
	//}
	//for(i=0; i<largestCluster; i++){
	//	free(seqsInClusterA[i]);
	//	free(seqsInClusterB[i]);
	//}
	//free(seqsInClusterA);
	//free(seqsInClusterB);
	//for(i=0; i<MAXNUMBEROFCLUSTERS; i++){
	//	free(cluster_seqs[i]);
	//}
	//free(cluster_seqs);
	//for(i=1; i< numberOfNodesToCut; i++){
	//	double** distMatCluster = (double **)malloc((clusterSize[i]+1)*sizeof(double *));
	//	for(j=0; j<clusterSize[i]+1; j++){
	//		distMatCluster[j] = (double *)malloc((clusterSize[i]+1)*sizeof(double));
	//	}
	//	for(j=0; j<clusterSize[i]; j++){
	//		for(k=0; k<clusterSize[i]; k++){
	//			distMatCluster[j][k]=0;
	//		}
	//	}
		//char** cluster_sequences = (char **)malloc(clusterSize[i]*sizeof(char *));
		//for(j=0; j<clusterSize[i]; j++){
		//	cluster_sequences[j] = (char *)malloc(fasta_specs[1]*sizeof(char));
		//}
		//int index=0;
		//for(j=0; j<fasta_specs[0]; j++){
		//	for(k=0; k<clusterSize[i]; k++){
		//		if ( strcmp(seqNames[j],clusters[i][k])==0 ){
		//			strcpy(cluster_sequences[index],sequences[j]);
		//			index++;
		//		}
		//	}
		//}
		//createDistMat(cluster_sequences,distMatCluster,clusterSize[i],fasta_specs);
		//root = NJ(tree,distMatCluster,clusterSize[i],i,i);
	//}
	//double averageAvg = average_distance;
	//printf("count is %d\n",count);
	//double shortestDistBetweenClusters = averageDistances[0];
	//for(i=0; i<count; i++){
	//	averageAvg = averageDistances[i] + averageAvg;
	//}
	//averageAvg = averageAvg/count;
	//free(averageDistances);
	//freeDistMatAvg(distMatAvg,clusterSize,count);
	//freeTreeArr(tree,clusterSize);
	//double average = calculateAvg[0]/calculateAvg[1];
	//free(calculateAvg);
	//printf("average pairwise: %lf\n",averageAvg);
	if (numberOfUnAssigned == kseqs){ break;}
	clock_gettime(CLOCK_MONOTONIC, &tend);
	printf("Took %lf seconds\n",((double)tend.tv_sec + 1.0e-9*tend.tv_nsec) - ((double)tstart.tv_sec + 1.0e-9*tstart.tv_nsec));
	if ( opt.numthreads > opt.numberOfLinesToRead/2 ){
		opt.numthreads = opt.numberOfLinesToRead/2;
	} else if ( opt.numthreads > numberOfUnAssigned ){
		opt.numthreads = numberOfUnAssigned;
	}
	pthread_t threads[opt.numthreads];
	mystruct mstr[opt.numthreads];
	for(i=0; i<opt.numthreads; i++){
		mstr[i].str = malloc(sizeof(struct resultsStruct));
		if (opt.average != -1.0){
			mstr[i].average = opt.average;
		}else{
			mstr[i].average = average_distance;
		}
		mstr[i].clusterSize = clusterSize;
		mstr[i].number_of_kseqs = kseqs;
		mstr[i].numAssigned = 0;
		mstr[i].num_threads = opt.numthreads;
		mstr[i].number_of_clusters = numberOfNodesToCut;
		//mstr[i].clusterNames = (char ***)malloc(numberOfNodesToCut*sizeof(char **));
		mstr[i].fasta_specs = fasta_specs;
		mstr[i].nw_struct = initialize_nw(fasta_specs[1]); // fasta_specs[1] = max seq length; [4] was cluster count (buffer overflow!)
		//mstr[i].seqNames = (char **)malloc(opt.numberOfLinesToRead*sizeof(char *));
		//mstr[i].sequences = (char **)malloc(opt.numberOfLinesToRead*sizeof(char *));
		//mstr[i].taxonomy = (char **)malloc(opt.numberOfLinesToRead*sizeof(char *));
		mstr[i].chooseK = (int *)malloc(kseqs*sizeof(int));
		for(j=0; j<kseqs; j++){
			mstr[i].chooseK[j] = chooseK[j];
		}
		//for(j=0; j<opt.numberOfLinesToRead; j++){
		//	mstr[i].seqNames[j] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
		//	mstr[i].sequences[j] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
		//	mstr[i].taxonomy[j] = (char *)malloc(FASTA_MAXLINE*sizeof(char));
		//}
		//for(j=0; j<numberOfNodesToCut; j++){
			//mstr[i].clusterNames[j]=(char **)malloc(clusterSize[j]*sizeof(char *));
			//for(k=0; k<clusterSize[j]; k++){
				//mstr[i].clusterNames[j][k]=(char *)malloc(MAXNAME*sizeof(char));
				//mstr[i].clusterSeqs[j][k]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
				//strcpy(mstr[i].clusterNames[j][k],clusters[j][k]);
				//strcpy(mstr[i].clusterSeqs[j][k],(char *)hashmap_get(&map,clusters[j][k]));
			//}
		//}
		/*mstr[i].clusterSeqs = (char ***)malloc((numberOfNodesToCut+PADDING)*sizeof(char **));
		for(j=0; j<numberOfNodesToCut+PADDING; j++){
			if (j<numberOfNodesToCut){
				if (j>0){
					mstr[i].clusterSeqs[j]=(char **)malloc(clusterSize[j]*sizeof(char *));
					for(k=0; k<clusterSize[j]; k++){
						mstr[i].clusterSeqs[j][k]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
						for(l=0; l<fasta_specs[0]; l++){
							if (strcmp(clusters[j][k],clusters[0][l])==0){
								break;
							}
						}
						strcpy(mstr[i].clusterSeqs[j][k],cluster_seqs[0][l]);
						//strcpy(mstr[i].clusterSeqs[j][k],(char *)hashmap_get(&map,clusters[j][k]));
					}
				}else{
					mstr[i].clusterSeqs[j]=(char **)malloc(MAXNUMBEROFKSEQS*sizeof(char *));
					for(k=0; k<MAXNUMBEROFKSEQS; k++){
						mstr[i].clusterSeqs[j][k]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
						if (k<clusterSize[j]){
							for(l=0; l<fasta_specs[0]; l++){
								if (strcmp(clusters[0][l],clusters[j][k])==0){
									break;
								}
							}
							strcpy(mstr[i].clusterSeqs[j][k],cluster_seqs[0][l]);
						}
					}
				}
			}else{
				mstr[i].clusterSeqs[j]=(char **)malloc(1*sizeof(char *));
				for(k=0; k<1; k++){
					mstr[i].clusterSeqs[j][k]=(char *)malloc((fasta_specs[1]+1)*sizeof(char));
				}
			}
		}*/
		//allocateMemForResults(mstr[i].str, opt.numberOfLinesToRead, opt.numthreads, numberOfNodesToCut, averageAvg, fasta_specs);
		//mstr[i].str->accession = (char **)malloc((opt.numberOfLinesToRead)*sizeof(char *));
		//mstr[i].str->savedForNewClusters = (char **)malloc((opt.numberOfLinesToRead)*sizeof(char *));
		//mstr[i].str->clusterNumber = (int *)malloc(opt.numberOfLinesToRead*sizeof(int));
		//mstr[i].str->assigned = (char **)malloc((opt.numberOfLinesToRead*sizeof(char *)));
		//freeDistMat(distMat,kseqs+1);
		mstr[i].str->numassigned=0;
		mstr[i].str->numunassigned=0;
		//for(j=0; j<opt.numberOfLinesToRead; j++){
			//mstr[i].str->accession[j] = malloc((fasta_specs[2]+1)*sizeof(char));
			//mstr[i].str->assigned[j] = malloc((fasta_specs[2]+1)*sizeof(char));
			//mstr[i].str->savedForNewClusters[j] = malloc((fasta_specs[2]+1)*sizeof(char));
			//mstr[i].str->clusterNumber[j]=-1;
			//memset(mstr[i].str->assigned[j],'\0',fasta_specs[2]+1);
			//memset(mstr[i].str->accession[j],'\0',fasta_specs[2]+1);
			//memset(mstr[i].str->savedForNewClusters[j],'\0',fasta_specs[2]+1);
		//}
		mstr[i].str->average = 0;
		mstr[i].str->number_of_clusters = numberOfNodesToCut;
		mstr[i].str->clusterSizes = (int *)malloc(numberOfNodesToCut*sizeof(int));
		for (j=0; j<numberOfNodesToCut; j++){
			mstr[i].str->clusterSizes[j] = clusterSize[j];
		}
		//mstr[i].seqsToCompare = seqsToCompare;
		//mstr[i].assignedSeqs = (char **)malloc(fasta_specs[0]*sizeof(char *));
		//for( j=0; j<fasta_specs[0]; j++){
		//	mstr[i].assignedSeqs[j] = (char *)malloc(MAXNAME*sizeof(char));
		//	mstr[i].assignedSeqs[j][0] = '\0';
		//}
		//int place;
		//for(j=fasta_specs[0]-1; j>=0; j--){
		//	if (assigned[j][0]=='\0'){
		//		place=j;
		//	}
		//}
		//for( j=0; j<place; j++){
		//	strcpy(mstr[i].assignedSeqs[j],assigned[j]);
		//}
		mstr[i].chooseK = (int *)malloc(kseqs*sizeof(int));
		for(j=0; j<kseqs; j++){
			mstr[i].chooseK[j] = chooseK[j];
		}
	}
	int closestCluster=0;
	int next=0;
	int update_initial_cluster = kseqs;
	int largest_cluster = findLargestCluster(clusterSize,numberOfNodesToCut);
	clock_gettime(CLOCK_MONOTONIC, &tstart);
	printf("Starting to assign sequences to clusters\n");
	if (numberOfUnAssigned == fasta_specs[0]){
		assignedSeqs = (int *)malloc(sizeof(int)*fasta_specs[0]);
		for (i=0; i<fasta_specs[0]; i++){
			assignedSeqs[i]=-1;
		}
	}
	for(i=0; i<kseqs; i++){
		assignedSeqs[chooseK[i]]=1;
	}
	int start=0;
	int end=0;
	int returnLineNumber=0;
	int numberToAssign = opt.numberOfLinesToRead;
	int endOfAssign = fasta_specs[0];
	if (numberOfUnAssigned < fasta_specs[0]){
		numberToAssign = numberOfUnAssigned/opt.numthreads;
		endOfAssign = numberOfUnAssigned;
	}
	readsStruct = malloc(sizeof(struct readsToAssign));
	readsStruct->sequence = (char **)malloc(sizeof(char *)*numberToAssign);
	readsStruct->name = (char **)malloc(sizeof(char *)*numberToAssign);
	if (opt.hasTaxFile==1){
		readsStruct->taxonomy = (char **)malloc(sizeof(char *)*numberToAssign);
	}
	for(i=0; i<numberToAssign; i++){
		readsStruct->sequence[i] = (char *)malloc(sizeof(char)*(fasta_specs[1]+1));
		readsStruct->name[i] = (char *)malloc(sizeof(char)*(fasta_specs[2]+1));
		memset(readsStruct->sequence[i],'\0',fasta_specs[1]+1);
		memset(readsStruct->name[i],'\0',fasta_specs[2]+1);
		if ( opt.hasTaxFile==1 ){
			readsStruct->taxonomy[i] = (char *)malloc(sizeof(char)*FASTA_MAXLINE);
			memset(readsStruct->taxonomy[i],'\0',FASTA_MAXLINE);
		}
	}
	for(i=0; i<(fasta_specs[0]-kseqs); i++){
		sequencesToClusterLater[i] = -1;
	}
	
	gzFile *fasta_to_assign = gzopen(opt.fasta,"r");
	FILE* taxonomy_file;
	if (opt.hasTaxFile==1){
		if (( taxonomy_file = fopen(opt.taxonomy,"r")) == (FILE *) NULL ) fprintf(stderr,"TAXONOMY file could not be opened.\n");
	}
	int divideFile=0;	
	//j=0;
		for(i=0; i<opt.numthreads; i++){
			//start = j;
			//end = j+numberToAssign;
			//if (i==opt.numthreads-1)
			//	end=endOfAssign;
			//mstr[i].start=start;
			//mstr[i].end=end;
			mstr[i].largest_cluster=largest_cluster;
			mstr[i].threadnumber=i;
			mstr[i].use_nw = opt.use_nw;
			//mstr[i].seqNames = (char **)malloc((end-start)*sizeof(char *));
			//mstr[i].sequences = (char **)malloc((end-start)*sizeof(char *));
			//mstr[i].taxonomy = (char **)malloc((end-start)*sizeof(char *));
			mstr[i].str->index = (int *)malloc((numberToAssign)*sizeof(int));
			//mstr[i].str->accession = (char **)malloc((fasta_specs[0]/opt.numthreads)*sizeof(char *));
			mstr[i].str->savedForNewClusters = (int *)malloc((numberToAssign)*sizeof(int));
			mstr[i].str->clusterNumber = (int *)malloc((numberToAssign)*sizeof(int));
			for(k=0; k<numberToAssign; k++){
				//mstr[i].seqNames[k] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
				//mstr[i].sequences[k] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
				//mstr[i].taxonomy[k] = (char *)malloc(FASTA_MAXLINE*sizeof(char));
				//mstr[i].str->accession[k] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
				mstr[i].str->savedForNewClusters[k] = -1;
			       	mstr[i].str->clusterNumber[k] = -1;
				mstr[i].str->index[k]=-1;
				mstr[i].str->numunassigned=0;
				//memset(mstr[i].str->accession[k],'\0',fasta_specs[2]+1);
				//memset(mstr[i].str->savedForNewClusters[k],'\0',fasta_specs[2]+1);
				//strcpy(mstr[i].seqNames[k],seqNames[j+k]);
				//strcpy(mstr[i].sequences[k],sequences[j+k]);
				//strcpy(mstr[i].taxonomy[k],taxonomy[j+k]);
			}
			//j=j+numberToAssign;
		}
	int iter=0;
	int* skipped = malloc((fasta_specs[0])*sizeof(int));
	for(i=0; i<fasta_specs[0]; i++){
		skipped[i]=0;
	}
	while (1){
		for(i=0; i<fasta_specs[0]; i++){
			skipped[i]=0;
		}
		returnLineNumber=readInXNumberOfLines(numberToAssign, fasta_to_assign, chooseK, fasta_specs[2]+1, fasta_specs[1]+1, iter, kseqs,skipped,assignedSeqs,fasta_specs,taxonomy_file,opt);
		if (returnLineNumber==0){
			break;
		}
		for(i=0; i<numberToAssign; i++){
			if ( readsStruct->name[i][0] == '\0' ){
				divideFile=i;
				break;
			}
		}
		if ( i == numberToAssign ){
			divideFile=i;
		}
		int endDivideFile = divideFile;
		divideFile =divideFile/opt.numthreads;
		j=0;
		for(i=0; i<opt.numthreads; i++){
			start = j;
			end=j+divideFile;
			if (i==opt.numthreads-1){
				end=endDivideFile;
			}
			mstr[i].skipped=skipped;
			mstr[i].start=start;
			mstr[i].end=end;
			mstr[i].iteration = iter;
			/* The whole buffer, not just this chunk's share: a slot left from a larger
			 * earlier share was reported again as a leftover, and that duplicate, picked
			 * as a seed, stopped the seeds after it from loading (18S_WANDA_AML2 lost 2). */
			for(k=0; k<numberToAssign; k++){
				mstr[i].str->clusterNumber[k]=-1;
				mstr[i].str->index[k]=-1;
				mstr[i].str->savedForNewClusters[k]=-1;
			}
			j=j+divideFile;
		}
		for(i=0; i<opt.numthreads; i++){
			size_t default_stack_size;
			pthread_attr_t stack_size_custom_attr;
			pthread_attr_init(&stack_size_custom_attr);
			pthread_attr_getstacksize(&stack_size_custom_attr,&default_stack_size);
			if (default_stack_size < MIN_REQ_SSIZE){
				pthread_attr_setstacksize(&stack_size_custom_attr,(size_t)MIN_REQ_SSIZE);
			}
			//pthread_create(&threads[i], NULL, runAssignToCluster, &mstr[i]);
			pthread_create(&threads[i], &stack_size_custom_attr, runAssignToCluster, &mstr[i]);
		}
		for(i=0; i<opt.numthreads; i++){
			pthread_join(threads[i], NULL);
		}
		for(i=0; i<opt.numthreads; i++){
			if (opt.output_fasta==1){
				printClusters(starting_number_of_clusters,mstr[i].str->number_of_clusters,opt,taxonomy,mstr[i],mstr[i].numAssigned,taxMap,opt.hasTaxFile,fasta_specs,numberToAssign);
			}
			if (opt.clstr_format==1){
				saveCLSTR(starting_number_of_clusters,fasta_specs[0],mstr[i],mstr[i].numAssigned,clstr,clstr_lengths,fasta_specs[1],numberToAssign,fasta_specs);
			}
			for( l=0; l<mstr[i].str->numunassigned; l++){
				if (mstr[i].str->savedForNewClusters[l]==-1){ break; }
				int place=-1;
				for( j=fasta_specs[0]-kseqs-1; j>=0; j--){
					if (sequencesToClusterLater[j] == -1){
						place=j;
					}
				}
				sequencesToClusterLater[place]=mstr[i].str->savedForNewClusters[l];
			}
			//for( j=0; j<numberToAssign/opt.numthreads; j++){
			//	mstr[i].str->clusterNumber[j]=-1;
			//	mstr[i].str->index[j]=-1;
			//	mstr[i].str->savedForNewClusters[j]=-1;
			//}

		}
		for(i=0; i<numberToAssign; i++){
			memset(readsStruct->sequence[i],'\0',fasta_specs[1]+1);
			memset(readsStruct->name[i],'\0',fasta_specs[2]+1);
			if (opt.hasTaxFile==1){
				memset(readsStruct->taxonomy[i],'\0',FASTA_MAXLINE);
			}
		}
		iter = returnLineNumber;

	}
	gzclose(fasta_to_assign);
	if ( opt.hasTaxFile==1){
		fclose(taxonomy_file);
	}
	for(l=0; l<fasta_specs[0]; l++){
		assignedSeqs[l] = 1;
	}
	for(l=0; l<fasta_specs[0]-kseqs; l++){
		if (sequencesToClusterLater[l]==-1){ break; }
		assignedSeqs[sequencesToClusterLater[l]]=-1;
	}
	for(i=0; i<numberToAssign; i++){
		free(readsStruct->sequence[i]);
		free(readsStruct->name[i]);
		if (opt.hasTaxFile==1){
			free(readsStruct->taxonomy[i]);
		}
	}
	free(readsStruct->sequence);
	free(readsStruct->name);
	if (opt.hasTaxFile==1){
		free(readsStruct->taxonomy);
	}
	free(readsStruct);
	k=0;
	//char** actualSeqsToClusterLater = (char **)malloc((fasta_specs[0]-kseqs)*sizeof(char *));
	//for(i=0; i<(fasta_specs[0]-kseqs); i++){
	//	actualSeqsToClusterLater[i] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
	//	memset(actualSeqsToClusterLater[i],'\0',fasta_specs[1]+1);
	//	memset(sequencesToClusterLater[i],'\0',MAXNAME);
	//}
	//for(i=0; i<opt.numthreads; i++){
	//	for(j=0; j<numberToAssign; j++){
	//		if (mstr[i].str->savedForNewClusters[j][0]!='\0'){
	//			int dont_add=0;
	//			for(m=0; m<mstr[i].end-mstr[i].start; m++){
	//				if (strcmp(sequencesToClusterLater[m],readsStruct->name[mstr[i].str->savedForNewClusters[j]])==0){
	//					dont_add=1;
	//				}
	//			}
	//			if (dont_add==0){
	//				strcpy(sequencesToClusterLater[k],readsStruct->name[mstr[i].str->savedForNewClusters[j]]);
					//for(l=0; l<mstr[i].end-mstr[i].start; l++){
					//	if ( strcmp(clusters[0][l],mstr[i].str->savedForNewClusters[j])==0 ){
					//		break;
					//	}
					//}
	//				strcpy(actualSeqsToClusterLater[k],readsStruct->sequence[mstr[i].str->savedForNewClusters[j]]);
				//strcpy(actualSeqsToClusterLater[k],(char*)hashmap_get(&map,mstr[i].str->savedForNewClusters[j]));
				//hashmap_put(&map,sequencesToClusterLater[k],(char*)hashmap_get(&map,mstr[i].str->savedForNewClusters[j]));
	//				k++;
	//			}
	//		}
	//	}
	//}
	//for(i=0; i<opt.numthreads; i++){
	//	for(j=0; j<mstr[i].str->numassigned; j++){
	//		int place;
	//		for(k=fasta_specs[0]-1; k>=0; k--){
	//			if (assigned[k]=='\0'){
	//				place=k;
	//			}
	//		}
	//		strcpy(assigned[place],mstr[i].str->assigned[j]);
			//hashmap_put(&assignedSeqs,mstr[i].str->assigned[j],1);
	//	}
	//}
	//for(i=0; i<opt.numthreads; i++){
	//	if (opt.output_fasta==1){
	//		printClusters(starting_number_of_clusters,mstr[i].str->number_of_clusters,opt,taxonomy,mstr[i],mstr[i].numAssigned,taxMap,opt.hasTaxFile);
	//	}
	//	if(opt.clstr_format==1){
	//		saveCLSTR(starting_number_of_clusters,fasta_specs[0],mstr[i],mstr[i].numAssigned,clstr,clstr_lengths,fasta_specs[1],seqNames,sequences);
	//	}
	//}
	starting_number_of_clusters = starting_number_of_clusters + mstr[0].str->number_of_clusters - 1;
	for(i=0; i<opt.numthreads; i++){
		start=l;
		end=l+numberToAssign;
		if(i==opt.numthreads-1)
			end=endOfAssign;
		free(mstr[i].chooseK);
		//for(j=0; j<end-start; j++){
			//free(mstr[i].seqNames[j]);
			//free(mstr[i].sequences[j]);
			//free(mstr[i].taxonomy[j]);
			//free(mstr[i].str->accession[j]);
			//free(mstr[i].str->assigned[j]);
			//free(mstr[i].str->savedForNewClusters[j]);
		//}
		//free(mstr[i].seqNames);
		//free(mstr[i].sequences);
		//free(mstr[i].taxonomy);
		free(mstr[i].nw_struct);
		//free(mstr[i].str->accession);
		//free(mstr[i].str->assigned);
		free(mstr[i].str->savedForNewClusters);
		free(mstr[i].str->clusterNumber);
		free(mstr[i].str->clusterSizes);
		//for(j=0; j<numberOfNodesToCut; j++){
			//for(k=0; k<clusterSize[j]; k++){
			//	free(mstr[i].clusterNames[j][k]);
			//}
			//free(mstr[i].clusterNames[j]);
		//}
		//free(mstr[i].clusterNames);
		//for(j=0; j<fasta_specs[0]; j++){
		//	free(mstr[i].assignedSeqs[j]);
		//}
		//free(mstr[i].assignedSeqs);
		/*for(j=0; j<numberOfNodesToCut+PADDING; j++){
			if (j<numberOfNodesToCut){
				if (j>0){
					for(k=0; k<clusterSize[j]; k++){
						free(mstr[i].clusterSeqs[j][k]);
					}
				}else{
					for(k=0; k<MAXNUMBEROFKSEQS; k++){
						free(mstr[i].clusterSeqs[j][k]);
					}
				}
			}else{
				free(mstr[i].clusterSeqs[j][0]);
			}
			free(mstr[i].clusterSeqs[j]);
		}
		free(mstr[i].clusterSeqs);*/
		l=l+numberToAssign;
	}
	//for(i=0; i<fasta_specs[0]; i++){
	//	memset(seqNames[i],'\0',fasta_specs[2]);
	//	memset(sequences[i],'\0',fasta_specs[2]);
	//}
	numberOfUnAssigned=countNumUnassigned(sequencesToClusterLater,fasta_specs,kseqs);
	numberOfSequencesLeft=numberOfUnAssigned;
	printf("number of sequences left: %d\n",numberOfUnAssigned);
	//for(i=0; i<numberOfUnAssigned; i++){
	//	strcpy(seqNames[i],sequencesToClusterLater[i]);
	//	strcpy(sequences[i],actualSeqsToClusterLater[i]);
	//}
	//for(i=0; i<fasta_specs[0]; i++){
	//	free(actualSeqsToClusterLater[i]);
	//}
	//free(actualSeqsToClusterLater);
	free(clusterSize);
	clock_gettime(CLOCK_MONOTONIC, &tend);
	//int* newClusterSizes = (int *)malloc(MAXNUMBEROFCLUSTERS*sizeof(int));
	//numberOfNodesToCut=findNewClusterSizes(newClusterSizes,fasta_specs);
	printf("Finished! Took %lf seconds\n",((double)tend.tv_sec + 1.0e-9*tend.tv_nsec) - ((double)tstart.tv_sec + 1.0e-9*tstart.tv_nsec));
	//free(newClusterSizes);
	//hashmap_destroy(&seqsToCompare);
	for(i=0; i<fasta_specs[4]; i++){
		for(j=0;j<kseqs;j++){
			memset(clusters[i][j],'\0',fasta_specs[2]+1);
		}
	}
	for(i=0; i<kseqs; i++){
		chooseK[i]=-1;
	}
	if (numberOfUnAssigned<=3 && sequencesToClusterLater[0]!= -1){
		char** seqsToPrint = (char **)malloc(numberOfUnAssigned*sizeof(char *));
		char** actualSeqsToPrint = (char **)malloc(numberOfUnAssigned*sizeof(char *));
		for(i=0; i<numberOfUnAssigned; i++){
			seqsToPrint[i] = (char *)malloc((fasta_specs[2]+1)*sizeof(char));
			actualSeqsToPrint[i] = (char *)malloc((fasta_specs[1]+1)*sizeof(char));
		}
		if (opt.output_fasta==1){
			gzFile *fasta_to_assign = gzopen(opt.fasta,"r");
			FILE* taxonomy_file;
			printLessThanFour(fasta_to_assign, numberOfUnAssigned, opt, starting_number_of_clusters, taxonomy_file, fasta_specs[2], fasta_specs[1]+1,sequencesToClusterLater,seqsToPrint,actualSeqsToPrint);
		}
		if (opt.clstr_format==1){
			printLessThanFour_CLSTR(numberOfUnAssigned, clstr, clstr_lengths,fasta_specs[1],seqsToPrint,actualSeqsToPrint);
		}
		for(i=0; i<numberOfUnAssigned; i++){
			free(seqsToPrint[i]);
			free(actualSeqsToPrint[i]);
		}
		free(seqsToPrint);
		free(actualSeqsToPrint);
	}
	}
	if (opt.clstr_format==1){
		printCLSTR(opt,clstr,clstr_lengths,fasta_specs[0],starting_number_of_clusters);
		for(i=0; i<MAXNUMBEROFCLUSTERS; i++){
			for(j=0; j<fasta_specs[0]; j++){
				free(clstr[i][j]);
			}
			free(clstr_lengths[i]);
			free(clstr[i]);
		}
		free(clstr);
		free(clstr_lengths);
	}
		//freeMemForAlign(DATA,fasta_specs[1],mult);
	//freeMemForDistMat(clusterSize,largest_cluster,distMat2);
	freeClusters(fasta_specs[4]+1,kseqs,cluster_seqs);
	if (opt.hasTaxFile==1){
		freeSequences(fasta_specs[0],taxonomy);
	}
	free(fasta_specs);
	free(chooseK);
	//hashmap_destroy(&map);
	if (small_max_count>0) printf("Warning, max < 1e-11 at %lu sites (%lu of them exactly 0)\n", small_max_count, zero_max_count);
}
