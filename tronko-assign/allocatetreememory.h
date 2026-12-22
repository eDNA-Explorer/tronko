#ifndef _ALLOC_TREE_
#define _ALLOC_TREE_

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <ctype.h>
#include "global.h"

void allocatetreememory_for_nucleotide_Arr(int numberOfTrees);
//void printNewick(FILE* file, int whichRoot, int idx);
void allocateTreeArrMemory(int whichPartition, int max_nodename, int with_posteriors);
void *calloc_check(size_t nmemb, size_t size);
void allocateMemoryForTaxArr(int whichPartitions, int max_tax_name_len);
void allocateMemoryForTaxArrCompact(int whichPartitions);
extern int g_compact_strings;
char *str_arena_copy(const char *s, size_t n);
char *str_intern(const char *s);
void str_intern_done(void);
void str_arena_free(void);
void getReverseComplement(char *read, char *reverseComplement, int max_query_length);
#endif /* _ALLOC_TREE */
