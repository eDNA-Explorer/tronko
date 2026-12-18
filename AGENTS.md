# tronko

Phylogeny-based taxonomic assignment for metabarcoding. Two C programs: `tronko-build` makes a reference database from trees, MSAs and taxonomy; `tronko-assign` assigns reads against it.

## Build

```bash
make -C tronko-build            # add NATIVE_ARCH=1 for -march=native; `make debug` / `make asan` for debugging
make -C tronko-assign
make -C tronko-assign bwa-mem3  # the aligner tronko-assign runs; put beside the binary
```

- tronko-build needs GCC with OpenMP. On macOS the Makefile picks Homebrew `gcc-NN`, because Apple clang has no OpenMP.
- The shipped bwa-mem3 must be built with clang 19 (default) or GCC 15; see the comment in `tronko-assign/Makefile` for other compilers.

## Test

```bash
make -C tronko-assign test

# tronko-build smoke test on the single-tree example
tronko-build -l -m tronko-build/example_datasets/single_tree/Charadriiformes_MSA.fasta \
  -x tronko-build/example_datasets/single_tree/Charadriiformes_taxonomy.txt \
  -t tronko-build/example_datasets/single_tree/RAxML_bestTree.Charadriiformes.reroot \
  -d tronko-build/example_datasets/single_tree
```

## Things the code doesn't make obvious

- Multi-cluster builds find their inputs by file name: `[N]_MSA.fasta`, `[N]_taxonomy.txt`, `RAxML_bestTree.[N].reroot`.
- Taxonomy files are `FASTA_header<TAB>domain;phylum;class;order;family;genus;species`.
- Partition mode (`-y`) calls `raxmlHPC-PTHREADS`, `famsa` and `nw_reroot` from `bin/`.
- `tronko-assign/WFA2/` is a vendored third-party library; change it only to update it.
- `ops/release/launch.sh` builds and publishes a reference database on a Jetstream2 VM (see README).
