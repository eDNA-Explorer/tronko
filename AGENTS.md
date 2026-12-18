# tronko

Phylogeny-based taxonomic assignment for metabarcoding. Two C programs: `tronko-build` makes a reference database from trees, MSAs and taxonomy; `tronko-assign` assigns reads against it.

## Build

```bash
make -C tronko-build            # add NATIVE_ARCH=1 for -march=native; `make -C tronko-build debug` or `asan` for debugging
make -C tronko-assign
make -C tronko-assign bwa-mem3  # the aligner tronko-assign runs; builds it beside the binary
```

- tronko-build needs GCC with OpenMP. On macOS the Makefile picks Homebrew `gcc-NN`, because Apple clang has no OpenMP.
- tronko-assign links librt, so it builds on Linux only; build and test it in Linux or Docker.
- The shipped bwa-mem3 must be built with clang 19 (default) or GCC 15, so alignments match the released builds; see `tronko-assign/Makefile` for other compilers.

## Test

```bash
make -C tronko-assign test
PATH="$PWD/bin:$PATH" tests/test_tronko_build_golden.sh   # as CI runs it; writes to a temp dir
```

You're done when both pass. CI also runs `ancestralclust/test_*.sh` and `make -f Makefile.simple test` in `tests/`; run those when you change those parts.
Don't run tronko-build with `-d tronko-build/example_datasets/single_tree`, because that overwrites `reference_tree.txt`, the file the golden test compares against.

## Things the code doesn't make obvious

- Multi-cluster builds find their inputs by file name: `[N]_MSA.fasta`, `[N]_taxonomy.txt`, `RAxML_bestTree.[N].reroot`.
- Taxonomy files are `FASTA_header<TAB>domain;phylum;class;order;family;genus;species`.
- Partition mode (`-y`) runs `famsa`, `nw_reroot` and `raxmlHPC-PTHREADS` (or FastTree with `-a`) from PATH; put `bin/` first, as CI does.
- `tronko-assign/WFA2/` is a vendored third-party library; change it only to update it.
- `ops/release/launch.sh` builds and publishes a reference database on a Jetstream2 VM (see README).
