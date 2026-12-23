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
- Partition mode (`-y`) runs `famsa`, `nw_reroot` and the tree tool (`--tree-tool raxml|fasttree|veryfasttree`, default `raxml`) from PATH; put `bin/` first, as CI does.
- `tronko-assign/WFA2/` is a vendored third-party library; change it only to update it.

## Release builds

Production models are built from an rcrux release by `ops/release/launch.sh` on a Jetstream2 VM, which runs `scripts/release_tronko.sh` with the settings in `scripts/tronko_build.conf` and per-marker overrides in `scripts/tronko_build.d/`. The edna-skills `build-reference` skill has the procedure.

- The release recipe uses VeryFastTree and ancestralclust above `CLUSTER_CUTOFF`, not tronko-build's own defaults, so test a build change with `release_tronko.sh`, not only `tronko-build`.
- `VERSION` names every release (`<marker>_tronko_vX.Y.Z`, with `X.Y` from `VERSION`), and one code version on one rcrux release with the same settings is one release. A change to build output or to the recipe needs a new `VERSION`, or the launcher refuses to rebuild. The same pull request adds its entry to `VERSION_HISTORY.md`.
- `launch.sh` refuses a checkout whose `scripts/` or `ops/release/` differ from `main`, because the VM runs those files from the checkout, so changes there only reach releases after they merge.
- A real launch writes a row to production RefDB before the VM exists and copies the model to Google Cloud Storage after the build; use `--dry-run` when trying something.
