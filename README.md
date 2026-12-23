# tronko

A phylogeny-based method for assigning species to metabarcoding reads. It has two programs:

- `tronko-build` builds a reference database from trees, alignments and taxonomy.
- `tronko-assign` assigns reads to species using that database.

`tronko-build -h` and `tronko-assign -h` list every option.

## Compile

```
sudo apt-get install -y zlib1g-dev libzstd-dev    # macOS: brew install zlib zstd gcc
make -C tronko-build
make -C tronko-assign && make -C tronko-assign bwa-mem3
```

## Build a database from an rCRUX release

One command builds a database on a Jetstream2 VM and opens its release PR:

```
ops/release/launch.sh --marker CO1_BF3_BR2 --rcrux-tag CO1_BF3_BR2_v1.0.0
```

It creates the VM, runs the release image there, then pushes the release's branch and opens its PR with your own `git` and `gh`, and deletes the VM. Merging the PR tags the release `<marker>_tronko_<version>`.

The VM pulls the image of `--ref`, but its boot script, the copy to Google Cloud Storage and the RefDB row come from the checkout `launch.sh` runs from.
So `launch.sh` refuses to start unless that checkout's `ops/release` and `scripts` are `main`'s: pull first.
A checkout that was not pulled would launch today's image without the copy, and say nothing.
`--any-checkout` launches with the checkout as it is, to try a change to the launcher.

The VM gets the storage keys and no GitHub credential. Before launching, the launcher reads the rcrux tag with your `gh`: its commit, the marker's `curated.dvc`, `data.dvc` (its NCBI taxdump) and the rcrux remote's settings. The VM then downloads the inputs from that remote by hash. It commits the release on the VM and prints it on the console as a git bundle (a few KB, with its checksum), which the launcher pushes. You can close your laptop while it runs: `launch.sh list` shows the VMs, `launch.sh logs NAME` the build output, and `launch.sh wait NAME` picks one up again. A VM whose build failed is kept, powered off, until `launch.sh delete NAME`, or until `launch.sh resume NAME [--volume GB]` starts it again where it stopped: a new VM of the same name and flavor on the old one's disk, grown to GB first if given, which skips the steps the build finished (clustering, the cluster trees, tronko-build) with the image it started with. Only a VM launched since `resume` existed can be resumed. `TRONKO_MEM` lines on the console give memory, disk and load every 10 minutes, and the peaks at the end.

The launcher also copies the release's `tronko/` folder to Google Cloud Storage, under `UPLOAD_TO` (default `gs://edna-explorer-ref-dbs/tronko-databases`); `--no-upload` leaves that out.
The copy is the folder's DVC objects (`files/md5/...`, its `.dir` manifest last), the same layout as on the `tronko` remote.
That bucket is only a drop-off: a transfer job moves what lands there into the reference bucket, so nothing pulls from `UPLOAD_TO` itself.
The reference bucket's copy is the `refdbs` DVC remote (`gs://edna-reference-databases/tronko-databases`), which is where a release is read from: `dvc pull -r refdbs databases/<marker>/tronko.dvc`, or `dvc.api.open(path, repo=..., rev=<tag>, remote="refdbs")`.
DVC reads `.dvc/config` as it was at the tag, so a tag made before the remote was added does not have it; there, give the URL with the call (`remote_config={"url": ...}`).
`tronko_holdout/` is not copied.
The VM gets no Google credential for it: the launcher signs an upload policy for that one folder with the `js2-worker` key, good for `UPLOAD_HOURS` (default 168, a week, which has to outlast the build), and the VM uploads with `curl`.
Anyone who can read the VM's user data in that time can write, and overwrite, objects under that folder.
A copy that fails does not fail the release, which is already on the `tronko` remote: `launch.sh wait` opens the PR, then copies the release from that remote itself (with `dvc` and the Jetstream S3 keys) and says if that failed too.
`launch.sh wait` always says what became of the copy: copied, failed, did not run, or not asked for (`--no-upload`).

The release also gets its row in RefDB before the VM exists; `--no-refdb` launches without one, and `--no-upload` only goes with it.
The row is what the admin offers a release from and what the primer-ready sensor promotes, so a release without one is on the DVC remote and nowhere QC looks.
It was opt-in (`--refdb`) at first, and the releases built without it had to be given their rows by hand afterwards.
The row is a PrimerVersion named by the release's version, with step `tronko_running`, on the Primer whose `rcruxMarker` or id is the marker, or on `--primer-id`.
The version is worked out before the build and handed to publish (the tag step below).
`--new-primer` creates the Primer when RefDB has none; it is never created otherwise, because some rcrux markers are RefDB primers under an older name.
A new Primer is laid out as RefDB's others are: of the marker `18S_1389F_1510R`, `18S` is its `marker` and `1389F` and `1510R` its primers' names, and the whole name is its `id` and `rcruxMarker`; a marker not named `gene_forward_reverse` is refused.
`launch.sh wait` sets the step to `tronko_published` once the PR is open and the copy to Google Cloud Storage has succeeded, and to `failed_tronko` or `failed_upload` otherwise.
It never sets `Done`: the copy is in the drop-off bucket, and the launcher cannot see the reference bucket.
The primer-ready sensor in edna-explorer-data-pipelines sets `Done`, once the release is tagged and its files are in the reference bucket.
It finds the release by its tag, so `launch.sh wait` records the tag (`<marker>_tronko_<version>`) on the row with `tronko_published`; the tag itself is made when the PR is merged.
RefDB then weighs the version for its primer's default, the one QC assigns with: the newest `Done` version takes it unless the default holds a release tag.
QC reads such a release from the DVC objects on the `refdbs` remote, when a run asks for it (`reference_store` in edna-explorer-data-pipelines).
The launcher refuses a RefDB API that would make the unfinished row the default at once.
The API is `REFDB_API_URL` and `REFDB_API_KEY`, or the `refdb-api-url-<stage>` and `refdb-api-key-<stage>` secrets of `REFDB_STAGE` (`prod` unless set to `staging`: there is one drop-off bucket, and it feeds prod); the VM never holds the key.

It takes every build setting below as an option (`--set KEY=VALUE`; not `--config FILE`, which the VM cannot read), plus `--ref` (the tronko commit, branch or tag to build with, default `main`), `--flavor`, `--volume` and `--dry-run`. `launch.sh --help` lists what it needs on your machine.

The image is `Dockerfile.release`: one tronko commit and every tool the build needs, at fixed versions. CI pushes one for every commit on `main`, which the VM pulls. For any other `--ref`, build it first: `gh workflow run build-push-tronko-release.yml -f ref=<commit>`.

To build without a VM (it lands in `./work/out`, nothing is published):

```
docker build -f Dockerfile.release --build-arg TRONKO_REF=<commit or tag> --ssh default -t tronko-release .
docker run --rm --ipc=host -e AWS_ACCESS_KEY_ID -e AWS_SECRET_ACCESS_KEY -v "$PWD/work:/work" \
    tronko-release --marker CO1_BF3_BR2 --rcrux-tag CO1_BF3_BR2_v1.0.0 \
    --work /work --steps fetch,build --threads 32
```

What each step does:

| Step | What happens |
|---|---|
| fetch | Reads the curated LCA FASTA and taxonomy, and the NCBI taxdump they were named from, from rcrux-py's DVC remote at `--rcrux-tag`. |
| build | Runs `build-tronko-db.sh`: clustering, alignment, trees, `tronko-build`, `tronko-convert`, bwa and BWA-MEM3 indexes. Given rCRUX's taxonomy with its taxids and the taxdump (`--taxdump`), it also writes `<marker>_taxids.txt` (rCRUX's taxid per sequence) and `<marker>_lineage_taxids.txt` (below). |
| publish | Pushes the database to this repository's `tronko` DVC remote and commits `databases/<marker>/tronko.dvc` on a `publish/...` branch. With it goes `tronko_holdout.dvc`: the files a holdout rebuild needs besides the database (below). |
| tag | On merge, the "Tag tronko releases" workflow tags the commit. The version is `v<X.Y>.<Z>`: `X.Y` is the tronko code version (`VERSION`) and `Z` the number registered for the rcrux code version it was built from in `RCRUX_NUMBERS` (`scripts/rcrux_number.py`), whatever the tronko major: tronko 2.0 on rcrux v5.2.0 is `v2.0.2` and tronko 3.0 on it is `v3.0.2`, for every marker. A new rcrux version gets the next number by a code change before its first tronko build. One code version on one rcrux release is one release: other settings need a new `VERSION`. |

What each tronko `X.Y` changed in the databases it builds is in [`VERSION_HISTORY.md`](VERSION_HISTORY.md).

The image is `linux/amd64` only, so every release comes from one platform. An arm64 host runs it under emulation, which is only practical for a small test, and only with `--set ASSIGNMENT_CHECK_READS_PER_QUERY=0`: the assignment check's scoring (polars) crashes under emulation.

### Holdout rebuilds from a release

A holdout analysis removes records from a database and rebuilds only the partitions that lose any (`build_holdout_tronko_reference`, community-lib in edna-explorer-data-pipelines). Besides the database it reads `tree_list.txt`, `reference_tree.txt.gz`, `build_metadata.json` and each final partition's `partition<N>_taxonomy.txt`. A release publishes those as `databases/<marker>/tronko_holdout/`, tracked by `tronko_holdout.dvc` in the same commit and under the same tag as `tronko.dvc`. The partition taxonomies are in one file, `partition_taxonomy.tar.gz`: there are thousands, and the storage refuses that many small uploads. The rebuild's master directory is the two pulled into one, with the archive unpacked:

```
git checkout <marker>_tronko_<version>
dvc pull -r tronko databases/<marker>/tronko.dvc databases/<marker>/tronko_holdout.dvc
mkdir master && cp -Rs "$PWD"/databases/<marker>/tronko/* "$PWD"/databases/<marker>/tronko_holdout/* master/
tar -xzf master/partition_taxonomy.tar.gz -C master
```

Each release's own assignment check rebuilds its holdout references from that layout. The partitions' alignments and trees are not published, so the rebuild re-aligns and re-trees (its default) and cannot prune instead.

### Build settings

The defaults are our standard recipe, in `scripts/tronko_build.conf`:

| Setting | Default |
|---|---|
| `THREADS` | all CPUs |
| `CLUSTER_CUTOFF` | 25000 (cluster with AncestralClust above this many sequences) |
| `ANCESTRALCLUST_BIN_SIZE`, `ANCESTRALCLUST_MIN_DESCENDANTS` | 10000, 75 |
| `TREE_TOOL` | `veryfasttree` (or `fasttree`, `raxml`) |
| `PARTITION`, `SP_THRESHOLD`, `MIN_LEAF` | `min_leaf`, 0.1, 5000 (trees of at most 5000 sequences; `--sp-threshold 0.1` gives the sum-of-pairs split of 2.0) |
| `SP_FORMULA` | `legacy` (or `corrected`) |
| `CLUSTER_JOBS` | empty: no cap on clusters aligned at once (threads are shared by cluster size) |
| `TRONKO_BUILD_JOBS` | one per 8 threads (8 on 64 CPUs) |
| `ANCESTRALCLUST_ARGS`, `FAMSA_ARGS`, `TREE_ARGS`, `TRONKO_BUILD_ARGS`, `BWA_INDEX_ARGS` | empty (extra arguments for that tool) |
| `ASSIGNMENT_CHECK_COMMUNITIES`, `ASSIGNMENT_CHECK_SPECIES`, `ASSIGNMENT_CHECK_READS_PER_QUERY` | 6, 150 (200 for 12S MiFish), 20: the holdout communities assigned after the build; 0 reads skips it |

Change one for a run with `--set KEY=VALUE`, or several with `--config FILE`. `--print-config` shows what will be used. Every value used is recorded in the database's `metadata.json`.

## Build a database from your own trees

Input files:

- **Taxonomy:** `name<TAB>domain;phylum;class;order;family;genus;species`, one line per sequence, all 7 ranks filled (`NA` for an unknown one).
- **Alignment:** FASTA with each sequence on one line.
- **Names:** identical in the tree, the alignment and the taxonomy.

One tree:

```
tronko-build -l -t tree.nwk -m alignment.fasta -x taxonomy.txt -d outdir
```

Several clusters, numbered in one directory (`1_MSA.fasta`, `1_taxonomy.txt`, `RAxML_bestTree.1.reroot`, ...), split further by sum-of-pairs score or by leaf count:

```
tronko-build -y -e clusters_dir -n 2 -d outdir -s -u 0.1
tronko-build -y -e clusters_dir -n 2 -d outdir -v -f 500
```

Splitting needs `famsa` on PATH, plus `raxmlHPC-PTHREADS` and `nw_reroot`, or `FastTree` with `-a`. Clusters run largest first with threads shared by size; `-J N` runs at most N at once.

The database is `outdir/reference_tree.txt`. `tronko-convert -i reference_tree.txt -o reference_tree.trkb` makes the binary form, which loads fastest.

## Assign reads

```
tronko-assign -r -6 -f reference_tree.trkb -a marker.fasta -p -1 forward.fasta -2 reverse.fasta -o results.txt
tronko-assign -r -6 -f reference_tree.trkb -a marker.fasta -s -g reads.fasta -o results.txt
```

- Reads can be FASTA or FASTQ (`-q`), plain, gzip or zstd.
- Orientation is not detected: `-z` reverse-complements the second read of a pair, `-v` a single read.
- `-6` uses the BWA-MEM3 index beside the reference FASTA, and builds it there if it is missing.
- `--parquet PREFIX` (a build with `ENABLE_PARQUET=1`) writes `PREFIX.parquet` instead of `-o`. `--taxids <marker>_lineage_taxids.txt` adds a nullable `Taxid` column to it: the NCBI taxid of each read's `Taxonomic_Path`, from the release's table, null where the path has none.

The output is tab-separated, one row per read:

```
Readname	Taxonomic_Path	Score	Forward_Mismatch	Reverse_Mismatch	Tree_Number	Node_Number
```

A database built from an rCRUX release has `<marker>_lineage_taxids.txt`: every `Taxonomic_Path` tronko-assign can print, at any rank, with the NCBI taxid of its deepest named rank (`path`, `rank`, `taxid`, tab-separated). Join on `Taxonomic_Path` to give each read a taxid. A path of only `NA` has none. `scripts/tronko_release.py add-lineage-taxids` adds the file to a release published before it existed.

## Try it on the example data

```
tronko-build -l -m tronko-build/example_datasets/single_tree/Charadriiformes_MSA.fasta \
    -x tronko-build/example_datasets/single_tree/Charadriiformes_taxonomy.txt \
    -t tronko-build/example_datasets/single_tree/RAxML_bestTree.Charadriiformes.reroot -d outdir

tronko-assign -r -f outdir/reference_tree.txt \
    -a tronko-build/example_datasets/single_tree/Charadriiformes.fasta \
    -s -g example_datasets/single_tree/missingreads_singleend_150bp_2error.fasta -o results.txt -w
```

## Test

```
tests/test_tronko_build_golden.sh
./run_tests.sh
```

## More

- [docs/](docs/README.md): how the build and the assignment work, with step-by-step workflows in [docs/examples/](docs/examples/).
- [docs/performance-logging.md](docs/performance-logging.md) and [docs/crash-debugging.md](docs/crash-debugging.md): the `-V`, `-R`, `-T` and `-l` flags.
- [tests/README.md](tests/README.md): the test suites.
- Pipes L, Nielsen R (2024). A rapid phylogeny-based method for accurate community profiling of large-scale metabarcoding datasets. eLife. https://elifesciences.org/articles/85794
