#!/usr/bin/env python3
"""
Version a tronko reference build against the rcrux-py release it was built from.

The rcrux build is versioned by a git tag in rcrux-py ({marker}_v1.0.0) whose
.dvc pointers name the exact curated sequences. This script gives the tronko
build the same treatment in the tronko repository, with DVC as the only
storage on both sides:

1. fetch    Read the curated FASTA + taxonomy from the rcrux DVC remote at the
            rcrux tag (DVCFileSystem, remote "rcrux"), and record which bytes
            were read in inputs.json.
2. (build)  Run tronko-build however the marker needs; this script does not
            build trees.
3. publish  Check the nine files tronko-assign needs, write metadata.json
            beside them with the build log and the build settings (always
            required), then in a tronko checkout:
            dvc add databases/{marker}/tronko, dvc push -r tronko, and commit
            tronko.dvc on a publish branch.
            The version is vX.Y.Z: X.Y is the version of the tronko code
            that built the tree (the VERSION file, which the build records
            in its settings), the same for every marker, and Z is the number
            registered for the rcrux code version it was built from
            (RCRUX_NUMBERS in rcrux_number.py). It is stamped into tronko.dvc as
            meta.tronko_release_version, beside the rcrux tag the build came
            from.
4. tag      Automatic: when the branch merges, the tronko repository's "Tag
            tronko releases" workflow tags {marker}_tronko_v{version} there.
            `tag` does the same by hand, for a merge the workflow did not tag.

Usage:
    python tronko_release.py fetch --marker MARKER --rcrux-tag TAG --out DIR
    python tronko_release.py publish --marker MARKER --build-dir DIR --inputs DIR/inputs.json \
        --build-log build.log --build-params params.json --tronko-checkout PATH \
        --tronko-sha <commit that built the tree, or set TRONKO_REF> \
        [--tronko-version v1.2.1] [--replace]
    python tronko_release.py tag --marker MARKER [--tronko-version v1.0.0] [--tronko-checkout PATH]
    python tronko_release.py add-lineage-taxids --marker MARKER --tronko-checkout PATH --work DIR

<marker>_lineage_taxids.txt (written by build-tronko-db.sh, from the taxdump
fetch downloads; see lineage_taxids.py) gives the NCBI taxid of every lineage
path tronko-assign can print: path, rank, taxid. add-lineage-taxids adds it to
a release published before it existed.
"""

import argparse
import datetime
import hashlib
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import yaml
from lineage_taxids import TAXDUMP_FILES, TAXONOMY_RANKS, lineage_taxids_name, write_lineage_taxids
from rcrux_number import rcrux_number, release_version
from settings_id import NOT_THE_MODEL, settings_id

SCHEMA_VERSION = "1.0"
DEFAULT_RCRUX_REPO = "https://github.com/eDNA-Explorer/rcrux-py"
# Inputs are read from rcrux-py's "rcrux" DVC remote; the build is pushed to
# the tronko repository's "tronko" remote. Both repositories also configure a
# "gcs" remote; versioning never touches it.
RCRUX_REMOTE = "rcrux"
TRONKO_REMOTE = "tronko"
PUSH_ATTEMPTS = 3
PUSH_RETRY_SECONDS = 60
# tronko builds from rcrux's LCA tier: curated/lca.fasta + lca_taxonomy.txt.
INPUT_TIER = "lca"
# bwa's index, then the one file BWA-MEM3 adds (it shares .amb .ann .pac);
# tronko-assign aligns with BWA-MEM3.
BWA_INDEX_EXTENSIONS = (".amb", ".ann", ".bwt", ".pac", ".sa", ".bwt.2bit.64")
VERSION_PATTERN = re.compile(r"v\d+\.\d+\.\d+")
METADATA_FILENAME = "metadata.json"
INPUTS_FILENAME = "inputs.json"
BUILD_LOG_FILENAME = "build.log"
BUILD_PARAMS_FILENAME = "build_params.json"
ASSIGNMENT_CHECK_FILENAME = "assignment_check.json"
# Reads of species the database holds (the normal tier) should not get a false call.
ASSIGNMENT_WRONG_WARNING = 0.01


def required_files(marker: str) -> list[str]:
    """The nine files of a database: RefDB ingestion's eight, plus the BWA-MEM3 index."""
    fasta = f"{marker}.fasta"
    return [
        fasta,
        *(fasta + ext for ext in BWA_INDEX_EXTENSIONS),
        "reference_tree.trkb",
        f"{marker}_taxonomy.txt",
    ]


def published_files(build_dir: Path, marker: str) -> list[str]:
    """The required files, plus <marker>_taxids.txt and <marker>_lineage_taxids.txt
    when the build wrote them (rCRUX's taxid per accession and per lineage path;
    a 2-column input has neither)."""
    optional = (f"{marker}_taxids.txt", lineage_taxids_name(marker), ASSIGNMENT_CHECK_FILENAME)
    return required_files(marker) + [name for name in optional if (build_dir / name).is_file()]


# What a holdout rebuild reads besides the database: three files the build leaves,
# and the final partitions' taxonomy, packed by write_partition_archive.
HOLDOUT_BUILD_FILES = ("tree_list.txt", "reference_tree.txt.gz", "build_metadata.json")
HOLDOUT_ARCHIVE = "partition_taxonomy.tar.gz"
HOLDOUT_FILES = (*HOLDOUT_BUILD_FILES, HOLDOUT_ARCHIVE)
# data-pipelines' holdout rebuild looks for partition files in the database
# directory and in any partitions_*/ under it.
HOLDOUT_PARTITIONS = "partitions_final"


def write_partition_archive(build_dir: Path) -> int:
    """Pack each final partition's taxonomy into one file and return how many.

    They are what a holdout rebuild reads to find the partitions that lose
    records. One file, because a release has thousands of them and the storage
    refuses that many small uploads (429 Too Many Requests).
    """
    partitions = re.findall(
        r"RAxML_bestTree\.(partition\d+)\.reroot", (build_dir / "tree_list.txt").read_text()
    )
    with tarfile.open(build_dir / HOLDOUT_ARCHIVE, "w:gz") as archive:
        for name in partitions:
            archive.add(build_dir / f"{name}_taxonomy.txt", f"{HOLDOUT_PARTITIONS}/{name}_taxonomy.txt")
    return len(partitions)


def holdout_master(build_dir: Path, marker: str, out: Path) -> None:
    """A build's published files as a holdout rebuild takes them: links laid out as a
    pulled release's tronko/ and tronko_holdout/ in one directory, the archive unpacked."""
    out.mkdir(parents=True)
    write_partition_archive(build_dir)
    for name in (*published_files(build_dir, marker), *HOLDOUT_FILES):
        (out / name).symlink_to((build_dir / name).resolve())
    with tarfile.open(out / HOLDOUT_ARCHIVE) as archive:
        archive.extractall(out)


def file_digest(path: Path, algorithm: str) -> str:
    digest = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def count_fasta_records(path: Path) -> int:
    with open(path, "rb") as handle:
        return sum(1 for line in handle if line.startswith(b">"))


def count_lines(path: Path) -> int:
    with open(path, "rb") as handle:
        return sum(1 for line in handle if line.strip())


def run(command: list[str], cwd: Path | None = None) -> str:
    """Run a command, returning stdout; raise with its stderr on failure."""
    result = subprocess.run(command, check=False, cwd=cwd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"{' '.join(command)} failed ({result.returncode}): {result.stderr.strip()}"
        )
    return result.stdout.strip()


def check_version(version: str) -> str:
    if not VERSION_PATTERN.fullmatch(version):
        raise ValueError(f"Version must look like v1.0.0, got {version!r}")
    return version


def tronko_tag(marker: str, version: str) -> str:
    return f"{marker}_tronko_{check_version(version)}"


# A version names the code that built the release and the rcrux code version it was
# built from (RCRUX_NUMBERS in rcrux_number.py). It is stamped into tronko.dvc as
# meta.tronko_release_version so the merge can be tagged from git alone.
META_KEY = "tronko_release_version"


def tronko_versions(tags: list[str], marker: str) -> list[str]:
    """This marker's tronko release versions among ``tags``, exact names only."""
    pattern = re.compile(rf"{re.escape(marker)}_tronko_(v\d+\.\d+\.\d+)")
    return [m.group(1) for t in tags if (m := pattern.fullmatch(t))]


def known_tags(repo: Path) -> list[str]:
    """Local tags plus origin's, so a release cut elsewhere is not reused."""
    tags = set(run(["git", "tag", "--list"], cwd=repo).splitlines())
    try:
        remote = run(["git", "ls-remote", "--tags", "origin"], cwd=repo)
    except RuntimeError:
        remote = ""
    for line in remote.splitlines():
        tags.add(line.split("\t")[-1].removeprefix("refs/tags/").removesuffix("^{}"))
    return sorted(t for t in tags if t)


def read_pointer_version(text: str) -> str | None:
    meta = (yaml.safe_load(text) or {}).get("meta")
    version = meta.get(META_KEY) if isinstance(meta, dict) else None
    return str(version) if version is not None else None


def stamp_pointer(pointer: Path, version: str, **extra: str) -> None:
    """Record the release version (and any extra keys) in a .dvc pointer's meta."""
    data = yaml.safe_load(pointer.read_text()) or {}
    current = data.get("meta")
    meta = dict(current) if isinstance(current, dict) else {}
    # A release stamped here is not the legacy model it may replace.
    meta.pop("legacy_version", None)
    meta.update({META_KEY: check_version(version), **extra})
    data["meta"] = meta
    pointer.write_text(yaml.safe_dump(data, sort_keys=False))


def file_at(repo: Path, ref: str, path: str) -> str:
    """A file as ``ref`` has it; empty when it has none."""
    result = subprocess.run(
        ["git", "show", f"{ref}:{path}"], cwd=repo, capture_output=True, text=True, check=False
    )
    return result.stdout if result.returncode == 0 else ""


# ---------------------------------------------------------------------------
# fetch
# ---------------------------------------------------------------------------


def dvc_out_md5(dvc_file_text: str) -> str:
    """The md5 a .dvc pointer records for its single output."""
    outs = (yaml.safe_load(dvc_file_text) or {}).get("outs") or []
    if len(outs) != 1 or not outs[0].get("md5"):
        raise ValueError("Expected a .dvc file with exactly one output carrying an md5")
    return outs[0]["md5"]


def curated_input_names(listing: list[str], marker: str) -> tuple[str, str]:
    """Pick the LCA FASTA and taxonomy from a curated/ listing.

    rcrux writes unprefixed names (lca.fasta); its legacy layout prefixes
    them with the marker (MiFish_lca.fasta). Exactly one layout must match.
    """
    names = set(listing)
    tier = INPUT_TIER
    candidates = [
        (f"{tier}.fasta", f"{tier}_taxonomy.txt"),
        (f"{marker}_{tier}.fasta", f"{marker}_{tier}_taxonomy.txt"),
    ]
    found = [pair for pair in candidates if pair[0] in names and pair[1] in names]
    if len(found) != 1:
        raise ValueError(
            f"Expected one {tier} FASTA + taxonomy pair in curated/, found "
            f"{len(found)} among: {', '.join(sorted(names))}"
        )
    return found[0]


def resolve_tag_commit(repo: str, tag: str) -> str:
    """The commit a tag points to, for annotated and lightweight tags alike."""
    out = run(["git", "ls-remote", repo, f"refs/tags/{tag}", f"refs/tags/{tag}^{{}}"])
    refs = dict(line.split("\t")[::-1] for line in out.splitlines() if line)
    commit = refs.get(f"refs/tags/{tag}^{{}}") or refs.get(f"refs/tags/{tag}")
    if not commit:
        raise ValueError(f"Tag {tag} not found in {repo}")
    return commit


def remote_object(remote: dict, md5: str) -> tuple[object, str]:
    """A filesystem and the path of one object in a DVC 3 remote (files/md5/ab/cdef...)."""
    import fsspec

    url = remote["url"]
    protocol, _, root = url.partition("://") if "://" in url else ("file", "", url)
    options = {"client_kwargs": {"endpoint_url": remote["endpointurl"]}} if "endpointurl" in remote else {}
    return fsspec.filesystem(protocol, **options), f"{root.rstrip('/')}/files/md5/{md5[:2]}/{md5[2:]}"


def fetch_taxdump(rcrux_repo: str, commit: str, out_dir: Path) -> dict[str, str]:
    """The NCBI taxdump rcrux-py tracks in data/ at a commit: nodes, names and merged, by md5."""
    from dvc.api import DVCFileSystem

    fs = DVCFileSystem(rcrux_repo, rev=commit, remote=RCRUX_REMOTE)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in TAXDUMP_FILES:
        fs.get_file(f"data/taxdump/{name}", str(out_dir / name))
    return {f"data/taxdump/{name}": file_digest(out_dir / name, "md5") for name in TAXDUMP_FILES}


def read_pointer(pointer_dir: Path) -> tuple[str, str, dict]:
    """The rcrux commit, curated.dvc and the rcrux remote's settings that the launcher saved."""
    from configobj import ConfigObj

    config = ConfigObj(str(pointer_dir / "dvc_config"))
    return (
        (pointer_dir / "commit").read_text().strip(),
        (pointer_dir / "curated.dvc").read_text(),
        dict(config[f'remote "{RCRUX_REMOTE}"']),
    )


def fetch(
    marker: str,
    rcrux_tag: str,
    out_dir: Path,
    rcrux_repo: str = DEFAULT_RCRUX_REPO,
    pointer_dir: Path | None = None,
    forward_primer: str | None = None,
    reverse_primer: str | None = None,
) -> dict:
    """Download the curated inputs at an rcrux tag and write inputs.json.

    With pointer_dir, the tag's commit, curated.dvc, data.dvc and the rcrux remote's
    settings come from files there (the release launcher reads them with the
    user's GitHub access), and the files from the remote by hash alone, so
    this needs storage keys and no access to rcrux-py.

    The primers the release was built with are recorded too (the assignment
    check needs them): from the pointer's ``primers`` file, else from the
    release's build.log or config.py preset; forward_primer and
    reverse_primer replace them.
    """
    from rcrux_primers import primers
    out_dir.mkdir(parents=True, exist_ok=True)
    input_files = {}
    # The taxdump the release's lineages came from, for <marker>_lineage_taxids.txt.
    taxdump = out_dir / "taxdump"
    if pointer_dir is None:
        from dvc.api import DVCFileSystem

        commit = resolve_tag_commit(rcrux_repo, rcrux_tag)
        # Pin the commit, not the tag name, so a moved tag cannot change what is read.
        fs = DVCFileSystem(rcrux_repo, rev=commit, remote=RCRUX_REMOTE)
        marker_dir = f"databases/{marker}"
        with fs.open(f"{marker_dir}/curated.dvc", "r") as handle:
            curated_md5 = dvc_out_md5(handle.read())
        listing = [Path(p).name for p in fs.ls(f"{marker_dir}/curated", detail=False)]
        fasta_name, taxonomy_name = curated_input_names(listing, marker)
        for name in (fasta_name, taxonomy_name):
            fs.get_file(f"{marker_dir}/curated/{name}", str(out_dir / name))

        def text(path: str) -> str:
            return fs.read_text(path) if fs.exists(path) else ""

        recorded = primers(marker, text(f"{marker_dir}/build.log"), text("src/rcrux/config.py"))
        input_files |= fetch_taxdump(rcrux_repo, commit, taxdump)
    else:
        commit, curated_dvc, remote = read_pointer(pointer_dir)
        pair = (pointer_dir / "primers").read_text().split() if (pointer_dir / "primers").is_file() else []
        recorded = (pair[0], pair[1]) if len(pair) == 2 else None
        curated_md5 = dvc_out_md5(curated_dvc)
        fs, path = remote_object(remote, curated_md5)
        md5s = {entry["relpath"]: entry["md5"] for entry in json.loads(fs.cat_file(path))}
        fasta_name, taxonomy_name = curated_input_names(list(md5s), marker)
        for name in (fasta_name, taxonomy_name):
            fs.get_file(remote_object(remote, md5s[name])[1], str(out_dir / name))
            if file_digest(out_dir / name, "md5") != md5s[name]:
                raise ValueError(f"curated/{name} from the {RCRUX_REMOTE} remote is not md5 {md5s[name]}")
        data_fs, data_path = remote_object(remote, dvc_out_md5((pointer_dir / "data.dvc").read_text()))
        data_md5s = {entry["relpath"]: entry["md5"] for entry in json.loads(data_fs.cat_file(data_path))}
        taxdump.mkdir(exist_ok=True)
        for name in TAXDUMP_FILES:
            md5 = data_md5s[f"taxdump/{name}"]
            data_fs.get_file(remote_object(remote, md5)[1], str(taxdump / name))
            if file_digest(taxdump / name, "md5") != md5:
                raise ValueError(f"data/taxdump/{name} from the {RCRUX_REMOTE} remote is not md5 {md5}")
            input_files[f"data/taxdump/{name}"] = md5
    for name in (fasta_name, taxonomy_name):
        local = out_dir / name
        if local.stat().st_size == 0:
            raise ValueError(f"curated/{name} at {rcrux_tag} is empty")
        input_files[f"curated/{name}"] = file_digest(local, "md5")

    inputs = {
        "schema_version": SCHEMA_VERSION,
        "marker": marker,
        "rcrux_repo": rcrux_repo,
        "rcrux_tag": rcrux_tag,
        "rcrux_commit": commit,
        "dvc_remote": RCRUX_REMOTE,
        "input_tier": INPUT_TIER,
        "input_md5": curated_md5,
        "input_files": input_files,
        "fasta": fasta_name,
        "taxonomy": taxonomy_name,
        "forward_primer": forward_primer or (recorded[0] if recorded else None),
        "reverse_primer": reverse_primer or (recorded[1] if recorded else None),
    }
    (out_dir / INPUTS_FILENAME).write_text(json.dumps(inputs, indent=2) + "\n")
    return inputs


# ---------------------------------------------------------------------------
# publish
# ---------------------------------------------------------------------------


def validate_build(build_dir: Path, marker: str) -> None:
    problems = []
    for name in (*required_files(marker), *HOLDOUT_BUILD_FILES):
        path = build_dir / name
        if not path.is_file():
            problems.append(f"{name} missing")
        elif path.stat().st_size == 0:
            problems.append(f"{name} empty")
    if problems:
        raise ValueError(f"Build in {build_dir} is incomplete: " + "; ".join(problems))


SHA_PATTERN = re.compile(r"[0-9a-f]{7,40}")


def resolve_tronko_sha(explicit: str | None) -> str:
    """The tronko commit that built the tree, which must be stated.

    It is never taken from the checkout running publish: the tree may have
    been built from an image or another checkout.
    """
    sha = explicit or os.environ.get("TRONKO_REF")
    if not sha:
        raise ValueError(
            "Say which tronko commit built the tree: --tronko-sha <commit> or TRONKO_REF"
        )
    if not SHA_PATTERN.fullmatch(sha):
        raise ValueError(f"tronko sha must be a git commit (7-40 hex characters), got {sha!r}")
    return sha


def build_metadata(
    marker: str,
    version: str,
    build_dir: Path,
    inputs: dict,
    sha: str,
    build_params: dict,
    now: datetime.datetime,
) -> dict:
    # A release without its build settings cannot be reproduced; never publish one.
    if not isinstance(build_params, dict) or not build_params:
        raise ValueError("Build settings are required: a non-empty JSON object")
    if inputs.get("marker") != marker:
        raise ValueError(f"inputs.json is for {inputs.get('marker')!r}, not {marker!r}")
    files = {
        name: file_digest(build_dir / name, "sha256") for name in published_files(build_dir, marker)
    }
    partitions = write_partition_archive(build_dir)
    tree = build_dir / "reference_tree.trkb"
    return {
        "schema_version": SCHEMA_VERSION,
        "marker": marker,
        "tronko_version": check_version(version),
        "tronko_tag": tronko_tag(marker, version),
        "tronko_sha": sha,
        "rcrux_tag": inputs["rcrux_tag"],
        "rcrux_commit": inputs["rcrux_commit"],
        "input_tier": inputs["input_tier"],
        "input_md5": inputs["input_md5"],
        "input_files": inputs["input_files"],
        "files": files,
        "holdout_files": {
            **{name: file_digest(build_dir / name, "sha256") for name in HOLDOUT_FILES},
            HOLDOUT_PARTITIONS: partitions,
        },
        "row_counts": {
            "fasta_records": count_fasta_records(build_dir / f"{marker}.fasta"),
            "taxonomy_rows": count_lines(build_dir / f"{marker}_taxonomy.txt"),
        },
        "build_params": build_params,
        "built_at": datetime.datetime.fromtimestamp(
            tree.stat().st_mtime, tz=datetime.timezone.utc
        ).isoformat(),
        "published_at": now.isoformat(),
    }


# A release this much smaller than the one before it is flagged for the reviewer.
SHRINK_WARNING = 0.10


def _spread(values: list[float]) -> str:
    if not values:
        return "none"
    return f"{min(values):,g} / {statistics.median(values):,g} / {max(values):,g}"


TIER_NAMES = {
    "normal": "normal",
    "haplotype": "haplotype held out",
    "species_holdout": "species held out",
    "genus_holdout": "genus held out",
}


def assignment_section(check: dict) -> list[str]:
    settings = check["settings"]
    lines = [
        "## Assignment check",
        f"{settings['communities']} synthetic communities of {settings['richness']} species drawn from "
        f"this database, {settings['reads_per_query']} read pairs per query, each community assigned "
        f"with tronko-assign (LCA cut-off {settings['lca_cutoff']}) against this database less its "
        "held-out records. Each read is scored at the deepest rank this database can resolve for it; "
        "precision, recall and F1 are means over the communities."
        + (
            f" community-lib from edna-explorer-data-pipelines `{settings['data_pipelines_commit'][:12]}`."
            if "data_pipelines_commit" in settings
            else ""
        ),
        "",
    ]
    for profile, tiers in check["summary"].items():
        lines += [
            f"**{profile}**",
            "",
            "| tier | reads | false calls | precision | recall | F1 |",
            "|---|---|---|---|---|---|",
            *(
                f"| {TIER_NAMES.get(tier, tier)} | {t['reads']:,} | {t['fp']:,} | "
                f"{t['precision']:.3f} | {t['recall']:.3f} | {t['f1']:.3f} |"
                for tier, t in tiers.items()
            ),
            "",
        ]
    removed = [c["removed_records"] for c in check["communities"]]
    orphans = [c["audit"]["unplaced_orphans"] for c in check["communities"]]
    lines += [
        f"Held-out records removed per community: {min(removed):,} to {max(removed):,}.",
        f"Kept records not placed back in a tree per community: {min(orphans):,} to {max(orphans):,}.",
        "",
    ]
    return lines


def _clades(newick: str) -> tuple[list[str], set[tuple[int, int]], list[float]]:
    """A tree's leaf names in order, each node's (first, last) leaf position, and its branch lengths."""
    leaves, spans, open_at, lengths, closed = [], set(), [], [], False
    # Accessions cannot hold spaces (release_tronko.sh checks), so whitespace is never part of a name.
    for token in re.findall(r"[(),;]|[^(),;\s]+", newick):
        if token == "(":
            open_at.append(len(leaves))
        elif token == ")":
            spans.add((open_at.pop(), len(leaves) - 1))
        elif token not in ",;":
            name, _, length = token.partition(":")
            if length:
                lengths.append(float(length))
            if not closed:  # after ")" the name is the inner node's label, not a leaf
                spans.add((len(leaves), len(leaves)))
                leaves.append(name)
        closed = token == ")"
    return leaves, spans, lengths


SIZE_BINS = ((1, 9), (10, 49), (50, 199), (200, 999), (1000, None))
CLADE_RANKS = (6, 5, 4)  # species, genus, family


def tree_report(build_dir: Path) -> list[str]:
    """What the release's trees look like: sizes, lengths, and how well they agree with the taxonomy.

    Read from the files tronko-build leaves for each tree it kept: its Newick
    tree and the lineages of its leaves.
    """
    sizes, longest, total = [], [], []
    # per rank: taxa with 2+ leaves in a tree, how many of those are one clade,
    # the trees each taxon is in, and the trees holding a single name
    seen = {rank: 0 for rank in CLADE_RANKS}
    whole = {rank: 0 for rank in CLADE_RANKS}
    homes = {rank: {} for rank in CLADE_RANKS}
    pure = {rank: 0 for rank in CLADE_RANKS}
    broken = []
    for number in (build_dir / "final_partitions.txt").read_text().split():
        with open(build_dir / f"partition{number}_taxonomy.txt") as handle:
            lineage = dict(line.rstrip("\n").split("\t") for line in handle if line.strip())
        leaves, spans, lengths = _clades((build_dir / f"RAxML_bestTree.partition{number}.reroot").read_text())
        sizes.append(len(leaves))
        longest.append(max(lengths, default=0.0))
        total.append(sum(lengths))
        for rank in CLADE_RANKS:
            positions = {}
            for position, leaf in enumerate(leaves):
                name = (lineage[leaf].split(";") + [""] * 7)[rank]
                if name not in ("", "NA"):
                    positions.setdefault(name, []).append(position)
            pure[rank] += len(positions) == 1
            for name, at in positions.items():
                homes[rank][name] = homes[rank].get(name, 0) + 1
                if len(at) > 1:
                    seen[rank] += 1
                    if (at[0], at[-1]) in spans and at[-1] - at[0] + 1 == len(at):
                        whole[rank] += 1
                    elif rank == 6:
                        smallest = min(b - a + 1 for a, b in spans if a <= at[0] and b >= at[-1])
                        broken.append((len(at), name, smallest, number))

    def share(part, of):
        return f"{part:,} of {of:,}" + (f" ({part / of:.0%})" if of else "")

    return [
        "## Trees",
        f"- {len(sizes):,} trees; sequences per tree: {_spread(sizes)}",
        "",
        "| sequences in the tree | trees | sequences |",
        "|---|---|---|",
        *(
            f"| {low:,}{f' to {high:,}' if high else ' or more'} | "
            f"{sum(1 for n in sizes if n >= low and (not high or n <= high)):,} | "
            f"{sum(n for n in sizes if n >= low and (not high or n <= high)):,} |"
            for low, high in SIZE_BINS
        ),
        "",
        f"- tree length (substitutions per site, smallest / median / largest): {_spread(total)}",
        f"- longest branch in a tree: {_spread(longest)}",
        "",
        "| | form one clade in their tree | are in more than one tree | trees holding only one |",
        "|---|---|---|---|",
        *(
            f"| {TAXONOMY_RANKS[rank]} | {share(whole[rank], seen[rank])} | "
            f"{share(sum(1 for n in homes[rank].values() if n > 1), len(homes[rank]))} | "
            f"{share(pure[rank], len(sizes))} |"
            for rank in CLADE_RANKS
        ),
        "",
        "One clade is counted for a name with two or more sequences in a rooted tree.",
        "",
        "<details><summary>Largest species that are not one clade</summary>",
        "",
        *(
            f"- {name}: {n:,} sequences in tree {number}, whose smallest clade holding them has {smallest:,}"
            for n, name, smallest, number in sorted(broken, reverse=True)[:10]
        ),
        "",
        "</details>",
        "",
    ]


def release_report(metadata: dict, build_dir: Path, build_log: Path, previous: dict | None) -> str:
    """The release PR's description: what a reviewer checks before merging.

    Everything comes from files the build already wrote. Checks that fail are
    listed first; they do not stop the publish.
    """
    marker = metadata["marker"]
    build = metadata["build_params"].get("build", {})
    settings = metadata["build_params"].get("settings", {})
    counts = metadata["row_counts"]
    log = build_log.read_text(errors="replace").splitlines()

    cluster_sizes = [
        int(m.group(1)) for line in log if (m := re.search(r"Launched cluster \d+ \(.* (\d+) seqs, ", line))
    ]
    # A tree is under the sum-of-pairs threshold when tronko-build wanted to split it
    # and could not: every refused split, less the input clusters refused before any
    # scoring. (Its SPscore lines also cover partitions it split and dropped, and
    # arrive cut up by its other output, so they are not read.)
    weak_trees = sum("partition too small" in line for line in log) - sum(
        "materialising unsplit cluster" in line for line in log
    )
    problems = [line.strip() for line in log if re.search(r"\bERROR\b|Traceback", line)]
    notices = [line.strip() for line in log if re.search(r"\bWARNING\b", line, re.IGNORECASE)]
    with open(build_dir / f"{marker}_taxonomy.txt") as handle:
        lineages = [line.rstrip("\n").split("\t")[1].split(";") for line in handle if line.strip()]
    named = [
        {lineage[i] for lineage in lineages if i < len(lineage) and lineage[i] not in ("", "NA")}
        for i in range(len(TAXONOMY_RANKS))
    ]
    no_species = sum(1 for lineage in lineages if len(lineage) < 7 or lineage[6] in ("", "NA"))
    taxid_table = build_dir / lineage_taxids_name(marker)
    taxid_rows = [line.rstrip("\n").split("\t") for line in open(taxid_table)] if taxid_table.is_file() else []

    warnings = []
    n_in = build.get("input_sequences")
    if n_in is not None and n_in != counts["fasta_records"]:
        warnings.append(f"{n_in:,} sequences went in but {counts['fasta_records']:,} came out")
    if counts["fasta_records"] != counts["taxonomy_rows"]:
        warnings.append(
            f"{counts['fasta_records']:,} FASTA records but {counts['taxonomy_rows']:,} taxonomy rows"
        )
    if problems:
        warnings.append(f"the build log has {len(problems)} error lines, the first: `{problems[0][:200]}`")
    check_path = build_dir / ASSIGNMENT_CHECK_FILENAME
    check = json.loads(check_path.read_text()) if check_path.is_file() else None
    normal = (check or {}).get("summary", {}).get("illumina_typical", {}).get("normal")
    if normal and normal["fp"] > normal["reads"] * ASSIGNMENT_WRONG_WARNING:
        warnings.append(
            f"the assignment check made {normal['fp']:,} false calls on {normal['reads']:,} reads of "
            "species the database holds (normal tier, illumina_typical)"
        )
    if previous and counts["fasta_records"] < previous["row_counts"]["fasta_records"] * (1 - SHRINK_WARNING):
        warnings.append(
            f"more than {SHRINK_WARNING:.0%} fewer sequences than {previous['tronko_version']}"
        )

    def change(now, before):
        return "" if before is None else f" | {before:,} | {now - before:+,}"

    def split_line(s: dict) -> str:
        if s.get("PARTITION") == "min_leaf":
            return f"by leaf count, at most {s.get('MIN_LEAF', '?')} sequences per tree (`PARTITION=min_leaf`)"
        if s.get("PARTITION") == "sum_of_pairs":
            return f"by sum-of-pairs score at {s.get('SP_THRESHOLD', '?')} (`PARTITION=sum_of_pairs`)"
        return "not recorded"

    def model_settings(s: dict) -> dict:
        return {k: v for k, v in s.items() if not f"{k}=".startswith(NOT_THE_MODEL)}

    # The previous release's settings beside these: a recipe change (tronko_build.conf) is
    # not an override, so "changed from the recipe" alone would not show it.
    since = []
    if previous:
        old_settings = previous.get("build_params", {}).get("settings", {})
        before, now = model_settings(old_settings), model_settings(settings)
        changed = [
            f"`{k}` {before.get(k, 'unset')} → {now.get(k, 'unset')}"
            for k in sorted(set(before) | set(now))
            if before.get(k) != now.get(k)
        ]
        since.append(f"- settings changed since {previous['tronko_version']}: {', '.join(changed) or 'none'}")
        if split_line(old_settings) != split_line(settings):
            since.append(f"- {previous['tronko_version']} split trees {split_line(old_settings)}")

    old = previous or {}
    old_build = old.get("build_params", {}).get("build", {})
    was = f" | {old['tronko_version']} | change" if previous else ""
    lines = [
        *(
            ["**Checks failed:**", *(f"- {w}" for w in warnings)]
            if warnings
            else ["All checks passed: sequence counts agree and the build log has no errors."]
        ),
        "",
        "## Build",
        f"- rcrux release: `{metadata['rcrux_tag']}` ({metadata['input_tier']} tier, "
        f"commit `{metadata['rcrux_commit'][:12]}`)",
        f"- tronko commit: `{metadata['tronko_sha'][:12]}`",
        f"- settings changed from the recipe: "
        f"{', '.join(o.removeprefix('set:') for o in metadata['build_params'].get('overrides', [])) or 'none'}",
        f"- trees split {split_line(settings)}",
        *since,
        f"- {build.get('threads', '?')} threads, {build.get('total_build_time_seconds', '?')} s "
        f"({build.get('tronko_build_time_seconds', '?')} s in tronko-build)",
        "",
        "## Size",
        f"| | this release{was} |",
        "|---|---|" + ("---|---|" if previous else ""),
        f"| sequences | {counts['fasta_records']:,}"
        f"{change(counts['fasta_records'], old.get('row_counts', {}).get('fasta_records'))} |",
        *(
            f"| {label} | {build[key]:,}{change(build[key], old_build.get(key) if previous else None)} |"
            for key, label in (("ac_clusters", "clusters"), ("n_trees", "trees"))
            if isinstance(build.get(key), int)
        ),
        "",
        "## Shape (smallest / median / largest)",
        f"- sequences per cluster: {_spread(cluster_sizes)}; {len(cluster_sizes)} clusters",
        *(
            [
                f"- trees under the {settings.get('SP_THRESHOLD')} sum-of-pairs threshold, "
                f"too small to split further: {weak_trees:,} of {build.get('n_trees', 0):,}"
            ]
            if settings.get("PARTITION") == "sum_of_pairs"
            else []
        ),
        "",
        # tronko-build's list of the trees it kept; absent from a build made elsewhere.
        *(tree_report(build_dir) if (build_dir / "final_partitions.txt").is_file() else []),
        *(assignment_section(check) if check else []),
        "## Taxonomy",
        "- distinct names: " + ", ".join(f"{len(names):,} {rank}" for rank, names in zip(TAXONOMY_RANKS, named)),
        f"- sequences with no species name: {no_species:,} of {len(lineages):,}",
        *(
            [f"- lineage paths with an NCBI taxid: {sum(1 for row in taxid_rows if row[2]):,} of {len(taxid_rows):,}"]
            if taxid_rows
            else []
        ),
        "",
        f"## Build log warnings: {len(notices)}",
        *(f"- `{line[:200]}`" for line in sorted(set(notices))[:10]),
        "",
        "<details><summary>Every setting</summary>",
        "",
        *(f"- `{key}={value}`" for key, value in settings.items()),
        "",
        "</details>",
        "",
        "<details><summary>Files (sha256)</summary>",
        "",
        *(
            f"- `{name}` {(build_dir / name).stat().st_size:,} bytes `{digest}`"
            for name, digest in metadata["files"].items()
        ),
        "",
        "For holdout rebuilds, in `tronko_holdout/`:",
        "",
        *(
            f"- `{name}` {(build_dir / name).stat().st_size:,} bytes `{metadata['holdout_files'][name]}`"
            for name in HOLDOUT_FILES
        ),
        f"- {metadata['holdout_files'][HOLDOUT_PARTITIONS]:,} partition taxonomy files in `{HOLDOUT_ARCHIVE}`",
        "",
        "</details>",
    ]
    return "\n".join(lines)


# A release's two DVC-tracked directories: the database, and what a holdout rebuild adds to it.
RELEASE_DIRS = ("tronko", "tronko_holdout")


def _branch_exists(repo: Path, branch: str) -> bool:
    return (
        subprocess.run(
            ["git", "rev-parse", "--verify", "--quiet", f"refs/heads/{branch}"],
            cwd=repo,
            capture_output=True,
            check=False,
        ).returncode
        == 0
    )


def _roll_back(repo: Path, start: str, branch: str, marker: str) -> None:
    """Undo a publish that failed after creating its branch: back to ``start``.

    The checkout was clean before publish began, so discarding is safe; a
    tronko/ the start commit tracks is restored from the DVC cache.
    """
    run(["git", "checkout", "-f", start], cwd=repo)
    if _branch_exists(repo, branch):
        run(["git", "branch", "-D", branch], cwd=repo)
    for name in RELEASE_DIRS:
        pointer = repo / "databases" / marker / f"{name}.dvc"
        if pointer.is_file() and not run(["git", "ls-files", str(pointer.relative_to(repo))], cwd=repo):
            pointer.unlink()
        if pointer.is_file():
            subprocess.run(
                ["dvc", "checkout", str(pointer.relative_to(repo))],
                cwd=repo,
                capture_output=True,
                check=False,
            )
        elif (repo / "databases" / marker / name).exists():
            shutil.rmtree(repo / "databases" / marker / name)
    # A marker's first publish creates its directory and the .gitignore dvc add writes.
    ignore = repo / "databases" / marker / ".gitignore"
    if ignore.is_file() and not run(["git", "ls-files", str(ignore.relative_to(repo))], cwd=repo):
        ignore.unlink()
    for directory in (ignore.parent, ignore.parent.parent):
        if directory.is_dir() and not any(directory.iterdir()):
            directory.rmdir()


def push_release(repo: Path, target: str) -> None:
    # Jetstream's S3 sometimes fails the last step of a large file's multipart
    # upload; push again sends only what the remote is still missing.
    for attempt in range(PUSH_ATTEMPTS):
        try:
            run(["dvc", "push", "-r", TRONKO_REMOTE, f"{target}.dvc"], cwd=repo)
            return
        except RuntimeError:
            if attempt == PUSH_ATTEMPTS - 1:
                raise
            time.sleep(PUSH_RETRY_SECONDS)


def add_lineage_taxids(marker: str, tronko_checkout: Path, work: Path, rcrux_repo: str = DEFAULT_RCRUX_REPO) -> list[str]:
    """Add <marker>_lineage_taxids.txt to a release already committed in tronko_checkout.

    For releases published before the file existed: the checkout has the
    release's commit checked out (its publish branch). The release is pulled,
    the table written from its taxonomy, taxids and the taxdump at its rcrux
    commit, metadata.json updated, and the new tronko/ pushed and committed
    with the same version and rcrux tag.
    """
    repo = tronko_checkout
    target = f"databases/{marker}/tronko"
    pointer = repo / f"{target}.dvc"
    version = read_pointer_version(pointer.read_text())
    run(["dvc", "pull", "-r", TRONKO_REMOTE, f"{target}.dvc"], cwd=repo)
    dest = repo / target
    metadata = json.loads((dest / METADATA_FILENAME).read_text())
    metadata["input_files"] |= fetch_taxdump(rcrux_repo, metadata["rcrux_commit"], work / "taxdump")
    lines = write_lineage_taxids(dest, marker, work / "taxdump")
    name = lineage_taxids_name(marker)
    metadata["files"][name] = file_digest(dest / name, "sha256")
    (dest / METADATA_FILENAME).write_text(json.dumps(metadata, indent=2) + "\n")
    run(["dvc", "add", target], cwd=repo)
    stamp_pointer(pointer, version, rcrux_tag=metadata["rcrux_tag"])
    push_release(repo, target)
    run(["git", "add", f"{target}.dvc"], cwd=repo)
    run(["git", "commit", "-m", f"Release: add {name}", "-m", "\n".join(lines)], cwd=repo)
    return lines


def publish(
    marker: str,
    build_dir: Path,
    inputs_path: Path,
    build_log: Path,
    build_params_path: Path,
    version: str | None,
    tronko_checkout: Path,
    replace: bool = False,
    push_branch: bool = False,
    dry_run: bool = False,
    tronko_sha: str | None = None,
    base_branch: str = "main",
) -> dict:
    """Track a finished build in the tronko repository's DVC and commit it on a branch.

    The branch starts from the latest ``origin/<base_branch>``, whatever the
    checkout had checked out. The version is named by ``rcrux_number``.
    If any step after the branch is created fails, the checkout is put back as
    it was, so publish can simply be rerun.
    """
    if version is not None:
        check_version(version)
    validate_build(build_dir, marker)
    if not build_log.is_file() or build_log.stat().st_size == 0:
        raise ValueError(f"Build log {build_log} is missing or empty")
    inputs = json.loads(inputs_path.read_text())
    if not build_params_path.is_file():
        raise ValueError(f"Build settings {build_params_path} not found")
    params = json.loads(build_params_path.read_text())
    sha = resolve_tronko_sha(tronko_sha)

    repo = tronko_checkout
    # Untracked files are fine: publish commits only the files it names, and a
    # tronko/ left over from an earlier publish is untracked once main is back.
    if run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=repo):
        raise RuntimeError(f"{repo} has uncommitted changes to tracked files")
    run(["git", "fetch", "origin", base_branch], cwd=repo)
    base = f"origin/{base_branch}"
    marker_path = f"databases/{marker}"
    pointer_path = f"{marker_path}/tronko.dvc"
    code = params["tronko_code_version"]
    rcrux_tag = inputs["rcrux_tag"]
    version = release_version(code, rcrux_number(marker, rcrux_tag)[1], version, marker, rcrux_tag)
    # One tronko on one rcrux release is one version, so it is released once: the same
    # settings would be the same model, and other settings have no version to take.
    settings = settings_id([f"{k}={v}" for k, v in params["settings"].items()])
    run(["git", "fetch", "--force", "--tags", "origin"], cwd=repo)
    releases = [
        (tronko_tag(marker, earlier), earlier, file_at(repo, tronko_tag(marker, earlier), pointer_path))
        for earlier in tronko_versions(known_tags(repo), marker)
    ]
    # The base branch's release counts too: merged, its tag may be still to come.
    base_pointer = file_at(repo, base, pointer_path)
    on_base = read_pointer_version(base_pointer) if base_pointer else None
    if on_base:
        releases.append((f"{base}'s {marker} tronko {on_base}", on_base, base_pointer))
    for name, earlier, pointer in releases:
        if not earlier.startswith(f"v{code}."):
            continue
        meta = (yaml.safe_load(pointer) or {}).get("meta") or {}
        if meta.get("rcrux_tag") == rcrux_tag:
            raise ValueError(
                f"{name} was already built by tronko {code} from {rcrux_tag} with these settings; "
                "a rebuild would be the same model"
                if meta.get("settings") == settings
                else f"{name} is tronko {code} on {rcrux_tag} with other settings; one tronko "
                "code version on one rcrux release is one release, so a settings change needs a "
                "new tronko VERSION"
            )
        if earlier == version:
            raise ValueError(f"{name} already exists, built from {meta.get('rcrux_tag')}")
    if base_pointer and not replace:
        raise ValueError(
            f"{base} already has a tronko release of {marker}{f' ({on_base})' if on_base else ''}; "
            f"pass --replace to put {version} in its place"
        )
    previous = None
    # A legacy model (published from the 2023 builds) has no metadata.json to compare with.
    if base_pointer and "legacy_version" not in ((yaml.safe_load(base_pointer) or {}).get("meta") or {}):
        from dvc.api import DVCFileSystem

        with DVCFileSystem(str(repo), rev=base).open(f"{marker_path}/tronko/{METADATA_FILENAME}") as handle:
            previous = json.load(handle)
    metadata = build_metadata(
        marker,
        version,
        build_dir,
        inputs,
        sha,
        params,
        datetime.datetime.now(datetime.timezone.utc),
    )

    branch = f"publish/{marker}-tronko-{version}"
    if _branch_exists(repo, branch):
        raise ValueError(f"Branch {branch} already exists in {repo}; delete it or publish again")
    dest = repo / marker_path / "tronko"
    report = release_report(metadata, build_dir, build_log, previous)
    if dry_run:
        print(json.dumps(metadata, indent=2))
        print(report)
        print(
            f"would track {dest} and tronko_holdout with DVC, push to {TRONKO_REMOTE}, "
            f"commit on {branch} from {base}"
        )
        return metadata

    current = run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=repo)
    start = current if current != "HEAD" else run(["git", "rev-parse", "HEAD"], cwd=repo)
    run(["git", "checkout", "-b", branch, base], cwd=repo)
    try:
        if dest.exists():
            shutil.rmtree(dest)
        dest.mkdir(parents=True)
        for name in published_files(build_dir, marker):
            shutil.copy2(build_dir / name, dest / name)
        shutil.copy2(build_log, dest / BUILD_LOG_FILENAME)
        (dest / BUILD_PARAMS_FILENAME).write_text(json.dumps(params, indent=2) + "\n")
        (dest / METADATA_FILENAME).write_text(json.dumps(metadata, indent=2) + "\n")
        holdout = repo / marker_path / "tronko_holdout"
        if holdout.exists():
            shutil.rmtree(holdout)
        holdout.mkdir(parents=True)
        for name in HOLDOUT_FILES:
            shutil.copy2(build_dir / name, holdout / name)

        for name in RELEASE_DIRS:
            target = f"{marker_path}/{name}"
            run(["dvc", "add", target], cwd=repo)
            stamp_pointer(
                repo / f"{target}.dvc", version, rcrux_tag=rcrux_tag, settings=settings
            )
            push_release(repo, target)
            run(["git", "add", f"{target}.dvc"], cwd=repo)
        run(["git", "add", f"{marker_path}/.gitignore"], cwd=repo)
        run(
            [
                "git",
                "commit",
                "-m",
                f"Publish {marker} tronko {version} built from {rcrux_tag}",
                "-m",
                report,
            ],
            cwd=repo,
        )
    except Exception:
        _roll_back(repo, start, branch, marker)
        raise
    if push_branch:
        run(["git", "push", "-u", "origin", branch], cwd=repo)
    return metadata


# ---------------------------------------------------------------------------
# tag
# ---------------------------------------------------------------------------


def tag(
    marker: str,
    version: str | None,
    tronko_checkout: Path,
    ref: str = "origin/main",
    push: bool = True,
) -> str:
    """Tag the merged commit that carries this build's tronko.dvc.

    The version is the one publish stamped into the pointer; a ``version``
    given here must agree with it, so a tag never names a later publish.
    """
    if push:
        run(["git", "fetch", "origin", "--tags"], cwd=tronko_checkout)
    commit = run(["git", "rev-parse", f"{ref}^{{commit}}"], cwd=tronko_checkout)
    pointer = f"databases/{marker}/tronko.dvc"
    shown = subprocess.run(
        ["git", "show", f"{commit}:{pointer}"],
        check=False,
        cwd=tronko_checkout,
        capture_output=True,
        text=True,
    )
    if shown.returncode:
        raise ValueError(f"{ref} has no {pointer}; merge the publish branch first")
    published = read_pointer_version(shown.stdout)
    if published is None:
        raise ValueError(f"{pointer} at {ref} has no meta.{META_KEY}; publish stamps it")
    if version is not None and published != version:
        raise ValueError(f"{ref} carries {marker} tronko {published}, not {version}")
    name = tronko_tag(marker, published)
    if run(["git", "tag", "--list", name], cwd=tronko_checkout):
        raise ValueError(f"Tag {name} already exists")
    run(["git", "tag", name, commit], cwd=tronko_checkout)
    if push:
        run(["git", "push", "origin", name], cwd=tronko_checkout)
    return name


def tag_changed(tronko_checkout: Path, before: str, ref: str, push: bool = True) -> list[str]:
    """Tag every tronko.dvc that changed between ``before`` and ``ref``.

    This is what the "Tag tronko releases" workflow runs on a push to main. A
    pointer whose tag already exists is left alone, so a rerun is harmless.
    """
    changed = run(
        ["git", "diff", "--name-only", before, ref, "--", "databases/*/tronko.dvc"],
        cwd=tronko_checkout,
    ).splitlines()
    names = []
    for path in changed:
        try:
            names.append(tag(Path(path).parent.name, None, tronko_checkout, ref, push))
        except ValueError as error:
            if "already exists" not in str(error) and "has no" not in str(error):
                raise
            print(f"skipped {path}: {error}")
    return names


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p_fetch = sub.add_parser("fetch", help="Download curated inputs at an rcrux tag")
    p_fetch.add_argument("--marker", required=True)
    p_fetch.add_argument("--rcrux-tag", required=True, help="e.g. CO1_BF3_BR2_v1.0.0")
    p_fetch.add_argument("--out", required=True, type=Path)
    p_fetch.add_argument("--rcrux-repo", default=DEFAULT_RCRUX_REPO)
    p_fetch.add_argument(
        "--rcrux-pointer", type=Path, help="Directory with the tag's commit, curated.dvc, data.dvc and dvc_config"
    )
    p_fetch.add_argument("--forward-primer", help="Replaces the primer the release records")
    p_fetch.add_argument("--reverse-primer", help="Replaces the primer the release records")

    p_pub = sub.add_parser("publish", help="Track a finished build in the tronko repo's DVC")
    p_pub.add_argument("--marker", required=True)
    p_pub.add_argument("--build-dir", required=True, type=Path)
    p_pub.add_argument("--inputs", required=True, type=Path, help="inputs.json from fetch")
    p_pub.add_argument("--build-log", required=True, type=Path)
    p_pub.add_argument(
        "--build-params", required=True, type=Path, help="JSON of every build setting used"
    )
    p_pub.add_argument(
        "--tronko-version",
        help="Not needed, and refused unless it is the version publish gives: the tronko "
        "code version that built the tree, then the number registered for the rcrux "
        "version (RCRUX_NUMBERS in rcrux_number.py), as v1.2.3",
    )
    p_pub.add_argument(
        "--tronko-sha",
        help="Commit of the tronko that built the tree (default: $TRONKO_REF; one is required)",
    )
    p_pub.add_argument("--base-branch", default="main", help="tronko branch to start from")
    p_pub.add_argument(
        "--tronko-checkout",
        required=True,
        type=Path,
        help="A clean tronko checkout to commit the release on (not the one running this)",
    )
    p_pub.add_argument(
        "--replace",
        action="store_true",
        help="The base branch has a release of the marker, from another rcrux release or "
        "tronko code version: put this one in its place",
    )
    p_pub.add_argument("--push-branch", action="store_true")
    p_pub.add_argument("--dry-run", action="store_true")

    p_add = sub.add_parser(
        "add-lineage-taxids", help="Add <marker>_lineage_taxids.txt to a release on its checked-out branch"
    )
    p_add.add_argument("--marker", required=True)
    p_add.add_argument("--tronko-checkout", required=True, type=Path)
    p_add.add_argument("--work", required=True, type=Path, help="Where the taxdump is downloaded")
    p_add.add_argument("--rcrux-repo", default=DEFAULT_RCRUX_REPO)

    p_master = sub.add_parser(
        "holdout-master", help="Link a build's published files into one directory, as a holdout rebuild reads them"
    )
    p_master.add_argument("--marker", required=True)
    p_master.add_argument("--build-dir", required=True, type=Path)
    p_master.add_argument("--out", required=True, type=Path)

    p_tag = sub.add_parser("tag", help="Tag the merged commit carrying tronko.dvc")
    p_tag.add_argument("--marker", help="Tag this marker's release")
    p_tag.add_argument("--tronko-version", help="Must match the version publish stamped")
    p_tag.add_argument(
        "--changed-since",
        metavar="COMMIT",
        help="Instead of --marker: tag every tronko.dvc changed between COMMIT and --ref",
    )
    p_tag.add_argument("--tronko-checkout", type=Path, default=Path("."))
    p_tag.add_argument("--ref", default="origin/main")
    p_tag.add_argument("--no-push", action="store_true", help="Create the tag locally only")

    args = parser.parse_args(argv)
    try:
        if args.command == "fetch":
            inputs = fetch(
                args.marker, args.rcrux_tag, args.out, args.rcrux_repo, args.rcrux_pointer,
                args.forward_primer, args.reverse_primer,
            )  # fmt: skip
            print(f"Wrote {args.out / INPUTS_FILENAME} (input_md5 {inputs['input_md5']})")
        elif args.command == "publish":
            metadata = publish(
                args.marker,
                args.build_dir,
                args.inputs,
                args.build_log,
                args.build_params,
                args.tronko_version,
                args.tronko_checkout,
                args.replace,
                args.push_branch,
                args.dry_run,
                args.tronko_sha,
                args.base_branch,
            )
            if not args.dry_run:
                print(
                    f"Committed {args.marker} tronko {metadata['tronko_version']}; open a PR. "
                    f"Merging it tags {metadata['tronko_tag']} (Tag tronko releases workflow)."
                )
        elif args.command == "holdout-master":
            holdout_master(args.build_dir, args.marker, args.out)
        elif args.command == "add-lineage-taxids":
            print("\n".join(add_lineage_taxids(args.marker, args.tronko_checkout, args.work, args.rcrux_repo)))
        elif args.changed_since:
            names = tag_changed(
                args.tronko_checkout, args.changed_since, args.ref, not args.no_push
            )
            print(f"Tagged {', '.join(names) or 'nothing'}")
        elif args.marker:
            name = tag(
                args.marker, args.tronko_version, args.tronko_checkout, args.ref, not args.no_push
            )
            print(f"Tagged {name}")
        else:
            parser.error("tag needs --marker or --changed-since")
    except (ValueError, RuntimeError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
