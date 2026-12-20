#!/usr/bin/env python3
"""A release's row in RefDB: made before the build, marked published after it.

launch.sh --refdb runs this on the launcher's machine; the VM holds no RefDB key.

    refdb_row.py start --marker M --version v1.0.0 --forward SEQ --reverse SEQ \
        [--primer-id ID] [--new-primer]
    refdb_row.py step --primer-id ID --version v1.0.0 --step tronko_published \
        --git-tag MARKER_tronko_v1.0.0

start finds the release's Primer and gives it a PrimerVersion with step
"tronko_running", then prints the Primer's id. The Primer is --primer-id, or the
one whose rcruxMarker or id is the marker. It is created only with --new-primer:
some rcrux markers are renames of a primer RefDB has under an older name, and a
second Primer for it would split its versions. A new Primer is laid out as
RefDB's others are: of the marker 18S_1389F_1510R, "18S" is its marker and
"1389F" and "1510R" its primers' names; the whole name is its id and rcruxMarker.

step sets the version's step: "tronko_published" once the release is published
and copied, "failed_tronko" or "failed_upload" otherwise, and "tronko_running"
again when a failed build is resumed. It never sets "Done":
the copy lands in a drop-off bucket, and the launcher cannot see the reference
bucket QC reads. The primer-ready sensor in edna-explorer-data-pipelines sets
"Done", once it has checked the release's files there.

That sensor only takes a version that names its release tag, so --git-tag
records it with "tronko_published". The tag is not in git until the publish PR
is merged; the sensor waits for it. RefDB refuses a tag for another primer, or
one another version holds.

RefDB weighs a version for its primer's default (LTS), which is what QC assigns
with, when the version becomes Done: the newest Done one takes it, unless the
default holds a release tag. An unfinished row must not become the default, so
start refuses a RefDB API that still makes every new version the default, and
checks afterwards that the default did not move.

The API's address and key come from REFDB_API_URL and REFDB_API_KEY, never from
the command line. Standard library only: the launcher runs it with the system
python3.
"""

import argparse
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

RUNNING = "tronko_running"
PUBLISHED = "tronko_published"
DONE = "Done"
STEPS = (PUBLISHED, "failed_tronko", "failed_upload", RUNNING)


class RefdbError(Exception):
    pass


class Refdb:
    def __init__(self, url: str, key: str):
        self.url, self.key = url.rstrip("/"), key

    def call(self, method: str, path: str, payload: dict | None = None, missing_ok: bool = False):
        request = urllib.request.Request(
            self.url + path,
            method=method,
            data=None if payload is None else json.dumps(payload).encode(),
            headers={"X-API-Key": self.key, "Content-Type": "application/json"},
        )
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                return json.load(response)
        except urllib.error.HTTPError as error:
            if error.code == 404 and missing_ok:
                return None
            detail = error.read().decode(errors="replace")[:500]
            raise RefdbError(f"RefDB answered {error.code} to {method} {path}: {detail}") from None
        except (urllib.error.URLError, TimeoutError, ValueError) as error:
            raise RefdbError(f"could not reach RefDB for {method} {path}: {error}") from None

    def primers(self) -> list[dict]:
        primers = self.call("GET", "/v1/primers")
        if not isinstance(primers, list):
            raise RefdbError("RefDB's primer list is not a list")
        return primers

    def primer(self, primer_id: str) -> dict:
        found = [p for p in self.primers() if p.get("id") == primer_id]
        if len(found) != 1:
            raise RefdbError(f"RefDB has no primer {primer_id}")
        return found[0]

    def version(self, primer_id: str, version: str) -> dict | None:
        quoted = (urllib.parse.quote(primer_id, safe=""), urllib.parse.quote(version, safe=""))
        return self.call("GET", "/v1/primer-versions/by-primer/%s/%s" % quoted, missing_ok=True)

    def set_step(self, primer_id: str, version: str, step: str, git_tag: str | None = None) -> dict:
        payload = {"primerId": primer_id, "version": version, "step": step}
        if git_tag:
            payload["gitTag"] = git_tag
        return self.call("POST", "/v1/primer-versions", payload)


def sequences(record: dict) -> tuple[str, str]:
    return tuple(str(record.get(key) or "").strip().upper() for key in ("forwardSequence", "reverseSequence"))


def find_primer(
    api: Refdb, primers: list[dict], marker: str, pair: tuple[str, str], primer_id: str | None, new_primer: bool
) -> dict:
    """The release's Primer, created only when asked for and nothing in RefDB is it already."""
    wanted = primer_id or marker
    named = [p for p in primers if p.get("id") == wanted or (not primer_id and p.get("rcruxMarker") == marker)]
    if named:
        other = named[0].get("rcruxMarker")
        if other and other != marker:
            raise RefdbError(f"RefDB primer {named[0]['id']} is rcrux marker {other}, not {marker}")
        if sequences(named[0]) != pair:
            print(
                f"warning: RefDB primer {named[0]['id']} has other primer sequences than this release",
                file=sys.stderr,
            )
        return named[0]
    same = [p["id"] for p in primers if sequences(p) == pair]
    if same:
        raise RefdbError(
            f"RefDB has no primer {wanted}, but primer {same[0]} has this release's primer sequences; "
            f"pass --primer-id {same[0]}"
        )
    if not new_primer:
        raise RefdbError(
            f"RefDB has no primer {wanted}; pass --primer-id for the primer this marker is in RefDB, "
            "or --new-primer to create it"
        )
    names = marker.split("_")
    if len(names) != 3:
        raise RefdbError(
            f"--new-primer reads the gene and primer names from a marker named gene_forward_reverse, which "
            f"{marker} is not; create its primer in RefDB and pass --primer-id"
        )
    return api.call(
        "POST",
        "/v1/primers",
        {
            "id": wanted,
            "marker": names[0],
            "forwardSequence": pair[0],
            "reverseSequence": pair[1],
            "forwardCitationName": names[1],
            "reverseCitationName": names[2],
            "rcruxMarker": marker,
        },
    )


def start(
    api: Refdb, marker: str, version: str, forward: str, reverse: str, primer_id: str | None, new_primer: bool
) -> str:
    primers = api.primers()
    if primers and "rcruxMarker" not in primers[0]:
        raise RefdbError(
            "this RefDB API makes every new version its primer's default at once, so an unfinished build "
            "would become what QC assigns with; it needs the release that makes only a Done version the default"
        )
    primer = find_primer(
        api, primers, marker, (forward.strip().upper(), reverse.strip().upper()), primer_id, new_primer
    )
    existing = api.version(primer["id"], version)
    if existing and existing.get("step") in (DONE, PUBLISHED):
        raise RefdbError(
            f"RefDB already has {primer['id']} {version} as {existing['step']}; release another version"
        )
    row = api.set_step(primer["id"], version, RUNNING)
    default = api.primer(primer["id"]).get("ltsPrimerVersionId")
    if default == row["id"] or default != primer.get("ltsPrimerVersionId"):
        raise RefdbError(
            f"RefDB changed the default version of {primer['id']} when the unfinished {version} was added; "
            "QC now assigns with it. Put the default back before anything else."
        )
    return primer["id"]


def step(api: Refdb, primer_id: str, version: str, name: str, git_tag: str | None = None) -> str:
    existing = api.version(primer_id, version)
    if existing is None:
        raise RefdbError(f"RefDB has no version {version} of {primer_id}; it is made when the build is launched")
    if name == PUBLISHED and existing.get("step") == DONE:
        # "wait" can run again after the sensor has promoted the row.
        return f"RefDB: {primer_id} {version} is already Done"
    if name == RUNNING and existing.get("step") in (PUBLISHED, DONE):
        raise RefdbError(f"RefDB has {primer_id} {version} as {existing['step']}; a published release is not resumed")
    api.set_step(primer_id, version, name, git_tag)
    if name != PUBLISHED:
        return f"RefDB: {primer_id} {version} is {name}"
    return (
        f"RefDB: {primer_id} {version} is {name}{f' as {git_tag}' if git_tag else ''}; "
        "it becomes Done once Dagster has checked its files in the reference bucket"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p_start = sub.add_parser("start")
    p_start.add_argument("--marker", required=True)
    p_start.add_argument("--version", required=True)
    p_start.add_argument("--forward", required=True)
    p_start.add_argument("--reverse", required=True)
    p_start.add_argument("--primer-id")
    p_start.add_argument("--new-primer", action="store_true")
    p_step = sub.add_parser("step")
    p_step.add_argument("--primer-id", required=True)
    p_step.add_argument("--version", required=True)
    p_step.add_argument("--step", required=True, choices=STEPS)
    p_step.add_argument("--git-tag")
    args = parser.parse_args(argv)
    if args.command == "step" and args.git_tag and args.step != PUBLISHED:
        parser.error(f"--git-tag goes with --step {PUBLISHED}")

    url, key = os.environ.get("REFDB_API_URL"), os.environ.get("REFDB_API_KEY")
    if not url or not key:
        print("error: set REFDB_API_URL and REFDB_API_KEY", file=sys.stderr)
        return 1
    api = Refdb(url, key)
    try:
        if args.command == "start":
            print(start(api, args.marker, args.version, args.forward, args.reverse, args.primer_id, args.new_primer))
        else:
            print(step(api, args.primer_id, args.version, args.step, args.git_tag))
    except RefdbError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
