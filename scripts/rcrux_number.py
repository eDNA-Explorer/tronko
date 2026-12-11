#!/usr/bin/env python3
"""The Z of a tronko release: the number of the rcrux release it was built from.

<marker>_tronko_vX.Y.Z is tronko code X.Y (the VERSION file) on the marker's
rcrux release number Z. The number belongs to the rcrux release, so it is the
same under every tronko code version: with rcrux v5.0.1, v5.1.1 and v5.2.1 as
0, 1 and 2, tronko 2.0 on v5.1.1 is v2.0.1 and tronko 3.0 on v5.2.1 is v3.0.2.
Counting starts at a marker's first rcrux release of v5 or later; an older one
has no number, and a tronko release built from it is named by hand
(--tronko-version).

The numbers are kept in databases/<marker>/rcrux_releases.tsv (rcrux_tag,
number), committed with the release that first needs a row, and a number once
given never changes: an rcrux tag deleted or made again later shifts nothing.
A tag with no row gets one together with every other v5+ tag of the marker
that has none, in version order, after the table's highest number.

``tronko_release.py publish`` names the release with this and writes the table;
``ops/release/launch.sh`` runs this file before it makes a VM, with main's table
and the marker's rcrux-py tags:

    rcrux_number.py --marker M --rcrux-tag M_v5.1.1 --code 2.0 --table FILE \
        --tags M_v5.0.1,M_v5.1.1 [--tronko-version v2.0.1]

prints the version and the number ("v2.0.1 1"), or the version alone for an
rcrux release without a number.
"""

import argparse
import re
import sys
from pathlib import Path

TABLE_NAME = "rcrux_releases.tsv"
HEADER = ("rcrux_tag", "number")
FIRST_MAJOR = 5


def read_table(text: str) -> dict[str, int]:
    """A table's rows, rcrux tag to number, in the file's order."""
    rows = [tuple(line.split("\t")) for line in text.splitlines() if line]
    return {tag: int(number) for tag, number in rows if (tag, number) != HEADER}


def table_text(rows: dict[str, int]) -> str:
    return "".join(f"{tag}\t{number}\n" for tag, number in [HEADER, *rows.items()])


def number_release(
    rows: dict[str, int], tags: list[str], marker: str, rcrux_tag: str
) -> tuple[int | None, dict[str, int]]:
    """The number of ``rcrux_tag`` and the table's rows with it in.

    ``rows`` is the table as main has it and ``tags`` every tag of rcrux-py that
    may be the marker's; names of other markers (M_v2_v5.0.1 beside M) are left
    out here. None is for an rcrux release that gets no number.
    """
    if rcrux_tag in rows:
        return rows[rcrux_tag], rows
    pattern = re.compile(rf"{re.escape(marker)}_v(\d+)\.(\d+)\.(\d+)")
    versions = {
        tag: tuple(int(part) for part in found.groups())
        for tag in [*tags, rcrux_tag]
        if (found := pattern.fullmatch(tag)) and int(found.group(1)) >= FIRST_MAJOR
    }
    if rcrux_tag not in versions:
        return None, rows
    if rcrux_tag not in tags:
        raise ValueError(
            f"{rcrux_tag} has no row in {marker}'s {TABLE_NAME} and is not among the rcrux tags "
            f"given; give every rcrux-py tag of {marker} (--rcrux-tags TAG,TAG)"
        )
    unlisted = sorted((tag for tag in versions if tag not in rows), key=versions.__getitem__)
    first = max(rows.values(), default=-1) + 1
    rows = rows | {tag: first + i for i, tag in enumerate(unlisted)}
    return rows[rcrux_tag], rows


def release_version(code: str, number: int | None, requested: str | None, marker: str, rcrux_tag: str) -> str:
    """vX.Y.Z for tronko code ``code`` (X.Y) on rcrux release ``number``; a requested version must be it."""
    if not re.fullmatch(r"\d+\.\d+", code):
        raise ValueError(f"tronko code version must look like 1.2, got {code!r}")
    if requested is not None and not requested.startswith(f"v{code}."):
        raise ValueError(f"{requested} is not a v{code}.* version; tronko {code} built {marker}")
    if number is None:
        if requested is None:
            raise ValueError(
                f"{rcrux_tag} is not a v{FIRST_MAJOR} or later rcrux release of {marker}, so it has "
                "no number to name the tronko release with; give --tronko-version"
            )
        return requested
    version = f"v{code}.{number}"
    if requested not in (None, version):
        raise ValueError(
            f"{requested} is not {version}: {rcrux_tag} is rcrux release {number} of {marker}, "
            "and the last number of a tronko version names the rcrux release"
        )
    return version


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--marker", required=True)
    parser.add_argument("--rcrux-tag", required=True)
    parser.add_argument("--code", required=True, help="tronko code version, e.g. 2.0")
    parser.add_argument("--table", required=True, type=Path, help=f"main's {TABLE_NAME}; empty for none")
    parser.add_argument("--tags", required=True, help="the marker's rcrux-py tags, comma-separated")
    parser.add_argument("--tronko-version", help="refused unless it is the version this gives")
    args = parser.parse_args()
    try:
        number, _ = number_release(
            read_table(args.table.read_text()), args.tags.split(","), args.marker, args.rcrux_tag
        )
        chosen = release_version(args.code, number, args.tronko_version, args.marker, args.rcrux_tag)
    except ValueError as error:
        sys.exit(f"error: {error}")
    print(chosen if number is None else f"{chosen} {number}")
