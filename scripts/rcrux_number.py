#!/usr/bin/env python3
"""The Z of a tronko release: the number registered for the rcrux code version it was built from.

<marker>_tronko_vX.Y.Z is tronko code X.Y (the VERSION file) on rcrux code
version A.B (the marker's rcrux tag <marker>_vA.B.C; the patch C is ignored).
Z is the number RCRUX_NUMBERS gives A.B, whatever the tronko major: tronko 2.0
on rcrux v5.2.0 is v2.0.2 and tronko 3.0 on it is v3.0.2, for every marker.

A new rcrux code version gets the next number by a code change here, before
its first tronko build; an rcrux tag of a version not registered is refused.

``tronko_release.py publish`` names the release with this; ``ops/release/launch.sh``
runs this file before it makes a VM:

    rcrux_number.py --marker M --rcrux-tag M_v5.2.0 --code 2.0 [--tronko-version v2.0.2]

prints the version, the rcrux code version and the number ("v2.0.2 5.2 2").
"""

import argparse
import re
import sys

# The last number of every tronko version, by the rcrux code version it was built from.
# Register a new rcrux version here, with the next number, before its first tronko build.
RCRUX_NUMBERS = {"5.0": 0, "5.1": 1, "5.2": 2, "5.3": 3}


def rcrux_number(marker: str, rcrux_tag: str) -> tuple[str, int]:
    """The rcrux code version of ``rcrux_tag`` (A.B) and its registered number."""
    found = re.fullmatch(rf"{re.escape(marker)}_v(\d+)\.(\d+)\.(\d+)", rcrux_tag)
    rcrux_code = f"{found[1]}.{found[2]}" if found else None
    if rcrux_code not in RCRUX_NUMBERS:
        raise ValueError(
            f"{rcrux_tag} is not a {marker}_vA.B.C tag of a registered rcrux version "
            f"({', '.join(RCRUX_NUMBERS)}); register its version in RCRUX_NUMBERS "
            "(scripts/rcrux_number.py) with the next number first"
        )
    return rcrux_code, RCRUX_NUMBERS[rcrux_code]


def release_version(code: str, number: int, requested: str | None, marker: str, rcrux_tag: str) -> str:
    """vX.Y.Z for tronko code ``code`` (X.Y) on rcrux number ``number``; a requested version must be it."""
    if requested is not None and not requested.startswith(f"v{code}."):
        raise ValueError(f"{requested} is not a v{code}.* version; tronko {code} built {marker}")
    version = f"v{code}.{number}"
    if requested not in (None, version):
        raise ValueError(
            f"{requested} is not {version}: {rcrux_tag} is rcrux version number {number} of {marker}, "
            "and the last number of a tronko version is the one registered for it"
        )
    return version


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--marker", required=True)
    parser.add_argument("--rcrux-tag", required=True)
    parser.add_argument("--code", required=True, help="tronko code version, e.g. 2.0")
    parser.add_argument("--tronko-version", help="refused unless it is the version this gives")
    args = parser.parse_args()
    try:
        rcrux_code, number = rcrux_number(args.marker, args.rcrux_tag)
        chosen = release_version(args.code, number, args.tronko_version, args.marker, args.rcrux_tag)
    except ValueError as error:
        sys.exit(f"error: {error}")
    print(chosen, rcrux_code, number)
