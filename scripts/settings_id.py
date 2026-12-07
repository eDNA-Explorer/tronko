#!/usr/bin/env python3
"""A short id of a tronko build's settings, to tell two builds' settings apart.

A release records it in its tronko.dvc pointer (``settings``), and a build with the
same tronko code, rcrux release and settings as an earlier release is refused: by
``tronko_release.py publish``, and by ``ops/release/launch.sh`` before it makes a VM
(it pipes ``release_tronko.sh --print-config`` to this file).
"""

import hashlib
import sys


# Not the model's: how many jobs the machine runs, and the check made after the build.
NOT_THE_MODEL = ("THREADS=", "TRONKO_BUILD_JOBS=", "CLUSTER_JOBS=", "ASSIGNMENT_CHECK_")


def settings_id(lines: list[str]) -> str:
    """The id of settings given as ``KEY=VALUE`` lines, in any order."""
    model = sorted(line for line in lines if not line.startswith(NOT_THE_MODEL))
    return "sha256:" + hashlib.sha256("\n".join(model).encode()).hexdigest()[:12]


if __name__ == "__main__":
    shown = sys.stdin.read().splitlines()
    print(settings_id([line for line in shown if line and not line.startswith("#")]))
