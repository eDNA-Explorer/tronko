#!/usr/bin/env python3
"""A short id of a tronko build's settings, to tell two builds' settings apart.

A release records it in its tronko.dvc pointer (``settings``), and
``tronko_release.py publish`` tells with it whether a build of the same tronko code
on the same rcrux release as an earlier release is the same model or other settings.
"""

import hashlib


# Not the model's: how many jobs the machine runs, and the check made after the build.
NOT_THE_MODEL = ("THREADS=", "TRONKO_BUILD_JOBS=", "CLUSTER_JOBS=", "ASSIGNMENT_CHECK_")


def settings_id(lines: list[str]) -> str:
    """The id of settings given as ``KEY=VALUE`` lines, in any order."""
    model = sorted(line for line in lines if not line.startswith(NOT_THE_MODEL))
    return "sha256:" + hashlib.sha256("\n".join(model).encode()).hexdigest()[:12]

