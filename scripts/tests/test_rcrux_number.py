"""The last number of a tronko version: the one registered for the rcrux code version (scripts/rcrux_number.py)."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

import rcrux_number as rn

M = "CO1_Test"
FIRST, SECOND, THIRD, FOURTH = f"{M}_v5.0.1", f"{M}_v5.1.1", f"{M}_v5.2.1", f"{M}_v5.3.0"


def test_the_registered_rcrux_versions_have_their_numbers():
    assert rn.rcrux_number(M, FIRST) == ("5.0", 0)
    assert rn.rcrux_number(M, SECOND) == ("5.1", 1)
    assert rn.rcrux_number(M, THIRD) == ("5.2", 2)
    assert rn.rcrux_number(M, FOURTH) == ("5.3", 3)


def test_tronko_2_1_on_rcrux_5_3_is_v2_1_3():
    assert rn.release_version("2.1", rn.rcrux_number(M, FOURTH)[1], None, M, FOURTH) == "v2.1.3"


def test_the_patch_digit_is_ignored():
    assert rn.rcrux_number(M, f"{M}_v5.2.0") == rn.rcrux_number(M, f"{M}_v5.2.17")


@pytest.mark.parametrize("tag", [f"{M}_v1.0.0", f"{M}_v4.0.0", f"{M}_v6.0.0", f"{M}_v5.9.0", f"{M}_v5.2", M, f"Other_v5.2.0"])
def test_an_unregistered_unparseable_or_another_markers_tag_is_refused(tag):
    with pytest.raises(ValueError, match="register its version in RCRUX_NUMBERS"):
        rn.rcrux_number(M, tag)


def test_a_marker_whose_name_continues_another_is_not_confused_with_it():
    with pytest.raises(ValueError, match="RCRUX_NUMBERS"):
        rn.rcrux_number(M, f"{M}_v2_v5.0.0")  # CO1_Test_v2's tag
    assert rn.rcrux_number(f"{M}_v2", f"{M}_v2_v5.0.0") == ("5.0", 0)


def test_the_version_is_the_tronko_code_then_the_registered_number():
    assert rn.release_version("2.0", 1, None, M, SECOND) == "v2.0.1"
    assert rn.release_version("3.0", 2, None, M, THIRD) == "v3.0.2"  # the major does not change Z
    assert rn.release_version("3.0", 2, "v3.0.2", M, THIRD) == "v3.0.2"
    with pytest.raises(ValueError, match=r"v3\.0\.0 is not v3\.0\.2"):
        rn.release_version("3.0", 2, "v3.0.0", M, THIRD)
    with pytest.raises(ValueError, match="not a v3.0"):
        rn.release_version("3.0", 2, "v2.0.2", M, THIRD)


def test_the_registry_is_consistent():
    assert all(re.fullmatch(r"\d+\.\d+", key) for key in rn.RCRUX_NUMBERS)
    assert len(set(rn.RCRUX_NUMBERS.values())) == len(rn.RCRUX_NUMBERS)


def test_the_launcher_reads_the_version_the_rcrux_version_and_the_number():
    command = [sys.executable, str(Path(rn.__file__)), "--marker", M, "--code", "2.0"]
    run = lambda *more: subprocess.run([*command, *more], capture_output=True, text=True)  # noqa: E731
    assert run("--rcrux-tag", SECOND).stdout == "v2.0.1 5.1 1\n"
    assert run("--rcrux-tag", SECOND, "--tronko-version", "v2.0.1").stdout == "v2.0.1 5.1 1\n"
    for refused in (run("--rcrux-tag", f"{M}_v4.0.0"), run("--rcrux-tag", SECOND, "--tronko-version", "v2.0.9")):
        assert refused.returncode == 1 and refused.stderr.startswith("error: ") and refused.stdout == ""
