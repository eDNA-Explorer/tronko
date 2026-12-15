"""The last number of a tronko version: the rcrux release's (scripts/rcrux_number.py)."""

import subprocess
import sys
from pathlib import Path

import pytest

import rcrux_number as rn

M = "CO1_Test"
FIRST, SECOND, THIRD = f"{M}_v5.0.1", f"{M}_v5.1.1", f"{M}_v5.2.1"


def test_the_number_is_the_rcrux_minor_version():
    assert rn.number_release({}, [FIRST], M, FIRST) == (0, {FIRST: 0})


def test_a_marker_that_skipped_an_rcrux_version_numbers_like_every_other():
    # v5.0 then v5.2 with no v5.1: tronko 2.0 on v5.2 is v2.0.2, as for every marker
    assert rn.number_release({}, [FIRST, THIRD], M, THIRD) == (2, {FIRST: 0, THIRD: 2})


def test_a_tag_in_the_table_keeps_its_number_and_the_table_is_left_alone():
    rows = {FIRST: 0, SECOND: 1}
    # Whatever tags there are now, and with none given at all.
    assert rn.number_release(rows, [THIRD, SECOND], M, SECOND) == (1, rows)
    assert rn.number_release(rows, [], M, FIRST) == (0, rows)


def test_unlisted_tags_are_added_in_version_order():
    number, rows = rn.number_release({FIRST: 0}, [THIRD, FIRST, SECOND], M, THIRD)
    assert number == 2
    assert list(rows.items()) == [(FIRST, 0), (SECOND, 1), (THIRD, 2)]


def test_version_order_is_by_number_not_by_text():
    ninth, tenth = f"{M}_v5.9.1", f"{M}_v5.10.1"
    number, rows = rn.number_release({}, [tenth, ninth], M, tenth)
    assert number == 10 and list(rows.items()) == [(ninth, 9), (tenth, 10)]


def test_rcrux_releases_of_another_major_have_no_number():
    others = [f"{M}_v1.0.0", f"{M}_v4.9.9", f"{M}_v6.2.0"]
    assert rn.number_release({}, [*others, FIRST], M, FIRST) == (0, {FIRST: 0})
    for other in others:
        assert rn.number_release({FIRST: 0}, [*others, FIRST], M, other) == (None, {FIRST: 0})


def test_a_deleted_rcrux_tag_does_not_shift_the_numbers_given():
    rows = {FIRST: 0, SECOND: 1}
    number, after = rn.number_release(rows, [SECOND, THIRD], M, THIRD)  # FIRST's tag is gone
    assert number == 2 and after == {FIRST: 0, SECOND: 1, THIRD: 2}
    # Made again, it is still number 0.
    assert rn.number_release(after, [FIRST, SECOND, THIRD], M, FIRST) == (0, after)


def test_tags_of_a_marker_whose_name_starts_with_this_ones_are_not_counted():
    others = [f"{M}_v2_v5.0.1", f"{M}_v5.0.1_tronko_v2.0.0", f"x{M}_v5.0.0", f"{M}_v5.3"]
    assert rn.number_release({}, [*others, SECOND], M, SECOND) == (1, {SECOND: 1})
    # and the longer-named marker counts its own
    assert rn.number_release({}, [SECOND, f"{M}_v2_v5.0.1"], f"{M}_v2", f"{M}_v2_v5.0.1") == (0, {f"{M}_v2_v5.0.1": 0})


def test_the_rcrux_tag_being_built_must_be_among_the_tags():
    with pytest.raises(ValueError, match="has no row in .* not among the rcrux tags"):
        rn.number_release({FIRST: 0}, [FIRST], M, SECOND)


def test_the_table_reads_back_as_written():
    rows = {SECOND: 0, FIRST: 1}
    assert rn.table_text(rows) == f"rcrux_tag\tnumber\n{SECOND}\t0\n{FIRST}\t1\n"
    assert list(rn.read_table(rn.table_text(rows)).items()) == list(rows.items())
    assert rn.read_table("") == {}
    with pytest.raises(ValueError):
        rn.read_table(f"{FIRST}\tfirst\n")


def test_the_version_is_the_tronko_code_then_the_rcrux_releases_number():
    assert rn.release_version("2.0", 1, None, M, SECOND) == "v2.0.1"
    assert rn.release_version("3.0", 2, None, M, THIRD) == "v3.0.2"  # not v3.0.0
    assert rn.release_version("3.0", 2, "v3.0.2", M, THIRD) == "v3.0.2"
    with pytest.raises(ValueError, match=r"v3\.0\.0 is not v3\.0\.2"):
        rn.release_version("3.0", 2, "v3.0.0", M, THIRD)
    with pytest.raises(ValueError, match="not a v3.0"):
        rn.release_version("3.0", 2, "v2.0.2", M, THIRD)


def test_a_release_without_a_number_is_named_only_by_hand():
    with pytest.raises(ValueError, match="give --tronko-version"):
        rn.release_version("2.0", None, None, M, f"{M}_v4.0.0")
    assert rn.release_version("2.0", None, "v2.0.5", M, f"{M}_v4.0.0") == "v2.0.5"


def test_the_launcher_reads_the_version_and_the_number(tmp_path):
    table = tmp_path / "table"
    table.write_text(rn.table_text({FIRST: 0}))
    command = [sys.executable, str(Path(rn.__file__)), "--marker", M, "--code", "2.0", "--table", str(table)]
    run = lambda *more: subprocess.run([*command, *more], capture_output=True, text=True)  # noqa: E731
    assert run("--rcrux-tag", SECOND, "--tags", f"{FIRST},{SECOND}").stdout == "v2.0.1 1\n"
    assert run("--rcrux-tag", f"{M}_v4.0.0", "--tags", "", "--tronko-version", "v2.0.9").stdout == "v2.0.9 none\n"
    refused = run("--rcrux-tag", SECOND, "--tags", FIRST)
    assert refused.returncode == 1 and refused.stderr.startswith("error: ") and refused.stdout == ""
