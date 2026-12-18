"""Tests for launch.sh resume, and for "wait" copying a release itself when the VM's copy failed.

OpenStack is a stand-in that keeps one VM in files under STATE: its status, flavor,
disk, properties and console. "server delete" and "volume set" are recorded,
"server create" keeps what it was given and replaces the console with
console.after, the console of the resumed build.
"""

import json
from pathlib import Path

import pytest
from test_refdb_row import GH, GIT, KEY, OLD_NAME, VERSION, VM, StandIn, carried, console
from test_release_upload import MARKER, launch


@pytest.fixture
def refdb():
    stand_in = StandIn([dict(OLD_NAME)])
    yield stand_in
    stand_in.close()


OPENSTACK = r"""case "$*" in
    "server show "*"-c status -c flavor -c volumes_attached"*) cat "$STATE/show.json" ;;
    *"-c properties"*) cat "$STATE/properties" ;;
    "volume show "*"-c size"*) cat "$STATE/size" ;;
    "volume show "*"-c status"*) echo available ;;
    *"-f value -c status"*) echo SHUTOFF ;;
    "volume set "*) echo "$*" >> "$STATE/grown" ;;
    "limits show "*) printf 'max_total_volume_gigabytes 30000\ntotal_gigabytes_used %s\n' "${USED_GB:-0}" ;;
    "server delete "*) echo "$*" >> "$STATE/deleted" ;;
    "server create "*)
        [ -z "${CREATE_FAILS:-}" ] || exit 1
        echo "$*" > "$STATE/created"
        properties='{}'
        while [ $# -gt 0 ]; do
            case "$1" in
                --user-data) cp "$2" "$CAPTURED" ;;
                --property) properties="$(jq -c --arg k "${2%%=*}" --arg v "${2#*=}" '. + {($k): $v}' <<< "$properties")" ;;
            esac
            shift
        done
        jq -cn --argjson p "$properties" '{properties: $p}' > "$STATE/properties"
        [ ! -f "$STATE/console.after" ] || mv "$STATE/console.after" "$STATE/console" ;;
    "console log show "*) cat "$STATE/console" ;;
esac"""


def vm(
    tmp_path: Path,
    properties: dict,
    console_text: str = "TRONKO_RELEASE failed\n",
    keep_disk: bool = True,
    size: int = 300,
) -> Path:
    folder = tmp_path / "state"
    folder.mkdir(exist_ok=True)
    show = {
        "status": "SHUTOFF",
        "flavor": {"name": "m3.2xl", "original_name": "m3.2xl"},
        "volumes_attached": [{"id": "disk-1", "delete_on_termination": not keep_disk}],
    }
    (folder / "show.json").write_text(json.dumps(show))
    (folder / "properties").write_text(json.dumps({"properties": properties}))
    (folder / "console").write_text(console_text)
    (folder / "console.after").write_text("TRONKO_RELEASE start (resumed)\nTRONKO_RELEASE failed\n")
    (folder / "size").write_text(f"{size}\n")
    return folder


def resume(tmp_path, key_file, folder: Path, *options: str, env: dict | None = None):
    return launch(
        tmp_path,
        key_file,
        command=["resume", VM, *options],
        stubs={"openstack": OPENSTACK, "git": GIT, "gh": GH},
        env={"STATE": str(folder), "REFDB_API_KEY": KEY, **(env or {})},
    )


def test_resume_boots_a_vm_of_the_same_name_on_the_old_disk_grown(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "failed_tronko")
    folder = vm(tmp_path, carried(refdb))

    result, user_data = resume(tmp_path, key_file, folder, "--volume", "600")

    assert (folder / "deleted").read_text().split() == ["server", "delete", "--wait", VM]
    assert (folder / "grown").read_text().split() == ["volume", "set", "--size", "600", "disk-1"]
    created = (folder / "created").read_text().split()
    assert created[:3] == ["server", "create", VM]
    assert created[created.index("--volume") + 1] == "disk-1"
    assert created[created.index("--flavor") + 1] == "m3.2xl"
    assert "--image" not in created and "--boot-from-volume" not in created
    # The new VM carries the row and the copy, so "wait" marks the row and expects the copy.
    assert json.loads((folder / "properties").read_text())["properties"] == carried(refdb)
    # Only what expires comes with it; the rest is on the disk, in /work/settings.sh.
    text = user_data.read_text()
    assert "RESUME=1" in text
    assert "storage-secret" not in text and "MARKER=" not in text.split("# The release VM's boot script")[0]
    fields = dict(line.split("=", 1) for line in text.splitlines()[:9] if "=" in line)
    assert fields["UPLOAD_POLICY"] not in ("", "''") and fields["UPLOAD_SIGNATURE"] not in ("", "''")
    assert fields["UPLOAD_KEY_PREFIX"] == "tronko-databases/files/md5/"
    # Running again while it builds; the resumed build "failed" too, which "wait" then says.
    assert [step for _, payload in refdb.writes for step in [payload.get("step")] if step] == [
        "tronko_running",
        "failed_tronko",
    ]
    assert "failed and is kept" in result.stderr


def test_resume_without_volume_keeps_the_disk_as_it_is(tmp_path, key_file):
    folder = vm(tmp_path, {"resumable": "1"})

    resume(tmp_path, key_file, folder)

    assert (folder / "created").exists()
    assert not (folder / "grown").exists()
    assert "UPLOAD_POLICY=''" in (tmp_path / "user_data").read_text()  # launched with --no-upload


def test_resume_refuses_a_vm_launched_before_resume(tmp_path, key_file):
    folder = vm(tmp_path, {"gcs_copy": "1"})

    result, _ = resume(tmp_path, key_file, folder)

    assert result.returncode == 1
    assert "launched before resume existed" in result.stderr
    assert not (folder / "deleted").exists()


def test_resume_refuses_a_vm_that_finished(tmp_path, key_file):
    folder = vm(tmp_path, {"resumable": "1"}, console_text=console())

    result, _ = resume(tmp_path, key_file, folder)

    assert result.returncode == 1
    assert f"{VM} finished" in result.stderr and "publishes it" in result.stderr
    assert not (folder / "deleted").exists()


def test_resume_refuses_a_vm_whose_disk_goes_with_it(tmp_path, key_file):
    folder = vm(tmp_path, {"resumable": "1"}, keep_disk=False)

    result, _ = resume(tmp_path, key_file, folder)

    assert result.returncode == 1
    assert "could delete its disk too" in result.stderr
    assert not (folder / "deleted").exists()


def test_resume_refuses_to_shrink_the_disk(tmp_path, key_file):
    folder = vm(tmp_path, {"resumable": "1"}, size=600)

    result, _ = resume(tmp_path, key_file, folder, "--volume", "300")

    assert result.returncode == 1
    assert "a disk cannot shrink" in result.stderr
    assert not (folder / "deleted").exists()


def test_launch_marks_the_vm_resumable(tmp_path, key_file):
    result, _ = launch(tmp_path, key_file)

    assert "--property resumable=1" in Path(f"{tmp_path / 'user_data'}.create").read_text()


def test_launch_refuses_resume_as_a_build_option(tmp_path, key_file):
    result, user_data = launch(tmp_path, key_file, "--resume")

    assert result.returncode == 1
    assert "--resume does not work here" in result.stderr
    assert not user_data.exists()


# "wait" copies a release whose VM could not: the publish branch's pointer, pulled from the
# DVC remote into a worktree, then uploaded as the VM would have. git and dvc stand in for
# the repository and the remote: the worktree gets the pointer, the pull its cache.
POINTER = f"outs:\n- md5: {'ab' * 16}.dir\n  path: tronko\n"
COPY_GIT = r"""case "$*" in
    *"log -1"*) echo "Publish" ;;
    *"worktree add"*)
        dir="${@: -2:1}"
        mkdir -p "$dir/databases/%(m)s"
        printf '%%s' "$POINTER" > "$dir/databases/%(m)s/tronko.dvc" ;;
esac""" % {"m": MARKER}
COPY_DVC = r"""case "$*" in
    "pull "*)
        cache=.dvc/cache/files/md5
        mkdir -p "$cache/ab" "$cache/cd"
        printf '[{"md5": "%s", "relpath": "reference_tree.trkb"}]' "$(printf 'cd%.0s' {1..16})" > "$cache/ab/$(printf 'ab%.0s' {1..15}).dir"
        echo tree > "$cache/cd/$(printf 'cd%.0s' {1..15})" ;;
esac"""


def wait_with_copy(tmp_path, key_file, folder, curl: str = "exit 0"):
    result, _ = launch(
        tmp_path,
        key_file,
        command=["wait", VM],
        stubs={"openstack": OPENSTACK, "git": COPY_GIT, "gh": GH, "dvc": COPY_DVC, "curl": curl},
        env={"STATE": str(folder), "REFDB_API_KEY": KEY, "POINTER": POINTER, "UPLOAD_RETRY_SECONDS": "0"},
    )
    return result


def test_wait_copies_the_release_itself_when_the_vm_could_not(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = vm(tmp_path, carried(refdb), console_text=console(upload="failed at 0123 after 0 objects"))

    result = wait_with_copy(tmp_path, key_file, folder)

    assert result.returncode == 0, result.stderr
    assert "the VM's copy to Google Cloud Storage failed at 0123 after 0 objects; copying it from here" in result.stdout
    assert "copied to Google Cloud Storage: 2 objects" in result.stdout
    assert refdb.step("CO1_Old_Name") == "tronko_published"
    assert (folder / "deleted").exists()


def test_wait_says_when_its_own_copy_fails_too(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = vm(tmp_path, carried(refdb), console_text=console(upload="failed at 0123 after 0 objects"))

    result = wait_with_copy(tmp_path, key_file, folder, curl="exit 22")

    assert result.returncode == 1
    assert "its copy to Google Cloud Storage failed at " in result.stderr  # the object it stopped at
    assert refdb.step("CO1_Old_Name") == "failed_upload"


def test_launch_of_an_image_without_resume_says_so(tmp_path, key_file):
    old = tmp_path / "release_tronko.sh"
    old.write_text("# from before --resume\n")

    result, _ = launch(tmp_path, key_file, env={"IMAGE_RELEASE": str(old)})

    assert "'resume' cannot start it again" in result.stdout
    assert "resumable" not in Path(f"{tmp_path / 'user_data'}.create").read_text()


def test_resume_refuses_to_grow_past_the_volume_quota(tmp_path, key_file):
    folder = vm(tmp_path, {"resumable": "1"})

    result, _ = resume(tmp_path, key_file, folder, "--volume", "600", env={"USED_GB": "29800"})

    assert result.returncode == 1
    assert "needs more volume quota than the 200 GB left" in result.stderr
    assert not (folder / "deleted").exists()


def test_a_vm_that_cannot_be_made_again_leaves_the_disk_and_the_way_to_boot_it(tmp_path, key_file):
    folder = vm(tmp_path, {"resumable": "1"})

    result, _ = resume(tmp_path, key_file, folder, env={"CREATE_FAILS": "1", "TMPDIR": str(tmp_path)})

    assert result.returncode == 1
    assert "its disk disk-1 kept, with the work on it" in result.stderr
    assert "openstack server create " + VM in result.stderr and "--volume disk-1" in result.stderr
    assert "volume delete" not in result.stderr
