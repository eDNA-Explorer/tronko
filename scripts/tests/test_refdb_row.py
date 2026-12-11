"""Tests for a release's RefDB row (launch.sh --refdb, scripts/refdb_row.py).

RefDB here is a local stand-in that keeps primers and versions and applies the
API's rule for a primer's default (LTS) version: only a version that becomes
Done takes it. ``done_rule=False`` is the API before that rule, which made
every new version the default and did not know rcruxMarker.
"""

import base64
import hashlib
import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest
from test_release_upload import MARKER, STUBS, launch

SCRIPT = Path(__file__).resolve().parents[1] / "refdb_row.py"
KEY = "refdb-test-key"
VERSION = "v2.0.0"  # tronko 2.0 on the marker's rcrux release 0, as launch() has them
TAG = f"{MARKER}_tronko_{VERSION}"
VM = "tronko-release-co1-upload-01010000"


class StandIn:
    def __init__(self, primers: list[dict] | None = None, done_rule: bool = True):
        self.done_rule = done_rule
        self.primers = {p["id"]: {"ltsPrimerVersionId": None, **p} for p in primers or []}
        self.versions: list[dict] = []
        self.writes: list[tuple[str, dict]] = []
        stand_in = self

        class Handler(BaseHTTPRequestHandler):
            def answer(self, status: int, body):
                data = json.dumps(body).encode()
                self.send_response(status)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def handle_call(self, payload: dict | None):
                if self.headers.get("X-API-Key") != KEY:
                    return self.answer(403, {"detail": "Invalid API key"})
                status, body = stand_in.call(self.command, self.path, payload)
                self.answer(status, body)

            def do_GET(self):
                self.handle_call(None)

            def do_POST(self):
                self.handle_call(json.loads(self.rfile.read(int(self.headers["Content-Length"]))))

            def log_message(self, *args):
                pass

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()

    def close(self):
        self.server.shutdown()
        self.server.server_close()

    def shown(self, primer: dict) -> dict:
        return primer if self.done_rule else {k: v for k, v in primer.items() if k != "rcruxMarker"}

    def call(self, method: str, path: str, payload: dict | None):
        if (method, path) == ("GET", "/v1/primers"):
            return 200, [self.shown(p) for p in self.primers.values()]
        if method == "GET" and path.startswith("/v1/primer-versions/by-primer/"):
            primer_id, version = path.split("/")[-2:]
            found = [v for v in self.versions if (v["primerId"], v["version"]) == (primer_id, version)]
            return (200, found[0]) if found else (404, {"detail": "PrimerVersion not found"})
        self.writes.append((path, payload))
        if (method, path) == ("POST", "/v1/primers"):
            self.primers[payload["id"]] = {
                "ltsPrimerVersionId": None,
                "rcruxMarker": None,
                **payload,
            }
            return 200, self.shown(self.primers[payload["id"]])
        if (method, path) == ("POST", "/v1/primer-versions"):
            primer = self.primers.get(payload["primerId"])
            if primer is None:
                return 404, {"detail": "Primer not found"}
            found = [v for v in self.versions if (v["primerId"], v["version"]) == (primer["id"], payload["version"])]
            row = (
                found[0]
                if found
                else {
                    "id": f"version-{len(self.versions) + 1}",
                    "step": None,
                    **payload,
                }
            )
            tag = payload.get("gitTag")
            if tag and any(v.get("gitTag") == tag and v is not row for v in self.versions):
                return 409, {"detail": f"gitTag {tag} already belongs to another version"}
            if tag:
                row["gitTag"] = tag
            became_done = payload["step"] == "Done" and row["step"] != "Done"
            row["step"] = payload["step"]
            if not found:
                self.versions.append(row)
            if became_done if self.done_rule else not found:
                primer["ltsPrimerVersionId"] = row["id"]
            return 200, row
        return 404, {"detail": "Not found"}

    def add_version(self, primer_id: str, version: str, step: str, default: bool = False) -> dict:
        row = {
            "id": f"version-{len(self.versions) + 1}",
            "primerId": primer_id,
            "version": version,
            "step": step,
        }
        self.versions.append(row)
        if default:
            self.primers[primer_id]["ltsPrimerVersionId"] = row["id"]
        return row

    def step(self, primer_id: str, version: str = VERSION) -> str | None:
        found = [v for v in self.versions if (v["primerId"], v["version"]) == (primer_id, version)]
        return found[0]["step"] if found else None


OLD_NAME = {
    "id": "CO1_Old_Name",
    "marker": "CO1",
    "forwardSequence": "ACGT",
    "reverseSequence": "TTGA",
    "rcruxMarker": MARKER,
}


@pytest.fixture
def refdb():
    """RefDB with the marker's primer under an older name, whose default is a Done version."""
    stand_in = StandIn([dict(OLD_NAME)])
    stand_in.add_version("CO1_Old_Name", "2026-11-10", "Done", default=True)
    yield stand_in
    stand_in.close()


def row(refdb: StandIn, *args: str, key: str = KEY) -> subprocess.CompletedProcess:
    env = {k: v for k, v in os.environ.items() if not k.startswith("REFDB_")}
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        env={**env, "REFDB_API_URL": refdb.url, "REFDB_API_KEY": key},
        capture_output=True,
        text=True,
    )


def start(refdb: StandIn, *extra: str, marker: str = MARKER, key: str = KEY) -> subprocess.CompletedProcess:
    return row(
        refdb,
        "start",
        "--marker",
        marker,
        "--version",
        VERSION,
        "--forward",
        "acgt",
        "--reverse",
        "TTGA",
        *extra,
        key=key,
    )


def test_start_adds_an_unfinished_version_to_the_markers_primer(refdb):
    result = start(refdb)

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "CO1_Old_Name"
    assert refdb.step("CO1_Old_Name") == "tronko_running"
    assert refdb.writes == [
        (
            "/v1/primer-versions",
            {"primerId": "CO1_Old_Name", "version": VERSION, "step": "tronko_running"},
        )
    ]
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-1"  # still the 2026-11-10 one


def test_start_refuses_an_api_that_makes_a_new_version_the_default():
    refdb = StandIn([dict(OLD_NAME)], done_rule=False)
    try:
        result = start(refdb, "--primer-id", "CO1_Old_Name")
    finally:
        refdb.close()

    assert result.returncode == 1
    assert "makes every new version its primer's default at once" in result.stderr
    assert refdb.writes == []


def test_start_stops_loudly_if_the_default_moved_anyway(refdb):
    refdb.call = lambda method, path, payload, call=refdb.call: (  # an API that says it has the rule and has not
        setattr(refdb, "done_rule", method == "GET") or call(method, path, payload)
    )

    result = start(refdb)

    assert result.returncode == 1
    assert "RefDB changed the default version of CO1_Old_Name" in result.stderr


def test_start_creates_a_primer_only_when_told_to(refdb):
    refused = start(refdb, marker="18S_New-F_New-R", *("--forward", "GGCC"))
    assert refused.returncode == 1
    assert "RefDB has no primer 18S_New-F_New-R" in refused.stderr and "--new-primer" in refused.stderr
    assert refdb.writes == []

    created = row(
        refdb, "start", "--marker", "18S_New-F_New-R", "--version", VERSION, "--forward", "ggcc", "--reverse", "TTGA",
        "--new-primer",
    )  # fmt: skip
    assert created.returncode == 0, created.stderr
    assert created.stdout.strip() == "18S_New-F_New-R"
    # Laid out as RefDB's other primers: the gene is the marker users see, the full name the link to rcrux.
    assert refdb.writes[0] == (
        "/v1/primers",
        {
            "id": "18S_New-F_New-R",
            "marker": "18S",
            "forwardSequence": "GGCC",
            "reverseSequence": "TTGA",
            "forwardCitationName": "New-F",
            "reverseCitationName": "New-R",
            "rcruxMarker": "18S_New-F_New-R",
        },
    )
    assert refdb.step("18S_New-F_New-R") == "tronko_running"
    assert refdb.primers["18S_New-F_New-R"]["ltsPrimerVersionId"] is None


def test_a_new_primer_needs_a_marker_named_gene_forward_reverse(refdb):
    refused = row(
        refdb, "start", "--marker", "18S_New", "--version", VERSION, "--forward", "GGCC", "--reverse", "TTGA", "--new-primer"
    )  # fmt: skip
    assert refused.returncode == 1
    assert "gene_forward_reverse" in refused.stderr and "--primer-id" in refused.stderr
    assert refdb.writes == []


def test_start_names_the_primer_that_has_the_same_sequences(refdb):
    refdb.primers["CO1_Old_Name"]["rcruxMarker"] = None  # nobody has linked the two names yet

    result = start(refdb, "--new-primer")

    assert result.returncode == 1
    assert "primer CO1_Old_Name has this release's primer sequences; pass --primer-id CO1_Old_Name" in result.stderr
    assert refdb.writes == []
    assert start(refdb, "--primer-id", "CO1_Old_Name").stdout.strip() == "CO1_Old_Name"


def test_start_refuses_a_primer_that_is_another_rcrux_marker(refdb):
    refdb.primers["12S_Other"] = {
        **OLD_NAME,
        "id": "12S_Other",
        "rcruxMarker": "12S_Other_Marker",
        "ltsPrimerVersionId": None,
    }

    result = start(refdb, "--primer-id", "12S_Other")

    assert result.returncode == 1
    assert f"RefDB primer 12S_Other is rcrux marker 12S_Other_Marker, not {MARKER}" in result.stderr
    assert refdb.writes == []


def test_start_refuses_a_version_that_is_already_done(refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "Done")

    result = start(refdb)

    assert result.returncode == 1
    assert f"already has CO1_Old_Name {VERSION} as Done" in result.stderr
    assert refdb.writes == []


def test_start_refuses_a_version_that_is_published_and_waits_for_done(refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_published")

    result = start(refdb)

    assert result.returncode == 1
    assert f"already has CO1_Old_Name {VERSION} as tronko_published" in result.stderr
    assert refdb.writes == []


def test_start_takes_up_the_row_of_a_build_that_failed(refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "failed_tronko")

    assert start(refdb).returncode == 0
    assert refdb.step("CO1_Old_Name") == "tronko_running"
    assert len(refdb.versions) == 2


def test_published_leaves_done_and_the_default_to_the_sensor(refdb):
    start(refdb)

    result = row(
        refdb,
        "step",
        "--primer-id",
        "CO1_Old_Name",
        "--version",
        VERSION,
        "--step",
        "tronko_published",
    )

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == (
        f"RefDB: CO1_Old_Name {VERSION} is tronko_published; "
        "it becomes Done once Dagster has checked its files in the reference bucket"
    )
    assert refdb.step("CO1_Old_Name") == "tronko_published"
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-1"


def test_published_records_the_release_tag(refdb):
    start(refdb)

    result = row(
        refdb, "step", "--primer-id", "CO1_Old_Name", "--version", VERSION,
        "--step", "tronko_published", "--git-tag", TAG,
    )  # fmt: skip

    assert result.returncode == 0, result.stderr
    assert f"RefDB: CO1_Old_Name {VERSION} is tronko_published as {TAG};" in result.stdout
    assert refdb.writes[-1] == (
        "/v1/primer-versions",
        {"primerId": "CO1_Old_Name", "version": VERSION, "step": "tronko_published", "gitTag": TAG},
    )


def test_a_refused_tag_leaves_the_row_as_it_was(refdb):
    refdb.add_version("CO1_Old_Name", "v0.9.0", "Done")["gitTag"] = TAG
    start(refdb)

    result = row(
        refdb, "step", "--primer-id", "CO1_Old_Name", "--version", VERSION,
        "--step", "tronko_published", "--git-tag", TAG,
    )  # fmt: skip

    assert result.returncode == 1
    assert "RefDB answered 409" in result.stderr and "already belongs to another version" in result.stderr
    assert refdb.step("CO1_Old_Name") == "tronko_running"


def test_a_tag_only_goes_with_published(refdb):
    start(refdb)
    writes = list(refdb.writes)

    result = row(
        refdb, "step", "--primer-id", "CO1_Old_Name", "--version", VERSION,
        "--step", "failed_upload", "--git-tag", TAG,
    )  # fmt: skip

    assert result.returncode == 2
    assert "--git-tag goes with --step tronko_published" in result.stderr
    assert refdb.writes == writes


def test_published_does_not_take_done_back(refdb):
    """``wait`` run again after the sensor promoted the row."""
    refdb.add_version("CO1_Old_Name", VERSION, "Done")

    result = row(
        refdb,
        "step",
        "--primer-id",
        "CO1_Old_Name",
        "--version",
        VERSION,
        "--step",
        "tronko_published",
    )

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == f"RefDB: CO1_Old_Name {VERSION} is already Done"
    assert refdb.step("CO1_Old_Name") == "Done"
    assert refdb.writes == []


def test_the_launcher_cannot_set_done(refdb):
    start(refdb)
    writes = list(refdb.writes)

    result = row(
        refdb,
        "step",
        "--primer-id",
        "CO1_Old_Name",
        "--version",
        VERSION,
        "--step",
        "Done",
    )

    assert result.returncode == 2
    assert "invalid choice: 'Done'" in result.stderr
    assert refdb.writes == writes
    assert refdb.step("CO1_Old_Name") == "tronko_running"


def test_a_failed_step_leaves_the_default_alone(refdb):
    start(refdb)

    result = row(
        refdb,
        "step",
        "--primer-id",
        "CO1_Old_Name",
        "--version",
        VERSION,
        "--step",
        "failed_upload",
    )

    assert result.stdout.strip() == f"RefDB: CO1_Old_Name {VERSION} is failed_upload"
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-1"


def test_step_does_not_make_a_row_that_was_never_started(refdb):
    result = row(
        refdb,
        "step",
        "--primer-id",
        "CO1_Old_Name",
        "--version",
        VERSION,
        "--step",
        "tronko_published",
    )

    assert result.returncode == 1
    assert f"RefDB has no version {VERSION} of CO1_Old_Name" in result.stderr
    assert refdb.writes == []


def test_a_wrong_key_is_reported_without_the_key(refdb):
    result = start(refdb, key="not-the-key")

    assert result.returncode == 1
    assert "RefDB answered 403 to GET /v1/primers" in result.stderr
    assert "not-the-key" not in result.stdout + result.stderr


# openstack for a VM that carries a RefDB row: "server create" keeps the properties it
# was given, and the console and state come from files a test writes.
OPENSTACK = r"""case "$*" in
    "server create "*)
        properties='{}'
        while [ $# -gt 0 ]; do
            case "$1" in
                --user-data) cp "$2" "$CAPTURED" ;;
                --property) properties="$(jq -c --arg k "${2%%=*}" --arg v "${2#*=}" '. + {($k): $v}' <<< "$properties")" ;;
            esac
            shift
        done
        jq -cn --argjson p "$properties" '{properties: $p}' > "$STATE/properties" ;;
    *"-c status"*) echo SHUTOFF ;;
    *"-c properties"*) cat "$STATE/properties" ;;
    *"-c volumes_attached"*) echo '{"volumes_attached": []}' ;;
    "console log show "*) cat "$STATE/console" ;;
    "server delete "*) echo "$*" >> "$STATE/deleted" ;;
esac"""
# For "wait": the bundle is pushed and its PR found open, with no repository behind it.
GIT = 'case "$*" in *"log -1"*) echo "Publish" ;; esac'
GH = 'case "$*" in "pr list "*) echo https://github.com/eDNA-Explorer/tronko/pull/1 ;; esac'


def state(tmp_path: Path, console: str, properties: dict | str | None = None) -> Path:
    folder = tmp_path / "state"
    folder.mkdir(exist_ok=True)
    (folder / "console").write_text(console)
    if properties is not None:
        (folder / "properties").write_text(json.dumps({"properties": properties}))
    return folder


def console(
    branch: str = f"publish/{MARKER}-tronko-{VERSION}",
    upload: str | None = "ok 16 objects",
) -> str:
    bundle = b"a git bundle"
    lines = [f"TRONKO_UPLOAD {upload}"] if upload else []
    lines += [
        f"TRONKO_BUNDLE {branch} {hashlib.sha256(bundle).hexdigest()}",
        base64.b64encode(bundle).decode(),
    ]
    return "\n".join([*lines, "TRONKO_BUNDLE end", f"TRONKO_RELEASE ok {branch}", ""])


def carried(refdb: StandIn) -> dict:
    return {
        "refdb_primer": "CO1_Old_Name",
        "refdb_version": VERSION,
        "refdb_url": refdb.url,
        "refdb_stage": "prod",
        "gcs_copy": "1",
    }


def wait(tmp_path, key_file, folder: Path, key: str = KEY) -> subprocess.CompletedProcess:
    result, _ = launch(
        tmp_path,
        key_file,
        command=["wait", VM],
        stubs={"openstack": OPENSTACK, "git": GIT, "gh": GH},
        env={"STATE": str(folder), "REFDB_API_KEY": key},
    )
    return result


def deleted(folder: Path) -> bool:
    return (folder / "deleted").exists()


def test_launch_makes_the_row_and_the_vm_carries_it(tmp_path, key_file, refdb):
    folder = state(tmp_path, "TRONKO_RELEASE failed\n")

    result, user_data = launch(
        tmp_path, key_file, "--refdb", "--tronko-version", VERSION,
        stubs={"openstack": OPENSTACK},
        env={"STATE": str(folder), "REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
    )  # fmt: skip

    assert f"RefDB: CO1_Old_Name {VERSION} is tronko_running" in result.stdout
    assert json.loads((folder / "properties").read_text())["properties"] == carried(refdb)
    assert KEY not in user_data.read_text() + result.stdout + result.stderr
    # The stand-in VM's build "failed", which the row then says.
    assert "failed and is kept" in result.stderr
    assert refdb.step("CO1_Old_Name") == "failed_tronko"
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-1"


def test_a_launch_makes_the_row_without_being_asked(tmp_path, key_file, refdb):
    folder = state(tmp_path, "TRONKO_RELEASE failed\n")

    result, _ = launch(
        tmp_path, key_file, "--tronko-version", VERSION,
        stubs={"openstack": OPENSTACK},
        env={"STATE": str(folder), "REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
        refdb=True,
    )  # fmt: skip

    assert f"RefDB: CO1_Old_Name {VERSION} is tronko_running" in result.stdout
    assert json.loads((folder / "properties").read_text())["properties"] == carried(refdb)


def test_no_refdb_launches_without_a_row(tmp_path, key_file, refdb):
    result, user_data = launch(
        tmp_path, key_file, "--no-refdb", env={"REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY}
    )

    assert user_data.exists()  # the VM was made
    assert refdb.writes == [] and "RefDB" not in result.stdout


def test_the_row_goes_to_prod_unless_told_otherwise(tmp_path, key_file):
    """A release is copied to the one drop-off bucket there is, which feeds prod."""
    result, _ = launch(tmp_path, key_file, "--tronko-version", VERSION, "--dry-run", refdb=True)
    assert result.returncode == 0, result.stderr
    assert f"would give {MARKER} {VERSION} its row in RefDB (prod)" in result.stdout

    result, _ = launch(
        tmp_path, key_file, "--tronko-version", VERSION, "--dry-run", env={"REFDB_STAGE": "staging"}, refdb=True
    )
    assert f"would give {MARKER} {VERSION} its row in RefDB (staging)" in result.stdout


# gh for a marker with releases: main's table numbers its first two rcrux releases, a
# third is tagged since, and main carries tronko 2.0 on the first.
LATER = [f"{MARKER}_v5.1.1", f"{MARKER}_v5.2.1"]
RELEASED = (
    r"""case "$*" in
    *"/rcrux-py/git/matching-refs/tags/%(m)s_v"*)
        printf 'refs/tags/%%s\n' %(m)s_v5.2.1 %(m)s_v5.0.1 %(m)s_v5.1.1; exit ;;
    *"/rcrux_releases.tsv?ref=main"*) printf 'rcrux_tag\tnumber\n%(m)s_v5.0.1\t0\n%(m)s_v5.1.1\t1\n'; exit ;;
    *"/tronko.dvc?ref=main"*)
        printf 'outs: []\nmeta:\n  tronko_release_version: v2.0.0\n  rcrux_tag: %(m)s_v5.0.1\n'; exit ;;
esac
"""
    % {"m": MARKER}
    + STUBS["gh"]
)


def test_the_row_is_named_the_way_publish_names_the_release(tmp_path, key_file, refdb):
    """Without --tronko-version: the tronko of --ref, then the rcrux release's number."""
    folder = state(tmp_path, "TRONKO_RELEASE failed\n")

    result, user_data = launch(
        tmp_path, key_file, "--replace", "--rcrux-tag", LATER[0],
        stubs={"openstack": OPENSTACK, "gh": RELEASED},
        env={"STATE": str(folder), "REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
        refdb=True,
    )  # fmt: skip

    assert f"this release is {MARKER} v2.0.1 (rcrux release 1 of this marker)" in result.stdout
    assert refdb.versions[-1]["version"] == "v2.0.1"
    # Publish is told the same version, so the release cannot come out as another.
    assert "--tronko-version v2.0.1" in user_data.read_text()


def test_a_later_tronko_keeps_the_rcrux_releases_number(tmp_path, key_file, refdb):
    """tronko 3.0 on the marker's third rcrux release is v3.0.2, not v3.0.0."""
    folder = state(tmp_path, "TRONKO_RELEASE failed\n")

    result, _ = launch(
        tmp_path, key_file, "--replace", "--rcrux-tag", LATER[1],
        stubs={"openstack": OPENSTACK, "gh": RELEASED.replace("echo 2.0 ;;", "echo 3.0 ;;")},
        env={"STATE": str(folder), "REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
        refdb=True,
    )  # fmt: skip

    assert f"this release is {MARKER} v3.0.2 (rcrux release 2 of this marker)" in result.stdout
    assert refdb.versions[-1]["version"] == "v3.0.2"


def test_a_markers_first_v5_rcrux_release_is_number_zero(tmp_path, key_file, refdb):
    folder = state(tmp_path, "TRONKO_RELEASE failed\n")

    result, _ = launch(
        tmp_path, key_file,
        stubs={"openstack": OPENSTACK},
        env={"STATE": str(folder), "REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
        refdb=True,
    )  # fmt: skip

    assert f"this release is {MARKER} v2.0.0 (rcrux release 0 of this marker)" in result.stdout
    assert refdb.versions[-1]["version"] == "v2.0.0"


@pytest.mark.parametrize("unread", ["/rcrux-py/git/matching-refs/", "/rcrux_releases.tsv"])
def test_a_release_is_not_named_when_github_cannot_be_read(tmp_path, key_file, refdb, unread):
    """Without the marker's rcrux tags or main's table the number is a guess."""
    gh = f'case "$*" in *"{unread}"*) echo "gh: Bad Gateway (HTTP 502)" >&2; exit 1 ;; esac\n' + RELEASED

    result, user_data = launch(
        tmp_path, key_file, "--replace", "--rcrux-tag", LATER[0],
        stubs={"gh": gh},
        env={"REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
        refdb=True,
    )  # fmt: skip

    assert result.returncode == 1
    assert "could not read" in result.stderr and "from GitHub to name the release" in result.stderr
    assert refdb.writes == [] and not user_data.exists()


def test_a_release_that_cannot_be_named_is_not_launched(tmp_path, key_file, refdb):
    """The tronko of --ref has no VERSION to read, so the release has no name to go by."""
    gh = 'case "$*" in *"/contents/VERSION"*) exit 1 ;; esac\n' + STUBS["gh"]
    result, user_data = launch(
        tmp_path, key_file, stubs={"gh": gh}, env={"REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY}, refdb=True
    )

    assert result.returncode == 1
    assert "has no VERSION like 1.2" in result.stderr
    assert refdb.writes == [] and not user_data.exists()


def test_no_vm_is_made_when_refdb_refuses_the_row(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "Done")
    folder = state(tmp_path, "")

    result, user_data = launch(
        tmp_path, key_file, "--refdb", "--tronko-version", VERSION,
        stubs={"openstack": OPENSTACK},
        env={"STATE": str(folder), "REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
    )  # fmt: skip

    assert result.returncode == 1
    assert "nothing was launched" in result.stderr
    assert not user_data.exists() and not (folder / "properties").exists()


def test_dry_run_writes_nothing_to_refdb(tmp_path, key_file, refdb):
    result, _ = launch(
        tmp_path, key_file, "--refdb", "--tronko-version", VERSION, "--dry-run",
        env={"REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
    )  # fmt: skip

    assert result.returncode == 0, result.stderr
    assert f"would give {MARKER} {VERSION} its row in RefDB ({refdb.url})" in result.stdout
    assert refdb.writes == []


@pytest.mark.parametrize(
    ("options", "message"),
    [
        (["--no-upload", "--tronko-version", VERSION], "--no-upload goes with --no-refdb"),
        (
            ["--no-refdb", "--primer-id", "CO1_Old_Name"],
            "--primer-id and --new-primer do not go with --no-refdb",
        ),
        (["--no-refdb", "--new-primer"], "--primer-id and --new-primer do not go with --no-refdb"),
        (
            ["--tronko-version", VERSION, "--primer-id", "a b"],
            "--primer-id is not a primer id",
        ),
    ],
)
def test_refdb_options_that_do_not_go_together_are_refused(tmp_path, key_file, refdb, options, message):
    result, user_data = launch(
        tmp_path,
        key_file,
        *options,
        env={"REFDB_API_URL": refdb.url, "REFDB_API_KEY": KEY},
        refdb=True,
    )

    assert result.returncode == 1
    assert message in result.stderr
    assert refdb.writes == [] and not user_data.exists()


def test_wait_marks_the_row_published_once_published_and_copied(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = state(tmp_path, console(), carried(refdb))

    result = wait(tmp_path, key_file, folder)

    assert result.returncode == 0, result.stderr
    assert f"RefDB: CO1_Old_Name {VERSION} is tronko_published as {TAG};" in result.stdout
    assert "copied to Google Cloud Storage: 16 objects" in result.stdout
    assert refdb.step("CO1_Old_Name") == "tronko_published"
    # The tag the merge will make, which the sensor finds the release by.
    assert refdb.versions[-1]["gitTag"] == TAG
    # Done, and with it the primer's default, is the sensor's to give.
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-1"
    assert deleted(folder)


def test_wait_reads_properties_an_older_openstack_prints_as_text(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    text = ", ".join(f"{name}='{value}'" for name, value in carried(refdb).items())
    folder = state(tmp_path, console(), text)

    assert wait(tmp_path, key_file, folder).returncode == 0
    assert refdb.step("CO1_Old_Name") == "tronko_published"


def test_wait_keeps_the_vm_when_refdb_cannot_be_told(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = state(tmp_path, console(), carried(refdb))

    result = wait(tmp_path, key_file, folder, key="not-the-key")

    assert result.returncode != 0
    assert refdb.step("CO1_Old_Name") == "tronko_running"
    assert not deleted(folder)  # it carries the row: "wait" again marks it


def test_wait_does_not_mark_done_a_release_whose_copy_failed(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = state(tmp_path, console(upload="failed at 0123 after 3 objects"), carried(refdb))

    result = wait(tmp_path, key_file, folder)

    assert result.returncode == 1
    assert "its copy to Google Cloud Storage failed at 0123 after 3 objects" in result.stderr
    assert refdb.step("CO1_Old_Name") == "failed_upload"
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-1"
    assert deleted(folder)


def test_wait_does_not_mark_done_another_version_than_the_rows(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = state(tmp_path, console(branch=f"publish/{MARKER}-tronko-v1.1.0"), carried(refdb))

    result = wait(tmp_path, key_file, folder)

    assert result.returncode == 1
    assert f"not the {VERSION} RefDB has a row for" in result.stderr
    assert refdb.step("CO1_Old_Name") == "tronko_running"
    assert not deleted(folder)


def test_wait_shows_why_a_build_failed_even_without_a_way_into_refdb(tmp_path, key_file, refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = state(tmp_path, "the build's last words\nTRONKO_RELEASE failed\n", {**carried(refdb), "refdb_stage": "-"})

    result = wait(tmp_path, key_file, folder, key="")

    assert "the build's last words" in result.stdout + result.stderr
    assert f"{VM} failed and is kept" in result.stderr
    assert refdb.step("CO1_Old_Name") == "tronko_running"


def test_wait_says_a_copy_that_was_asked_for_did_not_run(tmp_path, key_file, refdb):
    """The VM was launched with the copy, and its console has no word of it."""
    refdb.add_version("CO1_Old_Name", VERSION, "tronko_running")
    folder = state(tmp_path, console(upload=None), carried(refdb))

    result = wait(tmp_path, key_file, folder)

    assert result.returncode == 1
    assert "its copy to Google Cloud Storage did not run; it is on the DVC remote only" in result.stderr
    assert refdb.step("CO1_Old_Name") == "failed_upload"
    assert deleted(folder)


def test_wait_says_a_vm_launched_without_the_copy_was_not_copied(tmp_path, key_file):
    """--no-upload, or a launcher from before the copy: said, and not an error."""
    folder = state(tmp_path, console(upload=None), {})

    result = wait(tmp_path, key_file, folder, key="")

    assert result.returncode == 0, result.stderr
    assert f"not copied to Google Cloud Storage: {VM} was launched without the copy" in result.stdout
    assert deleted(folder)


def test_wait_for_a_vm_without_a_row_asks_refdb_nothing(tmp_path, key_file):
    folder = state(tmp_path, console(), {})

    result = wait(tmp_path, key_file, folder, key="")

    assert result.returncode == 0, result.stderr
    assert "copied to Google Cloud Storage: 16 objects" in result.stdout
    assert "RefDB" not in result.stdout + result.stderr
    assert deleted(folder)
