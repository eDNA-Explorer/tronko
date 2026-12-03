"""Tests for a release's RefDB row (scripts/refdb_row.py).

RefDB here is a local stand-in that keeps primers and versions and applies the
API's rule for a primer's default (LTS) version: only a version that becomes
Done takes it. ``done_rule=False`` is the API before that rule, which made
every new version the default and did not know rcruxMarker.
"""

import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest
from test_release_upload import MARKER

SCRIPT = Path(__file__).resolve().parents[1] / "refdb_row.py"
KEY = "refdb-test-key"
VERSION = "v1.0.0"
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
    refused = start(refdb, marker="18S_New", *("--forward", "GGCC"))
    assert refused.returncode == 1
    assert "RefDB has no primer 18S_New" in refused.stderr and "--new-primer" in refused.stderr
    assert refdb.writes == []

    created = row(
        refdb, "start", "--marker", "18S_New", "--version", VERSION, "--forward", "ggcc", "--reverse", "TTGA", "--new-primer"
    )  # fmt: skip
    assert created.returncode == 0, created.stderr
    assert created.stdout.strip() == "18S_New"
    assert refdb.writes[0] == (
        "/v1/primers",
        {"id": "18S_New", "marker": "18S_New", "forwardSequence": "GGCC", "reverseSequence": "TTGA", "rcruxMarker": "18S_New"},
    )  # fmt: skip
    assert refdb.step("18S_New") == "tronko_running"
    assert refdb.primers["18S_New"]["ltsPrimerVersionId"] is None


def test_start_names_the_primer_that_has_the_same_sequences(refdb):
    refdb.primers["CO1_Old_Name"]["rcruxMarker"] = None  # nobody has linked the two names yet

    result = start(refdb, "--new-primer")

    assert result.returncode == 1
    assert "primer CO1_Old_Name has this release's primer sequences; pass --primer-id CO1_Old_Name" in result.stderr
    assert refdb.writes == []
    assert start(refdb, "--primer-id", "CO1_Old_Name").stdout.strip() == "CO1_Old_Name"


def test_start_refuses_a_version_that_is_already_done(refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "Done")

    result = start(refdb)

    assert result.returncode == 1
    assert f"already has CO1_Old_Name {VERSION} as Done" in result.stderr
    assert refdb.writes == []


def test_start_takes_up_the_row_of_a_build_that_failed(refdb):
    refdb.add_version("CO1_Old_Name", VERSION, "failed_tronko")

    assert start(refdb).returncode == 0
    assert refdb.step("CO1_Old_Name") == "tronko_running"
    assert len(refdb.versions) == 2


def test_done_makes_the_version_its_primers_default(refdb):
    start(refdb)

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

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == f"RefDB: CO1_Old_Name {VERSION} is Done and its primer's default version"
    assert refdb.step("CO1_Old_Name") == "Done"
    assert refdb.primers["CO1_Old_Name"]["ltsPrimerVersionId"] == "version-2"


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
        "Done",
    )

    assert result.returncode == 1
    assert f"RefDB has no version {VERSION} of CO1_Old_Name" in result.stderr
    assert refdb.writes == []


def test_a_wrong_key_is_reported_without_the_key(refdb):
    result = start(refdb, key="not-the-key")

    assert result.returncode == 1
    assert "RefDB answered 403 to GET /v1/primers" in result.stderr
    assert "not-the-key" not in result.stdout + result.stderr
