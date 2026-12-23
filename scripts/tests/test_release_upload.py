"""Tests for the release's copy to Google Cloud Storage (launch.sh, unless --no-upload).

ops/release/upload_policy.sh signs an upload policy on the launcher's machine
and ops/release/vm_upload.sh uploads with it on the VM. Nothing here talks to
Google: the key is made for the test, and the uploads go to a local server
that keeps what a bucket would. The uploaded tree is compared with what
``dvc push`` writes to a remote, which is the layout the copy has to have.
"""

import base64
import datetime
import functools
import json
import os
import re
import shutil
import subprocess
import tempfile
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RELEASE = REPO / "ops" / "release"
BUCKET = "test-bucket"
PREFIX = "tronko-databases/files/md5/"
MARKER = "CO1_UPLOAD"
RCRUX_TAG = f"{MARKER}_v5.0.1"  # the marker's rcrux release 0
FORM_FIELDS = {
    "key",
    "policy",
    "x-goog-algorithm",
    "x-goog-credential",
    "x-goog-date",
    "x-goog-signature",
    "file",
}

pytestmark = pytest.mark.skipif(
    not all(shutil.which(tool) for tool in ("bash", "curl", "jq", "openssl")),
    reason="needs bash, curl, jq and openssl",
)


def bash(script: str, env: dict | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["bash", "-euo", "pipefail", "-c", script],
        env={**os.environ, **(env or {})},
        capture_output=True,
        text=True,
    )


def sign(key_file: Path, hours: int = 48) -> dict:
    """The four form fields sign_upload_policy sets."""
    result = bash(
        f'. "{RELEASE}/upload_policy.sh"\n'
        f'sign_upload_policy "{key_file}" {BUCKET} {PREFIX} {hours}\n'
        'jq -n --arg policy "$UPLOAD_POLICY" --arg credential "$UPLOAD_CREDENTIAL" '
        '--arg date "$UPLOAD_DATE" --arg signature "$UPLOAD_SIGNATURE" '
        "'{policy: $policy, credential: $credential, date: $date, signature: $signature}'"
    )
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


def test_policy_allows_only_the_folder_for_the_hours_asked(key_file):
    signed = sign(key_file, hours=3)
    policy = json.loads(base64.b64decode(signed["policy"]))
    date = signed["date"]

    assert policy["conditions"] == [
        {"bucket": BUCKET},
        ["starts-with", "$key", PREFIX],
        ["content-length-range", 0, 100 * 1024**3],
        {"x-goog-algorithm": "GOOG4-RSA-SHA256"},
        {"x-goog-credential": signed["credential"]},
        {"x-goog-date": date},
    ]
    assert signed["credential"] == (f"uploader@test.iam.gserviceaccount.com/{date[:8]}/auto/storage/goog4_request")
    signed_at = datetime.datetime.strptime(date, "%Y%m%dT%H%M%SZ")
    expires = datetime.datetime.strptime(policy["expiration"], "%Y-%m-%dT%H:%M:%SZ")
    assert expires - signed_at == datetime.timedelta(hours=3)
    now = datetime.datetime.now(datetime.UTC).replace(tzinfo=None)
    assert abs(now - signed_at) < datetime.timedelta(minutes=5)


def test_signature_is_the_one_googles_library_makes(key_file):
    """Google checks RSA-SHA256 over the encoded policy, in hex: sign the same bytes with its own signer."""
    from google.oauth2 import service_account

    signed = sign(key_file)
    credentials = service_account.Credentials.from_service_account_file(str(key_file))

    assert signed["signature"] == credentials.sign_bytes(signed["policy"].encode()).hex()


def test_a_key_file_without_a_key_is_refused(tmp_path):
    key = tmp_path / "key.json"
    key.write_text(json.dumps({"client_email": "uploader@test.iam.gserviceaccount.com"}))

    result = bash(f'. "{RELEASE}/upload_policy.sh"; sign_upload_policy "{key}" {BUCKET} {PREFIX} 1')

    assert result.returncode != 0
    assert "could not sign" in result.stderr


class Bucket:
    """A local stand-in for the bucket's form upload endpoint: it keeps each object under root."""

    def __init__(self, root: Path, refuse: str | None = None, answer: bool = True):
        self.root, self.refuse = root, refuse
        self.closing = threading.Event()
        self.posts: list[dict[str, bytes]] = []
        bucket = self

        class Handler(BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def do_POST(self):
                body = self.rfile.read(int(self.headers["Content-Length"]))
                boundary = self.headers["Content-Type"].split("boundary=")[1].encode()
                fields = {}
                for part in body.split(b"--" + boundary)[1:-1]:
                    head, _, content = part.partition(b"\r\n\r\n")
                    name = head.split(b'name="')[1].split(b'"')[0].decode()
                    fields[name] = content[: -len(b"\r\n")]
                bucket.posts.append(fields)
                if not answer:
                    bucket.closing.wait()
                    return
                key = fields["key"].decode()
                status = 403 if bucket.refuse and key.endswith(bucket.refuse) else 204
                if status == 204:
                    path = bucket.root / key
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_bytes(fields["file"])
                self.send_response(status)
                self.send_header("Content-Length", "0")
                self.end_headers()

            def log_message(self, *args):
                pass

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}/{BUCKET}/"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()

    def close(self):
        self.closing.set()
        self.server.shutdown()
        self.server.server_close()


@pytest.fixture
def release(tmp_path: Path) -> Path:
    """A checkout with a release's tronko/ folder tracked by DVC and pushed to a local remote."""
    repo = tmp_path / "release"
    folder = repo / "databases" / MARKER / "tronko"
    folder.mkdir(parents=True)
    (folder / f"{MARKER}.fasta").write_text(">a\nACGT\n")
    (folder / "reference_tree.trkb").write_bytes(bytes(range(256)) * 64 + b"\r\n--\r\n")
    (folder / "build.log").write_text("built\n")
    (folder / "metadata.json").write_text("built\n")  # the same bytes as build.log: one object
    commands = [
        ["git", "init", "--quiet"],
        ["dvc", "init", "--quiet"],
        ["dvc", "remote", "add", "--default", "local", str(tmp_path / "remote")],
        ["dvc", "add", "--quiet", f"databases/{MARKER}/tronko"],
        ["dvc", "push", "--quiet"],
    ]
    for command in commands:
        subprocess.run(command, cwd=repo, check=True, capture_output=True)
    return repo


def upload(release: Path, url: str, pointer: Path | None = None) -> subprocess.CompletedProcess:
    pointer = pointer or release / "databases" / MARKER / "tronko.dvc"
    return bash(
        f'. "{RELEASE}/vm_upload.sh"; upload_release "{release}/.dvc/cache/files/md5" "{pointer}"',
        env={
            "UPLOAD_URL": url,
            "UPLOAD_KEY_PREFIX": PREFIX,
            "UPLOAD_POLICY": "POLICY-TEXT",
            "UPLOAD_CREDENTIAL": "CREDENTIAL-TEXT",
            "UPLOAD_DATE": "20260101T000000Z",
            "UPLOAD_SIGNATURE": "SIGNATURE-TEXT",
            "UPLOAD_RETRY_SECONDS": "0",
            "UPLOAD_STALL_SECONDS": "1",
        },
    )


def tree(root: Path) -> dict[str, bytes]:
    return {str(p.relative_to(root)): p.read_bytes() for p in root.rglob("*") if p.is_file()}


def test_upload_writes_what_dvc_push_writes(release, tmp_path):
    bucket = Bucket(tmp_path / "bucket")
    try:
        result = upload(release, bucket.url)
    finally:
        bucket.close()

    assert result.returncode == 0, result.stdout + result.stderr
    pushed = tree(tmp_path / "remote" / "files" / "md5")
    assert tree(tmp_path / "bucket" / PREFIX) == pushed
    # Three files (two share their bytes) and the folder's manifest, which goes last.
    assert len(pushed) == 4
    assert result.stdout.strip() == "TRONKO_UPLOAD ok 4 objects"
    assert bucket.posts[-1]["key"].endswith(b".dir")
    for post in bucket.posts:
        assert set(post) == FORM_FIELDS
        assert list(post)[-1] == "file"
        assert post["policy"] == b"POLICY-TEXT"
        assert post["x-goog-algorithm"] == b"GOOG4-RSA-SHA256"
        assert post["x-goog-credential"] == b"CREDENTIAL-TEXT"
        assert post["x-goog-date"] == b"20260101T000000Z"
        assert post["x-goog-signature"] == b"SIGNATURE-TEXT"


def test_a_refused_object_is_retried_then_reported_without_the_policy(release, tmp_path):
    manifest = (release / "databases" / MARKER / "tronko.dvc").read_text().split("md5: ")[1].split()[0]
    bucket = Bucket(tmp_path / "bucket", refuse=manifest[2:])
    try:
        result = upload(release, bucket.url)
    finally:
        bucket.close()

    assert result.returncode == 1
    assert result.stdout.strip() == f"TRONKO_UPLOAD failed at {manifest} after 3 objects"
    assert sum(post["key"].endswith(b".dir") for post in bucket.posts) == 3
    for secret in ("POLICY-TEXT", "SIGNATURE-TEXT", "CREDENTIAL-TEXT"):
        assert secret not in result.stdout + result.stderr


def test_a_bucket_that_never_answers_is_given_up_on(release, tmp_path):
    bucket = Bucket(tmp_path / "bucket", answer=False)
    try:
        result = upload(release, bucket.url)
    finally:
        bucket.close()

    assert result.returncode == 1
    assert result.stdout.startswith("TRONKO_UPLOAD failed at ")
    assert result.stdout.strip().endswith("after 0 objects")
    assert len(bucket.posts) == 3


def test_a_pointer_without_a_folder_hash_uploads_nothing(release, tmp_path):
    pointer = tmp_path / "tronko.dvc"
    pointer.write_text("outs:\n- md5: 0123456789abcdef0123456789abcdef\n  path: one_file\n")
    bucket = Bucket(tmp_path / "bucket")
    try:
        result = upload(release, bucket.url, pointer)
    finally:
        bucket.close()

    assert result.returncode == 1
    assert result.stdout.startswith("TRONKO_UPLOAD failed: no folder hash in ")
    assert bucket.posts == []


def test_a_manifest_missing_from_the_cache_uploads_nothing(release, tmp_path):
    pointer = tmp_path / "tronko.dvc"
    pointer.write_text("outs:\n- md5: 0123456789abcdef0123456789abcdef.dir\n  path: tronko\n")
    bucket = Bucket(tmp_path / "bucket")
    try:
        result = upload(release, bucket.url, pointer)
    finally:
        bucket.close()

    assert result.returncode == 1
    assert "TRONKO_UPLOAD failed: no files listed in 0123456789abcdef0123456789abcdef.dir" in result.stdout
    assert bucket.posts == []


# launch.sh's own commands, standing in for the cloud: the VM is "created" by
# keeping its user data, and is found powered off with a failed build. GitHub has
# tronko 2.0, no release of the marker, and the marker's first v5 rcrux release
# (and this checkout's scripts/rcrux_number.py, or the file IMAGE_NUMBERS names).
STUBS = {
    "gcloud": 'case "$*" in *print-access-token*) echo registry-token ;; esac',
    "curl": "exit 0",
    "gh": r"""case "$*" in
    *"/tronko/contents/VERSION"*) echo 2.0 ;;
    *"/tronko/contents/scripts/rcrux_number.py"*) cat "${IMAGE_NUMBERS:-%(numbers)s}" ;;
    *"/tronko/contents/scripts/release_tronko.sh"*) cat "${IMAGE_RELEASE:-%(release)s}" ;;
    *"/tronko/git/matching-refs/"*) ;;
    *"/tronko/contents/databases/"*) echo "gh: Not Found (HTTP 404)" >&2; exit 1 ;;
    *"/commits/"*) echo 0123456789abcdef0123456789abcdef01234567 ;;
    *) echo "outs: []" ;;
esac"""
    % {"m": MARKER, "numbers": REPO / "scripts" / "rcrux_number.py", "release": REPO / "scripts" / "release_tronko.sh"},
    "openstack": r"""case "$*" in
    "server create "*)
        echo "$*" > "$CAPTURED.create"
        while [ $# -gt 0 ]; do [ "$1" = --user-data ] && cp "$2" "$CAPTURED"; shift; done ;;
    *"-c status"*) echo SHUTOFF ;;
    "console log show "*) echo "TRONKO_RELEASE failed" ;;
esac""",
}


# launch.sh asks GitHub for main's ops/release and scripts before it launches. Every
# gh stand-in answers with MAIN_OPS_RELEASE and MAIN_SCRIPTS, which launch() sets to
# this checkout's own, so a test's checkout is "main's" unless the test says otherwise.
MAINS_LAUNCHER = r"""case "$*" in
    *"/git/trees/main:ops/release"*) echo "$MAIN_OPS_RELEASE"; exit ;;
    *"/git/trees/main:scripts"*) echo "$MAIN_SCRIPTS"; exit ;;
esac
"""


@functools.cache
def checkout_tree(folder: str) -> str:
    """The git tree of a folder of this checkout, with its files as they are now."""
    with tempfile.TemporaryDirectory() as tmp:
        env = {**os.environ, "GIT_INDEX_FILE": str(Path(tmp) / "index")}
        for args in (["read-tree", "HEAD"], ["add", "-u", "--", folder]):
            subprocess.run(["git", "-C", str(REPO), *args], env=env, check=True)
        written = subprocess.run(
            ["git", "-C", str(REPO), "write-tree", f"--prefix={folder}/"],
            env=env, check=True, capture_output=True, text=True,
        )  # fmt: skip
    return written.stdout.strip()


def launch(
    tmp_path: Path,
    key_file: Path,
    *options: str,
    command: list[str] | None = None,
    stubs: dict[str, str] | None = None,
    env: dict[str, str] | None = None,
    refdb: bool | None = None,
) -> tuple[subprocess.CompletedProcess, Path]:
    """Run launch.sh for MARKER with ``options``, or ``command`` (such as wait NAME) in its place.

    ``refdb`` says whether the launch makes its RefDB row; left out, only one given --refdb does.
    """
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    for name, body in {**STUBS, **(stubs or {})}.items():
        body = MAINS_LAUNCHER + body if name == "gh" else body
        (bin_dir / name).write_text(f"#!/bin/bash\n{body}\n")
        (bin_dir / name).chmod(0o755)
    captured = tmp_path / "user_data"
    release = ["--marker", MARKER, "--rcrux-tag", RCRUX_TAG, "--forward-primer", "ACGT"]
    release += ["--reverse-primer", "TTGA", *options]
    # A launch makes a RefDB row by default; a test that is not about the row launches without one.
    if refdb is None:
        refdb = "--refdb" in options
    if not refdb and "--no-refdb" not in options:
        release.append("--no-refdb")
    # A RefDB the developer's shell points at is not this test's.
    inherited = {k: v for k, v in os.environ.items() if not k.startswith("REFDB_")}
    result = subprocess.run(
        [str(RELEASE / "launch.sh"), *(command or release)],
        env={
            **inherited,
            "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
            "GCP_KEY": str(key_file),
            "CAPTURED": str(captured),
            "AWS_ACCESS_KEY_ID": "storage-id",
            "AWS_SECRET_ACCESS_KEY": "storage-secret",
            "GIT_CONFIG_COUNT": "2",
            "GIT_CONFIG_KEY_0": "user.name",
            "GIT_CONFIG_VALUE_0": "Test",
            "GIT_CONFIG_KEY_1": "user.email",
            "GIT_CONFIG_VALUE_1": "test@example.org",
            "MAIN_OPS_RELEASE": checkout_tree("ops/release"),
            "MAIN_SCRIPTS": checkout_tree("scripts"),
            **(env or {}),
        },
        capture_output=True,
        text=True,
    )
    return result, captured


def settings(user_data: Path) -> dict[str, str]:
    """The KEY=value lines launch.sh wrote above the boot script, as bash reads them."""
    names = "MARKER UPLOAD_URL UPLOAD_KEY_PREFIX UPLOAD_POLICY UPLOAD_CREDENTIAL UPLOAD_DATE UPLOAD_SIGNATURE"
    head = "\n".join(line for line in user_data.read_text().splitlines() if line.split("=")[0] in names.split())
    out = bash(f'{head}\nfor name in {names}; do printf "%s\\n" "${{!name}}"; done').stdout.split("\n")
    return dict(zip(names.split(), out))


def test_launch_names_the_release_for_its_rcrux_release_and_tells_publish(tmp_path, key_file):
    """With or without a RefDB row: tronko 2.0 on the marker's first v5 rcrux release."""
    result, user_data = launch(tmp_path, key_file)

    assert f"this release is {MARKER} v2.0.0 (rcrux 5.0, registered as 0)" in result.stdout
    # Publish is told the version.
    line = next(line for line in user_data.read_text().splitlines() if line.startswith("ARGS=("))
    args = bash(f"{line}\nprintf '%s\\n' \"${{ARGS[@]}}\"").stdout.splitlines()
    assert args[-2:] == ["--tronko-version", "v2.0.0"]


def test_launch_refuses_a_version_that_is_not_the_registered_number(tmp_path, key_file):
    result, user_data = launch(tmp_path, key_file, "--tronko-version", "v2.0.3")
    assert f"v2.0.3 is not v2.0.0: {RCRUX_TAG} is rcrux version number 0" in result.stderr
    assert result.returncode == 1 and not user_data.exists()

    result, user_data = launch(tmp_path, key_file, "--tronko-version", "v2.0.0")
    assert user_data.read_text().count("--tronko-version") == 1


def test_launch_refuses_an_unregistered_rcrux_version(tmp_path, key_file):
    for tag in (f"{MARKER}_v1.0.0", f"{MARKER}_v5.4.0"):
        result, user_data = launch(tmp_path, key_file, "--rcrux-tag", tag, "--tronko-version", "v2.0.7")
        assert "register its version in RCRUX_NUMBERS" in result.stderr
        assert result.returncode == 1 and not user_data.exists()


def test_launch_numbers_the_release_by_the_images_registry(tmp_path, key_file):
    """main may register an rcrux version the --ref image does not: publish would refuse it after the build."""
    numbers = tmp_path / "rcrux_number.py"
    numbers.write_text(re.sub(r'"5\.[12]": \d+, ', "", (REPO / "scripts" / "rcrux_number.py").read_text()))
    assert '"5.2"' not in numbers.read_text()
    result, user_data = launch(
        tmp_path, key_file, "--rcrux-tag", f"{MARKER}_v5.2.1", env={"IMAGE_NUMBERS": str(numbers)}
    )
    assert "register its version in RCRUX_NUMBERS" in result.stderr
    assert result.returncode == 1 and not user_data.exists()


def test_launch_refuses_a_version_that_is_released_already(tmp_path, key_file):
    """Before any VM: the version's tag exists, or main carries it with its tag still to come."""
    pointer = rf"printf 'meta:\n  tronko_release_version: v2.0.0\n  rcrux_tag: {RCRUX_TAG}\n'"
    gh = f'case "$*" in *"/tronko.dvc?ref={MARKER}_tronko_v2.0.0"*) {pointer}; exit ;; esac\n' + STUBS["gh"]

    result, user_data = launch(tmp_path, key_file, stubs={"gh": gh})
    assert f"{MARKER} tronko v2.0.0 is released already, built from {RCRUX_TAG};" in result.stderr
    assert not user_data.exists()  # no VM

    # Other settings would be the same version: they need a new tronko code version.
    result, user_data = launch(tmp_path, key_file, "--set", "SP_THRESHOLD=0.42", stubs={"gh": gh})
    assert "a settings change needs a new tronko VERSION" in result.stderr and not user_data.exists()

    # Whatever the tag was built from (built from another rcrux tag).
    other = gh.replace(RCRUX_TAG + r"\n", f"{MARKER}_v5.1.1" + r"\n")
    result, user_data = launch(tmp_path, key_file, stubs={"gh": other})
    assert f"is released already, built from {MARKER}_v5.1.1;" in result.stderr and not user_data.exists()

    # Merged with its tag still to come: main's pointer is the release.
    merged = gh.replace(f"ref={MARKER}_tronko_v2.0.0", "ref=main")
    result, user_data = launch(tmp_path, key_file, "--replace", stubs={"gh": merged})
    assert "is released already" in result.stderr and not user_data.exists()

    # Another tronko code version on the same rcrux release is another release.
    result, user_data = launch(tmp_path, key_file, stubs={"gh": gh.replace("echo 2.0 ;;", "echo 2.1 ;;")})
    assert f"this release is {MARKER} v2.1.0" in result.stdout and user_data.exists()


def test_launch_refuses_a_ref_from_before_rcrux_release_numbering(tmp_path, key_file):
    """Its image would stop at --rcrux-tags, with the VM and the RefDB row made."""
    gh = 'case "$*" in *"/scripts/rcrux_number.py"*) echo "TABLE_NAME = 1"; exit ;; esac\n' + STUBS["gh"]
    result, user_data = launch(tmp_path, key_file, stubs={"gh": gh})
    assert "from before releases were numbered by RCRUX_NUMBERS" in result.stderr
    assert result.returncode == 1 and not user_data.exists()


def test_launch_needs_replace_for_a_marker_main_has_a_release_of(tmp_path, key_file):
    earlier = rf"printf 'meta:\n  tronko_release_version: v1.3.0\n  rcrux_tag: {MARKER}_v4.0.0\n'"
    gh = f'case "$*" in *"/tronko.dvc?ref=main"*) {earlier}; exit ;; esac\n' + STUBS["gh"]

    result, user_data = launch(tmp_path, key_file, stubs={"gh": gh})
    assert "pass --replace to put v2.0.0 in its place" in result.stderr and not user_data.exists()

    result, user_data = launch(tmp_path, key_file, "--replace", stubs={"gh": gh})
    assert user_data.exists()


@pytest.mark.parametrize("folder", ["MAIN_OPS_RELEASE", "MAIN_SCRIPTS"])
def test_launch_refuses_a_checkout_whose_launcher_is_not_mains(tmp_path, key_file, folder):
    """The VM gets this checkout's boot script and copy, whatever image it pulls."""
    result, user_data = launch(tmp_path, key_file, env={folder: "0" * 40})

    assert result.returncode == 1
    assert "is not main's" in result.stderr and "pull main" in result.stderr
    assert not user_data.exists()  # no VM

    # A dry run says so too: it is run to see what a launch would do.
    result, _ = launch(tmp_path, key_file, "--dry-run", env={folder: "0" * 40})
    assert result.returncode == 1 and "is not main's" in result.stderr


def test_launch_refuses_when_mains_launcher_cannot_be_read(tmp_path, key_file):
    gh = 'case "$*" in *"/git/trees/"*) exit 1 ;; esac\n' + STUBS["gh"]

    result, user_data = launch(tmp_path, key_file, stubs={"gh": gh}, env={"MAIN_SCRIPTS": "", "MAIN_OPS_RELEASE": ""})

    assert result.returncode == 1
    assert not user_data.exists()


def test_any_checkout_launches_with_the_launcher_as_it_is(tmp_path, key_file):
    result, user_data = launch(tmp_path, key_file, "--any-checkout", env={"MAIN_OPS_RELEASE": "0" * 40})

    assert "is not main's" not in result.stderr
    assert user_data.exists()


def test_launch_hands_the_vm_a_policy_and_no_key(tmp_path, key_file):
    result, user_data = launch(tmp_path, key_file)

    assert "failed and is kept" in result.stderr  # the stand-in VM's build "failed"
    text = user_data.read_text()
    values = settings(user_data)
    assert values["MARKER"] == MARKER
    assert values["UPLOAD_URL"] == "https://storage.googleapis.com/edna-explorer-ref-dbs/"
    assert values["UPLOAD_KEY_PREFIX"] == PREFIX
    policy = json.loads(base64.b64decode(values["UPLOAD_POLICY"]))
    assert policy["conditions"][:2] == [{"bucket": "edna-explorer-ref-dbs"}, ["starts-with", "$key", PREFIX]]
    assert len(values["UPLOAD_SIGNATURE"]) == 512
    assert "PRIVATE KEY" not in text
    # The boot script is whole and runs after the upload function it calls.
    assert subprocess.run(["bash", "-n", str(user_data)]).returncode == 0
    assert text.index("upload_release() {") < text.index("TRONKO_RELEASE start")
    assert len(base64.b64encode(text.encode())) < 65535  # OpenStack's limit on user data
    # "wait" expects a word about the copy from a VM that carries this.
    assert "--property gcs_copy=1" in Path(f"{user_data}.create").read_text()


def test_launch_with_no_upload_hands_the_vm_no_policy(tmp_path, key_file):
    _, user_data = launch(tmp_path, key_file, "--no-upload")

    values = settings(user_data)
    assert values["MARKER"] == MARKER
    assert [values[name] for name in values if name.startswith("UPLOAD_")] == [""] * 6
    assert "gcs_copy" not in Path(f"{user_data}.create").read_text()


def test_dry_run_names_the_destination_and_not_the_signature(tmp_path, key_file):
    result, user_data = launch(tmp_path, key_file, "--dry-run")

    assert result.returncode == 0, result.stderr
    assert f"would copy the release to https://storage.googleapis.com/edna-explorer-ref-dbs/{PREFIX}" in result.stdout
    assert "(policy good for 168 h)" in result.stdout
    assert not user_data.exists()
    assert not [word for word in result.stdout.split() if len(word) >= 512]


@pytest.mark.parametrize(
    "destination", ["edna-explorer-ref-dbs/x", "gs://bucket", "gs://bucket/a b", "gs://bucket/$(id)"]
)
def test_a_destination_that_is_not_a_bucket_folder_is_refused(tmp_path, key_file, destination, monkeypatch):
    monkeypatch.setenv("UPLOAD_TO", destination)

    result, user_data = launch(tmp_path, key_file)

    assert result.returncode == 1
    assert "UPLOAD_TO must look like gs://bucket/folder" in result.stderr
    assert not user_data.exists()
