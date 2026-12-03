"""Tests for the release's copy to Google Cloud Storage.

ops/release/upload_policy.sh signs an upload policy on the launcher's machine.
Nothing here talks to Google: the key is made for the test.
"""

import base64
import datetime
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RELEASE = REPO / "ops" / "release"
BUCKET = "test-bucket"
PREFIX = "tronko-databases/files/md5/"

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


@pytest.fixture
def key_file(tmp_path: Path) -> Path:
    """A service account key file with a private key made here."""
    pem = subprocess.run(["openssl", "genrsa", "2048"], capture_output=True, text=True, check=True).stdout
    path = tmp_path / "key.json"
    path.write_text(
        json.dumps(
            {
                "type": "service_account",
                "client_email": "uploader@test.iam.gserviceaccount.com",
                "private_key": pem,
                "token_uri": "https://oauth2.googleapis.com/token",
            }
        )
    )
    return path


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
