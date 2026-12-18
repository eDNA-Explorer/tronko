#!/usr/bin/env bash
# Build and publish a tronko reference database on a Jetstream2 VM, from here.
#
#   ops/release/launch.sh --marker CO1_BF3_BR2 --rcrux-tag CO1_BF3_BR2_v1.0.0
#
# It creates a VM that pulls the release image CI pushed for --ref (every commit
# on main has one), runs it, pushes the database to the DVC remote and commits
# the release, then powers off. This script waits, pushes the publish branch and
# opens its PR with your git and gh, and deletes the VM. Merging the PR tags the
# release. Closing the laptop is fine: "launch.sh wait NAME" picks the VM up again.
#
#   launch.sh [--ref main] [--flavor m3.2xl] [--volume GB] [--dry-run] [--no-upload]
#             [--any-checkout] [--no-refdb] [--primer-id ID] [--new-primer]
#             [--forward-primer SEQ --reverse-primer SEQ] OPTIONS
#   launch.sh list           the release VMs and their states
#   launch.sh logs NAME      a VM's console: the build's output so far
#   launch.sh wait NAME      wait for a VM; open its PR and delete it, or show why it failed
#   launch.sh resume NAME [--volume GB]
#                            start a failed build again where it stopped: a new VM
#                            of the same name and flavor on the old one's disk,
#                            grown to GB first if given
#   launch.sh delete NAME    delete a VM and its disk
#
# OPTIONS are scripts/release_tronko.sh's (--set KEY=VALUE, --sp-threshold,
# --replace, ...) and are checked here before anything is created. The primers
# (for the assignment check) are read from the rcrux release; the two primer
# options give them for a release that records none, or replace them. --config,
# --steps, --work and --tronko-checkout do not apply to a VM.
#
# The VM runs the image of --ref, but its boot script, the copy to Google Cloud
# Storage and the RefDB row are this checkout's ops/release and scripts. So the
# launcher refuses to start unless those two folders are main's: a checkout that
# was not pulled launches a build with no copy and no word about it.
# --any-checkout launches with the checkout as it is, to try a change to it.
#
# The release's tronko/ folder is also copied to Google Cloud Storage, as the
# DVC objects it is on the DVC remote (files/md5/...), under UPLOAD_TO (default
# gs://edna-explorer-ref-dbs/tronko-databases); --no-upload leaves that out.
# The VM gets no Google credential for it: this script signs an upload policy
# for that folder with the js2-worker key, good for UPLOAD_HOURS (default 168,
# a week, which has to outlast the build), and the VM uploads with it. Whoever
# reads the VM's user data in that time can write any object under that folder.
# A copy that fails does not fail the release: "wait" then copies the release
# from the DVC remote itself (with dvc and the Jetstream S3 keys), and says so if
# that fails too. "wait" always says what became of the copy: copied, failed,
# did not run, or not asked for.
#
# A build that stops, a disk that fills or a VM that hangs, leaves its VM powered
# off with the work on its disk. "resume" deletes that VM but not its disk, grows
# the disk if asked, and boots a new VM of the same name from it, with a fresh
# upload policy: the build skips what it finished (clustering, the cluster trees,
# tronko-build) with the image it started with, so the release is still one
# commit's. Only a VM launched since resume existed can be resumed.
#
# The release gets its row in RefDB before the VM exists, and "wait" marks it
# when the VM is done (scripts/refdb_row.py). The row is what the admin offers
# a release from and what the primer-ready sensor promotes, so a release
# without one is on the DVC remote and nowhere QC looks. --no-refdb launches
# without it, for a build that is not for QC; a row needs the copy above, so
# --no-upload goes with --no-refdb. The row is a PrimerVersion, named by the
# release's version, with step "tronko_running".
# The Primer is --primer-id, or the one whose rcruxMarker or
# id is the marker; --new-primer creates it when RefDB has none. "wait" sets the
# step to "tronko_published" once the PR is open and the copy to Google Cloud
# Storage has succeeded; otherwise to "failed_tronko" or "failed_upload". It
# never sets "Done": the copy is in a drop-off bucket, so the primer-ready
# sensor in edna-explorer-data-pipelines sets it, once the files are in the
# reference bucket. That sensor finds the release by its tag, so "wait" records
# the tag (<marker>_tronko_<version>) on the row too. A Done version becomes its primer's default, which QC
# assigns with, unless the default holds a release tag. The VM holds no RefDB
# key. The API is
# REFDB_API_URL and REFDB_API_KEY, or the refdb-api-url/key secrets of
# REFDB_STAGE (prod unless it is set to staging: a release is copied to the one
# drop-off bucket there is, which feeds prod).
#
# The release's version is worked out here, before the build, and publish is
# told it: the VERSION of the tronko of --ref, then the number of the rcrux
# code version (RCRUX_NUMBERS in scripts/rcrux_number.py). A version already released is
# not built again. --replace is for a marker main already has a release of.
#
# Needs gcloud, openstack, gh, git, jq, openssl and python3; the js2-worker service account key at
# ~/.rcrux/gcs-key.json (it reads the Jetstream credentials); and
# AWS_ACCESS_KEY_ID / AWS_SECRET_ACCESS_KEY for the Jetstream S3 remotes.
# The VM gets those keys in its user data and no GitHub credential: this script
# reads the rcrux tag for it, and pushes and opens the PR itself. The VM is
# deleted when it succeeds.
set -euo pipefail

usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; exit "${1:-0}"; }
die() { echo "error: $*" >&2; exit 1; }

HERE="$(cd "$(dirname "$0")" && pwd)"
FLAVOR="${FLAVOR:-m3.2xl}"
VOLUME="${VOLUME:-300}"
VM_IMAGE="${VM_IMAGE:-Featured-Ubuntu22}"  # has Docker
NETWORK="${NETWORK:-auto_allocated_network}"
UPLOAD_TO="${UPLOAD_TO:-gs://edna-explorer-ref-dbs/tronko-databases}"
UPLOAD_HOURS="${UPLOAD_HOURS:-168}"
REGISTRY=northamerica-northeast2-docker.pkg.dev/edna-explorer-shared/jetstream2-images

# RefDB's address and key for the row of a release. $1 is the address a VM was
# launched with (it wins: the row is there) and $2 the stage; what neither that
# nor the environment gives comes from the stage's secrets.
refdb_env() {
    local url="${1:-${REFDB_API_URL:-}}" stage="$2"
    if [ -z "$url" ] || [ -z "${REFDB_API_KEY:-}" ]; then
        case "$stage" in
            prod | staging) ;;
            *) die "set REFDB_API_URL and REFDB_API_KEY, or REFDB_STAGE to prod or staging" ;;
        esac
        [ -n "$url" ] || url="$(gcloud secrets versions access latest --secret="refdb-api-url-$stage" --project=edna-explorer-shared)"
        [ -n "${REFDB_API_KEY:-}" ] \
            || REFDB_API_KEY="$(gcloud secrets versions access latest --secret="refdb-api-key-$stage" --project=edna-explorer-shared)"
    fi
    export REFDB_API_URL="$url" REFDB_API_KEY
}

refdb_step() { python3 "$HERE/../../scripts/refdb_row.py" step --primer-id "$1" --version "$2" --step "$3" ${4:+--git-tag "$4"}; }

delete() {
    local volumes
    volumes="$(openstack server show "$1" -f json -c volumes_attached | jq -r '.volumes_attached[].id')"
    openstack server delete --wait "$1"
    [ -z "$volumes" ] || openstack volume delete $volumes
}

# The bucket, folder and address UPLOAD_TO names, and a check of UPLOAD_HOURS.
upload_destination() {
    [[ "$UPLOAD_TO" =~ ^gs://([a-z0-9][a-z0-9._-]*)/([A-Za-z0-9._-]+(/[A-Za-z0-9._-]+)*)/?$ ]] \
        || die "UPLOAD_TO must look like gs://bucket/folder, not $UPLOAD_TO"
    UPLOAD_BUCKET="${BASH_REMATCH[1]}" UPLOAD_KEY_PREFIX="${BASH_REMATCH[2]}/files/md5/"
    UPLOAD_URL="https://storage.googleapis.com/$UPLOAD_BUCKET/"
    [[ "$UPLOAD_HOURS" =~ ^[1-9][0-9]*$ ]] || die "UPLOAD_HOURS must be a whole number of hours, not $UPLOAD_HOURS"
}

# A VM's properties as KEY=VALUE lines; an older openstack prints them as text.
vm_properties() {
    openstack server show "$1" -f json -c properties | jq -r '.properties as $p
        | if ($p | type) == "object" then $p | to_entries[] | "\(.key)=\(.value)"
          else ($p // "") | scan("([A-Za-z0-9_]+)=\u0027([^\u0027]*)\u0027") | "\(.[0])=\(.[1])" end'
}

# Copy a published release from the DVC remote to Google Cloud Storage from here,
# for a VM whose own copy failed. Prints the TRONKO_UPLOAD line the VM would have.
copy_from_here() {
    local branch="$1" marker work repo="$HERE/../.." ref="refs/publish/copy/$1"
    marker="${branch#publish/}" marker="${marker%-tronko-v*}"
    command -v dvc > /dev/null || { echo "TRONKO_UPLOAD failed: no dvc here to copy it with"; return; }
    work="$(mktemp -d)"
    (
        upload_destination && . "$HERE/upload_policy.sh" && . "$HERE/vm_upload.sh" \
            && git -C "$repo" fetch --quiet origin "+refs/heads/$branch:$ref" \
            && git -C "$repo" worktree add --quiet --detach "$work/release" "$ref" \
            && (cd "$work/release" && dvc config --local cache.dir "$work/release/.dvc/cache" \
                && dvc pull --quiet -r tronko "databases/$marker/tronko.dvc") \
            || { echo "TRONKO_UPLOAD failed: could not pull $branch from the DVC remote here"; exit 1; }
        # Signed once it is all here, so a slow pull does not eat into its hours.
        sign_upload_policy "$CLOUDSDK_AUTH_CREDENTIAL_FILE_OVERRIDE" "$UPLOAD_BUCKET" "$UPLOAD_KEY_PREFIX" 6 \
            || { echo "TRONKO_UPLOAD failed: could not sign an upload policy here"; exit 1; }
        upload_release "$work/release/.dvc/cache/files/md5" "$work/release/databases/$marker/tronko.dvc"
    ) || true
    git -C "$repo" worktree remove --force "$work/release" 2> /dev/null || true
    git -C "$repo" update-ref -d "$ref" 2> /dev/null || true
    rm -rf "$work"
}

# Push the release commit the VM printed as a bundle, and open (or find) its PR.
publish() {
    local console="$1" branch sha bundle repo
    read -r branch sha < <(grep '^TRONKO_BUNDLE [^ ]* [0-9a-f]\{64\}$' <<< "$console" | tail -1 | cut -d' ' -f2-) || true
    [ -n "${branch:-}" ] || die "no release bundle on the console"
    bundle="$(mktemp)"
    awk '/^TRONKO_BUNDLE [^ ]* [0-9a-f]+$/ { body = 1; next } /^TRONKO_BUNDLE end$/ { body = 0 }
        body && /^[A-Za-z0-9+\/=]+$/' <<< "$console" | base64 --decode > "$bundle"
    [ "$( { sha256sum 2> /dev/null || shasum -a 256; } < "$bundle" | cut -d' ' -f1)" = "$sha" ] \
        || die "the release bundle came back damaged; '$0 wait NAME' reads the console again"
    repo="$HERE/../.."
    # Launches share a checkout and may publish at once, so the bundle goes to a ref of its
    # own: FETCH_HEAD is shared, and another launch's fetch can replace it before the push.
    local ref="refs/publish/$branch"
    git -C "$repo" fetch --quiet origin main  # the bundle's base
    git -C "$repo" fetch --quiet "$bundle" "+refs/heads/$branch:$ref"
    git -C "$repo" push --quiet origin "$ref:refs/heads/$branch"
    # An open PR for the branch is reused (a rerun of wait); a closed one is not.
    local open
    open="$(gh pr list --repo eDNA-Explorer/tronko --head "$branch" --state open --json url --jq '.[0].url // empty')" \
        || die "pushed $branch, but could not look up its PR; '$0 wait NAME' tries again"
    [ -n "$open" ] && echo "$open" \
        || gh pr create --repo eDNA-Explorer/tronko --base main --head "$branch" \
            --title "$(git -C "$repo" log -1 --format=%s "$ref")" \
            --body "$(git -C "$repo" log -1 --format=%b "$ref")"
    git -C "$repo" update-ref -d "$ref"
    rm -f "$bundle"
}

wait_for() {
    openstack server show "$1" > /dev/null  # no such VM stops here; a later lost connection only retries
    echo "waiting for $1 (Ctrl-C is safe; '$0 wait $1' picks it up again)"
    until [ "$(openstack server show "$1" -f value -c status)" = SHUTOFF ]; do sleep 60; done
    local console result upload primer version url stage copy tag
    console="$(openstack console log show "$1" | tr -d '\r')"
    result="$(grep -o 'TRONKO_RELEASE .*' <<< "$console" | tail -1 || true)"
    # A VM launched with a RefDB row carries it: the primer, the version and which RefDB.
    # One launched with the copy to Google Cloud Storage carries gcs_copy.
    IFS=$'\t' read -r primer version url stage copy < <(openstack server show "$1" -f json -c properties | jq -r '
        .properties as $p | ["refdb_primer", "refdb_version", "refdb_url", "refdb_stage", "gcs_copy"]
        | map(. as $k | if ($p | type) == "object" then $p[$k] // "-"
            else (($p // "") | capture($k + "=\u0027(?<v>[^\u0027]*)\u0027") | .v) // "-" end)
        | @tsv') || true
    case "$result" in
        "TRONKO_RELEASE ok "*)
            publish "$console"
            # A VM launched with --no-upload prints no TRONKO_UPLOAD line. So does one whose
            # boot script had no copy in it, which gcs_copy tells apart.
            upload="$(grep -o 'TRONKO_UPLOAD .*' <<< "$console" | tail -1 || true)"
            if [[ "$upload" == "TRONKO_UPLOAD failed"* ]]; then
                echo "the VM's copy to Google Cloud Storage ${upload#TRONKO_UPLOAD }; copying it from here"
                upload="$(copy_from_here "${result#TRONKO_RELEASE ok }" | grep -o 'TRONKO_UPLOAD .*' | tail -1 || true)"
            fi
            # The row is marked before the VM, which carries it, is deleted: if RefDB
            # cannot be reached, "wait" again finds the PR open and marks it.
            if [ "${primer:--}" != - ]; then
                refdb_env "${url#-}" "${stage#-}"
                [[ "$result" == "TRONKO_RELEASE ok publish/"*"-tronko-$version" ]] \
                    || die "the VM published ${result#TRONKO_RELEASE ok }, not the $version RefDB has a row for; $1 is kept"
                # The tag the merge will make, from the branch publish/<marker>-tronko-<version>.
                tag="${result#TRONKO_RELEASE ok publish/}"
                tag="${tag%"-tronko-$version"}_tronko_$version"
                case "$upload" in
                    "TRONKO_UPLOAD ok "*) refdb_step "$primer" "$version" tronko_published "$tag" ;;
                    *) refdb_step "$primer" "$version" failed_upload ;;
                esac
            fi
            delete "$1"
            # Every outcome is said: no word about the copy read as "copied".
            case "$upload" in
                "TRONKO_UPLOAD ok "*) echo "copied to Google Cloud Storage: ${upload#TRONKO_UPLOAD ok }" ;;
                "")
                    [ "${copy:--}" = - ] || die "the release is published, but its copy to Google Cloud Storage did not run; it is on the DVC remote only"
                    echo "not copied to Google Cloud Storage: $1 was launched without the copy; the release is on the DVC remote only"
                    ;;
                *) die "the release is published, but its copy to Google Cloud Storage ${upload#TRONKO_UPLOAD }; it is on the DVC remote only" ;;
            esac
            ;;
        *)
            # Best effort, in a subshell: RefDB being out of reach must not hide why the build failed.
            [ "${primer:--}" = - ] || (refdb_env "${url#-}" "${stage#-}" && refdb_step "$primer" "$version" failed_tronko) || true
            # The end of the boot script's output, without the shutdown that follows it.
            # (OpenStack keeps only the console's last 100 KiB, so its start may be gone.)
            openstack console log show "$1" | tr -d '\r' | sed '/TRONKO_RELEASE failed/q' | tail -40 || true
            die "$1 failed and is kept, powered off; '$0 delete $1' removes it"
            ;;
    esac
}

# Start a failed build again on a new VM with the old one's disk (see the top).
resume() {
    local name="$1" gb="" json volume size flavor result line props=() resumable=0 copy=0
    local primer="" version="" url="" stage=""
    shift
    while [ $# -gt 0 ]; do
        case "$1" in
            --volume) gb="$2"; shift 2 ;;
            *) die "resume takes NAME and --volume GB, not $1" ;;
        esac
    done
    [[ -z "$gb" || "$gb" =~ ^[1-9][0-9]*$ ]] || die "--volume must be a whole number of GB, not $gb"
    json="$(openstack server show "$name" -f json -c status -c flavor -c volumes_attached)"
    [ "$(jq -r .status <<< "$json")" = SHUTOFF ] \
        || die "$name is not powered off: '$0 wait $name' waits for it, or 'openstack server stop $name' stops one that hangs"
    result="$(openstack console log show "$name" | tr -d '\r' | grep -o 'TRONKO_RELEASE .*' | tail -1 || true)"
    [[ "$result" != "TRONKO_RELEASE ok "* ]] || die "$name finished; '$0 wait $name' publishes it"
    # The new VM carries the old one's properties: the RefDB row and whether to copy.
    while IFS= read -r line; do
        case "$line" in
            resumable=1) resumable=1; continue ;;
            gcs_copy=1) copy=1 ;;
            refdb_primer=*) primer="${line#*=}" ;;
            refdb_version=*) version="${line#*=}" ;;
            refdb_url=*) url="${line#*=}" ;;
            refdb_stage=*) stage="${line#*=}" ;;
        esac
        props+=(--property "$line")
    done < <(vm_properties "$name")
    [ "$resumable" = 1 ] \
        || die "$name was launched before resume existed, so its disk has no settings to resume with; nothing was changed"
    [ "$(jq '.volumes_attached | length' <<< "$json")" = 1 ] || die "$name does not have exactly one disk; nothing was changed"
    volume="$(jq -r '.volumes_attached[0].id' <<< "$json")"
    [ "$(jq -r '.volumes_attached[0].delete_on_termination' <<< "$json")" = false ] \
        || die "deleting $name could delete its disk too; nothing was changed"
    size="$(openstack volume show "$volume" -f value -c size)"
    [ -z "$gb" ] || [ "$gb" -ge "$size" ] || die "a disk cannot shrink: $name's is $size GB; nothing was changed"
    if [ -n "$gb" ] && [ "$gb" -gt "$size" ]; then
        local room
        room="$(openstack limits show --absolute -f value \
            | awk '$1 == "max_total_volume_gigabytes" {m = $2} $1 == "total_gigabytes_used" {u = $2} END {print (m < 0 ? 1e9 : m - u)}')"
        [ "$room" -ge $((gb - size)) ] || die "growing the disk by $((gb - size)) GB needs more volume quota than the $room GB left; nothing was changed"
    fi
    flavor="$(jq -r '.flavor | if type == "object" then .original_name // .name // .id else . end' <<< "$json")"

    # Everything that can fail is done before the VM goes: its disk only has the settings
    # that last, so the registry token and the upload policy come fresh.
    REGISTRY_TOKEN="$(gcloud auth print-access-token)"
    UPLOAD_URL="" UPLOAD_KEY_PREFIX="" UPLOAD_POLICY="" UPLOAD_CREDENTIAL="" UPLOAD_DATE="" UPLOAD_SIGNATURE=""
    if [ "$copy" = 1 ]; then
        upload_destination
        . "$HERE/upload_policy.sh"
        sign_upload_policy "$CLOUDSDK_AUTH_CREDENTIAL_FILE_OVERRIDE" "$UPLOAD_BUCKET" "$UPLOAD_KEY_PREFIX" "$UPLOAD_HOURS" \
            || die "could not sign the upload policy; nothing was changed"
    fi
    # Kept if the new VM cannot be made: the command below boots the disk with it.
    USER_DATA="$(mktemp)"
    {
        echo '#!/bin/bash'
        echo 'RESUME=1'
        for key in REGISTRY_TOKEN UPLOAD_URL UPLOAD_KEY_PREFIX UPLOAD_POLICY UPLOAD_CREDENTIAL UPLOAD_DATE UPLOAD_SIGNATURE; do
            printf '%s=%q\n' "$key" "${!key}"
        done
        cat "$HERE/vm_upload.sh" "$HERE/vm_run.sh"
    } > "$USER_DATA"

    local create=(openstack server create "$name" --flavor "$flavor" --volume "$volume" --network "$NETWORK"
        --user-data "$USER_DATA" --property resumable=1 ${props[@]+"${props[@]}"} --wait)
    [ -z "${KEY_NAME:-}" ] || create+=(--key-name "$KEY_NAME")
    # From here on the old VM is gone; a step that fails leaves the disk, and says how to boot it.
    stranded() {
        STRANDED=1  # the user data stays, for the command below
        local grow=""
        [ -z "$gb" ] || [ "$gb" -le "$size" ] || grow="openstack volume set --size $gb $volume (if it is still $size GB), then "
        die "$1; $name is deleted and its disk $volume kept, with the work on it. When the cause is fixed," \
            "${grow}this boots it and goes on with the build, then '$0 wait $name': $(printf '%q ' "${create[@]}")." \
            "Its registry token lasts about an hour: later the build stops at docker login, and '$0 resume $name' starts it with a new one."
    }
    trap '[ -z "${STRANDED:-}" ] || exit; rm -f "$USER_DATA"' EXIT
    echo "deleting $name and keeping its disk $volume"
    openstack server delete --wait "$name"
    if [ -n "$gb" ] && [ "$gb" -gt "$size" ]; then
        echo "growing $volume from $size to $gb GB"
        openstack volume set --size "$gb" "$volume" || stranded "could not grow $volume"
        local status
        local tries=0
        # A failed look is tried again a few times; only a real status other than extending stops it.
        while status="$(openstack volume show "$volume" -f value -c status)" || { ((++tries < 6)) && status=extending; }; [ "$status" = extending ]; do
            sleep 10
        done
        [ "$status" = available ] || stranded "$volume is $status after growing"
    fi
    if ! "${create[@]}" > /dev/null; then
        # A VM that failed to start can still hold the disk; deleting it keeps the disk.
        openstack server delete --wait "$name" > /dev/null 2>&1 || true
        stranded "could not create $name again"
    fi
    rm -f "$USER_DATA"
    if [ -n "$primer" ]; then
        (refdb_env "$url" "$stage" && refdb_step "$primer" "$version" tronko_running) \
            || echo "warning: RefDB still says $primer $version failed; 'wait' marks it when the build ends" >&2
    fi
    wait_for "$name"
}

case "${1:-}" in -h | --help | "") usage ;; esac

export CLOUDSDK_AUTH_CREDENTIAL_FILE_OVERRIDE="${GCP_KEY:-$HOME/.rcrux/gcs-key.json}"
OPENSTACK_CREDENTIALS="$(gcloud secrets versions access latest --secret=openstack-credentials --project=edna-explorer-shared)"
eval "$OPENSTACK_CREDENTIALS"

case "$1" in
    list) openstack server list --name '^tronko-release-' -c Name -c Status; exit ;;
    logs) openstack console log show "${2:?NAME}"; exit ;;
    wait) wait_for "${2:?NAME}"; exit ;;
    resume) shift; resume "${1:?NAME}" "${@:2}"; exit ;;
    delete) delete "${2:?NAME}"; exit ;;
esac

REF=main DRY_RUN=0 ANY_CHECKOUT=0 UPLOAD=1 REFDB=1 PRIMER_ID="" NEW_PRIMER=0 TRONKO_VERSION="" MARKER="" RCRUX_TAG="" FORWARD_PRIMER="" REVERSE_PRIMER="" ARGS=()
while [ $# -gt 0 ]; do
    case "$1" in
        --ref) REF="$2"; shift 2 ;;
        --flavor) FLAVOR="$2"; shift 2 ;;
        --volume) VOLUME="$2"; shift 2 ;;
        --dry-run) DRY_RUN=1; shift ;;
        --any-checkout) ANY_CHECKOUT=1; shift ;;
        --no-upload) UPLOAD=0; shift ;;
        --refdb) REFDB=1; shift ;;  # the default; kept for commands written before it was
        --no-refdb) REFDB=0; shift ;;
        --primer-id) PRIMER_ID="$2"; shift 2 ;;
        --new-primer) NEW_PRIMER=1; shift ;;
        --marker) MARKER="$2"; ARGS+=("$1" "$2"); shift 2 ;;
        --rcrux-tag) RCRUX_TAG="$2"; ARGS+=("$1" "$2"); shift 2 ;;
        --forward-primer) FORWARD_PRIMER="$2"; shift 2 ;;
        --reverse-primer) REVERSE_PRIMER="$2"; shift 2 ;;
        # release_tronko.sh checks this only when it publishes, after the build.
        --tronko-version)
            [[ "$2" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || die "--tronko-version must look like v1.0.0"
            TRONKO_VERSION="$2"; ARGS+=("$1" "$2"); shift 2
            ;;
        # The VM cannot read a local file, always runs every step, and sets its own paths.
        --config | --steps | --work | --tronko-checkout | --print-config | --rcrux-repo | --rcrux-pointer | --push | --resume)
            die "$1 does not work here; settings go in --set KEY=VALUE"
            ;;
        -h | --help) usage ;;
        *) ARGS+=("$1"); shift ;;
    esac
done
[ -n "$MARKER" ] || die "--marker is required"
[ -n "$RCRUX_TAG" ] || die "--rcrux-tag is required"
UPLOAD_URL="" UPLOAD_KEY_PREFIX="" UPLOAD_POLICY="" UPLOAD_CREDENTIAL="" UPLOAD_DATE="" UPLOAD_SIGNATURE=""
[ "$UPLOAD" = 0 ] || upload_destination
if [ "$REFDB" = 1 ]; then
    [ "$UPLOAD" = 1 ] || die "--no-upload goes with --no-refdb: a release with a row in RefDB becomes Done only once its files are on Google Cloud Storage"
    [[ -z "$PRIMER_ID" || "$PRIMER_ID" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || die "--primer-id is not a primer id: $PRIMER_ID"
elif [ -n "$PRIMER_ID" ] || [ "$NEW_PRIMER" = 1 ]; then
    die "--primer-id and --new-primer do not go with --no-refdb"
fi
"$HERE/../../scripts/release_tronko.sh" "${ARGS[@]}" --print-config > /dev/null
# The image is --ref's, but the boot script, the copy and the RefDB row are this
# checkout's files. An older checkout launches today's image without them, silently.
checkout_tree() {
    local repo="$HERE/../.." index
    index="$(mktemp -u)"
    GIT_INDEX_FILE="$index" git -C "$repo" read-tree HEAD
    GIT_INDEX_FILE="$index" git -C "$repo" add -u -- "$1"  # the files as they are, not as committed
    GIT_INDEX_FILE="$index" git -C "$repo" write-tree --prefix="$1/"
    rm -f "$index"
}
if [ "$ANY_CHECKOUT" = 0 ]; then
    for folder in ops/release scripts; do
        ours="$(checkout_tree "$folder" 2> /dev/null)" \
            || die "could not read this checkout's $folder with git; --any-checkout launches without the check"
        mains="$(gh api "repos/eDNA-Explorer/tronko/git/trees/main:$folder" --jq .sha 2> /dev/null)" \
            || die "could not read main's $folder from GitHub; --any-checkout launches without the check"
        [ "$ours" = "$mains" ] || die "this checkout's $folder is not main's (not pulled, or changed here), and the VM" \
            "would get this one; pull main, or pass --any-checkout to launch with it as it is"
    done
fi
# The rcrux tag, read here with your GitHub access so the VM needs none: its
# commit, the marker's curated.dvc (the hash of the inputs), data.dvc (the
# taxdump's) and the remote's settings.
RCRUX_COMMIT="$(gh api "repos/eDNA-Explorer/rcrux-py/commits/$RCRUX_TAG" --jq .sha 2> /dev/null)" \
    || die "no rcrux-py tag $RCRUX_TAG"
rcrux_file() { gh api "repos/eDNA-Explorer/rcrux-py/contents/$1?ref=$RCRUX_COMMIT" -H "Accept: application/vnd.github.raw"; }
RCRUX_CURATED_DVC="$(rcrux_file "databases/$MARKER/curated.dvc")" || die "$RCRUX_TAG has no databases/$MARKER/curated.dvc"
RCRUX_DATA_DVC="$(rcrux_file data.dvc)" || die "$RCRUX_TAG has no data.dvc (its taxdump)"
RCRUX_DVC_CONFIG="$(rcrux_file .dvc/config)"
if [ -z "$FORWARD_PRIMER" ] || [ -z "$REVERSE_PRIMER" ]; then
    recorded="$(python3 "$HERE/../../scripts/rcrux_primers.py" "$MARKER" \
        <(rcrux_file "databases/$MARKER/build.log" 2> /dev/null || true) \
        <(rcrux_file src/rcrux/config.py 2> /dev/null || true))" \
        || die "$RCRUX_TAG records no primers; give --forward-primer and --reverse-primer"
    FORWARD_PRIMER="${FORWARD_PRIMER:-${recorded% *}}" REVERSE_PRIMER="${REVERSE_PRIMER:-${recorded#* }}"
fi

# The commit behind a branch, a tag or a short SHA; the image is tagged with it.
SHA="$(gh api "repos/eDNA-Explorer/tronko/commits/$REF" --jq .sha 2> /dev/null)" || die "no tronko commit $REF"

# A missing file or ref prints nothing: gh writes the 404 body to stdout, so keep it only on success.
tronko_file() { local out; out="$(gh api "repos/eDNA-Explorer/tronko/contents/$1?ref=$2" -H "Accept: application/vnd.github.raw" 2> /dev/null)" && printf '%s\n' "$out"; true; }
CODE="$(tronko_file VERSION "$SHA")"
[[ "$CODE" =~ ^[0-9]+\.[0-9]+$ ]] || die "tronko $REF has no VERSION like 1.2 to name the release for"
# An image from before RCRUX_NUMBERS would have publish ask for --rcrux-tags and stop there.
# A VM can be resumed only if its image's release_tronko.sh knows --resume.
RESUMABLE=(--property resumable=1)
case "$(tronko_file scripts/release_tronko.sh "$SHA")" in
    *"--resume)"*) ;;
    *) RESUMABLE=(); echo "the tronko of $REF has no --resume: if this build stops, 'resume' cannot start it again" ;;
esac
NUMBERS="$(tronko_file scripts/rcrux_number.py "$SHA")"
grep -q RCRUX_NUMBERS <<< "$NUMBERS" \
    || die "the tronko of $REF is from before releases were numbered by RCRUX_NUMBERS (scripts/rcrux_number.py); launch a later --ref"
# The release is named here, before the build, by the image's own registry, the one
# publish checks it against: the RefDB row carries the name and publish is told it.
CHOSEN="$(python3 - --marker "$MARKER" --rcrux-tag "$RCRUX_TAG" --code "$CODE" \
    ${TRONKO_VERSION:+--tronko-version "$TRONKO_VERSION"} <<< "$NUMBERS")" || exit 1
read -r CHOSEN_VERSION RCRUX_CODE RCRUX_NUMBER <<< "$CHOSEN"
[ -n "$TRONKO_VERSION" ] || ARGS+=(--tronko-version "$CHOSEN_VERSION")
TRONKO_VERSION="$CHOSEN_VERSION"
echo "this release is $MARKER $TRONKO_VERSION (rcrux $RCRUX_CODE, registered as $RCRUX_NUMBER)"
# A version is released once, and publish refuses the second: say so before the build,
# not after. It is taken by its tag, or by main's pointer (merged, its tag still to come).
MAINS="$(tronko_file "databases/$MARKER/tronko.dvc" main)"
TAKEN="$(tronko_file "databases/$MARKER/tronko.dvc" "${MARKER}_tronko_$TRONKO_VERSION")"
! grep -q "tronko_release_version: $TRONKO_VERSION\$" <<< "$MAINS" || TAKEN="${TAKEN:-$MAINS}"
[ -z "$TAKEN" ] || die "$MARKER tronko $TRONKO_VERSION is released already, built from $(sed -n 's/^ *rcrux_tag: *//p' <<< "$TAKEN");" \
    "one tronko code version on one rcrux release is one release, so a settings change needs a new tronko VERSION"
# Publish refuses a marker main already has without --replace; say so before the build, not after.
case " ${ARGS[*]} " in
    *" --replace "*) ;;
    *) [ -z "$MAINS" ] || die "main already has a tronko release of $MARKER; pass --replace to put $TRONKO_VERSION in its place" ;;
esac
: "${AWS_ACCESS_KEY_ID:?set the Jetstream S3 keys}" "${AWS_SECRET_ACCESS_KEY:?set the Jetstream S3 keys}"
IMAGE="$REGISTRY/tronko-release:$SHA"
REGISTRY_TOKEN="$(gcloud auth print-access-token)"  # js2-worker's, to pull the image; lasts an hour
curl -fsS -o /dev/null -H "Authorization: Bearer $REGISTRY_TOKEN" \
    "https://${REGISTRY%%/*}/v2/${REGISTRY#*/}/tronko-release/manifests/$SHA" 2> /dev/null \
    || die "no image $IMAGE; build it: gh workflow run build-push-tronko-release.yml -f ref=$SHA"
# The release commit is made as you.
GIT_NAME="$(git config user.name)" && GIT_EMAIL="$(git config user.email)" || die "set git user.name and user.email"
if [ "$UPLOAD" = 1 ]; then
    . "$HERE/upload_policy.sh"
    sign_upload_policy "$CLOUDSDK_AUTH_CREDENTIAL_FILE_OVERRIDE" "$UPLOAD_BUCKET" "$UPLOAD_KEY_PREFIX" "$UPLOAD_HOURS" \
        || die "could not sign the upload policy; --no-upload launches without the copy to Google Cloud Storage"
fi

USER_DATA="$(mktemp)"
trap 'rm -f "$USER_DATA"' EXIT
{
    echo '#!/bin/bash'
    for key in IMAGE REGISTRY_TOKEN AWS_ACCESS_KEY_ID AWS_SECRET_ACCESS_KEY GIT_NAME GIT_EMAIL \
            RCRUX_COMMIT RCRUX_CURATED_DVC RCRUX_DATA_DVC RCRUX_DVC_CONFIG FORWARD_PRIMER REVERSE_PRIMER \
            MARKER UPLOAD_URL UPLOAD_KEY_PREFIX UPLOAD_POLICY UPLOAD_CREDENTIAL UPLOAD_DATE UPLOAD_SIGNATURE; do
        printf '%s=%q\n' "$key" "${!key}"
    done
    printf 'ARGS=(%s)\n' "$(printf '%q ' "${ARGS[@]}")"
    cat "$HERE/vm_upload.sh" "$HERE/vm_run.sh"
} > "$USER_DATA"

NAME="tronko-release-$(echo "$MARKER" | tr 'A-Z_' 'a-z-')-$(date +%m%d%H%M)"
CREATE=(openstack server create "$NAME" --flavor "$FLAVOR" --image "$VM_IMAGE" --network "$NETWORK"
    --boot-from-volume "$VOLUME" --user-data "$USER_DATA" ${RESUMABLE[@]+"${RESUMABLE[@]}"} --wait)
[ -z "${KEY_NAME:-}" ] || CREATE+=(--key-name "$KEY_NAME")  # only to ssh in from inside Jetstream
[ "$UPLOAD" = 0 ] || CREATE+=(--property gcs_copy=1)  # "wait" expects the copy's line on the console
if [ "$DRY_RUN" = 1 ]; then
    echo "would run: ${CREATE[*]}"
    [ "$UPLOAD" = 0 ] || echo "would copy the release to $UPLOAD_URL$UPLOAD_KEY_PREFIX (policy good for $UPLOAD_HOURS h)"
    [ "$REFDB" = 0 ] || echo "would give $MARKER $TRONKO_VERSION its row in RefDB (${REFDB_API_URL:-${REFDB_STAGE:-prod}})"
    exit
fi
if [ "$REFDB" = 1 ]; then
    REFDB_STAGE="${REFDB_STAGE:-prod}"
    refdb_env "" "$REFDB_STAGE"
    START=(start --marker "$MARKER" --version "$TRONKO_VERSION" --forward "$FORWARD_PRIMER" --reverse "$REVERSE_PRIMER")
    [ -z "$PRIMER_ID" ] || START+=(--primer-id "$PRIMER_ID")
    [ "$NEW_PRIMER" = 0 ] || START+=(--new-primer)
    PRIMER_ID="$(python3 "$HERE/../../scripts/refdb_row.py" "${START[@]}")" || die "RefDB has no row for this release; nothing was launched (--no-refdb launches without one)"
    echo "RefDB: $PRIMER_ID $TRONKO_VERSION is tronko_running"
    CREATE+=(--property "refdb_primer=$PRIMER_ID" --property "refdb_version=$TRONKO_VERSION"
        --property "refdb_url=$REFDB_API_URL" --property "refdb_stage=$REFDB_STAGE")
    "${CREATE[@]}" > /dev/null || { refdb_step "$PRIMER_ID" "$TRONKO_VERSION" failed_tronko || true; die "could not create $NAME"; }
    wait_for "$NAME"
    exit
fi
"${CREATE[@]}" > /dev/null
wait_for "$NAME"
