# The release VM's boot script. launch.sh puts "#!/bin/bash", these settings and
# vm_upload.sh above it and passes the result as the server's user data:
#   IMAGE (the release image, tagged with its tronko commit) REGISTRY_TOKEN
#   AWS_ACCESS_KEY_ID AWS_SECRET_ACCESS_KEY GIT_NAME GIT_EMAIL
#   RCRUX_COMMIT RCRUX_CURATED_DVC RCRUX_DATA_DVC RCRUX_DVC_CONFIG FORWARD_PRIMER REVERSE_PRIMER
#   (the rcrux tag and its primers, read by launch.sh)
#   MARKER UPLOAD_URL UPLOAD_KEY_PREFIX UPLOAD_POLICY UPLOAD_CREDENTIAL UPLOAD_DATE UPLOAD_SIGNATURE
#   (the upload fields are empty with launch.sh --no-upload)
#   ARGS (release_tronko.sh options)
# "launch.sh resume" gives a new VM the old one's disk and only RESUME=1, a fresh
# REGISTRY_TOKEN and the upload fields: the rest it reads from /work/settings.sh,
# which the first run wrote, and the build carries on from its last finished step.
#
# It holds no GitHub credential. tronko is public; the rcrux inputs come from
# the rcrux S3 remote by the hash launch.sh read; the release commit is made
# here and handed back on the console as a git bundle, which launch.sh pushes
# and opens the PR for with your own GitHub login.
#
# Everything it prints goes to the server's console log, which is what
# "launch.sh logs" shows, between "TRONKO_RELEASE start" and "TRONKO_RELEASE ok
# <branch>" or "TRONKO_RELEASE failed"; then the VM powers off, which is what
# launch.sh waits for. TRONKO_MEM lines report the VM's memory use, disk use and
# load, and a TRONKO_UPLOAD line the copy to Google Cloud Storage.
set -euo pipefail
exec > >(tee /var/log/tronko-release.log > /dev/console) 2>&1
export HOME=/root
disk_used() { df -BG --output=used / | tail -1 | tr -dc 0-9; }
disk_size() { df -BG --output=size / | tail -1 | tr -dc 0-9; }
echo 0 > /run/mem_peak
echo 0 > /run/disk_peak
trap 'rc=$?; rm -f /work/.headroom; echo "TRONKO_MEM peak $(cat /run/mem_peak) GiB, disk peak $(cat /run/disk_peak) of $(disk_size) GiB"; [ "$rc" = 0 ] || echo "TRONKO_RELEASE failed"; poweroff' EXIT
echo "TRONKO_RELEASE start${RESUME:+ (resumed)}"

# The settings of the first run, for a resumed one; not the registry token or the
# upload fields, which expire and come fresh with each run.
if [ -n "${RESUME:-}" ]; then
    [ -s /work/settings.sh ] || { echo "error: no /work/settings.sh; this disk is from a VM launched before resume"; exit 1; }
    . /work/settings.sh
else
    mkdir -p /work
    (umask 077 && declare -p IMAGE AWS_ACCESS_KEY_ID AWS_SECRET_ACCESS_KEY GIT_NAME GIT_EMAIL RCRUX_COMMIT \
        RCRUX_CURATED_DVC RCRUX_DATA_DVC RCRUX_DVC_CONFIG FORWARD_PRIMER REVERSE_PRIMER MARKER ARGS > /work/settings.sh)
fi

# 2 GB the build cannot fill, given back when it ends: a disk that fills still has room
# for the next boot's cloud-init, which "launch.sh resume" needs to start the build again.
fallocate -l 2G /work/.headroom 2> /dev/null || true

# Memory in use (MemTotal - MemAvailable, GiB) and disk in use (GiB, of the boot
# disk, which holds /work), sampled every 10 s: a TRONKO_MEM line every 10 minutes and the
# peaks on exit, to size the flavor and the volume for a marker. Each line ends
# with the 15-minute load average, to show how many cores are busy.
(
    i=0
    while sleep 10; do
        used="$(awk '/^MemTotal:/ {t = $2} /^MemAvailable:/ {a = $2} END {printf "%.1f", (t - a) / 1048576}' /proc/meminfo)"
        awk -v u="$used" -v p="$(cat /run/mem_peak)" 'BEGIN {exit !(u > p)}' && echo "$used" > /run/mem_peak
        disk="$(disk_used)"
        [ "$disk" -le "$(cat /run/disk_peak)" ] || echo "$disk" > /run/disk_peak
        (( ++i % 60 )) || echo "TRONKO_MEM $(date -u +%FT%TZ) used $used GiB, peak $(cat /run/mem_peak) GiB, disk $disk of $(disk_size) GiB, load $(cut -d' ' -f3 /proc/loadavg) of $(nproc) cores"
    done
) &

mkdir -p /work/pointer
# A resumed run's checkout may hold a half-made release commit: publish gets a clean one.
rm -rf /work/release
git clone --quiet https://github.com/eDNA-Explorer/tronko.git /work/release
printf '%s\n' "$RCRUX_COMMIT" > /work/pointer/commit
printf '%s\n' "$RCRUX_CURATED_DVC" > /work/pointer/curated.dvc
printf '%s\n' "$RCRUX_DATA_DVC" > /work/pointer/data.dvc
printf '%s\n' "$RCRUX_DVC_CONFIG" > /work/pointer/dvc_config
printf '%s %s\n' "$FORWARD_PRIMER" "$REVERSE_PRIMER" > /work/pointer/primers
echo "$REGISTRY_TOKEN" | docker login -u oauth2accesstoken --password-stdin "https://${IMAGE%%/*}"
docker pull --quiet "$IMAGE"

# --ipc=host: tronko-assign (the assignment check) stages its BWA-MEM3 index in
# /dev/shm, and a container's own is 64 MB.
docker run --rm --ipc=host -v /work:/work \
    -e AWS_ACCESS_KEY_ID="$AWS_ACCESS_KEY_ID" -e AWS_SECRET_ACCESS_KEY="$AWS_SECRET_ACCESS_KEY" \
    -e GIT_AUTHOR_NAME="$GIT_NAME" -e GIT_AUTHOR_EMAIL="$GIT_EMAIL" \
    -e GIT_COMMITTER_NAME="$GIT_NAME" -e GIT_COMMITTER_EMAIL="$GIT_EMAIL" \
    "$IMAGE" --work /work/build --tronko-checkout /work/release \
    --rcrux-pointer /work/pointer ${RESUME:+--resume} "${ARGS[@]}"

# The release's tronko/ folder goes to Google Cloud Storage too, unless
# launch.sh was given --no-upload. It is already on the DVC remote, so a copy that fails is reported
# (launch.sh reads the line) and the release is still handed back.
if [ -n "$UPLOAD_POLICY" ]; then
    upload_release /work/release/.dvc/cache/files/md5 "/work/release/databases/$MARKER/tronko.dvc" || true
fi

# publish left the checkout on its branch, one commit on origin/main: the PR's
# title and, below it, the QC report. A few KB, so the console carries it.
branch="$(git -C /work/release branch --show-current)"
git -C /work/release bundle create --quiet /work/release.bundle "origin/main..$branch"
echo "TRONKO_BUNDLE $branch $(sha256sum /work/release.bundle | cut -d' ' -f1)"
base64 -w 76 /work/release.bundle
echo "TRONKO_BUNDLE end"
echo "TRONKO_RELEASE ok $branch"
