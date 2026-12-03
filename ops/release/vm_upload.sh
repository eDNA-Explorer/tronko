# Part of the release VM's boot script (launch.sh puts it above vm_run.sh): copy a
# release's DVC objects to Google Cloud Storage with the upload policy launch.sh
# signed, so the VM holds no Google credential.
#
#   upload_release CACHE POINTER
#
# CACHE is the checkout's .dvc/cache/files/md5 and POINTER the release's
# tronko.dvc. Every file of the folder goes to
# $UPLOAD_URL$UPLOAD_KEY_PREFIX<ab>/<the rest of its md5>, which is where a DVC
# remote keeps it, and the folder's manifest (<md5>.dir) last: a manifest in the
# bucket has its files. Uses UPLOAD_POLICY, UPLOAD_CREDENTIAL, UPLOAD_DATE and
# UPLOAD_SIGNATURE (see upload_policy.sh).
#
# Prints "TRONKO_UPLOAD ok <n> objects" or "TRONKO_UPLOAD failed <what>", and
# never the policy or its signature: the console log is not private. An upload
# that stops moving is given up after UPLOAD_STALL_SECONDS, so a bucket that
# does not answer cannot keep the VM from handing the release back.
upload_object() {
    local attempt
    for attempt in 1 2 3; do
        curl --fail --silent --show-error --output /dev/null --connect-timeout 30 \
            --speed-limit 1024 --speed-time "${UPLOAD_STALL_SECONDS:-120}" \
            --form-string "key=$2" --form-string "policy=$UPLOAD_POLICY" \
            --form-string "x-goog-algorithm=GOOG4-RSA-SHA256" \
            --form-string "x-goog-credential=$UPLOAD_CREDENTIAL" \
            --form-string "x-goog-date=$UPLOAD_DATE" \
            --form-string "x-goog-signature=$UPLOAD_SIGNATURE" \
            --form "file=@$1" "$UPLOAD_URL" && return
        [ "$attempt" = 3 ] || sleep "${UPLOAD_RETRY_SECONDS:-30}"
    done
    return 1
}

upload_release() {
    local cache="$1" pointer="$2" manifest files md5 count=0
    manifest="$(grep -o '[0-9a-f]\{32\}\.dir' "$pointer" | head -1 || true)"
    [ -n "$manifest" ] || { echo "TRONKO_UPLOAD failed: no folder hash in $pointer"; return 1; }
    files="$(grep -o '"md5": *"[0-9a-f]\{32\}"' "$cache/${manifest:0:2}/${manifest:2}" \
        | grep -o '[0-9a-f]\{32\}' | sort -u || true)"
    [ -n "$files" ] || { echo "TRONKO_UPLOAD failed: no files listed in $manifest"; return 1; }
    for md5 in $files "$manifest"; do
        upload_object "$cache/${md5:0:2}/${md5:2}" "$UPLOAD_KEY_PREFIX${md5:0:2}/${md5:2}" \
            || { echo "TRONKO_UPLOAD failed at $md5 after $count objects"; return 1; }
        count=$((count + 1))
    done
    echo "TRONKO_UPLOAD ok $count objects"
}
