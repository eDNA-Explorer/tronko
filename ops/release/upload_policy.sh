# Sourced by launch.sh: sign a Google Cloud Storage upload policy for one folder.
#
#   sign_upload_policy KEY_FILE BUCKET KEY_PREFIX HOURS
#
# A signed policy document lets whoever holds it upload objects with a form POST
# and no Google credential (https://cloud.google.com/storage/docs/xml-api/post-object-forms).
# This one allows any object whose name starts with KEY_PREFIX, in BUCKET, until
# HOURS from now. A DVC remote names each object by the hash of its content, which
# nobody knows before the build, so the policy covers the remote's folder and not
# one object. An upload replaces an object of the same name: a policy cannot ask
# for create-only.
#
# KEY_FILE is a service account's JSON key; signing is done here with openssl and
# calls nothing. Sets UPLOAD_POLICY, UPLOAD_CREDENTIAL, UPLOAD_DATE and
# UPLOAD_SIGNATURE, the form fields the upload sends (see vm_upload.sh).
UPLOAD_MAX_BYTES=$((100 * 1024 * 1024 * 1024))  # per object

# The policy for service account EMAIL, encoded as it is signed and sent: sets
# every field but the signature.
upload_policy_fields() {
    local email="$1" bucket="$2" prefix="$3" hours="$4" document
    document="$(jq -cn --arg bucket "$bucket" --arg prefix "$prefix" --arg email "$email" \
        --argjson hours "$hours" --argjson max "$UPLOAD_MAX_BYTES" '
        now as $now | ($now | strftime("%Y%m%dT%H%M%SZ")) as $date
        | {conditions: [
            {bucket: $bucket},
            ["starts-with", "$key", $prefix],
            ["content-length-range", 0, $max],
            {"x-goog-algorithm": "GOOG4-RSA-SHA256"},
            {"x-goog-credential": "\($email)/\($date[0:8])/auto/storage/goog4_request"},
            {"x-goog-date": $date}],
           expiration: ($now + $hours * 3600 | strftime("%Y-%m-%dT%H:%M:%SZ"))}')"
    UPLOAD_CREDENTIAL="$(jq -r '.conditions[4]["x-goog-credential"]' <<< "$document")"
    UPLOAD_DATE="$(jq -r '.conditions[5]["x-goog-date"]' <<< "$document")"
    UPLOAD_POLICY="$(printf %s "$document" | base64 | tr -d '\n')"
}

sign_upload_policy() {
    local key_file="$1" email
    email="$(jq -er .client_email "$key_file")" || { echo "error: no client_email in $key_file" >&2; return 1; }
    upload_policy_fields "$email" "$2" "$3" "$4"
    # The signature is RSA-SHA256 over the encoded policy, in hex.
    UPLOAD_SIGNATURE="$(printf %s "$UPLOAD_POLICY" \
        | openssl dgst -sha256 -sign <(jq -er .private_key "$key_file") 2> /dev/null | od -An -tx1 | tr -d ' \n')" || true
    [ ${#UPLOAD_SIGNATURE} -ge 512 ] || { echo "error: could not sign with the key in $key_file" >&2; return 1; }
}
