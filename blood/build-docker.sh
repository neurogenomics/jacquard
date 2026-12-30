#!/usr/bin/env bash
# Only print a config path after checking the exact local image the task will run.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p target
tmp=$(mktemp -d target/build.XXXXXXXX)
trap 'rm -f "$tmp/image" "$tmp/resync.config"; rmdir "$tmp"' EXIT
docker build --iidfile "$tmp/image" . >&2
id=$(cat "$tmp/image")
[[ "$id" =~ ^sha256:[0-9a-f]{64}$ ]]
tag="127.0.0.1/jacquard-resync:${id#sha256:}"
docker tag "$id" "$tag"
./test-image.sh "$tag" >&2
cat > "$tmp/resync.config" <<CONFIG
process {
    withName: 'RESYNCBARCODES' {
        container = '$tag'
        beforeScript = 'test "\$(docker image ls --no-trunc --quiet $tag)" = "$id"'
        containerOptions = '--pull=never'
        ext.args = '--native /usr/local/bin/resync'
    }
}
CONFIG
config="target/resync-${id#sha256:}.config"
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
mv "$tmp/resync.config" "$config"
printf '%s/%s\n' "$PWD" "$config"
