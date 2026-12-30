#!/usr/bin/env bash
# Print only the config that passed the complete comparison.
set -euo pipefail
cd "$(dirname "$0")/../.."
id=${1:?Supply a trusted local Carmack image ID, including sha256:}
if [[ ! "$id" =~ ^sha256:[0-9a-f]{64}$ ]]; then
    echo "A full local image ID is required" >&2
    exit 1
fi
rev=6b2289efe8cfef2a04a75d07807ac7aca8f816c2
docker image inspect "$id" | python3 -c '
import json, sys
image, = json.load(sys.stdin)
labels = image["Config"]["Labels"]
if (image["Id"], image["Os"], image["Architecture"],
    labels.get("org.opencontainers.image.revision"),
    labels.get("org.opencontainers.image.version")) != (
        sys.argv[1], "linux", "arm64", sys.argv[2], "0.0.0+6b2289e"):
    raise SystemExit("Expected the local Linux arm64 runtime for Carmack " + sys.argv[2])
' "$id" "$rev"
docker run --rm -i --pull=never --network none --entrypoint python "$id" -I - < tools/carmack/check_image.py >&2
if [[ ! $PWD =~ ^[a-zA-Z0-9/_.-]+$ ]]; then
    echo "Use a checkout path containing only letters, digits, slashes, dots, underscores and hyphens" >&2
    exit 1
fi
mkdir -p work
tmp=$(mktemp -d "$PWD/work/carmack.XXXXXXXX")
cp -R tools/carmack/guard "$tmp/"
tag="jacquard-carmack:${id#sha256:}"
docker tag "$id" "$tag"
printf '%s\n' "$id" > "$tmp/image"
cat > "$tmp/check.config" <<CFG
process {
    withName: 'CARMACK_(EXTRACTBARCODES|EXTRACTUMIS|ASSIGNTARGETS|PREPAREREADS)' {
        container = '$tag'
        beforeScript = 'test "\$(docker image ls --no-trunc --quiet $tag)" = "$id"'
        containerOptions = '--pull=never --user $(id -u):$(id -g) -e XDG_CACHE_HOME=/tmp/cache -e MPLCONFIGDIR=/tmp/mpl --mount type=bind,src=$tmp/guard,dst=/opt/check,readonly --mount type=bind,src=$tmp/guard/carmack,dst=/opt/conda/bin/carmack,readonly'
    }
}
CFG
python3 tools/carmack/compare.py "$tmp" "$tag" >&2
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
mv "$tmp/check.config" "$tmp/verified.config"
printf '%s/verified.config\n' "$tmp"
