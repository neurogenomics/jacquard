#!/usr/bin/env bash
# Print only the config that passed the complete comparison.
set -euo pipefail
cd "$(dirname "$0")/../.."
id=${1:?Supply a trusted local Carmack image ID, including sha256:}
if [[ ! "$id" =~ ^sha256:[0-9a-f]{64}$ ]]; then
    echo "A full local image ID is required" >&2
    exit 1
fi
rev=c961b797978db4fc3d0c6e9d858dcd63b0403960
platform=$(docker image inspect "$id" | python3 -c '
import json, sys
image, = json.load(sys.stdin)
labels = image["Config"]["Labels"] or {}
platform = image["Os"] + "/" + image["Architecture"]
if platform not in ("linux/arm64", "linux/amd64"):
    raise SystemExit("Unsupported local Carmack platform: " + platform)
if (image["Id"],
    labels.get("org.opencontainers.image.revision"),
    labels.get("org.opencontainers.image.version")) != (
        sys.argv[1], sys.argv[2], "0.0.0+" + sys.argv[2][:7]):
    raise SystemExit("Expected the local Linux runtime for Carmack " + sys.argv[2])
print(platform)
' "$id" "$rev")
if [[ $# -gt 2 || ${2-$platform} != "$platform" ]]; then
    echo "Requested platform differs from local Carmack image platform $platform" >&2
    exit 1
fi
docker run --rm -i --pull=never --platform="$platform" --network none --entrypoint python "$id" -I - "$platform" < tools/carmack/check_image.py >&2
if [[ ! $PWD =~ ^[a-zA-Z0-9/_.-]+$ ]]; then
    echo "Use a checkout path containing only letters, digits, slashes, dots, underscores and hyphens" >&2
    exit 1
fi
mkdir -p work
tmp=$(mktemp -d "$PWD/work/carmack.XXXXXXXX")
cp -R tools/carmack/guard "$tmp/"
# A registry-qualified name keeps Nextflow from prepending Jacquard's default registry.
tag="127.0.0.1/jacquard-carmack:${id#sha256:}"
docker tag "$id" "$tag"
printf '%s\n' "$id" > "$tmp/image"
printf '%s\n' "$platform" > "$tmp/platform"
cat > "$tmp/check.config" <<CFG
process {
    withName: 'CARMACK_(EXTRACTBARCODES|EXTRACTUMIS|ASSIGNTARGETS|PREPAREREADS)' {
        container = '$tag'
        beforeScript = 'test "\$(docker image ls --no-trunc --quiet $tag)" = "$id"'
        containerOptions = '--pull=never --platform=$platform --user $(id -u):$(id -g) -e XDG_CACHE_HOME=/tmp/cache -e MPLCONFIGDIR=/tmp/mpl --mount type=bind,src=$tmp/guard,dst=/opt/check,readonly --mount type=bind,src=$tmp/guard/carmack,dst=/opt/conda/bin/carmack,readonly'
    }
}
CFG
python3 tools/carmack/compare.py "$tmp" "$tag" "$platform" >&2
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
mv "$tmp/check.config" "$tmp/verified.config"
printf '%s/verified.config\n' "$tmp"
