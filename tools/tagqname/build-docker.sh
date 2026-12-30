#!/usr/bin/env bash
# Publish the local selector only after exercising the real TAGQNAME module.
set -euo pipefail
cd "$(dirname "$0")/../.."
if [[ $# -gt 1 || ! $PWD =~ ^[a-zA-Z0-9/_.-]+$ ]]; then
    echo 'Use a simple checkout path and at most one local runtime image ID' >&2
    exit 1
fi
mkdir -p work
tmp=$(mktemp -d "$PWD/work/tagqname.XXXXXXXX")
base=standalone
if [[ $# == 1 ]]; then
    # Inherit the workflow runtime's exact HTSlib and compression libraries.
    [[ "$1" =~ ^sha256:[0-9a-f]{64}$ ]]
    test "$(docker image inspect --format '{{.Id}}' "$1")" = "$1"
    base="127.0.0.1/jacquard-tagqname-base:${1#sha256:}"
    docker tag "$1" "$base"
fi
docker build --iidfile "$tmp/image" --build-arg "RUNTIME=$base" tools/tagqname >&2
id=$(cat "$tmp/image")
[[ "$id" =~ ^sha256:[0-9a-f]{64}$ ]]
tag="127.0.0.1/jacquard-tagqname:${id#sha256:}"
if [[ $# == 1 ]]; then
    test "$(docker image inspect --format '{{.Id}}' "$base")" = "$1"
    docker image inspect "$1" "$id" | python3 -c '
import json, sys
base, result = json.load(sys.stdin)
if (base["RootFS"]["Layers"] != result["RootFS"]["Layers"][:-1]
        or base["Architecture"] != result["Architecture"]):
    raise SystemExit("Unexpected image parent or architecture")
'
fi
docker tag "$id" "$tag"
cat > "$tmp/trial.config" <<CONFIG
process {
    withName: 'TAGQNAME' {
        container = '$tag'
        beforeScript = 'test "\$(docker image ls --no-trunc --quiet $tag)" = "$id"'
        containerOptions = '--pull=never'
        ext.args = '--native /usr/local/bin/retag'
    }
}
CONFIG
tools/tagqname/test-nextflow.sh "$tmp/trial.config" >&2
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
mv "$tmp/trial.config" "$tmp/verified.config"
printf '%s/verified.config\n' "$tmp"
