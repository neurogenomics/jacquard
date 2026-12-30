#!/usr/bin/env bash
# Keep the public source and build files out of the runtime image.
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p work
tmp=$(mktemp -d "$PWD/work/bowtie2.XXXXXXXX")
rev=a1a9401bfc955605feb7f36476fbe59bc6a80487
compiler=gcc:13.3.0@sha256:50e85821c43ea2fd683bf5ae41f5d6981c41bab0641e7640962759291ceb7f78
git init -q "$tmp/git"
git -C "$tmp/git" fetch -q --depth=1 https://github.com/BenLangmead/bowtie2.git "$rev"
test "$(git -C "$tmp/git" rev-parse FETCH_HEAD)" = "$rev"
mkdir "$tmp/src" "$tmp/dist"
git -C "$tmp/git" archive "$rev" | tar -xf - -C "$tmp/src"
docker run --platform linux/amd64 --network none --rm --user "$(id -u):$(id -g)" \
    -v "$tmp/src:/src" -v "$tmp/dist:/dist" -w /src "$compiler" bash -ec '
    export LDFLAGS=-static
    make -j2 bowtie2-align-s bowtie2-align-s-v256 bowtie2-align-l bowtie2-align-l-v256
    strip bowtie2-align-{s,l}{,-v256}
    cp bowtie2 bowtie2-align-{s,l}{,-v256} /dist/
' >&2
cp tools/bowtie2/{Dockerfile,dispatch} "$tmp/dist/"
docker build --platform linux/amd64 --network none --iidfile "$tmp/image" "$tmp/dist" >&2
id=$(cat "$tmp/image")
[[ "$id" =~ ^sha256:[0-9a-f]{64}$ ]]
tag="127.0.0.1/jacquard-bowtie2-a1a9401:${id#sha256:}"
docker tag "$id" "$tag"
cat > "$tmp/trial.config" <<CONFIG
process {
    withName: 'BOWTIE2_ALIGN' {
        container = '$tag'
        beforeScript = 'test "\$(docker image ls --no-trunc --quiet $tag)" = "$id"'
        containerOptions = '--pull=never --platform linux/amd64'
    }
}
CONFIG
tools/bowtie2/test-nextflow.sh "$tmp/trial.config" "$tag" >&2
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
printf '%s\n' "$tmp/trial.config"
