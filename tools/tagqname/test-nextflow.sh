#!/usr/bin/env bash
# Keep the image, Python script, HTSlib and CPU allocation identical in both runs.
set -euo pipefail
config=${1:?Supply the absolute path to the generated config}
cd "$(dirname "$0")/../.."
id=$(cat "$(dirname "$config")/image")
[[ "$id" =~ ^sha256:[0-9a-f]{64}$ ]]
tag="127.0.0.1/jacquard-tagqname:${id#sha256:}"
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
root=$(mktemp -d "$PWD/work/tag-smoke.XXXXXXXX")
mkdir "$root/bin"
cp bin/tag_qname_to_bam.py "$root/bin/"
fixture=(docker run --rm --pull=never --network none --user "$(id -u):$(id -g)"
    -v "$PWD/tools/tagqname/smoke.py:/smoke.py:ro" -v "$root:/test" -w /test "$id" python3 /smoke.py)
"${fixture[@]}" generate
cd "$root"
cat > main.nf <<'NF'
include { TAGQNAME } from '../../modules/local/tagqname/main'
workflow {
    TAGQNAME(channel.of(tuple([id: 'check'], file("${projectDir}/input.bam", checkIfExists: true))))
}
NF
cat > common.config <<'CONFIG'
docker.enabled = true
docker.registry = 'quay.io'
docker.runOptions = '--network none'
process.cpus = 2
CONFIG
cat > python.config <<CONFIG
process {
    withName: 'TAGQNAME' {
        container = '$tag'
        beforeScript = 'test "\$(docker image ls --no-trunc --quiet $tag)" = "$id"'
        containerOptions = '--pull=never'
    }
}
CONFIG
nextflow -C "$root/common.config,$root/python.config" run main.nf -work-dir "$root/python"
nextflow -C "$root/common.config,$config" run main.nf -work-dir "$root/native"
"${fixture[@]}" verify
test "$(docker image ls --no-trunc --quiet "$tag")" = "$id"
