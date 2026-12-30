#!/usr/bin/env bash
# Exercise the generated selector with the real process and public test inputs.
set -euo pipefail
config=${1:?Supply the absolute config path from build-docker.sh}
cd "$(dirname "$0")/.."
mkdir -p work
smoke=$(mktemp -d work/resync.XXXXXXXX)
mkdir "$smoke/bin"
cp bin/resync_barcodes.py "$smoke/bin/"
cat > "$smoke/main.nf" <<'NF'
include { RESYNCBARCODES } from '../../modules/local/resyncbarcodes/main'
workflow {
    def reads = file("${params.data}/scrna_trimmed_r1.fastq.gz", checkIfExists: true)
    def barcodes = file("${params.data}/scrna_barcodes.fastq.gz", checkIfExists: true)
    RESYNCBARCODES(channel.of(tuple([id: 'check'], reads, barcodes)))
}
NF
echo "docker.registry = 'quay.io'" > "$smoke/registry.config"
nextflow -C "$smoke/registry.config,$config" run "$smoke/main.nf" -with-docker -work-dir "$smoke/work" --data "$PWD/tests/data"
python3 bin/resync_barcodes.py --reads tests/data/scrna_trimmed_r1.fastq.gz \
    --barcodes tests/data/scrna_barcodes.fastq.gz --output "$smoke/expected.gz"
# The Python writer includes the output filename. The native writer uses gzip -n.
# Check both the uncompressed payload and this independent sign of native execution.
python3 - "$smoke" <<'PY'
import gzip
import sys
from pathlib import Path

root = Path(sys.argv[1])
actual, = (root / "work").glob("*/*/check.resynced.barcodes.fastq.gz")
with actual.open("rb") as stream:
    if stream.read(4) != b"\x1f\x8b\x08\x00":
        raise SystemExit("Expected a gzip stream without the Python output filename")
with gzip.open(actual) as observed, gzip.open(root / "expected.gz") as reference:
    if observed.read() != reference.read():
        raise SystemExit("The selected barcode records differ")
PY
