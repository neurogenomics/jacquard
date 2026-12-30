#!/usr/bin/env bash
# Check the workflow command in the built image, including its gzip subprocesses.
set -euo pipefail
cd "$(dirname "$0")/.."
image=${1:?Supply the image built by build-docker.sh}
docker run --rm --pull=never --network none --cpus=1 --user "$(id -u):$(id -g)" \
    -v "$PWD/bin/resync_barcodes.py:/usr/local/bin/resync_barcodes.py:ro" \
    -v "$PWD/tests/data:/fixtures:ro" "$image" bash -euo pipefail -c '
    ps --version >/dev/null
    reads=/fixtures/scrna_trimmed_r1.fastq.gz
    barcodes=/fixtures/scrna_barcodes.fastq.gz
    resync_barcodes.py --reads "$reads" --barcodes "$barcodes" --output /tmp/ref.gz
    resync_barcodes.py --reads "$reads" --barcodes "$barcodes" --output /tmp/result.gz --native /usr/local/bin/resync
    gzip -dc /tmp/ref.gz >/tmp/expected
    gzip -dc /tmp/result.gz | cmp /tmp/expected -
    test -s /tmp/expected
    if resync_barcodes.py --reads "$reads" --barcodes /fixtures/scrna_barcodes_truncated.fastq.gz \
        --output /tmp/result.gz --native /usr/local/bin/resync 2>/tmp/error; then
        echo "Accepted incomplete barcode input" >&2
        exit 1
    fi
    grep -q "Missing barcode" /tmp/error
    gzip -dc /tmp/result.gz | cmp /tmp/expected -
'
