#!/usr/bin/env bash
# Run after a successful comparison, using its verified config and adjacent receipts.
set -euo pipefail
dir=$(dirname "${1:?Supply the verified config}")
cd "$(dirname "$0")/../.."
id=$(cat "$dir/image")
tag="jacquard-carmack:${id#sha256:}"
if tools/carmack/compare-docker.sh "$tag" >"$dir/rejected" 2>"$dir/rejected.log"; then
    echo "Accepted an image tag instead of an ID" >&2
    exit 1
fi
test ! -s "$dir/rejected"
grep -q 'full local image ID' "$dir/rejected.log"

# Simulate a different executable under the same path without modifying the image.
if docker run --rm -i --pull=never --network none --entrypoint python \
    --mount "type=bind,src=$PWD/tools/carmack/guard/native,dst=/usr/local/bin/carmack-blood,readonly" \
    "$id" -I - < tools/carmack/check_image.py >"$dir/replaced.log" 2>&1; then
    echo "Accepted a different executable" >&2
    exit 1
fi
grep -q 'Unexpected Carmack executable' "$dir/replaced.log"

# Test a substituted lookup table in a separate read-only mount.
table=$(docker run --rm --network none --pull=never --entrypoint python "$id" -I -c \
    'import carmack, pathlib; print(next(pathlib.Path(carmack.__file__).parent.rglob("*.tsv")))')
if docker run --rm -i --pull=never --network none --entrypoint python \
    --mount "type=bind,src=$dir/image,dst=$table,readonly" \
    "$id" -I - < tools/carmack/check_image.py >"$dir/table.log" 2>&1; then
    echo "Accepted a different lookup table" >&2
    exit 1
fi
grep -q 'Unexpected installed Python sources or lookup tables' "$dir/table.log"

# Equal Python outputs alone must not qualify a run as native.
cd tools/carmack
python3 - "$dir/python.tsv" "$tag" <<'PY'
import sys
from pathlib import Path
from compare import collect

try:
    collect(Path(sys.argv[1]), sys.argv[2], True)
except SystemExit as exc:
    if not str(exc).startswith("Missing successful native execution"):
        raise
else:
    raise SystemExit("Accepted a Python-only run as native")
PY
