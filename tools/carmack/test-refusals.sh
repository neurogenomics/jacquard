#!/usr/bin/env bash
# Run after a successful comparison, using its verified config and adjacent receipts.
set -euo pipefail
dir=$(dirname "${1:?Supply the verified config}")
cd "$(dirname "$0")/../.."
id=$(cat "$dir/image")
tag="127.0.0.1/jacquard-carmack:${id#sha256:}"
platform=$(cat "$dir/platform")
case "$platform" in
    linux/arm64) other=linux/amd64 ;;
    linux/amd64) other=linux/arm64 ;;
    *) echo "Unexpected platform receipt" >&2; exit 1 ;;
esac
runtime=(docker run --rm -i --platform="$platform" --network none --pull=never --entrypoint python)

if tools/carmack/compare-docker.sh "$tag" >"$dir/rejected" 2>"$dir/rejected.log"; then
    echo "Accepted an image tag instead of an ID" >&2
    exit 1
fi
test ! -s "$dir/rejected"
grep -q 'full local image ID' "$dir/rejected.log"

# Refuse a mismatched request before launching tasks, and check the runtime
# independently of the architecture advertised by the image.
if tools/carmack/compare-docker.sh "$id" "$other" >"$dir/wrong.out" 2>"$dir/wrong.log"; then
    echo "Accepted the wrong image platform" >&2
    exit 1
fi
test ! -s "$dir/wrong.out"
grep -q 'Requested platform differs' "$dir/wrong.log"
if "${runtime[@]}" "$id" -I - "$other" < tools/carmack/check_image.py >"$dir/machine.log" 2>&1; then
    echo "Accepted a mismatched runtime architecture" >&2
    exit 1
fi
grep -q 'runtime architecture differs' "$dir/machine.log"

for route in BIN UMI_BIN TARGET_BIN PREPARE_BIN; do
    if "${runtime[@]}" -e "CARMACK_NATIVE_${route}=0" "$id" -I - "$platform" \
        < tools/carmack/check_image.py >"$dir/route.log" 2>&1; then
        echo "Accepted disabled native route $route" >&2
        exit 1
    fi
    grep -Fxq "Unexpected native route for $route" "$dir/route.log"
done

# Keep the image labels intact but replace the installed package version.
metadata=$("${runtime[@]}" "$id" -I -c '
from importlib.metadata import distribution
d = distribution("carmack")
print(next(d.locate_file(f) for f in d.files if str(f).endswith(".dist-info/METADATA")))
')
printf 'Metadata-Version: 2.1\nName: carmack\nVersion: 0.0.0+6b2289e\n' >"$dir/old.metadata"
if "${runtime[@]}" \
    --mount "type=bind,src=$dir/old.metadata,dst=$metadata,readonly" \
    "$id" -I - "$platform" < tools/carmack/check_image.py >"$dir/version.log" 2>&1; then
    echo "Accepted the previous installed Carmack version" >&2
    exit 1
fi
grep -q 'Unexpected Carmack package version' "$dir/version.log"

# Simulate a different executable under the same path without modifying the image.
if "${runtime[@]}" \
    --mount "type=bind,src=$PWD/tools/carmack/guard/native,dst=/usr/local/bin/carmack-blood,readonly" \
    "$id" -I - "$platform" < tools/carmack/check_image.py >"$dir/replaced.log" 2>&1; then
    echo "Accepted a different executable" >&2
    exit 1
fi
grep -q 'Unexpected Carmack executable' "$dir/replaced.log"

# Test a substituted lookup table in a separate read-only mount.
table=$("${runtime[@]}" "$id" -I -c \
    'import carmack, pathlib; print(next(pathlib.Path(carmack.__file__).parent.rglob("*.tsv")))')
if "${runtime[@]}" \
    --mount "type=bind,src=$dir/image,dst=$table,readonly" \
    "$id" -I - "$platform" < tools/carmack/check_image.py >"$dir/table.log" 2>&1; then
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

python3 -B test_export_receipts.py
scratch=$(mktemp -d "$dir/receipt-check.XXXXXXXX")
cp "$dir/native.tsv" "$scratch/execution_trace_native.txt"
python3 -B export_receipts.py "$scratch/execution_trace_native.txt" "$dir/verified.config" "$dir/native"
if python3 -B export_receipts.py "$dir/python.tsv" "$dir/verified.config" "$dir/python" >"$scratch/control.log" 2>&1; then
    echo "Accepted Python control for native receipt export" >&2
    exit 1
fi
grep -q 'Missing or linked evidence file' "$scratch/control.log"
