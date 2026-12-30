"""Verify a trusted local SIF, run a paired comparison and export Apptainer receipts."""

import argparse
import hashlib
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from compare import TRACE, run_pair
from export_receipts import (
    INPUT_ERRORS,
    InvalidReceipt,
    publish,
    read,
    require,
    task_files,
    trace_command,
    verified_rows,
)

HERE = Path(__file__).resolve().parent
COMMON = "apptainer.enabled=true\napptainer.autoMounts=true\napptainer.registry='quay.io'\n" + TRACE
OPTIONS = "--cleanenv --env MPLBACKEND=Agg,OPENBLAS_NUM_THREADS=1,PYTHONHASHSEED=0,XDG_CACHE_HOME=/tmp/cache,MPLCONFIGDIR=/tmp/mpl"
DISABLE = ",".join("CARMACK_NATIVE_" + suffix + "=0" for suffix in ("BIN", "UMI_BIN", "TARGET_BIN", "PREPARE_BIN"))


def safe_path(path):
    require(re.fullmatch(r"/[a-zA-Z0-9/_.-]+", str(path)), "Unsupported path for comparison")


def check_sif(image, digest):
    safe_path(image)
    require(re.fullmatch("[a-f0-9]{64}", digest), "Supply the expected lowercase SHA-256")
    require(image.suffix == ".sif" and image.is_file() and image.resolve() == image, "Expected a regular absolute SIF path")
    actual = hashlib.sha256()
    with image.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            actual.update(block)
    require(actual.hexdigest() == digest, "SIF digest mismatch")


def worker_check(image, digest, guard):
    # Bind the image and both scripts to the comparison even on a different worker.
    files = [(image, digest)]
    for name in ("native", "carmack"):
        source = read(HERE / "guard" / name)
        require(read(guard / name) == source, "Guard changed")
        files.append((guard / name, hashlib.sha256(source).hexdigest()))
    return " && ".join(f'echo "{sha}  {path}" | sha256sum --check --status -' for path, sha in files) + " || exit 1"


def options(guard, native):
    if native:
        return f"{OPTIONS} --bind {guard}:/opt/check:ro --bind {guard}/carmack:/opt/conda/bin/carmack:ro"
    return f"{OPTIONS} --env {DISABLE}"


def overlay(image, guard, check, native):
    return f"""process {{
    withName: 'CARMACK_(EXTRACTBARCODES|EXTRACTUMIS|ASSIGNTARGETS|PREPAREREADS)' {{
        container = 'file://{image}'
        beforeScript = '{check}'
        containerOptions = '{options(guard, native)}'
    }}
}}
"""


def verify_launch(row, root, command, image, guard, check):
    launcher, lines = task_files(row, root, command)
    launches = [line for line in lines if " apptainer exec " in " " + line]
    require(len(launches) == 1 and lines.count(check) == 1, "Missing image check or Apptainer invocation")
    require(any(f"### name: {q}{row['name']}{q}" in lines for q in ("'", '"')), "Unexpected task name")
    args = shlex.split(launches[0].split("apptainer exec ", 1)[1])
    expected = shlex.split(options(guard, True))
    require(args[-4 - len(expected) : -4] == expected, "Unexpected Apptainer guards")
    require(args[-4:-1] == [str(image), "/bin/bash", "-c"], "Unexpected Apptainer image or shell")
    # Nextflow 25 and 26 quote the task directory differently.
    prefix = 'cd "$NXF_TASK_WORKDIR"; ' if args[-1].startswith('cd "') else "cd $NXF_TASK_WORKDIR; "
    require(args[-1].startswith(prefix), "Unexpected task working directory")
    shell = args[-1][len(prefix) :]
    require(
        shell == f"/bin/bash {launcher} nxf_trace"
        or trace_command([str(image), "/bin/bash", "-c", shell], str(image), launcher, lines),
        "Unexpected Apptainer command",
    )


def export(trace, config, root, image, digest):
    check_sif(image, digest)
    guard = config.parent / "guard"
    safe_path(guard)
    require(guard.resolve(strict=True) == guard, "Expected an unlinked guard directory")
    check = worker_check(image, digest, guard)
    require(read(config).decode() == overlay(image, guard, check, True), "Unexpected Apptainer configuration")
    work = root.resolve(strict=True)

    def verify(row, command):
        verify_launch(row, work, command, image, guard, check)

    raw, sha, receipts = verified_rows(trace, str(image), verify)
    return publish(trace, raw, sha, receipts, "jacquard-carmack-sif", {"sif_sha256": digest})


def compare(image, digest):
    check_sif(image, digest)
    require(platform.system() == "Linux" and platform.machine() == "x86_64", "Requires Linux amd64")
    os.chdir(HERE.parent.parent)
    Path("work").mkdir(exist_ok=True)
    work = Path("work").resolve()
    safe_path(work)
    require(work.parent == Path.cwd(), "Keep work in the checkout")
    root = Path(tempfile.mkdtemp(prefix="sif.", dir=work))
    guard = root / "guard"
    shutil.copytree(HERE / "guard", guard)
    check = worker_check(image, digest, guard)
    base = ["apptainer", "exec", "--contain", "--cleanenv"]
    python = [str(image), "/opt/conda/bin/python", "-I", "-"]
    subprocess.run(base + python + ["linux/amd64"], input=read(HERE / "check_image.py"), check=True, stdout=sys.stderr)
    disabled = "import os,sys; sys.exit(any(os.environ.get(k)!=v for k,v in (s.split('=') for s in sys.argv[1:])))"
    subprocess.run(
        base + ["--env", DISABLE] + python + DISABLE.split(","),
        input=disabled.encode(),
        check=True,
        stdout=sys.stderr,
    )
    candidate = root / "check.config"
    candidate.write_text(overlay(image, guard, check, True))

    def settings(mode):
        extra = "includeConfig 'check.config'\n" if mode == "native" else overlay(image, guard, check, False)
        return COMMON + extra

    run_pair(root, str(image), settings)
    count = export(root / "native.tsv", candidate, root / "native", image, digest)
    require(count == 4, "Expected four native command receipts")
    verified = root / "verified.config"
    candidate.rename(verified)
    print(verified)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image", type=Path)
    parser.add_argument("sha256")
    parser.add_argument("--export", nargs=3, type=Path, metavar=("TRACE", "CONFIG", "WORK"))
    args = parser.parse_args()
    try:
        if args.export:
            trace, config, root = args.export
            require(config.name == "verified.config", "Expected verified.config")
            count = export(trace, config, root, args.image, args.sha256)
            print(f"Exported {count} Apptainer receipts beside the trace.")
        else:
            compare(args.image, args.sha256)
    except InvalidReceipt as exc:
        parser.error(str(exc))
    except INPUT_ERRORS:
        parser.error("Could not verify the SIF, task files or comparison")


if __name__ == "__main__":
    main()
