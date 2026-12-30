"""Exercise the actual four modules on the same public pair with and without native routes."""

import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROUTES = {
    "CARMACK_EXTRACTBARCODES": "extract-barcodes",
    "CARMACK_EXTRACTUMIS": "extract-umis",
    "CARMACK_ASSIGNTARGETS": "assign-targets",
    "CARMACK_PREPAREREADS": "prepare-reads",
}
FLOW = """
include { CARMACK_EXTRACTBARCODES } from '../../modules/local/carmack/extractbarcodes'
include { CARMACK_EXTRACTUMIS } from '../../modules/local/carmack/extractumis'
include { CARMACK_ASSIGNTARGETS } from '../../modules/local/carmack/assigntargets'
include { CARMACK_PREPAREREADS } from '../../modules/local/carmack/preparereads'

workflow {
    chemistry = 'carmack_custom_seq_1_0'
    first = file(params.first, checkIfExists: true)
    second = file(params.second, checkIfExists: true)
    CARMACK_EXTRACTBARCODES(channel.of(tuple([id: 'sample'], first)), chemistry)
    CARMACK_EXTRACTUMIS(CARMACK_EXTRACTBARCODES.out.reads, chemistry)
    CARMACK_ASSIGNTARGETS(CARMACK_EXTRACTUMIS.out.reads, chemistry)
    CARMACK_PREPAREREADS(CARMACK_ASSIGNTARGETS.out.reads.map { meta, idx -> tuple(meta, idx, second) }, chemistry)
}
"""
TRACE = """process.cpus=2
trace.raw=false
trace.fields='task_id,hash,name,status,container,exit,submit,start,complete,duration,realtime,%cpu,cpus,peak_rss,workdir'
"""
COMMON = """
docker.enabled=true
docker.registry='quay.io'
docker.runOptions='--network none -e MPLBACKEND=Agg -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=0'
""" + TRACE


def digest(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    elif path.suffix == ".json":
        data = json.dumps(json.loads(data), sort_keys=True).encode()
    elif path.suffix == ".txt":
        data = b"".join(line for line in data.splitlines(True) if not line.startswith(b"# Report generated at:"))
    return hashlib.sha256(data).hexdigest()


def collect(trace, tag, native):
    outputs = {}
    remaining = ROUTES.copy()
    with trace.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            command = remaining.pop(row["name"].split()[0])
            if (row["status"], row["exit"], row["container"]) != ("COMPLETED", "0", tag):
                raise SystemExit(f"Unexpected task result for {command}")
            folder = Path(row["workdir"])
            receipt = folder / ".carmack-executed"
            if native:
                if not receipt.is_file() or receipt.read_text() != command + "\n":
                    raise SystemExit(f"Missing successful native execution for {command}")
            elif receipt.exists():
                raise SystemExit("Unexpected native command in Python control")
            for path in folder.rglob("sample.*"):
                if path.is_symlink() or not path.is_file():
                    continue
                if path.name in outputs:
                    raise SystemExit(f"Duplicate output {path.name}")
                outputs[path.name] = digest(path)
    if remaining or len(outputs) != 32:
        raise SystemExit("Expected four tasks and 32 outputs")
    return outputs


def compare(root, tag, platform):
    def settings(mode):
        extra = "includeConfig 'check.config'\n"
        if mode == "python":
            disabled = " ".join(f"-e CARMACK_NATIVE_{name}=0" for name in ("BIN", "UMI_BIN", "TARGET_BIN", "PREPARE_BIN"))
            extra = f"process {{\nwithName: 'CARMACK_.*' {{\ncontainer='{tag}'\ncontainerOptions='--pull=never --platform={platform} --user {os.getuid()}:{os.getgid()} -e XDG_CACHE_HOME=/tmp/cache -e MPLCONFIGDIR=/tmp/mpl {disabled}'\n}}\n}}\n"
        return COMMON + extra

    run_pair(root, tag, settings)


def run_pair(root, tag, settings, *, abba=False):
    with Path("tests/data/samplesheet_test.csv").open() as handle:
        pair = next(csv.DictReader(handle))
    flow = root / "main.nf"
    flow.write_text(FLOW)
    results = []
    timings = []
    passes = ["python", "native"]
    if abba:
        passes += ["native-repeat", "python-repeat"]
    for mode in passes:
        config = root / (mode + ".config")
        trace = root / (mode + ".tsv")
        route = mode.split("-")[0]
        config.write_text(settings(route))
        start = time.perf_counter()
        subprocess.run(
            [
                "nextflow",
                "-C",
                str(config),
                "run",
                str(flow),
                "-work-dir",
                str(root / mode),
                "-with-trace",
                str(trace),
                "--first",
                str(Path(pair["fastq_1"]).resolve()),
                "--second",
                str(Path(pair["fastq_2"]).resolve()),
            ],
            check=True,
            stdout=sys.stderr,
        )
        timings.append((mode, time.perf_counter() - start))
        results.append(collect(trace, tag, route == "native"))
    if any(result != results[0] for result in results[1:]):
        raise SystemExit("Native outputs differ from the Python control")
    print("All four native commands ran and all 32 outputs match", file=sys.stderr)
    return timings


if __name__ == "__main__":
    compare(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
