"""Compare two published Linux amd64 builds and optionally a verified native build."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import accessories
from compare import COMMON, FLOW, ROUTES, digest
from export_receipts import REVISION

LINEAR = "CARMACK_LINEARDEDUP"
LAYOUT = "sample.none.barcodes.json"
COUNTS = dict(zip(ROUTES, (10, 5, 7, 9), strict=True))
COUNTS[LINEAR] = 6
BAM = Path("tests/data/linear_dedup_fixture.bam")
VERSION = re.compile(r"^nxf_out_eval_\d+(?:_\d+)?=(.+)$", re.MULTILINE)
CLOCK = re.compile(rb"# Report generated at: [0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} UTC")
LINEAR_FLOW = """
include { CARMACK_LINEARDEDUP } from '../../modules/local/carmack/lineardedup'
workflow {
    bam = file(params.bam, checkIfExists: true)
    bai = file(params.bai, checkIfExists: true)
    CARMACK_LINEARDEDUP(channel.of(tuple([id: 'sample'], bam, bai)))
}
"""


@dataclass(frozen=True)
class Image:
    revision: str
    tag: str
    identity: str
    native: bool = False

    @property
    def version(self):
        return "0.0.0+" + self.revision[:7]

    def verify(self):
        value = subprocess.check_output(["docker", "image", "inspect", self.tag], text=True)
        (image,) = json.loads(value)
        actual = (
            image["Os"],
            image["Architecture"],
            image["Id"],
            image["Config"]["Labels"]["org.opencontainers.image.revision"],
        )
        if actual != ("linux", "amd64", self.identity, self.revision):
            raise ValueError(f"Image does not match {self.revision}")


def published(pull):
    images = []
    with Path(__file__).with_name("published.csv").open() as handle:
        for row in csv.DictReader(handle):
            tag = "ghcr.io/neurogenomics/carmack@" + row["manifest"]
            if not re.fullmatch(r"sha256:[0-9a-f]{64}", row["manifest"]):
                raise ValueError("Expected immutable manifest")
            if pull:
                subprocess.run(["docker", "pull", "--platform=linux/amd64", tag], check=True, stdout=sys.stderr)
            image = Image(row["revision"], tag, row["config"])
            image.verify()
            images.append(image)
    old, new = images
    if old.identity == new.identity:
        raise ValueError("Expected different releases")
    return old, new


def product(path, version):
    if not path.name.endswith("_stats.txt"):
        return hashlib.sha256(path.read_bytes()).hexdigest() if path.suffix == ".txt" else digest(path)
    lines = path.read_bytes().splitlines(keepends=True)
    if len(lines) < 3 or lines[0].rstrip() != f"# Carmack version: {version}".encode() or not CLOCK.fullmatch(lines[1].rstrip()):
        raise ValueError(f"Invalid version or clock in {path.name}")
    return hashlib.sha256(b"".join(lines[2:])).hexdigest()


def layout_check(folder):
    layout = json.loads((folder / LAYOUT).read_bytes())
    parts = layout["components"]
    if layout["chemistry"] != "carmack_custom_seq_1_0" or len(parts) < 2:
        raise ValueError("Unexpected chemistry or missing components")
    offset = 0
    for i, part in enumerate(parts):
        kind = "UMI" if i == len(parts) - 1 else "BARCODE"
        if part["type"] != kind or part["start"] != offset or type(part["length"]) is not int or part["length"] <= 0:
            raise ValueError("Unexpected component or offset")
        offset += part["length"]
    boundary = parts[-1]["start"]
    if (
        layout["cell_barcode"] != {"start": 0, "length": boundary}
        or layout["umi"] != {"start": boundary, "length": offset - boundary}
        or layout["length"] != offset
    ):
        raise ValueError("Layout spans differ from components")

    # The fixture's upstream annotation records the component values in read order.
    names = [part["name"].encode() for part in parts]
    annotations = {}
    with gzip.open(folder / "sample.r1_tgidx.fastq.gz") as source:
        for header in source:
            key, *tokens = header.split()
            values = [token.split(b"=", 1) for token in tokens if b"=" in token]
            if key in annotations:
                raise ValueError("Duplicate fixture identifier")
            annotations[key] = [(k, v) for k, v in values if k in names]
            for _ in range(3):
                if not source.readline():
                    raise ValueError("Truncated annotations")
    count = 0
    with gzip.open(folder / "scrna/sample.none.barcodes.fastq.gz") as handle:
        for header in handle:
            seq, plus, quality = (handle.readline().rstrip(b"\r\n") for _ in range(3))
            if not header.startswith(b"@") or not plus.startswith(b"+") or len(seq) != offset or len(quality) != offset:
                raise ValueError("Layout does not describe the barcode stream")
            fields = annotations.pop(header.split()[0], [])
            if (
                [k for k, v in fields] != names
                or [len(v) for k, v in fields] != [c["length"] for c in parts]
                or b"".join(v for k, v in fields) != seq
            ):
                raise ValueError("Layout disagrees with upstream read annotations")
            count += 1
    if not count:
        raise ValueError("Empty barcode stream")


def check_linear(folder, image):
    subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--pull=never",
            "--network=none",
            "--read-only",
            "--platform=linux/amd64",
            "--user",
            f"{os.getuid()}:{os.getgid()}",
            "-i",
            "--mount",
            f"type=bind,src={folder},dst=/result,readonly",
            "--entrypoint",
            "python",
            image.tag,
            "-I",
            "-B",
            "-",
        ],
        input=Path(__file__).with_name("check_linear.py").read_bytes(),
        check=True,
    )


def collect(trace, image, *, linear, layout):
    expected = {LINEAR} if linear else set(ROUTES)
    result = {}
    with trace.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["name"].split()[0]
            if name not in expected or (row["status"], row["exit"], row["container"]) != ("COMPLETED", "0", image.tag):
                raise ValueError(f"Unexpected task or image for {name}")
            expected.remove(name)
            folder = Path(row["workdir"])
            if VERSION.findall((folder / ".command.env").read_text()) != [image.version]:
                raise ValueError(f"Incorrect CLI version for {name}")
            receipt = folder / ".carmack-executed"
            if row["cpus"] != "2":
                raise ValueError("Unexpected CPU allocation")
            if image.native:
                if receipt.is_symlink() or receipt.read_text() != ROUTES[name] + "\n":
                    raise ValueError(f"Wrong receipt for {name}")
            elif receipt.exists():
                raise ValueError("Native receipt in published control")
            files = {}
            for path in sorted(folder.rglob("sample.*")):
                if path.is_file() and not path.is_symlink():
                    files[str(path.relative_to(folder))] = product(path, image.version)
            extra = name == "CARMACK_PREPAREREADS" and layout
            if (LAYOUT in files) != extra or len(files) != COUNTS[name] + int(extra):
                raise ValueError(f"Unexpected product set for {name}: {sorted(files)}")
            if extra:
                layout_check(folder)
            if linear:
                check_linear(folder, image)
            if not any(key.endswith("_stats.txt") for key in files):
                raise ValueError(f"No statistics for {name}")
            result[name] = {"files": files, "ms": int(row["realtime"]), "rss": row["peak_rss"]}
    if expected:
        raise ValueError(f"Missing task(s) {sorted(expected)}")
    return result


def differences(reference, observed, *, additional_layout=False):
    if set(reference) != set(observed):
        raise ValueError("Different task sets")
    changed = []
    for name in reference:
        left = reference[name]["files"]
        right = observed[name]["files"].copy()
        if additional_layout and name == "CARMACK_PREPAREREADS":
            if LAYOUT in left:
                raise ValueError("Unexpected layout in older release")
            right.pop(LAYOUT)
        for key in left.keys() | right.keys():
            if left.get(key) != right.get(key):
                changed.append((name, key))
    return sorted(changed)


def settings(image, native_config):
    base = COMMON.replace("trace.raw=false", "trace.raw=true")
    base = base.replace("--network none", "--network none --cpus=2")
    if image.native:
        return f"includeConfig '{native_config}'\n" + base
    return base + f"""
process {{
    withName: 'CARMACK_.*' {{
        container = '{image.tag}'
        containerOptions = '--pull=never --platform=linux/amd64 --user {os.getuid()}:{os.getgid()} -e XDG_CACHE_HOME=/tmp/cache -e MPLCONFIGDIR=/tmp/mpl'
    }}
}}
"""


def run(root, mode, image, native_config, linear, layout):
    image.verify()
    config = root / f"{mode}.config"
    trace = root / f"{mode}.tsv"
    config.write_text(settings(image, native_config))
    flow = root / "main.nf"
    flow.write_text(LINEAR_FLOW if linear else FLOW)
    if linear:
        args = ["--bam", str(BAM.resolve()), "--bai", str(BAM.resolve()) + ".bai"]
    else:
        with Path("tests/data/samplesheet_test.csv").open() as handle:
            pair = next(csv.DictReader(handle))
        args = ["--first", str(Path(pair["fastq_1"]).resolve()), "--second", str(Path(pair["fastq_2"]).resolve())]
    start = time.perf_counter()
    subprocess.run(
        ["nextflow", "-C", str(config), "run", str(flow), "-work-dir", str(root / mode), "-with-trace", str(trace), *args],
        stdout=sys.stderr,
        check=True,
    )
    seconds = time.perf_counter() - start
    tasks = collect(trace, image, linear=linear, layout=layout)
    image.verify()
    return {"run": mode, "revision": image.revision, "seconds": seconds, "tasks": tasks}


def benchmark(root, name, first, second, native_config=None, *, linear=False):
    extra = not linear and not second.native
    runs = []
    for mode, image in (("A1", first), ("B1", second), ("B2", second), ("A2", first)):
        row = run(root, name + mode, image, native_config, linear, image == second or second.native)
        runs.append(row)
        changed = differences(runs[0]["tasks"], row["tasks"], additional_layout=extra and image == second)
        if mode == "B2":
            changed.extend(differences(runs[1]["tasks"], row["tasks"]))
        if changed:
            raise ValueError(f"{name} {mode} changed products: {changed}")
        print("Verified pass", row["run"], file=sys.stderr)
    return runs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pull", action="store_true", help="pull both immutable manifests first")
    parser.add_argument("--native-config", type=Path, help="local verified amd64 config from compare-docker.sh")
    opts = parser.parse_args()
    Path("work").mkdir(exist_ok=True)
    root = Path(tempfile.mkdtemp(dir="work", prefix="published.")).resolve()
    print("Working directory", root, file=sys.stderr)
    if not re.fullmatch("[a-zA-Z0-9/_.-]+", str(root)):
        raise ValueError("Unsupported checkout path")
    old, new = published(opts.pull)
    results = {"linear": benchmark(root, "linear", old, new, linear=True), "prepare": benchmark(root, "prepare", old, new)}
    if opts.native_config:
        config = opts.native_config.resolve(strict=True)
        folder = config.parent
        if config.name != "verified.config" or not re.fullmatch("[a-zA-Z0-9/_.-]+", str(config)):
            raise ValueError("Expected the verified local comparison config")
        identity = (folder / "image").read_text().strip()
        tag = "127.0.0.1/jacquard-carmack:" + identity.removeprefix("sha256:")
        native = Image(REVISION, tag, identity, True)
        results["native"] = benchmark(root, "native", new, native, config)
        if differences(results["prepare"][1]["tasks"], results["native"][0]["tasks"]):
            raise ValueError("Published control changed between blocks")
    results["helpers"] = accessories.benchmark(root, old, new)
    (root / "measurements.json").write_text(json.dumps(results, indent=2))
    for key, group in results.items():
        for row in group:
            metrics = {name: [t["ms"], t["rss"], len(t["files"])] for name, t in row["tasks"].items()}
            print("VERIFIED", key, row["run"], f'{row["seconds"]:.6f}', json.dumps(metrics, sort_keys=True))


if __name__ == "__main__":
    main()
