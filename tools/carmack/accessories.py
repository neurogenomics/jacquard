"""Exercise both other Carmack-backed modules on the published releases."""

import csv
import hashlib
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

CHEMISTRY = "carmack_custom_seq_1_0"
SAM = Path("tests/data/sctip_qname_tagged.sam")
OUTPUTS = {"CHEMISTRYADAPTERS": CHEMISTRY + ".adapters.fasta", "TAGQNAME": "sample.bam"}
FLOW = """
include { CHEMISTRYADAPTERS } from '../../modules/local/chemistryadapters'
include { TAGQNAME } from '../../modules/local/tagqname'
workflow {
    CHEMISTRYADAPTERS(params.chemistry)
    TAGQNAME(channel.of(tuple([id: 'sample'], file(params.sam, checkIfExists: true))))
}
"""


def check_tags(records, observed):
    expected = []
    for line in records:
        name, body = line.split("\t", 1)
        read, *fields = name.split("|")
        tags = dict(field.split("=", 1) for field in fields)
        expected.append(f"{read}\t{body}\tCB:Z:{tags['CB']}\tUB:Z:{tags['UR']}")
    if not expected or expected != observed:
        raise ValueError("Tagged records differ from the ordered SAM, CB or UB")


def check_fasta(sequences, text):
    expected = []
    for name, sequence in sequences.items():
        if not sequence or set(sequence) - set("ACGT"):
            raise ValueError("Invalid declared sequence")
        reverse = sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        expected.extend([f">{name}", sequence, f">{name}_rc", reverse])
    if not expected or text.splitlines() != expected:
        raise ValueError("Adapter FASTA differs from the chemistry")


def inspect_outputs():
    import pysam
    from carmack.chemistry.chemistry_factory import ChemistryFactory

    chemistry = ChemistryFactory.get_chemistry(CHEMISTRY)
    check_fasta(chemistry.read_structure.get_known_sequences(), Path("/adapters.fasta").read_text())
    lines = Path("/input.sam").read_text().splitlines(keepends=True)
    with pysam.AlignmentFile("/result.bam", "rb") as bam:
        if bam.text != "".join(line for line in lines if line.startswith("@")):
            raise ValueError("Changed BAM header")
        check_tags([line.rstrip("\r\n") for line in lines if not line.startswith("@")], [read.to_string() for read in bam])


def verify_task(row, image, versions):
    name = row["name"].split()[0]
    version = image.version if name == "CHEMISTRYADAPTERS" else "0.24.1"
    if (row["container"], row["cpus"], row["status"], row["exit"], versions) != (image.tag, "2", "COMPLETED", "0", [version]):
        raise ValueError(f"Unexpected image, resources, status or version for {name}")


def collect(trace, image):
    import published

    tasks, products = {}, {}
    with trace.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["name"].split()[0]
            if name not in OUTPUTS or name in tasks:
                raise ValueError(f"Unexpected helper task {name}")
            folder = Path(row["workdir"])
            versions = published.VERSION.findall((folder / ".command.env").read_text())
            verify_task(row, image, versions)
            path = folder / OUTPUTS[name]
            if path.is_symlink() or list(folder.glob("*" + path.suffix)) != [path]:
                raise ValueError(f"Unexpected outputs for {name}")
            products[name] = path
            files = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()}
            tasks[name] = {"files": files, "ms": int(row["realtime"]), "rss": row["peak_rss"], "version": versions[0]}
    if tasks.keys() != OUTPUTS.keys():
        raise ValueError("Missing helper task")
    args = [
        "docker",
        "run",
        "--rm",
        "--pull=never",
        "--platform=linux/amd64",
        "--network=none",
        "--read-only",
        "-i",
        "--user",
        f"{os.getuid()}:{os.getgid()}",
    ]
    for path, target in [(SAM.resolve(), "input.sam"), (products["TAGQNAME"], "result.bam"), (products["CHEMISTRYADAPTERS"], "adapters.fasta")]:
        args.extend(["--mount", f"type=bind,src={path},dst=/{target},readonly"])
    subprocess.run([*args, "--entrypoint", "python", image.tag, "-I", "-B", "-"], input=Path(__file__).read_bytes(), check=True)
    return tasks


def run(root, mode, image):
    import published

    image.verify()
    config, trace = root / f"{mode}.config", root / f"{mode}.tsv"
    config.write_text(published.settings(image, None).replace("CARMACK_.*", "CHEMISTRYADAPTERS|TAGQNAME"))
    args = ["nextflow", "-C", str(config), "run", str(root / "helpers.nf"), "-work-dir", str(root / mode), "-with-trace", str(trace)]
    start = time.perf_counter()
    subprocess.run([*args, "--chemistry", CHEMISTRY, "--sam", str(SAM.resolve())], check=True, stdout=sys.stderr)
    elapsed = time.perf_counter() - start
    tasks = collect(trace, image)
    image.verify()
    return {"run": mode, "revision": image.revision, "seconds": elapsed, "tasks": tasks}


def benchmark(root, old, new):
    """Compare helper output bytes as well as checking the decoded records."""
    import published

    (root / "helpers.nf").write_text(FLOW)
    (root / "bin").mkdir()
    for script in ("chemistry_adapter_fasta.py", "tag_qname_to_bam.py"):
        shutil.copy2(Path("bin") / script, root / "bin")
    runs = []
    for mode, image in (("A1", old), ("B1", new), ("B2", new), ("A2", old)):
        row = run(root, "helpers" + mode, image)
        runs.append(row)
        if published.differences(runs[0]["tasks"], row["tasks"]):
            raise ValueError(f"Changed helper products in {mode}")
    return runs


if __name__ == "__main__":
    inspect_outputs()
