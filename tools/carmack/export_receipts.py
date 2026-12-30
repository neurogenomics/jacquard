"""Export native execution evidence for a local, guarded Carmack comparison."""

import argparse
import csv
import hashlib
import io
import json
import os
import re
import shlex
import subprocess
import tempfile
from pathlib import Path

from compare import ROUTES

REVISION = "6b2289efe8cfef2a04a75d07807ac7aca8f816c2"
INPUT_ERRORS = (OSError, ValueError, TypeError, KeyError, csv.Error, subprocess.SubprocessError)
REQUIRED = {"task_id", "hash", "name", "status", "exit", "container", "workdir", "submit"}


class InvalidReceipt(Exception):
    """Only fixed messages belong here. The trace and local paths stay private."""


def require(ok, message):
    if not ok:
        raise InvalidReceipt(message)


def read(path):
    require(path.is_file() and not path.is_symlink(), "Missing or linked evidence file")
    return path.read_bytes()


def check_image(tag, image, platform):
    raw = subprocess.check_output(["docker", "image", "inspect", tag], stderr=subprocess.DEVNULL)
    (info,) = json.loads(raw)
    labels = info["Config"]["Labels"]
    require(
        info["Id"] == image
        and info["Os"] + "/" + info["Architecture"] == platform
        and labels["org.opencontainers.image.revision"] == REVISION
        and labels["org.opencontainers.image.version"] == "0.0.0+6b2289e",
        "Unexpected local image",
    )


def trace_command(args, tag, launcher, lines):
    """Recognise the comparison and project Docker launchers without evaluating shell text."""
    if args[-4:] == [tag, "/bin/bash", str(launcher), "nxf_trace"]:
        return True
    # With a project bin directory, Nextflow passes PATH through a shell wrapper.
    starts = [i for i, line in enumerate(lines) if line.startswith("nxf_container_env")]
    if len(starts) != 1:
        return False
    start = starts[0]
    # The project config sets four environment variables and a stricter process
    # shell together. The standalone workflow has only the project bin path.
    project_env = [
        'export PYTHONNOUSERSITE="1"',
        'export R_PROFILE_USER="/.Rprofile"',
        'export R_ENVIRON_USER="/.Renviron"',
        'export JULIA_DEPOT_PATH="/usr/local/share/julia"',
    ]
    path_index = start + 2
    shell = "/bin/bash"
    if lines[path_index : path_index + len(project_env)] == project_env:
        path_index += len(project_env)
        shell = "bash -C -e -u -o pipefail"
    wrapped = f"eval $(nxf_container_env); {shell} {launcher} nxf_trace"
    return (
        args[-4:] == [tag, "/bin/bash", "-c", wrapped]
        and lines[start : start + 2] == ["nxf_container_env() {", "cat << EOF"]
        and lines[path_index + 1 : path_index + 3] == ["EOF", "}"]
        and re.fullmatch(r'export PATH="\\\$PATH:/[a-zA-Z0-9/_.-]+/bin"', lines[path_index]) is not None
    )


def task_files(row, root, command):
    folder = Path(row["workdir"])
    require(
        folder.parent.parent == root
        and folder.resolve(strict=True) == folder
        and re.fullmatch("[0-9a-f]{2}", folder.parent.name)
        and re.fullmatch("[0-9a-f]{30}", folder.name)
        and row["hash"] == folder.parent.name + "/" + folder.name[:6],
        "Task directory does not match trace hash",
    )
    script = folder / ".command.sh"
    launcher = folder / ".command.run"
    marker = folder / ".carmack-executed"
    exitcode = folder / ".exitcode"
    require(
        read(exitcode).strip() == b"0"
        and read(marker) == (command + "\n").encode()
        and script.stat().st_mtime_ns <= marker.stat().st_mtime_ns <= exitcode.stat().st_mtime_ns,
        "Missing, stale or conflicting native execution",
    )
    calls = re.findall(r"^carmack --hide-progress (\S+)", read(script).decode(), re.MULTILINE)
    require(calls == [command], "Unexpected Carmack command")
    lines = [line.strip() for line in read(launcher).decode().splitlines()]
    return launcher, lines


def verify_task(row, root, command, guard, tag, image, platform):
    launcher, lines = task_files(row, root, command)
    runs = [shlex.split(line) for line in lines if line.startswith("docker run ")]
    require(len(runs) == 1, "Expected one local Docker invocation")
    args = runs[0]
    mounts = [args[i + 1] for i, a in enumerate(args[:-1]) if a == "--mount"]
    require(
        any(f"### name: {q}{row['name']}{q}" in lines for q in ("'", '"'))
        and f'test "$(docker image ls --no-trunc --quiet {tag})" = "{image}"' in lines
        and "--pull=never" in args
        and "--platform=" + platform in args
        and f"type=bind,src={guard},dst=/opt/check,readonly" in mounts
        and f"type=bind,src={guard}/carmack,dst=/opt/conda/bin/carmack,readonly" in mounts
        and trace_command(args, tag, launcher, lines),
        "Missing guarded Docker invocation",
    )


def export(trace, config, work_root):
    root = work_root.resolve(strict=True)
    trial = config.parent.resolve(strict=True)
    guard = trial / "guard"
    image = read(trial / "image").decode().strip()
    platform = read(trial / "platform").decode().strip()
    require(re.fullmatch("sha256:[0-9a-f]{64}", image) and platform in ("linux/amd64", "linux/arm64"), "Invalid local image receipt")
    require(config.name == "verified.config" and guard.resolve(strict=True) == guard, "Expected verified comparison config")
    # Older comparisons used a bare local tag. Require a single exact declaration
    # so another registry containing that suffix cannot qualify as a local run.
    legacy = "jacquard-carmack:" + image.split(":")[1]
    declarations = [line.strip() for line in read(config).decode().splitlines() if re.match(r"^\s*container\b", line)]
    tag = legacy if declarations == [f"container = '{legacy}'"] else "127.0.0.1/" + legacy
    require(declarations == [f"container = '{tag}'"], "Unexpected comparison image declaration")
    for file in ("native", "carmack"):
        require(read(guard / file) == read(Path(__file__).parent / "guard" / file), "Guard changed")

    def verify(row, command):
        verify_task(row, root, command, guard, tag, image, platform)

    raw, digest, receipts = verified_rows(trace, tag, verify)
    check_image(tag, image, platform)
    return publish(trace, raw, digest, receipts, "jacquard-carmack", {"image_id": image})


def verified_rows(trace, tag, verify):
    raw = read(trace)
    digest = hashlib.sha256(raw).hexdigest()
    rows = csv.DictReader(io.StringIO(raw.decode()), delimiter="\t", strict=True)
    headers = rows.fieldnames or []
    require(REQUIRED.issubset(headers) and len(set(headers)) == len(headers), "Invalid trace header")
    receipts = []
    seen_ids, seen_hashes = set(), set()
    for row in rows:
        require(None not in row and None not in row.values(), "Incomplete trace")
        tid, task_hash = row["task_id"], row["hash"]
        require(re.fullmatch("[1-9][0-9]*", tid) and tid not in seen_ids, "Invalid or ambiguous task identity")
        seen_ids.add(tid)
        process = row["name"].split(" (", 1)[0].split(":")[-1]
        if process not in ROUTES or row["status"] != "COMPLETED":
            continue
        require(row["exit"] == "0" and row["container"] == tag, "Unexpected task exit or image")
        require(row["submit"].strip() not in ("", "-") and task_hash not in seen_hashes, "Missing submit or duplicate task hash")
        seen_hashes.add(task_hash)
        command = ROUTES[process]
        verify(row, command)
        key = hashlib.sha256(f"{digest}\t{tid}\t{task_hash}".encode()).hexdigest()
        receipts.append({"task_key": key, "process": process, "command": command})
    require(receipts, "No completed guarded tasks")
    return raw, digest, receipts


def publish(trace, raw, digest, receipts, prefix, identity):
    require(read(trace) == raw, "Trace changed during verification")
    data = {"schema": f"{prefix}-receipts/v1", "trace_sha256": digest, **identity, "revision": REVISION, "receipts": receipts}
    target = trace.with_name(f"{prefix}-{digest}.json")
    with tempfile.NamedTemporaryFile(dir=trace.parent) as tmp:
        tmp.write((json.dumps(data, sort_keys=True) + "\n").encode())
        tmp.flush()
        os.link(tmp.name, target)
    return len(receipts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("work_root", type=Path)
    args = parser.parse_args()
    try:
        count = export(args.trace, args.config, args.work_root)
    except InvalidReceipt as exc:
        parser.error(str(exc))
    except FileExistsError:
        parser.error("Receipt already exists")
    except INPUT_ERRORS:
        parser.error("Could not verify trace, task files or local Docker image")
    print(f"Exported {count} native execution receipts beside the trace.")


if __name__ == "__main__":
    main()
