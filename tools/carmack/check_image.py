"""Read the runtime as installed, without the source checkout on the import path."""

import hashlib
import os
import platform
import sys
from importlib.metadata import version
from pathlib import Path

import carmack

runtimes = {
    "linux/arm64": ("aarch64", "32fecbad5170738625f2f249e07fe399025bf99eaf50057771eafd830b89764b"),
    "linux/amd64": ("x86_64", "4618c4c0c820045729b182a2678e52d310c152266947f79b51f4ccea4fe029b1"),
}
if len(sys.argv) != 2 or sys.argv[1] not in runtimes:
    raise SystemExit("Expected a supported Linux image platform")
machine, executable_digest = runtimes[sys.argv[1]]
if sys.platform != "linux" or platform.machine() != machine:
    raise SystemExit("Carmack runtime architecture differs from the image platform")

if version("carmack") != "0.0.0+c961b79":
    raise SystemExit("Unexpected Carmack package version")

binary = Path("/usr/local/bin/carmack-blood")
if not os.access(binary, os.X_OK) or hashlib.sha256(binary.read_bytes()).hexdigest() != executable_digest:
    raise SystemExit("Unexpected Carmack executable")
for suffix in ("BIN", "UMI_BIN", "TARGET_BIN", "PREPARE_BIN"):
    if os.environ.get("CARMACK_NATIVE_" + suffix) != str(binary):
        raise SystemExit(f"Unexpected native route for {suffix}")

root = Path(carmack.__file__).parent
digest = hashlib.sha256()
for path in sorted([*root.rglob("*.py"), *root.rglob("*.tsv")]):
    digest.update(str(path.relative_to(root)).encode() + b"\0")
    digest.update(hashlib.sha256(path.read_bytes()).digest())
if digest.hexdigest() != "0d85dbd927c16b145b0cba61b06f91eec5b3a559ca15aed69535d696162c0947":
    raise SystemExit("Unexpected installed Python sources or lookup tables")
