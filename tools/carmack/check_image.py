"""Read the runtime as installed, without the source checkout on the import path."""

import hashlib
import os
from importlib.metadata import version
from pathlib import Path

import carmack

if version("carmack") != "0.0.0+a73c01f":
    raise SystemExit("Unexpected Carmack package version")

binary = Path("/usr/local/bin/carmack-blood")
if not os.access(binary, os.X_OK) or hashlib.sha256(binary.read_bytes()).hexdigest() != (
    "e4516ac19283b3cfaea711a68cfc21462d67ab9c010b37dfd138869827de18e0"
):
    raise SystemExit("Unexpected Carmack executable")
for suffix in ("BIN", "UMI_BIN", "TARGET_BIN", "PREPARE_BIN"):
    if os.environ.get("CARMACK_NATIVE_" + suffix) != str(binary):
        raise SystemExit(f"Unexpected native route for {suffix}")

root = Path(carmack.__file__).parent
digest = hashlib.sha256()
for path in sorted([*root.rglob("*.py"), *root.rglob("*.tsv")]):
    digest.update(str(path.relative_to(root)).encode() + b"\0")
    digest.update(hashlib.sha256(path.read_bytes()).digest())
if digest.hexdigest() != "f0a43a68530e0ebbf1ebb22d528db119088acfcbaacd3d451bff33deed3598cd":
    raise SystemExit("Unexpected installed Python sources or lookup tables")
