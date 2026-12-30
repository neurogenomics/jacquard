"""Read the runtime as installed, without the source checkout on the import path."""

import hashlib
import os
from importlib.metadata import version
from pathlib import Path

import carmack

if version("carmack") != "0.0.0+6b2289e":
    raise SystemExit("Unexpected Carmack package version")

binary = Path("/usr/local/bin/carmack-blood")
if not os.access(binary, os.X_OK) or hashlib.sha256(binary.read_bytes()).hexdigest() != (
    "05600f9235001ea0a6cea3dd1d13ac5b1d940bb37d57cf0fe7482eed21ae8f13"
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
if digest.hexdigest() != "46dfc9fe5390605f59c8bdad825317ccec5213cfbe3b32c2d9ada00d6901910a":
    raise SystemExit("Unexpected installed Python sources or lookup tables")
