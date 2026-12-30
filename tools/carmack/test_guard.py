"""Run the receipt guard with a fake CLI and a host-only temporary directory."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

GUARD = Path(__file__).resolve().parent / "guard" / "carmack"

# Substitute only the CLI. The real guard still has to
# create, check and remove their receipt without writing to the host TMPDIR.
SHELL = r"""
function /opt/conda/bin/python {
    if [[ $4 == --version ]]; then
        test -z "${CARMACK_RECEIPT+x}"
        echo version
        return
    fi
    test "$4" = --hide-progress
    "$PYTHON" -I -c 'import os, stat; print(stat.S_IMODE(os.stat(os.environ["CARMACK_RECEIPT"]).st_mode))' >mode
    test -f "$CARMACK_RECEIPT"
    test ! -s "$CARMACK_RECEIPT"
    test "$(dirname "$CARMACK_RECEIPT")" = "$PWD"
    printf '%s\n' "$CARMACK_RECEIPT" >observed
    case "$MODE" in
        fail) return 42 ;;
        empty) return 0 ;;
        wrong) echo prepare-reads >"$CARMACK_RECEIPT" ;;
        ok) printf '%s\n' "$5" >"$CARMACK_RECEIPT" ;;
    esac
}
source "$0" "$@"
"""


class GuardTests(unittest.TestCase):
    def invoke(self, task, mode, *args):
        return subprocess.run(
            ["bash", "-c", SHELL, str(GUARD), *args],
            cwd=task,
            env={"PYTHON": sys.executable, "PATH": os.environ["PATH"], "TMPDIR": str(task / "host only"), "MODE": mode},
            capture_output=True,
            check=False,
            text=True,
        )

    def test_receipt_in_mounted_work_directory(self):
        for mode, status in [("ok", 0), ("empty", 1), ("wrong", 1), ("fail", 42)]:
            with self.subTest(mode=mode), tempfile.TemporaryDirectory(prefix="task with spaces ") as folder:
                task = Path(folder).resolve()
                result = self.invoke(task, mode, "--hide-progress", "extract-umis")
                self.assertEqual(result.returncode, status, result.stderr)
                self.assertEqual(int((task / "mode").read_text()), 0o600)
                receipt = Path((task / "observed").read_text().rstrip("\n"))
                self.assertEqual(receipt.parent, task)
                self.assertFalse(receipt.exists())
                marker = task / ".carmack-executed"
                if mode == "ok":
                    self.assertEqual(marker.read_bytes(), b"extract-umis\n")
                else:
                    self.assertFalse(marker.exists())

    def test_version_needs_no_receipt(self):
        with tempfile.TemporaryDirectory() as folder:
            result = self.invoke(Path(folder), "fail", "--version")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, "version\n")
            self.assertEqual(list(Path(folder).iterdir()), [])
