"""Synthetic guarded execution and rejection cases for the local receipt exporter."""

import csv
import hashlib
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import export_receipts as exporter


class ExportTests(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name).resolve()
        self.trace = self.root / "execution_trace_test.txt"
        self.config = self.root / "verified.config"
        self.guard = self.root / "guard"
        shutil.copytree(Path(__file__).parent / "guard", self.guard)
        self.tag = "jacquard-carmack:" + "a" * 64
        self.image = "sha256:" + "a" * 64
        self.config.write_text(f"container = '{self.tag}'")
        (self.root / "image").write_text(self.image)
        (self.root / "platform").write_text("linux/amd64")
        self.info = {
            "Id": self.image,
            "Os": "linux",
            "Architecture": "amd64",
            "Config": {
                "Labels": {
                    "org.opencontainers.image.revision": exporter.REVISION,
                    "org.opencontainers.image.version": "0.0.0+6b2289e",
                }
            },
        }
        self.work = self.root / "work"
        self.task = self.work / "ab" / ("123456" + "d" * 24)
        self.task.mkdir(parents=True)
        self.name = "FLOW:PREP:CARMACK_EXTRACTUMIS (private-tag)"
        self.row = {
            "name": self.name,
            "task_id": "19",
            "hash": "ab/123456",
            "status": "COMPLETED",
            "exit": "0",
            "workdir": str(self.task),
            "container": self.tag,
            "submit": "2026-01-01 00:00:00",
        }
        self.launch = self.task / ".command.run"
        self.launch.write_text(
            f"### name: '{self.name}'\n"
            f'test "$(docker image ls --no-trunc --quiet {self.tag})" = "{self.image}"\n'
            f"docker run --platform=linux/amd64 --pull=never "
            f"--mount type=bind,src={self.guard},dst=/opt/check,readonly "
            f"--mount type=bind,src={self.guard}/carmack,dst=/opt/conda/bin/carmack,readonly "
            f"{self.tag} /bin/bash {self.launch} nxf_trace\n"
        )
        (self.task / ".command.sh").write_text("carmack --hide-progress extract-umis --input sample\n")
        self.marker = self.task / ".carmack-executed"
        self.marker.write_text("extract-umis\n")
        (self.task / ".exitcode").write_text("0")

    def run_export(self, *extra):
        with self.trace.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(self.row), delimiter="\t")
            writer.writeheader()
            writer.writerows((self.row, *extra))
        with patch("subprocess.check_output", return_value=json.dumps([self.info])) as inspect:
            count = exporter.export(self.trace, self.config, self.work)
            self.assertEqual(inspect.call_args.args[0], ["docker", "image", "inspect", self.tag])
        self.assertEqual(count, 1)

    def test_only_verified_scoped_tasks_leave_a_record(self):
        self.run_export(
            {**self.row, "task_id": "20", "status": "CACHED"},
            {**self.row, "task_id": "21", "status": "FAILED"},
            {**self.row, "task_id": "22", "name": "CARMACK_LINEARDEDUP"},
        )
        digest = hashlib.sha256(self.trace.read_bytes()).hexdigest()
        key = hashlib.sha256(digest.encode() + b"\t19\tab/123456").hexdigest()
        path = self.root / f"jacquard-carmack-{digest}.json"
        self.assertEqual(path.stat().st_mode & 0o777, 0o600)
        self.assertEqual(
            json.loads(path.read_bytes()),
            {
                "schema": "jacquard-carmack-receipts/v1",
                "trace_sha256": digest,
                "revision": exporter.REVISION,
                "image_id": self.image,
                "receipts": [{"task_key": key, "process": "CARMACK_EXTRACTUMIS", "command": "extract-umis"}],
            },
        )
        before = path.read_bytes()
        with self.assertRaises(FileExistsError), patch("subprocess.check_output", return_value=json.dumps([self.info])):
            exporter.export(self.trace, self.config, self.work)
        self.assertEqual(path.read_bytes(), before)

    def refuse(self, *extra):
        with self.assertRaises(exporter.InvalidReceipt):
            self.run_export(*extra)
        self.assertFalse(list(self.root.glob("*.json")))

    def project_bin_launch(self):
        direct = f"{self.tag} /bin/bash {self.launch} nxf_trace"
        wrapped = f'{self.tag} /bin/bash -c "eval $(nxf_container_env); /bin/bash {self.launch} nxf_trace"'
        helper = 'nxf_container_env() {\ncat << EOF\nexport PATH="\\$PATH:/project/bin"\nEOF\n}\n'
        return helper + self.launch.read_text().replace(direct, wrapped)

    def test_scoped_task_with_project_bin(self):
        self.launch.write_text(self.project_bin_launch())
        self.run_export()

    def test_refuse_different_project_bin_launch(self):
        wrapped = self.project_bin_launch()
        for before, after in (
            ("/bin/bash -c", "/bin/sh -c"),
            ("nxf_container_env);", "different);"),
            ("; /bin/bash", "; echo extra; /bin/bash"),
            ("nxf_trace", "nxf_trace; echo extra"),
            (str(self.launch), "/other/.command.run"),
            ("--pull=never", "--pull=always"),
            ("dst=/opt/check", "dst=/elsewhere"),
            (f"{self.tag} /bin/bash", "other /bin/bash"),
            ("export PATH=", "export OTHER="),
            ("/project/bin", "/project/bin$(echo extra)"),
            ("\nEOF\n", "\nexport OTHER=1\nEOF\n"),
        ):
            with self.subTest(before=before):
                changed = wrapped.replace(before, after)
                self.assertNotEqual(changed, wrapped)
                self.launch.write_text(changed)
                self.refuse()

    def test_identity_conflicts(self):
        self.refuse({**self.row, "task_id": "24"})
        self.refuse({**self.row, "status": "CACHED"})
        for field, wrong in (
            ("hash", "ab/ffffff"),
            ("exit", "1"),
            ("name", "CARMACK_EXTRACTUMIS"),
            ("container", "other"),
            ("task_id", ""),
            ("submit", "-"),
            ("status", "CACHED"),
        ):
            with self.subTest(field=field), patch.dict(self.row, {field: wrong}):
                self.refuse()

    def test_missing_stale_linked_or_wrong_marker(self):
        os.utime(self.marker, (1, 1))
        self.refuse()
        self.marker.unlink()
        self.refuse()
        self.marker.symlink_to(self.launch)
        self.refuse()
        self.marker.unlink()
        self.marker.write_text("prepare-reads\n")
        self.refuse()

    def test_task_outside_work_root(self):
        self.work = self.root
        self.refuse()

    def test_missing_submit(self):
        self.row["submit"] = "-"
        self.refuse()

    def test_live_tag_moved(self):
        self.info["Id"] = "sha256:" + "b" * 64
        self.refuse()

    def test_guard_changed(self):
        (self.guard / "native").write_text("exit 0\n")
        self.refuse()

    def test_unguarded_launcher(self):
        self.launch.write_text(self.launch.read_text().replace("/opt/check", "/opt/other"))
        self.refuse()

    def test_wrong_command(self):
        script = self.task / ".command.sh"
        original = script.stat()
        script.write_text("carmack --hide-progress prepare-reads\n")
        os.utime(script, ns=(original.st_atime_ns, original.st_mtime_ns))
        self.refuse()

    def test_changed_trace(self):
        with patch.object(exporter, "check_image", side_effect=lambda *_: self.trace.write_text("changed")):
            self.refuse()


if __name__ == "__main__":
    unittest.main()
