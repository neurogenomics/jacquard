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
        self.tag = "127.0.0.1/jacquard-carmack:" + "a" * 64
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
                    "org.opencontainers.image.revision": "c961b797978db4fc3d0c6e9d858dcd63b0403960",
                    "org.opencontainers.image.version": "0.0.0+c961b79",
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

    def change_tag(self, tag):
        self.launch.write_text(self.launch.read_text().replace(self.tag, tag))
        self.tag = tag
        self.row["container"] = tag
        self.config.write_text(f"container = '{tag}'")

    def test_reject_previous_runtime_even_with_current_tag(self):
        labels = self.info["Config"]["Labels"]
        for name, value in (
            ("revision", "6b2289efe8cfef2a04a75d07807ac7aca8f816c2"),
            ("version", "0.0.0+6b2289e"),
            ("revision", "c961b79" + "0" * 33),
        ):
            with self.subTest(name=name, value=value):
                with patch.dict(labels, {"org.opencontainers.image." + name: value}):
                    self.refuse()

    def test_legacy_local_tag(self):
        self.change_tag(self.tag.removeprefix("127.0.0.1/"))
        self.run_export()

    def test_refuse_unexpected_registry_even_if_trace_and_launcher_agree(self):
        self.change_tag(self.tag.replace("127.0.0.1/", "quay.io/"))
        self.refuse()

    def test_config_requires_one_exact_tag_matching_the_trace(self):
        qualified = self.tag
        legacy = self.tag.removeprefix("127.0.0.1/")
        for tag, other in ((qualified, legacy), (legacy, qualified)):
            self.change_tag(tag)
            for declaration in (
                f"container = '{other}'",
                f"container = 'quay.io/{tag}'",
                f"container = 'localhost/{legacy}'",
                f"container = '{tag}1'",
                f"// container = '{tag}'",
                f"container = '{tag}'\ncontainer = '{other}'",
            ):
                with self.subTest(declaration=declaration):
                    self.config.write_text(declaration)
                    self.refuse()

    def project_bin_launch(self, profile=False):
        direct = f"{self.tag} /bin/bash {self.launch} nxf_trace"
        shell = "bash -C -e -u -o pipefail" if profile else "/bin/bash"
        wrapped = f'{self.tag} /bin/bash -c "eval $(nxf_container_env); {shell} {self.launch} nxf_trace"'
        helper = "nxf_container_env() {\ncat << EOF\n"
        if profile:
            helper += (
                'export PYTHONNOUSERSITE="1"\n'
                'export R_PROFILE_USER="/.Rprofile"\n'
                'export R_ENVIRON_USER="/.Renviron"\n'
                'export JULIA_DEPOT_PATH="/usr/local/share/julia"\n'
            )
        helper += 'export PATH="\\$PATH:/project/bin"\nEOF\n}\n'
        return helper + self.launch.read_text().replace(direct, wrapped)

    def test_scoped_task_with_project_bin(self):
        self.launch.write_text(self.project_bin_launch())
        self.run_export()

    def test_project_docker_profile(self):
        self.launch.write_text(self.project_bin_launch(profile=True))
        self.run_export()

    def test_refuse_changed_project_profile(self):
        profile = self.project_bin_launch(profile=True)
        simple = self.project_bin_launch()
        for original, before, after in (
            (profile, 'PYTHONNOUSERSITE="1"', 'PYTHONNOUSERSITE="0"'),
            (profile, "/.Rprofile", "/other"),
            (profile, 'export R_ENVIRON_USER="/.Renviron"\n', ""),
            (profile, "/usr/local/share/julia", "/tmp/julia"),
            (profile, "export PATH=", "export EXTRA=1\nexport PATH="),
            (profile, "bash -C -e -u -o pipefail", "bash -e"),
            (profile, "bash -C -e -u -o pipefail", "/bin/bash"),
            (simple, "; /bin/bash ", "; bash -C -e -u -o pipefail "),
        ):
            with self.subTest(before=before, after=after):
                changed = original.replace(before, after)
                self.assertNotEqual(changed, original)
                self.launch.write_text(changed)
                self.refuse()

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
