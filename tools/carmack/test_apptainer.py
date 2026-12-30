"""Independent SIF checks using synthetic task evidence and a real worker checksum."""

import csv
import hashlib
import json
import os
import subprocess
import unittest

import compare_apptainer as sif
import test_export_receipts


class ApptainerTests(unittest.TestCase):
    def setUp(self):
        f = self.f = test_export_receipts.ExportTests()
        self.addCleanup(f.doCleanups)
        f.setUp()
        self.image = f.root / "trusted.sif"
        self.image.write_bytes(b"fixture")
        self.sha = hashlib.sha256(b"fixture").hexdigest()
        self.check = sif.worker_check(self.image, self.sha, f.guard)
        f.config.write_text(sif.overlay(self.image, f.guard, self.check, True))
        self.docker = f.launch.read_text()
        self.line = (
            f"### name: '{f.name}'\n"
            f"env - apptainer exec --no-home --pid -B {f.root} "
            f"{sif.options(f.guard, True)} {self.image} /bin/bash -c "
            f'"cd $NXF_TASK_WORKDIR; /bin/bash {f.launch} nxf_trace"\n'
            f"{self.check}\n"
        )
        f.launch.write_text(self.line)
        f.row["container"] = str(self.image)
        with f.trace.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=f.row, delimiter="\t")
            writer.writeheader()
            writer.writerow(f.row)

    def export(self):
        f = self.f
        return sif.export(f.trace, f.config, f.work, self.image, self.sha)

    def reject(self):
        with self.assertRaises(sif.InvalidReceipt):
            self.export()
        self.assertEqual(list(self.f.root.glob("*.json")), [])

    def test_separate_receipt(self):
        self.assertEqual(self.export(), 1)
        digest = hashlib.sha256(self.f.trace.read_bytes()).hexdigest()
        doc = json.loads((self.f.root / f"jacquard-carmack-sif-{digest}.json").read_bytes())
        self.assertEqual(doc["schema"], "jacquard-carmack-sif-receipts/v1")
        self.assertEqual(doc["trace_sha256"], digest)
        self.assertEqual(doc["sif_sha256"], self.sha)
        self.assertEqual(doc["receipts"][0]["command"], "extract-umis")
        trace_key = hashlib.sha256(f"{digest}\t19\tab/123456".encode()).hexdigest()
        key = hashlib.sha256(f"{trace_key}\t{self.sha}".encode()).hexdigest()
        self.assertEqual(doc["receipts"][0]["task_key"], key)
        with self.assertRaises(FileExistsError):
            self.export()

    def test_nextflow_quoted_workdir(self):
        self.f.launch.write_text(self.line.replace("$NXF_TASK_WORKDIR", r'\"$NXF_TASK_WORKDIR\"'))
        self.assertEqual(self.export(), 1)

    def test_worker_and_exporter_reject_replaced_image(self):
        subprocess.run(["bash", "-ec", self.check], check=True)
        self.image.write_bytes(b"changed")
        self.assertNotEqual(subprocess.call(["bash", "-ec", self.check]), 0)
        self.reject()

    def test_replaced_guard(self):
        (self.f.guard / "native").write_text("exit 0")
        self.assertNotEqual(subprocess.call(["bash", "-ec", self.check]), 0)
        self.reject()

    def test_reject_launcher_changes(self):
        for invalid in (
            self.docker,
            self.line + self.line,
            self.line.replace(self.check, ""),
            self.line.replace(str(self.image), "/other.sif"),
            self.line.replace("nxf_trace", "other"),
            self.line.replace(":ro", ":rw"),
            self.line.replace("--pid", "--pid --bind /other:/usr/local/bin"),
            self.line.replace("--pid", "--pid -B /opt/conda"),
            self.line.replace("--pid", "--pid -B /other/../usr"),
            self.line.replace("apptainer exec", "docker run"),
            self.line.replace(self.f.name, "other"),
        ):
            with self.subTest(invalid=invalid):
                self.f.launch.write_text(invalid)
                self.reject()

    def test_reject_stale_marker(self):
        os.utime(self.f.marker, (1, 1))
        self.reject()

    def test_reject_previous_revision(self):
        previous = "6b2289efe8cfef2a04a75d07807ac7aca8f816c2"
        self.f.config.write_text(self.f.config.read_text().replace(sif.REVISION, previous))
        self.reject()

    def test_reject_different_revision(self):
        self.f.config.write_text(self.f.config.read_text().replace(sif.REVISION, "b" * 40))
        self.reject()

    def test_reject_mixed_config(self):
        self.f.config.write_text(self.f.config.read_text() + "process.container='other'\n")
        self.reject()

    def test_bad_digest_before_execution(self):
        for bad in ("", "abc", "A" * 64, "0" * 64, self.sha + "\n"):
            with self.assertRaises(sif.InvalidReceipt):
                sif.compare(self.image, bad)
