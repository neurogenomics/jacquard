"""Offline rejection checks for the published image comparison."""

import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import published as pub


class PublishedTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.image = pub.Image("1234567", "registry/image", "expected")
        self.version = self.image.version
        self.report = self.root / "sample.linear_dedup_stats.txt"
        self.stats = b"# Carmack version: 0.0.0+1234567\n# Report generated at: 2025-02-20 08:40:01 UTC\ntotal 4\n"
        self.report.write_bytes(self.stats)

    def test_time_only(self):
        ref = pub.product(self.report, self.version)
        self.report.write_bytes(self.stats.replace(b"08:", b"09:"))
        self.assertEqual(ref, pub.product(self.report, self.version))
        self.report.write_bytes(self.stats.replace(b"total 4", b"total 3"))
        self.assertNotEqual(ref, pub.product(self.report, self.version))

    def test_report_version_required(self):
        with self.assertRaises(ValueError):
            pub.product(self.report, "wrong")
        self.report.write_bytes(self.stats.replace(b" UTC", b""))
        with self.assertRaises(ValueError):
            pub.product(self.report, self.version)

    def test_only_new_layout_may_be_added(self):
        step = "CARMACK_PREPAREREADS"
        old = {step: {"files": {"one": "a"}}}
        new = {step: {"files": {"one": "a", pub.LAYOUT: "b"}}}
        self.assertEqual(pub.differences(old, new, additional_layout=True), [])
        self.assertEqual(pub.differences(old, new), [(step, pub.LAYOUT)])
        new[step]["files"]["one"] = "changed"
        self.assertEqual(pub.differences(old, new, additional_layout=True), [(step, "one")])
        with self.assertRaises(ValueError):
            pub.differences(old, {})

    def test_layout_and_quality(self):
        path = self.root / "scrna/sample.none.barcodes.fastq.gz"
        path.parent.mkdir()
        layout = {"cell_barcode": {"start": 0, "length": 1}, "umi": {"start": 1, "length": 2}, "length": 3}
        layout["chemistry"] = "carmack_custom_seq_1_0"
        layout["components"] = [
            {"name": "cell", "type": "BARCODE", "start": 0, "length": 1},
            {"name": "umi", "type": "UMI", "start": 1, "length": 2},
        ]
        annotations = self.root / "sample.r1_tgidx.fastq.gz"
        annotations.write_bytes(gzip.compress(b"@a cell=A umi=CN\nN\n+\n!\n"))
        desc = self.root / pub.LAYOUT
        desc.write_text(json.dumps(layout))
        for data in (b"", b"@a\nACN\n+\n!!\n", b"@a\nAC\n+\n!!\n"):
            path.write_bytes(gzip.compress(data))
            with self.assertRaises(ValueError):
                pub.layout_check(self.root)
        path.write_bytes(gzip.compress(b"@a\nACN\n+\n!!!\n"))
        pub.layout_check(self.root)
        layout["cell_barcode"]["length"] = 2
        layout["umi"] = {"start": 2, "length": 1}
        desc.write_text(json.dumps(layout))
        with self.assertRaises(ValueError):
            pub.layout_check(self.root)
        layout["components"][0]["length"] = 2
        layout["components"][1].update(start=2, length=1)
        desc.write_text(json.dumps(layout))
        with self.assertRaises(ValueError):
            pub.layout_check(self.root)
        layout["umi"]["start"] = 0
        desc.write_text(json.dumps(layout))
        with self.assertRaises(ValueError):
            pub.layout_check(self.root)

    def test_nextflow_eval_keys(self):
        for key in ("nxf_out_eval_2", "nxf_out_eval_4_2"):
            env = f"\n{key}={self.version}\n/{key}/=exit:0\n"
            self.assertEqual(pub.VERSION.findall(env), [self.version])
        self.assertEqual(pub.VERSION.findall("nxf_out_eval_4_2_3=wrong"), [])

    def test_image_identity(self):
        info = {"Os": "linux", "Architecture": "amd64", "Id": "expected", "Config": {"Labels": {"org.opencontainers.image.revision": "1234567"}}}
        with patch("published.subprocess.check_output", return_value=json.dumps([info])):
            self.image.verify()
        for field in ("Os", "Architecture", "Id"):
            altered = json.dumps([{**info, field: "other"}])
            with patch("published.subprocess.check_output", return_value=altered), self.assertRaises(ValueError):
                self.image.verify()

    def test_task_provenance(self):
        trace = self.root / "trace"
        row = {
            "name": pub.LINEAR,
            "container": self.image.tag,
            "exit": "0",
            "cpus": "2",
            "status": "COMPLETED",
            "workdir": str(self.root),
            "peak_rss": "123",
            "realtime": "50",
        }
        env = self.root / ".command.env"
        env.write_text("nxf_out_eval_4_2=" + self.version + "\n")
        for n in range(5):
            (self.root / f"sample.file{n}").write_text("checked")

        def read(**changes):
            with trace.open("w") as out:
                writer = csv.DictWriter(out, fieldnames=list(row), delimiter="\t")
                writer.writeheader()
                writer.writerow({**row, **changes})
            return pub.collect(trace, self.image, linear=True, layout=False)

        with patch("published.check_linear") as check:
            self.assertEqual(read()[pub.LINEAR]["ms"], 50)
            check.assert_called_once_with(self.root, self.image)
        for field, value in [("name", "UNRELATED"), ("exit", "2"), ("container", "other"), ("status", "CACHED"), ("cpus", "8")]:
            with self.assertRaises(ValueError):
                read(**{field: value})
        env.write_text("nxf_out_eval_4_2=other\n")
        with self.assertRaises(ValueError):
            read()

    def test_pass_order_and_drift(self):
        newer = pub.Image("7654321", "new", "other")

        def run(_root, name, *_):
            return {"tasks": {pub.LINEAR: {"files": {"result": "same"}}}, "run": name}

        with patch("published.run", side_effect=run):
            runs = pub.benchmark(self.root, "test", self.image, newer, linear=True)
        self.assertEqual([r["run"] for r in runs], ["testA1", "testB1", "testB2", "testA2"])
        runs[-1]["tasks"][pub.LINEAR]["files"]["result"] = "different"
        with patch("published.run", side_effect=runs), self.assertRaises(ValueError):
            pub.benchmark(self.root, "test", self.image, newer, linear=True)

    def test_extra_layout_stable(self):
        def run(_root, name, image, *_):
            files = {"product": "same"}
            if image != self.image:
                files[pub.LAYOUT] = name
            return {"run": name, "tasks": {"CARMACK_PREPAREREADS": {"files": files}}}

        with patch("published.run", side_effect=run), self.assertRaisesRegex(ValueError, "B2"):
            pub.benchmark(self.root, "prep", self.image, pub.Image("7654321", "new", "other"))

    def test_nonreport_uses_exact_bytes(self):
        text = self.root / "sample.detected_targets.txt"
        text.write_bytes(self.stats)
        digest = pub.product(text, self.version)
        text.write_bytes(self.stats.replace(b"08:", b"09:"))
        self.assertNotEqual(digest, pub.product(text, self.version))
