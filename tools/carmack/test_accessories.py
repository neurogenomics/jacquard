"""Reject changed accessories and incomplete task evidence."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import accessories as helpers
import published


class AccessoryTests(unittest.TestCase):
    def test_bam_records_and_tags(self):
        records = ["id|CB=ACT|UR=NN\t0\tchr1"]
        transformed = ["id\t0\tchr1\tCB:Z:ACT\tUB:Z:NN"]
        helpers.check_tags(records, transformed)
        for bad in ([], transformed * 2, ["id\t0\tchr1\tCB:Z:ACT\tUR:Z:NN"], ["id\t0\tchr2\tCB:Z:ACT\tUB:Z:NN"]):
            with self.assertRaises(ValueError):
                helpers.check_tags(records, bad)

    def test_missing_or_changed_adapter(self):
        expected = {"x": "AGT"}
        helpers.check_fasta(expected, ">x\nAGT\n>x_rc\nACT\n")
        for bad in ("", ">x\nAGT\n", ">x\nAGT\n>x_rc\nAGT\n"):
            with self.assertRaises(ValueError):
                helpers.check_fasta(expected, bad)

    def test_task_identity(self):
        image = published.Image("1234567", "tag", "id")
        row = {"name": "TAGQNAME (sample)", "container": image.tag, "cpus": "2", "status": "COMPLETED", "exit": "0"}
        helpers.verify_task(row, image, ["0.24.1"])
        for versions in ([], ["other"], ["0.24.1"] * 2):
            with self.assertRaises(ValueError):
                helpers.verify_task(row, image, versions)
        for key, value in (("cpus", "8"), ("exit", "1"), ("status", "CACHED"), ("container", "wrong")):
            with self.assertRaises(ValueError):
                helpers.verify_task({**row, key: value}, image, ["0.24.1"])

    def test_drift(self):
        rows = [{"tasks": {"TAGQNAME": {"files": {"sample.bam": value}}}} for value in ("a", "a", "b", "a")]
        with tempfile.TemporaryDirectory() as tmp, patch("accessories.run", side_effect=rows), self.assertRaises(ValueError):
            helpers.benchmark(Path(tmp), None, None)
