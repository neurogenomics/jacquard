"""Check native QNAME tagging against synthetic assignments and the stock BAM writer."""

import importlib.util
import os
import subprocess
from array import array
from pathlib import Path

import pysam
import pytest

SCRIPT = Path(__file__).resolve().parents[3] / "bin" / "tag_qname_to_bam.py"
SPEC = importlib.util.spec_from_file_location("tag_qname_to_bam", SCRIPT)
tagger = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(tagger)
HEADER = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}, {"SN": "unused", "LN": 10}], "CO": ["keep this comment"]}


def invoke(src, dst, binary=None, threads=1):
    args = ["--input", str(src), "--output", str(dst), "--threads", str(threads)]
    if binary is not None:
        args += ["--native", str(binary)]
    return tagger.main(args)


@pytest.mark.parametrize("failure", ["missing", "failed", "unconfirmed", "wrong-marker"])
def test_bad_executable_preserves_destination(tmp_path, failure):
    src, dst, binary = (tmp_path / name for name in ("in.bam", "out.bam", "retag"))
    write_fixture(src, empty=True)
    if failure != "missing":
        command = {"failed": "echo 'retag-v1 complete' >&2\nexit 42", "unconfirmed": "exit 0", "wrong-marker": "echo 'done' >&2"}[failure]
        binary.write_text(f"#!/bin/sh\ncat\n{command}\n")
        binary.chmod(0o700)
    dst.write_bytes(b"prior")
    assert invoke(src, dst, binary) == 1
    assert dst.read_bytes() == b"prior"


@pytest.fixture
def native():
    path = os.environ.get("TAGQNAME_TEST_BINARY")
    if not path:
        pytest.skip("Set TAGQNAME_TEST_BINARY to the built Blood tagger")
    return Path(path).resolve(strict=True)


CLIPPED = "clip|UR=A|CB=T|x=ignored||UR=ACGN|CB=TT"
PAIR = "short|CB=NT|UR=A"
VECTOR = ("XA", array("i", [-1, 0, 231]))
BEFORE = [VECTOR, ("AS", -17), ("CB", "old"), ("UB", 42), ("NM", 1), ("CB", "extra"), ("UB", "second"), ("MD", "11A66"), ("UR", "leave")]
AFTER = [VECTOR, ("AS", -17), ("NM", 1), ("CB", "extra"), ("UB", "second"), ("MD", "11A66"), ("UR", "leave"), ("UB", "ACGN"), ("CB", "TT")]


def write_fixture(path, last=PAIR, empty=False):
    with pysam.AlignmentFile(path, "wb", header=HEADER) as writer:
        if empty:
            return
        for name, pos, flag, cigar, span in ((CLIPPED, 10, 0, "59S78M", 0), (PAIR, 130, 99, "25M", 45), (last, 150, 147, "25M", -45)):
            rec = pysam.AlignedSegment(writer.header)
            rec.query_name = name
            rec.reference_id, rec.reference_start, rec.flag = 0, pos, flag
            rec.cigarstring = cigar
            if span:
                rec.next_reference_id, rec.next_reference_start, rec.template_length = 0, (150 if span > 0 else 130), span
            length = rec.infer_query_length()
            rec.query_sequence = (("N" if not span else "") + "ACGT" * length)[:length]
            rec.query_qualities = pysam.qualitystring_to_array("I" * length)
            rec.set_tags([("MD", "25"), ("NM", 0)] if span else BEFORE)
            writer.write(rec)


@pytest.mark.parametrize("empty,threads", [(False, 1), (False, 2), (True, 2)])
def test_exact_bam_and_fresh_index(tmp_path, native, empty, threads):
    src, stock, dst = (tmp_path / name for name in ("input.bam", "stock.bam", "native.bam"))
    write_fixture(src, empty=empty)
    assert invoke(src, stock, threads=threads) == 0
    assert invoke(src, dst, native, threads) == 0
    assert dst.read_bytes() == stock.read_bytes()
    for path in (stock, dst):
        pysam.index(str(path))
    assert Path(f"{dst}.bai").read_bytes() == Path(f"{stock}.bai").read_bytes()
    with pysam.AlignmentFile(src) as source, pysam.AlignmentFile(dst) as reader:
        assert reader.text == source.text
        assert not list(reader.fetch("unused"))
        records = list(reader.fetch("chr1"))
        assert [r.query_name for r in records] == ([] if empty else ["clip", "short", "short"])
        if empty:
            return
        for before, after in zip(source, records, strict=True):
            assert after.to_string().split("\t")[1:11] == before.to_string().split("\t")[1:11]
        assert records[0].get_tags() == AFTER
        for rec in records[1:]:
            assert rec.get_tags() == [("MD", "25"), ("NM", 0), ("CB", "NT"), ("UB", "A")]


@pytest.mark.parametrize("bad", ["CB=T", "UR=N", "CB=T|UR=", "UR=G|CB=", "CB=T|UR=N|CB=", "UR=G|CB=A|UR="])
def test_bad_final_qname_preserves_output(tmp_path, native, bad):
    src, dst = tmp_path / "in.bam", tmp_path / "out.bam"
    write_fixture(src, last=f"bad|{bad}")
    dst.write_bytes(b"prior")
    assert invoke(src, dst, native) == 1
    assert dst.read_bytes() == b"prior"


@pytest.mark.parametrize("suffix", [".bam.bai", ".bam.csi", ".bai", ".csi"])
def test_refuses_existing_index(tmp_path, native, suffix):
    src, dst, index = tmp_path / "in.bam", tmp_path / "out.bam", tmp_path / f"out{suffix}"
    write_fixture(src)
    index.write_bytes(b"index")
    dst.write_bytes(b"prior")
    assert invoke(src, dst, native) == 1
    assert dst.read_bytes() == b"prior"
    assert index.read_bytes() == b"index"


def test_bad_gzip_crc_preserves_destination(tmp_path, native):
    src, dst = tmp_path / "in.bam", tmp_path / "out.bam"
    write_fixture(src)
    data = bytearray(src.read_bytes())
    # Damage the CRC of the record block only, leaving both the header and BGZF EOF marker intact.
    start = int.from_bytes(data[16:18], "little") + 1
    end = start + int.from_bytes(data[start + 16 : start + 18], "little") + 1
    assert end < len(data)
    data[end - 8] ^= 1
    src.write_bytes(data)
    pysam.quickcheck(str(src))
    dst.write_bytes(b"prior")
    assert invoke(src, dst, native) == 1
    assert dst.read_bytes() == b"prior"


def test_truncated_bam_with_valid_compression(tmp_path, native):
    src, dst = tmp_path / "in.bam", tmp_path / "out.bam"
    write_fixture(src)
    with pysam.BGZFile(str(src), "rb") as f:
        decoded = f.read()
    with pysam.BGZFile(str(src), "wb") as f:
        f.write(decoded[:-1])
    pysam.quickcheck(str(src))
    dst.write_bytes(b"prior")
    assert invoke(src, dst, native) == 1
    assert dst.read_bytes() == b"prior"


def test_refuses_overwriting_source_and_zero_threads(tmp_path, native):
    src, dst = tmp_path / "in.bam", tmp_path / "out.bam"
    write_fixture(src)
    original = src.read_bytes()
    assert invoke(src, src, native) == 1
    assert invoke(src, dst, native, threads=0) == 1
    assert src.read_bytes() == original and not dst.exists()


def test_refuses_fifo_destination(tmp_path, native):
    src, dst = tmp_path / "in.bam", tmp_path / "out.bam"
    write_fixture(src)
    os.mkfifo(dst)
    assert invoke(src, dst, native) == 1
    assert dst.is_fifo()


def test_late_failure_after_valid_prefix_preserves_destination(tmp_path, native, capsys):
    src, dst = tmp_path / "in.bam", tmp_path / "out.bam"
    with pysam.AlignmentFile(src, "wb", header=HEADER) as writer:
        record = pysam.AlignedSegment(writer.header)
        record.flag = 4
        record.query_sequence = "ACGTN" * 20
        for i in range(8192):
            record.query_name = f"valid{i}|CB=A|UR=NT"
            writer.write(record)
        record.query_name = "last|CB=A"
        writer.write(record)

    # Prove the filter emitted a large prefix before rejecting the final read.
    with pysam.BGZFile(str(src), "rb") as stream:
        result = subprocess.run([native], input=stream.read(), capture_output=True, check=False)
    assert result.returncode != 0
    assert result.stdout.startswith(b"BAM\x01") and len(result.stdout) > 131072
    dst.write_bytes(b"prior")
    assert invoke(src, dst, native) == 1
    assert dst.read_bytes() == b"prior"
    assert "TAGQNAME native complete" not in capsys.readouterr().err
