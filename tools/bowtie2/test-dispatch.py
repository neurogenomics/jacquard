"""Check failure propagation in the comparison image using only the synthetic fixture."""

import gzip
import subprocess
import tempfile
from pathlib import Path

LAUNCHER = "/opt/conda/bin/bowtie2"


def check(r1, r2, *, success=False, index="s/ref", message=True):
    command = [LAUNCHER, "-x", index, "-1", str(r1), "-2", str(r2), "--reorder"]
    result = subprocess.run(command, capture_output=True, timeout=20, check=False)
    if success:
        assert result.returncode == 0, result.stderr
        assert len([r for r in result.stdout.splitlines() if not r.startswith(b"@")]) == 8
    else:
        assert result.returncode != 0, "bad input succeeded"
        if message:
            assert b"paired gzip" in result.stderr, result.stderr


def test():
    assert b"version" in subprocess.check_output([LAUNCHER, "--version"])
    left, right = Path("mate1.fq.gz"), Path("mate2.fq.gz")
    check(left, right, success=True)
    with tempfile.TemporaryDirectory() as tmp:
        bad = Path(tmp) / "damaged.fq.gz"
        damaged = []
        for mate in (left, right):
            path = Path(tmp) / mate.name
            crc = bytearray(mate.read_bytes())
            crc[-8] ^= 1
            path.write_bytes(crc)
            damaged.append(path)
        check(*damaged)
        for mate in (left, right):
            data = mate.read_bytes()
            crc = bytearray(data)
            crc[-8] ^= 1
            raw = gzip.decompress(data)
            for invalid in (
                crc,
                data[:-4],
                data + b"bad",
                gzip.compress(b""),
                gzip.compress(raw[:-2]),
            ):
                bad.write_bytes(invalid)
                check(bad if mate == left else left, bad if mate == right else right)
        bad.write_bytes(gzip.compress(b"".join(raw.splitlines(keepends=True)[:4])))
        check(left, bad)
        bad.write_bytes(gzip.compress(b""))
        check(bad, bad)
        check(left, Path(tmp) / "missing.gz")
        check(left, str(right) + "," + str(right))
        # The decompressed stream exceeds pipe capacity. A failed index lookup
        # must release both producers even if neither mate has been drained.
        bad.write_bytes(left.read_bytes() * 2048)
        check(bad, bad, index="absent", message=False)


if __name__ == "__main__":
    test()
