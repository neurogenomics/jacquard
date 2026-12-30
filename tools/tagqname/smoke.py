"""Generate and check coordinate-sorted records inside the developer image."""

import sys
from pathlib import Path

import pysam

HEADER = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "synthetic", "LN": 2000000}, {"SN": "unused", "LN": 20}]}
GROUPS = 1024


def generate():
    with pysam.AlignmentFile("input.bam", "wb", header=HEADER) as writer:
        for group in range(GROUPS):
            start = group * 1000
            for i, (fields, cigar, sequence, md) in enumerate(
                [
                    ("CB=ACNG|UR=T", "31M", "A" * 31, "31"),
                    ("CB=ACNG|UR=T", "31M", "G" * 31, "31"),
                    ("UR=A|misc|CB=G|UR=TN", "59S78M", "N" * 59 + "A" * 78, "9T68"),
                    ("CB=A|CB=TT|UR=ACGT", "13M77N65M", "C" * 78, "78"),
                ]
            ):
                record = pysam.AlignedSegment(writer.header)
                record.query_name = f"read{group}.{max(i,1)}|{fields}"
                record.reference_id = 0
                record.reference_start = start + 8 * i
                record.mapping_quality = 60
                record.cigarstring = cigar
                record.query_sequence = sequence
                record.set_tags([("NM", int(i == 2)), ("MD", md)])
                if i < 2:
                    record.flag = 99 if i == 0 else 147
                    record.next_reference_id = 0
                    record.next_reference_start = start + 8 * (1 - i)
                    record.template_length = 39 if i == 0 else -39
                    record.query_qualities = [32] * len(sequence)
                if i == 3:
                    record.set_tag("CB", "old")
                    record.set_tag("UB", 10)
                    record.set_tag("CB", "second", replace=False)
                writer.write(record)


def verify(route):
    (bam,) = Path(route).glob("*/*/check.bam")
    task = bam.parent
    marker = (task / ".command.err").read_text().splitlines().count("TAGQNAME native complete")
    if marker != int(route == "native"):
        raise ValueError("Unexpected execution route")
    pysam.index(str(bam))
    with pysam.AlignmentFile(bam) as data:
        if data.count("synthetic", read_callback="nofilter") != GROUPS * 4 or data.count("unused") != 0:
            raise ValueError("Unexpected indexed count")
        expected = [
            [("CB", "ACNG"), ("UB", "T")],
            [("CB", "ACNG"), ("UB", "T")],
            [("UB", "TN"), ("CB", "G")],
            [("CB", "second"), ("CB", "TT"), ("UB", "ACGT")],
        ]
        for j, record in enumerate(data.fetch("synthetic")):
            group, i = divmod(j, 4)
            if record.query_name != f"read{group}.{max(i,1)}" or record.get_tags()[2:] != expected[i]:
                raise ValueError("Unexpected name or ordered tags")
    return bam.read_bytes(), Path(str(bam) + ".bai").read_bytes()


if __name__ == "__main__":
    if sys.argv[1:] == ["generate"]:
        generate()
    elif sys.argv[1:] == ["verify"]:
        if verify("python") != verify("native"):
            raise SystemExit("BAM or BAI differs from Python")
        print("Native execution confirmed. All indexed records, BAM and BAI match Python.")
    else:
        raise SystemExit("Expected generate or verify")
