"""Check the independent linear-dedup fixture winners in the published runtime."""

from collections import defaultdict
from pathlib import Path


def check(path):
    import pysam

    winners = {
        "diffcell_A",
        "diffcell_B",
        "diffchrom_1",
        "diffchrom_2",
        "dup_high_as",
        "filler_between_revdup",
        "noas_alone",
        "revdup_base",
        "scored_winner",
    }
    pairs = defaultdict(list)
    with pysam.AlignmentFile(path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary or not read.is_paired:
                raise ValueError("Unexpected non-primary or unpaired alignment")
            pairs[read.query_name].append((read.is_read1, read.is_read2))
    if set(pairs) != winners or any(sorted(mates) != [(False, True), (True, False)] for mates in pairs.values()):
        raise ValueError("Wrong duplicate winners or incomplete pairs")
    with pysam.AlignmentFile(path, "rb") as bam:
        ordered = [read.to_string() for read in bam.fetch(until_eof=True)]
    with pysam.AlignmentFile(path, "rb", require_index=True) as bam:
        if [read.to_string() for read in bam.fetch()] != ordered:
            raise ValueError("Indexed alignments differ from sequential reads")


if __name__ == "__main__":
    check(Path("/result/sample.linear_dedup.bam"))
