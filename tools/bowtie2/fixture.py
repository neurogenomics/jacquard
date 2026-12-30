"""Small artificial reference with known pair positions in two gzip members."""

import gzip
import random
import sys
from pathlib import Path


def reverse_complement(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write_fixture(root):
    rng = random.Random(314159)
    ref = "".join(rng.choices("ACGT", k=4096))
    (root / "ref.fa").write_text(">fixture\n" + ref + "\n")
    # Separate single-end, local-mode check. A mismatch at the junction fixes the clipping boundary.
    flank = "C" if ref[1499] != "C" else "A"
    clipped = flank * 59 + ref[1500:1578]
    (root / "clip.fq").write_text(f"@clip\n{clipped}\n+\n{'I' * len(clipped)}\n")
    # The second pair overlaps. The third has one substitution and the last cannot map.
    pairs = []
    for name, start, span, size in [("normal", 100, 180, 75), ("short", 600, 55, 40), ("snp", 900, 220, 78)]:
        left = ref[start : start + size]
        if name == "snp":
            left = left[:20] + ("A" if left[20] != "A" else "T") + left[21:]
        right = reverse_complement(ref[start + span - size : start + span])
        pairs.append((name, left, right))
    pairs.append(("ambiguous", "N" * 65, "N" * 65))
    for mate in [1, 2]:
        with (root / f"mate{mate}.fq.gz").open("wb") as out:
            for group in (pairs[:2], pairs[2:]):
                with gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as stream:
                    for pair in group:
                        seq = pair[mate]
                        stream.write(f"@{pair[0]}/{mate}\n{seq}\n+\n{'I' * len(seq)}\n".encode())

        damaged = bytearray((root / f"mate{mate}.fq.gz").read_bytes())
        damaged[-8] ^= 1
        (root / f"damaged{mate}.fq.gz").write_bytes(damaged)


if __name__ == "__main__":
    write_fixture(Path(sys.argv[1]))
