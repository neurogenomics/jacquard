#!/usr/bin/env python3
"""Move carmack's pipe-delimited scTIP QNAME fields into proper BAM tags.

carmack writes scTIP read names as `readid|CB=<barcode>|UR=<umi>` so the barcode and the UMI
survive as a SAM QNAME, which is truncated at the first whitespace. Downstream tools read tags,
not names, so the fields are lifted out here and the QNAME is restored to the bare read id.

Self-contained on purpose: it runs inside the carmack container, which has pysam but not this
repository's `core` package.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import pysam

# The QNAME spells the UMI `UR` — the raw, uncorrected UMI — while the BAM tag for it is `UB`.
QNAME_TAGS = {"CB": "CB", "UR": "UB"}


def qname_tags(qname: str) -> tuple[str, dict[str, str]]:
    """Split a carmack QNAME into its bare read id and the BAM tags its fields carry."""
    read_id, *fields = qname.split("|")
    tags = {}
    for field in fields:
        key, separator, value = field.partition("=")
        if separator and key in QNAME_TAGS:
            tags[QNAME_TAGS[key]] = value
    missing = [key for key, tag in QNAME_TAGS.items() if not tags.get(tag)]
    if missing:
        raise ValueError(f"Read '{qname}' carries no {' or '.join(f'{key}=' for key in missing)} field in its QNAME.")
    return read_id, tags


def retag_bam(source: Path, destination: Path, threads: int = 1) -> int:
    """Rewrite every record of `source` into `destination`, returning the number written."""
    written = 0
    with (
        pysam.AlignmentFile(str(source), threads=threads) as reader,
        pysam.AlignmentFile(str(destination), "wb", template=reader, threads=threads) as writer,
    ):
        for record in reader:
            read_id, tags = qname_tags(record.query_name)
            record.query_name = read_id
            for tag, value in tags.items():
                record.set_tag(tag, value, value_type="Z")
            writer.write(record)
            written += 1
    return written


def native_retag(source: Path, destination: Path, threads: int, binary: Path) -> None:
    """Replace the destination only after the decoder, tagger and BAM writer all succeed."""
    source = source.resolve(strict=True)
    if source == destination.resolve() or (destination.exists() and not destination.is_file()) or destination.is_symlink():
        raise ValueError("Need distinct input and output BAM paths")
    for suffix in (".csi", ".bai"):
        if any(os.path.lexists(p) for p in (str(destination) + suffix, destination.with_suffix(suffix))):
            raise ValueError("Refusing to leave a stale output index")
    if threads < 1:
        raise ValueError("Need at least one compression worker")
    pysam.quickcheck(str(source))
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        product = Path(tmp) / "new.bam"
        # A valid BAM prefix can still result from a failed upstream process. Check each
        # exit status and the filter's success signal before publishing anything.
        with tempfile.TemporaryFile(dir=tmp) as status, subprocess.Popen(["gzip", "-dc", str(source)], stdout=subprocess.PIPE) as decode:
            try:
                with subprocess.Popen([binary.resolve(strict=True)], stdin=decode.stdout, stdout=subprocess.PIPE, stderr=status) as tagger:
                    decode.stdout.close()
                    try:
                        # Use the installed HTSlib to frame and compress the records. Suppress
                        # the extra program header so this matches AlignmentFile(template=...).
                        pysam.view(
                            "--no-PG",
                            "-@",
                            str(threads),
                            "-b",
                            "-o",
                            str(product),
                            f"/dev/fd/{tagger.stdout.fileno()}",
                            catch_stdout=False,
                        )
                    finally:
                        tagger.stdout.close()
                    status_code = tagger.wait()
                    status.seek(0)
                    if status_code or status.read(64) != b"retag-v1 complete\n":
                        raise ValueError("Native tagger failed or did not confirm completion. Check BAM and CB/UR fields.")
            finally:
                decode.stdout.close()
            if decode.wait():
                raise ValueError("BAM decompression failed")
        pysam.quickcheck(str(product))
        os.replace(product, destination)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--native", type=Path, help="Use the specified local Blood tagger for BAM input")
    args = parser.parse_args(argv)

    try:
        if args.native is None:
            retag_bam(args.input, args.output, args.threads)
        else:
            native_retag(args.input, args.output, args.threads, args.native)
            print("TAGQNAME native complete", file=sys.stderr)
    except (ValueError, OSError, pysam.SamtoolsError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
