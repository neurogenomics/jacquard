#!/usr/bin/env python3
"""Upstream QC, read-fate conservation ledger, 4-bucket rRNA screen, molecule histogram, and contract emitter.

Bridges upstream `neurogenomics/jacquard` runs with downstream single-cell TIP-seq / multiome analysis
and `agentic-lab` governance contracts:

1. GTF-independent 4-bucket rRNA attribution (`mt_rrna`, `nuclear_45s_5s`, `standin_contigs`, `non_rrna`)
   reported on both `raw` and `mapped` read denominators, exposing unannotated 12S/16S mt-rRNA, 45S/5S
   rDNA multimappers, and 10x GTF stand-in capture loci (`FP671120.*`, `FP236383.*`, `MTRNR2L*`, `AC105402.3`).
2. Branch-local scTIP read-fate ledger (`raw_pairs`, `aligned`, `pre_umi_filtered`, `umi_in`,
   `umi_dedup_removed`, `umi_out`, `linear_dedup_out`) enforcing exact additive conservation so
   pre-UMI MAPQ / proper-pair losses are never conflated with `umi_tools` duplicate removal.
3. Pre-dedup molecule multiplicity histogram (`<sample>.molecule_histogram.tsv`) keyed on
   `(CB, chrom, strand, R1 5' cut)` (plus `<50 ms` exact analytical rarefaction and 2x-capped
   Good-Toulmin saturation evaluation), retiring 7-hour local BAM re-alignment for saturation curves.
4. Automated `QC_FLAGS.tsv` anomaly alerts catching Phred-independent NovaSeq 2-colour dark-cycle
   poly-G R2 libraries, empty constructs, and 0-passing-arm samples dropped silently when
   `--fail_on_no_arms false`.
5. Draft-2020-12 schema-validated `agentic-lab` `ExecutionReceipt` JSON (`<run>.execution_receipt.json`).
"""

from __future__ import annotations

import argparse
import base64
import csv
import datetime
import gzip
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import sys
import zlib
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

try:
    import pysam
except ImportError:  # pragma: no cover - optional when running pure-FASTQ/log modes in bare containers
    pysam = None  # type: ignore[assignment]

try:
    import jsonschema
    import referencing
except ImportError:  # pragma: no cover - optional fallback in minimal runtime containers
    jsonschema = None  # type: ignore[assignment]
    referencing = None  # type: ignore[assignment]


LIBRARY_BARCODE = "_library"

RRNA_BUCKETS: tuple[str, str, str, str] = (
    "mt_rrna",
    "nuclear_45s_5s",
    "standin_contigs",
    "non_rrna",
)

DEFAULT_STANDIN_PREFIXES: tuple[str, ...] = (
    "FP671120.",
    "FP236383.",
    "MTRNR2L",
    "AC105402.3",
    "Gm42418",
    "AY036118",
)
DEFAULT_RRNA_STANDIN_PREFIXES: tuple[str, ...] = DEFAULT_STANDIN_PREFIXES

COMBINED_REFERENCE_PREFIXES: tuple[str, ...] = (
    "GRCh38_",
    "hg38_",
    "mm10___",
    "mm10_",
    "GRCm38_",
    "GRCm39_",
)

_GENOME_PREFIX_RE = re.compile(r"^(?:GRCh38_|hg38_|mm10___|mm10_|GRCm38_|GRCm39_)", re.IGNORECASE)

# Mitochondrial 12S/16S rRNA coordinate intervals (0-based half-open) on common human/mouse builds
MT_RRNA_INTERVALS: dict[str, tuple[int, int]] = {
    "chrM": (647, 3230),
    "MT": (647, 3230),
    "GRCh38_chrM": (647, 3230),
    "hg38_chrM": (647, 3230),
    "mm10_chrM": (68, 2634),
    "GRCm38_chrM": (68, 2634),
    "GRCm39_chrM": (68, 2634),
}

MT_RRNA_GENE_TOKENS: frozenset[str] = frozenset(
    {
        "MT-RNR1",
        "MT-RNR2",
        "MT_RNR1",
        "MT_RNR2",
        "MTRNR1",
        "MTRNR2",
        "ENSG00000211459",
        "ENSG00000210082",
        "ENSMUSG00000064337",
        "ENSMUSG00000064339",
    }
)

NUCLEAR_RDNA_CONTIG_PREFIXES: tuple[str, ...] = (
    "GL000220",
    "KI270733",
    "CHRUN_GL000220",
    "CHR21_KI270733",
    "BK000964",
    "U13369",
    "NR_046235",
    "NR_003286",
    "NR_003287",
    "NR_003285",
    "NR_023363",
)

NUCLEAR_RDNA_GENE_PREFIXES: tuple[str, ...] = (
    "RNA45S",
    "RNA28S",
    "RNA18S",
    "RNA5-8S",
    "RNA5.8S",
    "RNA5S",
    "RN45S",
    "RN28S",
    "RN18S",
    "RN5-8S",
    "RN5S",
)

# Full-length mature human + mouse nuclear (18S, 5.8S, 28S, 5S) and mitochondrial (12S, 16S) rRNA
# NCBI RefSeq reference panel (`assets/rrna_mature_panel.fa.gz`, with embedded zlib+base64 fallback for
# standalone Nextflow container `$PATH` staging):
#   Human: NR_003286.4 (18S), NR_003285.3 (5.8S), NR_003287.4 (28S, 5070 nt), NR_023363.1 (5S),
#          NC_012920.1:648-1601 (MT-RNR1 12S), NC_012920.1:1671-3229 (MT-RNR2 16S)
#   Mouse: NR_003278.3 (18S), NR_003280.2 (5.8S), NR_003279.1 (28S, 4730 nt), NR_030686.1 (5S),
#          NC_005089.1:70-1024 (mt-Rnr1 12S), NC_005089.1:1094-2675 (mt-Rnr2 16S)
_EMBEDDED_RRNA_PANEL_ZLIB_B64 = (
    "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"
    "mtVyi3lQLeps/MCjJ2JWIEtxh5kpbijvfzLCVfQ="
)

PRIMER_D = "TTCCAGACCGACAAGTTAAGCC"
PRIMER_C = "TGTGTATAAGGACCTCGTTGCC"
PRIMER_A = "ATGGAAGCCGACGAATTAGACC"
TN5_ME = "AGATGTGTATAAGAGACAG"

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _is_low_complexity_kmer(kmer: str) -> bool:
    """Drop homopolymer-dominated or low-dinucleotide-diversity k-mers (Hiru/Astra 05_rrna filter)."""
    counts = Counter(kmer)
    if max(counts.values()) > 0.6 * len(kmer):
        return True
    if any(base * 10 in kmer for base in "ACGT"):
        return True
    dinucs = {kmer[idx : idx + 2] for idx in range(len(kmer) - 1)}
    return len(dinucs) <= 4


def load_rrna_mature_panel(panel_path: Path | None = None) -> list[tuple[str, str, str]]:
    """Load `(entry_id, bucket_group, sequence)` records from `assets/rrna_mature_panel.fa.gz` or embedded fallback."""
    resolved = panel_path
    if resolved is None:
        candidate = Path(__file__).resolve().parents[1] / "assets" / "rrna_mature_panel.fa.gz"
        if candidate.is_file():
            resolved = candidate
    if resolved is not None and resolved.is_file():
        opener = gzip.open if str(resolved).endswith(".gz") else open
        with opener(resolved, "rt", encoding="utf-8") as fh:
            raw_text = fh.read()
    else:
        raw_text = zlib.decompress(base64.b64decode(_EMBEDDED_RRNA_PANEL_ZLIB_B64)).decode("utf-8")

    entries: list[tuple[str, str, str]] = []
    cur_id = ""
    cur_group = ""
    buf: list[str] = []
    for raw_line in raw_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id and buf:
                entries.append((cur_id, cur_group, "".join(buf)))
            parts = line[1:].split("|")
            cur_id = parts[0]
            cur_group = parts[2] if len(parts) >= 3 else ("mt_rrna" if "MT" in cur_id.upper() or "RNR" in cur_id.upper() else "nuclear_45s_5s")
            buf = []
        else:
            buf.append(line.upper())
    if cur_id and buf:
        entries.append((cur_id, cur_group, "".join(buf)))
    return entries


def build_rrna_panel_kmer_tables(
    k: int = 31,
    panel_entries: Sequence[tuple[str, str, str]] | None = None,
) -> tuple[frozenset[str], frozenset[str], frozenset[str]]:
    """Build disjoint `(mt_rrna_kmers, nuclear_45s_5s_kmers, ambiguous_kmers)` across both strands."""
    entries = list(panel_entries) if panel_entries is not None else load_rrna_mature_panel()
    by_kmer: dict[str, set[str]] = defaultdict(set)
    for _entry_id, group, seq in entries:
        if len(seq) < k:
            continue
        for idx in range(len(seq) - k + 1):
            sub = seq[idx : idx + k]
            if "N" in sub or _is_low_complexity_kmer(sub):
                continue
            by_kmer[sub].add(group)
            by_kmer[_revcomp(sub)].add(group)
    mt_set = frozenset(km for km, groups in by_kmer.items() if groups == {"mt_rrna"})
    nuc_set = frozenset(km for km, groups in by_kmer.items() if groups == {"nuclear_45s_5s"})
    amb_set = frozenset(km for km, groups in by_kmer.items() if len(groups) > 1)
    return mt_set, nuc_set, amb_set


RRNA_PANEL_ENTRIES: tuple[tuple[str, str, str], ...] = tuple(load_rrna_mature_panel())
MT_RRNA_KMERS_31, NUCLEAR_45S_5S_KMERS_31, AMBIGUOUS_RRNA_KMERS_31 = build_rrna_panel_kmer_tables(k=31, panel_entries=RRNA_PANEL_ENTRIES)
MT_RRNA_KMERS_16, NUCLEAR_45S_5S_KMERS_16, _ = build_rrna_panel_kmer_tables(k=16, panel_entries=RRNA_PANEL_ENTRIES)


# ---------------------------------------------------------------------------
# Embedded Draft-2020-12 agentic-lab ExecutionReceipt & Common Schemas
# ---------------------------------------------------------------------------

EMBEDDED_AGENTIC_LAB_SCHEMAS: dict[str, dict[str, Any]] = {
    "common.schema.json": {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "https://github.com/neurogenomics/agentic-lab/contracts/common.schema.json",
        "title": "Shared definitions",
        "$defs": {
            "SourceRef": {
                "type": "object",
                "required": ["namespace", "native_id"],
                "additionalProperties": False,
                "properties": {
                    "namespace": {"type": "string", "pattern": "^[a-z][a-z0-9-]*:[a-z][a-z0-9_-]*$"},
                    "native_id": {"type": "string", "minLength": 1},
                    "version": {"type": "string", "minLength": 1},
                    "url": {"type": "string", "format": "uri"},
                },
            },
            "ContentHash": {"type": "string", "pattern": "^sha256:[0-9a-f]{64}$"},
            "Timestamp": {"type": "string", "format": "date-time"},
            "Actor": {
                "type": "object",
                "required": ["type", "id"],
                "additionalProperties": False,
                "properties": {
                    "type": {"enum": ["person", "agent", "service"]},
                    "id": {"type": "string", "minLength": 1},
                    "display_name": {"type": "string"},
                },
            },
            "Person": {
                "allOf": [
                    {"$ref": "common.schema.json#/$defs/Actor"},
                    {"properties": {"type": {"const": "person"}}, "required": ["type"]},
                ]
            },
        },
    },
    "execution-receipt.schema.json": {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "https://github.com/neurogenomics/agentic-lab/contracts/execution-receipt.schema.json",
        "title": "ExecutionReceipt",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "schema_version",
            "request_id",
            "idempotency_key",
            "capability",
            "status",
            "requested_by",
            "requested_at",
        ],
        "properties": {
            "schema_version": {"const": "0.1.0"},
            "request_id": {"type": "string"},
            "idempotency_key": {"type": "string", "minLength": 8},
            "capability": {"type": "string"},
            "requested_by": {"$ref": "common.schema.json#/$defs/Actor"},
            "requested_at": {"type": "string", "format": "date-time"},
            "approval": {
                "type": "object",
                "required": ["approved_by", "approved_at", "scope"],
                "additionalProperties": False,
                "properties": {
                    "approved_by": {"$ref": "common.schema.json#/$defs/Person"},
                    "approved_at": {"type": "string", "format": "date-time"},
                    "scope": {"type": "string"},
                },
            },
            "inputs": {
                "type": "array",
                "items": {
                    "type": "object",
                    "required": ["name"],
                    "additionalProperties": False,
                    "properties": {
                        "name": {"type": "string"},
                        "source": {"$ref": "common.schema.json#/$defs/SourceRef"},
                        "content_hash": {"$ref": "common.schema.json#/$defs/ContentHash"},
                        "value": {},
                    },
                },
            },
            "code_version": {"type": "string"},
            "reference_versions": {"type": "object", "additionalProperties": {"type": "string"}},
            "status": {
                "enum": ["proposed", "authorized", "running", "succeeded", "failed", "cancelled", "unknown"],
            },
            "started_at": {"type": "string", "format": "date-time"},
            "ended_at": {"type": "string", "format": "date-time"},
            "outputs": {"type": "array", "items": {"$ref": "common.schema.json#/$defs/SourceRef"}},
            "failure": {"type": "string"},
        },
        "allOf": [
            {
                "if": {
                    "properties": {"status": {"enum": ["authorized", "running", "succeeded", "failed", "unknown"]}},
                    "required": ["status"],
                },
                "then": {"required": ["approval"]},
            },
            {
                "if": {"properties": {"status": {"const": "succeeded"}}, "required": ["status"]},
                "then": {"required": ["approval", "code_version", "ended_at"]},
            },
        ],
    },
}


class ReadFateConservationError(ValueError):
    """Raised when a branch-local scTIP read-fate ledger violates additive conservation."""


# ---------------------------------------------------------------------------
# 1. Four-Bucket GTF-Independent rRNA Attribution
# ---------------------------------------------------------------------------


def _strip_genome_prefix(token: str) -> str:
    return _GENOME_PREFIX_RE.sub("", token.strip())


def is_standin_rrna_feature(
    feature_or_contig: str,
    standin_prefixes: Sequence[str] = DEFAULT_STANDIN_PREFIXES,
) -> bool:
    """Return True if a gene symbol, feature ID, or contig name is a 10x GTF rRNA stand-in / NUMT / mouse Gm42418 locus."""
    token = _strip_genome_prefix(feature_or_contig)
    if not token:
        return False
    upper = token.upper()
    return any(upper == p.upper() or upper.startswith(p.upper()) for p in standin_prefixes)


def _count_kmer_hits(seq: str, k: int, mt_table: frozenset[str], nuc_table: frozenset[str]) -> tuple[int, int]:
    if len(seq) < k:
        return 0, 0
    mt_hits = 0
    nuc_hits = 0
    for idx in range(len(seq) - k + 1):
        sub = seq[idx : idx + k]
        if sub in mt_table:
            mt_hits += 1
        elif sub in nuc_table:
            nuc_hits += 1
    return mt_hits, nuc_hits


def classify_rrna_sequence(
    seq: str,
    k: int = 31,
    *,
    min_hits: int = 3,
    mate_seq: str | None = None,
) -> str:
    """Classify a read (or paired mates) into (`mt_rrna`, `nuclear_45s_5s`, `non_rrna`) via full-length mature rRNA 31-mers."""
    s1 = seq.strip().upper()
    s2 = mate_seq.strip().upper() if mate_seq else ""
    max_len = max(len(s1), len(s2))
    if max_len < 16:
        return "non_rrna"

    use_k = 31 if (k >= 31 and max_len >= 31) else 16
    mt_table = MT_RRNA_KMERS_31 if use_k == 31 else MT_RRNA_KMERS_16
    nuc_table = NUCLEAR_45S_5S_KMERS_31 if use_k == 31 else NUCLEAR_45S_5S_KMERS_16

    mt_1, nuc_1 = _count_kmer_hits(s1, use_k, mt_table, nuc_table)
    mt_2, nuc_2 = _count_kmer_hits(s2, use_k, mt_table, nuc_table) if s2 else (0, 0)
    mt_hits = mt_1 + mt_2
    nuc_hits = nuc_1 + nuc_2
    total_hits = mt_hits + nuc_hits

    eff_windows = max(0, len(s1) - use_k + 1) + (max(0, len(s2) - use_k + 1) if s2 else 0)
    req_hits = min(min_hits, max(1, eff_windows))
    if total_hits < req_hits:
        return "non_rrna"
    return "mt_rrna" if mt_hits >= nuc_hits else "nuclear_45s_5s"


def classify_rrna_record(
    record: Mapping[str, Any] | str,
    standin_prefixes: Sequence[str] = DEFAULT_STANDIN_PREFIXES,
) -> tuple[str, bool]:
    """Classify one read or alignment record into the 4 mutually exclusive rRNA buckets.

    Returns `(bucket, is_mapped)` where `bucket` is one of:
      - `mt_rrna`
      - `nuclear_45s_5s`
      - `standin_contigs` (`FP671120.*`, `FP236383.*`, `MTRNR2L*`, `AC105402.3`, `Gm42418`, `AY036118`)
      - `non_rrna`
    """
    if isinstance(record, str):
        return classify_rrna_sequence(record), False

    is_mapped = bool(record.get("mapped", bool(record.get("chrom") or record.get("gene") or record.get("feature"))))
    gene = _strip_genome_prefix(str(record.get("gene") or record.get("feature") or ""))
    gene_id = _strip_genome_prefix(str(record.get("gene_id") or ""))
    chrom_raw = str(record.get("chrom") or record.get("contig") or "").strip()
    chrom_stripped = _strip_genome_prefix(chrom_raw)
    pos_raw = record.get("pos", record.get("start"))
    seq = str(record.get("seq") or record.get("sequence") or "").strip()
    mate_seq = str(record.get("mate_seq") or record.get("seq2") or "").strip() or None

    # 1. Explicit 10x GTF rRNA/NUMT/Gm42418 stand-in features or contigs
    for tok in (gene, gene_id, chrom_raw, chrom_stripped):
        if tok and is_standin_rrna_feature(tok, standin_prefixes=standin_prefixes):
            return "standin_contigs", is_mapped

    # 2. Mitochondrial 12S/16S rRNA by gene token or unannotated chrM:648-3229 / mm10_chrM:70-2675 interval
    if gene.upper() in MT_RRNA_GENE_TOKENS or gene_id.split(".")[0].upper() in MT_RRNA_GENE_TOKENS:
        return "mt_rrna", is_mapped
    iv_key = chrom_raw if chrom_raw in MT_RRNA_INTERVALS else (chrom_stripped if chrom_stripped in MT_RRNA_INTERVALS else None)
    if iv_key is not None and pos_raw is not None:
        iv_start, iv_end = MT_RRNA_INTERVALS[iv_key]
        pos = int(pos_raw)
        end = int(record.get("end", pos + max(len(seq), 1)))
        if pos < iv_end and end > iv_start:
            return "mt_rrna", is_mapped

    # 3. Nuclear 45S / 5S rDNA contigs (`GL000220.1`, `KI270733.1`, etc.) or rRNA gene prefixes
    chrom_up = chrom_stripped.upper()
    gene_up = gene.upper()
    if chrom_up and any(chrom_up.startswith(pref) for pref in NUCLEAR_RDNA_CONTIG_PREFIXES):
        return "nuclear_45s_5s", is_mapped
    if gene_up and any(gene_up.startswith(pref) for pref in NUCLEAR_RDNA_GENE_PREFIXES):
        return "nuclear_45s_5s", is_mapped

    # 4. GTF-independent full-length mature rRNA 31-mer lookup (catches unannotated multimappers & unmapped rRNA)
    if seq or mate_seq:
        seq_bucket = classify_rrna_sequence(seq, mate_seq=mate_seq)
        if seq_bucket != "non_rrna":
            return seq_bucket, is_mapped

    return "non_rrna", is_mapped


def _finalize_bucket_denom(
    counts: Mapping[str, int],
    sample: str,
    denom_name: str,
    *,
    status: str | None = None,
) -> dict[str, Any]:
    norm_counts: dict[str, int] = {}
    for bucket in RRNA_BUCKETS:
        val = int(counts.get(bucket, 0))
        if val < 0:
            raise ValueError(f"Sample '{sample}' ({denom_name}): negative rRNA bucket count {bucket}={val}")
        norm_counts[bucket] = val
    total = sum(norm_counts.values())
    if total > 0:
        fractions = {b: norm_counts[b] / total for b in RRNA_BUCKETS}
        if abs(sum(fractions.values()) - 1.0) > 1e-9:
            raise AssertionError("4-bucket rRNA fractions failed unit-sum conservation")
        total_rrna_frac = 1.0 - fractions["non_rrna"]
        resolved_status = status or "measured"
    else:
        fractions = {b: 0.0 for b in RRNA_BUCKETS}
        total_rrna_frac = 0.0
        resolved_status = status or "unmeasured"
    return {
        "denominator": total,
        "status": resolved_status,
        "counts": norm_counts,
        "fractions": fractions,
        "total_rrna_frac": total_rrna_frac,
    }


def compute_rrna_4bucket(
    records: Iterable[Mapping[str, Any] | str] | None = None,
    *,
    sample: str = "sample",
    raw_counts: Mapping[str, int] | None = None,
    mapped_counts: Mapping[str, int] | None = None,
    prepared_counts: Mapping[str, int] | None = None,
    raw_status: str | None = None,
    mapped_status: str | None = None,
    prepared_status: str | None = None,
    standin_prefixes: Sequence[str] = DEFAULT_STANDIN_PREFIXES,
) -> dict[str, Any]:
    """Compute GTF-independent 4-bucket rRNA attribution on `raw`, `mapped`, and optional `prepared_star_input` denominators."""
    if raw_counts is not None or mapped_counts is not None or prepared_counts is not None:
        if raw_counts is None or mapped_counts is None:
            raise ValueError("Both raw_counts and mapped_counts must be supplied when passing pre-tallied counts.")
        unknown_keys = (set(raw_counts) | set(mapped_counts) | set(prepared_counts or {})) - set(RRNA_BUCKETS)
        if unknown_keys:
            raise ValueError(f"Unrecognised rRNA bucket key(s): {sorted(unknown_keys)}")
        raw_res = _finalize_bucket_denom(raw_counts, sample, "raw", status=raw_status)
        map_res = _finalize_bucket_denom(mapped_counts, sample, "mapped", status=mapped_status)
        if raw_res["denominator"] > 0 and map_res["denominator"] > raw_res["denominator"]:
            raise ValueError(f"Sample '{sample}': mapped denominator ({map_res['denominator']}) exceeds raw denominator ({raw_res['denominator']})")
        out: dict[str, Any] = {"sample": sample, "raw": raw_res, "mapped": map_res}
        if prepared_counts is not None:
            out["prepared_star_input"] = _finalize_bucket_denom(prepared_counts, sample, "prepared_star_input", status=prepared_status)
        return out

    raw_tally: Counter[str] = Counter()
    map_tally: Counter[str] = Counter()
    for rec in records or ():
        weight = int(rec.get("count", 1)) if isinstance(rec, Mapping) else 1
        if weight < 0:
            raise ValueError(f"Negative record count weight {weight}")
        bucket, is_mapped = classify_rrna_record(rec, standin_prefixes=standin_prefixes)
        raw_tally[bucket] += weight
        if is_mapped:
            map_tally[bucket] += weight

    return {
        "sample": sample,
        "raw": _finalize_bucket_denom(raw_tally, sample, "raw", status=raw_status),
        "mapped": _finalize_bucket_denom(map_tally, sample, "mapped", status=mapped_status),
    }


def compute_masked_exonic_sense_ratio(
    gene_counts: Mapping[str, float],
    genefull_counts: Mapping[str, float],
    standin_prefixes: Sequence[str] = DEFAULT_STANDIN_PREFIXES,
) -> dict[str, float]:
    """Compare unmasked vs stand-in-masked `Gene / GeneFull` exonic-sense ratio."""
    all_genes = set(gene_counts) | set(genefull_counts)
    unmasked_gene = sum(float(gene_counts.get(g, 0.0)) for g in all_genes)
    unmasked_full = sum(float(genefull_counts.get(g, 0.0)) for g in all_genes)

    kept_genes = [g for g in all_genes if not is_standin_rrna_feature(g, standin_prefixes=standin_prefixes)]
    masked_gene = sum(float(gene_counts.get(g, 0.0)) for g in kept_genes)
    masked_full = sum(float(genefull_counts.get(g, 0.0)) for g in kept_genes)
    standin_full = unmasked_full - masked_full

    return {
        "unmasked_ratio": (unmasked_gene / unmasked_full) if unmasked_full > 0 else 0.0,
        "masked_ratio": (masked_gene / masked_full) if masked_full > 0 else 0.0,
        "standin_umi_frac": (standin_full / unmasked_full) if unmasked_full > 0 else 0.0,
        "umi_non_rrna_standin": masked_full,
    }


def write_rrna_4bucket_tsv(rrna_result: Mapping[str, Any], out_path: Path) -> Path:
    """Write `<sample>.rrna_4bucket.tsv` with `raw`, optional `prepared_star_input`, and `mapped` denominator rows."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    sample = str(rrna_result["sample"])
    header = [
        "sample",
        "denominator_kind",
        "denominator_reads",
        "mt_rrna",
        "nuclear_45s_5s",
        "standin_contigs",
        "non_rrna",
        "frac_mt_rrna",
        "frac_nuclear_45s_5s",
        "frac_standin_contigs",
        "frac_non_rrna",
        "total_rrna_frac",
        "measurement_status",
    ]
    denom_order = ["raw", "mapped"]
    if "prepared_star_input" in rrna_result:
        denom_order = ["raw", "prepared_star_input", "mapped"]
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(header)
        for kind in denom_order:
            block = rrna_result[kind]
            c = block["counts"]
            f = block["fractions"]
            status = str(block.get("status", "measured" if int(block["denominator"]) > 0 else "unmeasured"))
            writer.writerow(
                [
                    sample,
                    kind,
                    int(block["denominator"]),
                    int(c["mt_rrna"]),
                    int(c["nuclear_45s_5s"]),
                    int(c["standin_contigs"]),
                    int(c["non_rrna"]),
                    f"{f['mt_rrna']:.6f}",
                    f"{f['nuclear_45s_5s']:.6f}",
                    f"{f['standin_contigs']:.6f}",
                    f"{f['non_rrna']:.6f}",
                    f"{float(block['total_rrna_frac']):.6f}",
                    status,
                ]
            )
    return out_path


# ---------------------------------------------------------------------------
# 2. Branch-Local Pre-UMI vs umi_tools Read-Fate Ledger
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ReadFateLedger:
    sample: str
    tgidx: str
    raw_pairs: int
    aligned: int
    pre_umi_filtered: int
    umi_in: int
    umi_dedup_removed: int
    umi_out: int
    linear_dedup_out: int
    linear_dedup_removed: int
    linear_dedup_ineligible: int = 0
    arm_reads: int | None = None
    post_trim_pairs: int | None = None
    unaligned: int | None = None
    concordant_unique: int | None = None
    concordant_multi: int | None = None
    min_mapq: int = 30

    def to_dict(self) -> dict[str, Any]:
        return {
            "sample": self.sample,
            "tgidx": self.tgidx,
            "raw_pairs": self.raw_pairs,
            "arm_reads": self.arm_reads,
            "post_trim_pairs": self.post_trim_pairs,
            "unaligned": self.unaligned,
            "concordant_unique": self.concordant_unique,
            "concordant_multi": self.concordant_multi,
            "aligned": self.aligned,
            "pre_umi_filtered": self.pre_umi_filtered,
            "umi_in": self.umi_in,
            "umi_dedup_removed": self.umi_dedup_removed,
            "umi_out": self.umi_out,
            "linear_dedup_ineligible": self.linear_dedup_ineligible,
            "linear_dedup_removed": self.linear_dedup_removed,
            "linear_dedup_out": self.linear_dedup_out,
            "min_mapq": self.min_mapq,
        }


def validate_read_fate_ledger(ledger: Mapping[str, Any] | ReadFateLedger) -> ReadFateLedger:
    """Enforce exact branch-local additive conservation across the scTIP alignment and dedup chain."""
    data = ledger.to_dict() if isinstance(ledger, ReadFateLedger) else dict(ledger)
    required = (
        "raw_pairs",
        "aligned",
        "pre_umi_filtered",
        "umi_in",
        "umi_dedup_removed",
        "umi_out",
        "linear_dedup_out",
    )
    missing = [k for k in required if k not in data or data[k] is None]
    if missing:
        raise ReadFateConservationError(
            f"Missing required branch-local read-fate counter(s) {missing}; conflating pre-UMI filtering with umi_tools dedup is forbidden."
        )

    raw_pairs = int(data["raw_pairs"])
    aligned = int(data["aligned"])
    pre_umi_filtered = int(data["pre_umi_filtered"])
    umi_in = int(data["umi_in"])
    umi_dedup_removed = int(data["umi_dedup_removed"])
    umi_out = int(data["umi_out"])
    linear_dedup_out = int(data["linear_dedup_out"])
    linear_ineligible = int(data.get("linear_dedup_ineligible") or 0)
    if data.get("linear_dedup_removed") is None:
        linear_removed = umi_out - linear_ineligible - linear_dedup_out
    else:
        linear_removed = int(data["linear_dedup_removed"])

    for key, val in (
        ("raw_pairs", raw_pairs),
        ("aligned", aligned),
        ("pre_umi_filtered", pre_umi_filtered),
        ("umi_in", umi_in),
        ("umi_dedup_removed", umi_dedup_removed),
        ("umi_out", umi_out),
        ("linear_dedup_ineligible", linear_ineligible),
        ("linear_dedup_removed", linear_removed),
        ("linear_dedup_out", linear_dedup_out),
    ):
        if val < 0:
            raise ReadFateConservationError(f"Negative counter in read-fate ledger: {key}={val}")

    if aligned > raw_pairs:
        raise ReadFateConservationError(f"aligned ({aligned}) exceeds raw_pairs ({raw_pairs})")

    arm_reads = int(data["arm_reads"]) if data.get("arm_reads") is not None else None
    post_trim = int(data["post_trim_pairs"]) if data.get("post_trim_pairs") is not None else None
    unaligned = int(data["unaligned"]) if data.get("unaligned") is not None else None
    conc_unique = int(data["concordant_unique"]) if data.get("concordant_unique") is not None else None
    conc_multi = int(data["concordant_multi"]) if data.get("concordant_multi") is not None else None
    min_mapq = int(data.get("min_mapq", 30))

    if arm_reads is not None and arm_reads > raw_pairs:
        raise ReadFateConservationError(f"arm_reads ({arm_reads}) exceeds raw_pairs ({raw_pairs})")
    if post_trim is not None and arm_reads is not None and post_trim > arm_reads:
        raise ReadFateConservationError(f"post_trim_pairs ({post_trim}) exceeds arm_reads ({arm_reads})")
    if post_trim is not None and unaligned is not None and (unaligned + aligned != post_trim):
        raise ReadFateConservationError(f"unaligned ({unaligned}) + aligned ({aligned}) != post_trim_pairs ({post_trim})")
    if conc_unique is not None and conc_multi is not None:
        if conc_unique < 0 or conc_multi < 0 or (conc_unique + conc_multi != aligned):
            raise ReadFateConservationError(f"concordant_unique ({conc_unique}) + concordant_multi ({conc_multi}) != aligned ({aligned})")
        if min_mapq >= 30 and umi_in > conc_unique:
            raise ReadFateConservationError(f"umi_in ({umi_in}) exceeds concordant_unique ({conc_unique}) under min_mapq={min_mapq}")

    if pre_umi_filtered + umi_in != aligned:
        raise ReadFateConservationError(
            f"Pre-UMI conservation violation: pre_umi_filtered ({pre_umi_filtered}) + umi_in ({umi_in}) != aligned ({aligned})"
        )
    if umi_dedup_removed + umi_out != umi_in:
        raise ReadFateConservationError(f"UMI dedup violation: umi_dedup_removed ({umi_dedup_removed}) + umi_out ({umi_out}) != umi_in ({umi_in})")
    if linear_ineligible + linear_removed + linear_dedup_out != umi_out:
        raise ReadFateConservationError(
            f"Linear dedup violation: ineligible ({linear_ineligible}) + linear_dedup_removed ({linear_removed}) "
            f"+ linear_dedup_out ({linear_dedup_out}) != umi_out ({umi_out})"
        )

    return ReadFateLedger(
        sample=str(data.get("sample", "sample")),
        tgidx=str(data.get("tgidx", "TGIDX")),
        raw_pairs=raw_pairs,
        aligned=aligned,
        pre_umi_filtered=pre_umi_filtered,
        umi_in=umi_in,
        umi_dedup_removed=umi_dedup_removed,
        umi_out=umi_out,
        linear_dedup_out=linear_dedup_out,
        linear_dedup_removed=linear_removed,
        linear_dedup_ineligible=linear_ineligible,
        arm_reads=arm_reads,
        post_trim_pairs=post_trim,
        unaligned=unaligned,
        concordant_unique=conc_unique,
        concordant_multi=conc_multi,
        min_mapq=min_mapq,
    )


def parse_bowtie2_log(path: Path) -> dict[str, int]:
    """Parse Bowtie 2 paired-end alignment summary log."""
    text = path.read_text(encoding="utf-8", errors="replace")
    m_total = re.search(r"^\s*(\d+)\s+reads;\s+of these:", text, flags=re.MULTILINE)
    m_zero = re.search(r"^\s*(\d+)\s+\([0-9.]+%\)\s+aligned concordantly 0 times", text, flags=re.MULTILINE)
    m_uniq = re.search(r"^\s*(\d+)\s+\([0-9.]+%\)\s+aligned concordantly exactly 1 time", text, flags=re.MULTILINE)
    m_mult = re.search(r"^\s*(\d+)\s+\([0-9.]+%\)\s+aligned concordantly >1 times", text, flags=re.MULTILINE)
    if not (m_total and m_zero and m_uniq and m_mult):
        raise ValueError(f"Could not parse paired-end Bowtie 2 summary fields from {path}")
    total = int(m_total.group(1))
    unaligned = int(m_zero.group(1))
    uniq = int(m_uniq.group(1))
    mult = int(m_mult.group(1))
    return {
        "post_trim_pairs": total,
        "unaligned": unaligned,
        "concordant_unique": uniq,
        "concordant_multi": mult,
        "aligned": uniq + mult,
    }


def parse_umitools_log(path: Path) -> dict[str, int]:
    """Parse `umi_tools dedup` log (`Input Reads` & `Number of reads out`) into read-pair counts."""
    text = path.read_text(encoding="utf-8", errors="replace")
    # umi_tools dedup --paired logs `INFO Reads: Input Reads: <N>` where N counts R1 templates (read pairs)
    m_in = re.search(r"Input Reads:\s*(\d+)", text)
    m_out = re.search(r"Number of reads out:\s*(\d+)", text)
    if not (m_in and m_out):
        raise ValueError(f"Could not parse Input Reads / Number of reads out from umi_tools log {path}")
    umi_in = int(m_in.group(1))
    umi_out = int(m_out.group(1))
    return {
        "umi_in": umi_in,
        "umi_out": umi_out,
        "umi_dedup_removed": umi_in - umi_out,
    }


def parse_linear_dedup_stats(path: Path) -> dict[str, int]:
    """Parse `carmack linear-dedup` `*.linear_dedup_stats.txt`."""
    text = path.read_text(encoding="utf-8", errors="replace")
    m_total = re.search(r"^Total pairs:\s*(\d+)", text, flags=re.MULTILINE)
    m_elig = re.search(r"^Eligible:\s*(\d+)", text, flags=re.MULTILINE)
    m_kept = re.search(r"^Pairs kept:\s*(\d+)", text, flags=re.MULTILINE)
    m_rem = re.search(r"^Pairs removed \(duplicates\):\s*(\d+)", text, flags=re.MULTILINE)
    if not (m_total and m_elig and m_kept and m_rem):
        raise ValueError(f"Could not parse carmack linear-dedup stats from {path}")
    total = int(m_total.group(1))
    eligible = int(m_elig.group(1))
    kept = int(m_kept.group(1))
    removed = int(m_rem.group(1))
    return {
        "linear_dedup_total": total,
        "linear_dedup_ineligible": total - eligible,
        "linear_dedup_removed": removed,
        "linear_dedup_out": kept,
    }


def build_read_fate_ledger_from_logs(
    *,
    sample: str,
    tgidx: str,
    bowtie2_log: Path,
    umitools_log: Path,
    linear_dedup_stats: Path | None = None,
    raw_pairs: int | None = None,
    arm_reads: int | None = None,
    min_mapq: int = 30,
) -> ReadFateLedger:
    """Assemble and validate an additive-conserving `ReadFateLedger` directly from `jacquard` tool logs."""
    bt2 = parse_bowtie2_log(bowtie2_log)
    umi = parse_umitools_log(umitools_log)
    if linear_dedup_stats is not None and linear_dedup_stats.is_file():
        lin = parse_linear_dedup_stats(linear_dedup_stats)
        lin_out = lin["linear_dedup_out"]
        lin_rem = lin["linear_dedup_removed"]
        lin_inel = lin["linear_dedup_ineligible"]
    else:
        # `--skip_linear_dedup` leaves the arm on `umi_out` with 0 linear duplicates removed
        lin_out = umi["umi_out"]
        lin_rem = 0
        lin_inel = 0

    resolved_raw = raw_pairs if raw_pairs is not None else (arm_reads if arm_reads is not None else bt2["post_trim_pairs"])
    pre_umi_filtered = bt2["aligned"] - umi["umi_in"]
    return validate_read_fate_ledger(
        {
            "sample": sample,
            "tgidx": tgidx,
            "raw_pairs": resolved_raw,
            "arm_reads": arm_reads,
            "post_trim_pairs": bt2["post_trim_pairs"],
            "unaligned": bt2["unaligned"],
            "concordant_unique": bt2["concordant_unique"],
            "concordant_multi": bt2["concordant_multi"],
            "aligned": bt2["aligned"],
            "pre_umi_filtered": pre_umi_filtered,
            "umi_in": umi["umi_in"],
            "umi_dedup_removed": umi["umi_dedup_removed"],
            "umi_out": umi["umi_out"],
            "linear_dedup_ineligible": lin_inel,
            "linear_dedup_removed": lin_rem,
            "linear_dedup_out": lin_out,
            "min_mapq": min_mapq,
        }
    )


def write_read_fate_ledger_tsv(ledger: ReadFateLedger | Mapping[str, Any], out_path: Path) -> Path:
    """Validate and write `<sample>.<tgidx>.read_fate_ledger.tsv`."""
    checked = validate_read_fate_ledger(ledger)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "sample",
        "tgidx",
        "raw_pairs",
        "arm_reads",
        "post_trim_pairs",
        "unaligned",
        "concordant_unique",
        "concordant_multi",
        "aligned",
        "pre_umi_filtered",
        "umi_in",
        "umi_dedup_removed",
        "umi_out",
        "linear_dedup_ineligible",
        "linear_dedup_removed",
        "linear_dedup_out",
        "min_mapq",
    ]
    as_dict = checked.to_dict()
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(fields)
        writer.writerow(["" if as_dict[k] is None else as_dict[k] for k in fields])
    return out_path


# ---------------------------------------------------------------------------
# 3. Pre-Dedup Molecule Multiplicity Histogram & <50 ms Analytical Saturation
# ---------------------------------------------------------------------------


def _extract_cb_from_record(read: Any, barcode_tag: str = "CB") -> str:
    for tag in (barcode_tag, "CR"):
        if read.has_tag(tag):
            val = str(read.get_tag(tag)).strip()
            if val and val != "-":
                return val
    qname = read.query_name or ""
    for part in qname.split("|")[1:]:
        if part.startswith("CB="):
            return part[3:]
    raise ValueError(f"Alignment record '{qname}' carries neither a '{barcode_tag}' BAM tag nor 'CB=' in QNAME.")


def _extract_umi_from_record(read: Any) -> str:
    for tag in ("UB", "UR", "RX"):
        if read.has_tag(tag):
            val = str(read.get_tag(tag)).strip()
            if val and val != "-":
                return val
    qname = read.query_name or ""
    for part in qname.split("|")[1:]:
        if part.startswith("UMI="):
            return part[4:]
    if "_" in qname:
        tail = qname.rsplit("_", 1)[-1]
        if 6 <= len(tail) <= 20 and set(tail.upper()).issubset({"A", "C", "G", "T", "N"}):
            return tail.upper()
    return ""


def compute_star_rna_molecule_histogram_from_bam(
    bam_path: Path,
    *,
    barcode_tag: str = "CB",
) -> dict[str, Counter[int]]:
    """Compute pre-dedup per-barcode RNA molecule multiplicity histogram `n_r` from a STARsolo BAM.

    Molecules are keyed on `(CB, feature_or_locus, UMI)` over primary mapped records so cell-level
    and library-level analytical rarefaction (`<sample>.none.molecule_histogram.tsv`) work without
    re-running STAR or keeping multi-GB BAMs downstream.
    """
    if pysam is None:
        raise RuntimeError("pysam is required to compute STAR RNA molecule histograms from BAM inputs.")
    per_cb_molecules: dict[str, Counter[tuple[str, str]]] = {}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            if read.is_paired and read.is_read1:
                # In paired STARsolo runs, R2 carries the cDNA alignment; avoid double-counting mates.
                continue
            try:
                cb = _extract_cb_from_record(read, barcode_tag=barcode_tag)
            except ValueError:
                continue
            umi = _extract_umi_from_record(read)
            if not umi:
                continue
            feature = ""
            for ftag in ("GX", "GN"):
                if read.has_tag(ftag):
                    fval = str(read.get_tag(ftag)).strip()
                    if fval and fval != "-":
                        feature = fval
                        break
            if not feature:
                feature = f"{read.reference_name}:{int(read.reference_start) // 100}"
            per_cb_molecules.setdefault(cb, Counter())[(feature, umi)] += 1
    return {cb: Counter(mol_counts.values()) for cb, mol_counts in per_cb_molecules.items()}


def compute_molecule_histogram_from_bam(
    bam_path: Path,
    *,
    min_mapq: int = 30,
    barcode_tag: str = "CB",
) -> dict[str, Counter[int]]:
    """Compute pre-dedup per-barcode molecule multiplicity histogram `n_r` from a BAM.

    Molecules are keyed identically to `carmack linear-dedup`: `(CB, chrom, strand, r1_5prime)`
    over primary, paired, mapped R1 records meeting `min_mapq`.
    """
    if pysam is None:
        raise RuntimeError("pysam is required to compute molecule histograms from BAM inputs.")
    per_cb_molecules: dict[str, Counter[tuple[str, str, int]]] = {}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if not read.is_read1 or not read.is_paired:
                continue
            if read.is_secondary or read.is_supplementary or read.is_unmapped or read.mate_is_unmapped:
                continue
            if read.mapping_quality < min_mapq:
                continue
            cb = _extract_cb_from_record(read, barcode_tag=barcode_tag)
            chrom = str(read.reference_name)
            strand = "-" if read.is_reverse else "+"
            r1_5prime = (int(read.reference_end) - 1) if read.is_reverse else int(read.reference_start)
            mol_counter = per_cb_molecules.setdefault(cb, Counter())
            mol_counter[(chrom, strand, r1_5prime)] += 1

    return {cb: Counter(mol_counts.values()) for cb, mol_counts in per_cb_molecules.items()}


def compute_molecule_histogram_from_records(
    records: Iterable[Mapping[str, Any] | tuple[str, str, str, int]],
) -> dict[str, Counter[int]]:
    """Compute per-barcode molecule multiplicity histogram `n_r` from `(cb, chrom, strand, r1_5prime)` records."""
    per_cb_molecules: dict[str, Counter[tuple[str, str, int]]] = {}
    for rec in records:
        if isinstance(rec, Mapping):
            cb = str(rec.get("cb", "CB0"))
            chrom = str(rec["chrom"])
            strand = str(rec.get("strand", "+"))
            pos = int(rec["r1_5prime"])
            copies = int(rec.get("reads", 1))
        else:
            cb, chrom, strand, pos = str(rec[0]), str(rec[1]), str(rec[2]), int(rec[3])
            copies = 1
        if copies < 1:
            raise ValueError(f"Molecule read count must be >= 1, got {copies}")
        per_cb_molecules.setdefault(cb, Counter())[(chrom, strand, pos)] += copies

    return {cb: Counter(mol_counts.values()) for cb, mol_counts in per_cb_molecules.items()}


def write_molecule_histogram_tsv(
    per_barcode_hist: Mapping[str, Mapping[int, int]],
    out_path: Path,
) -> Path:
    """Write `<sample>.molecule_histogram.tsv` (`barcode`, `reads_per_molecule`, `molecules`).

    Includes per-barcode rows sorted deterministically and pooled `_library` rows matching
    downstream `sctip` `src/lib/saturation.py` format natively.
    """
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pooled: Counter[int] = Counter()
    rows: list[tuple[str, int, int]] = []

    for cb in sorted(per_barcode_hist):
        if cb == LIBRARY_BARCODE:
            continue
        hist = per_barcode_hist[cb]
        for r in sorted(hist):
            n_r = int(hist[r])
            if r < 1 or n_r < 0:
                raise ValueError(f"Invalid histogram entry for {cb}: r={r}, n_r={n_r}")
            if n_r > 0:
                rows.append((cb, int(r), n_r))
                pooled[int(r)] += n_r

    if not pooled and LIBRARY_BARCODE in per_barcode_hist:
        for r, n_r in sorted(per_barcode_hist[LIBRARY_BARCODE].items()):
            if int(n_r) > 0:
                pooled[int(r)] += int(n_r)

    for r in sorted(pooled):
        rows.append((LIBRARY_BARCODE, r, pooled[r]))

    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["barcode", "reads_per_molecule", "molecules"])
        writer.writerows(rows)
    return out_path


def load_library_histogram_tsv(path: Path, barcode: str = LIBRARY_BARCODE) -> dict[int, int]:
    """Load `{r: n_r}` multiplicity histogram for `barcode` (default `_library`) from TSV."""
    hist: Counter[int] = Counter()
    fallback: Counter[int] = Counter()
    with open(path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            r = int(row.get("reads_per_molecule") or row["multiplicity"])
            n_r = int(row.get("molecules") or row["molecule_count"])
            cb = row.get("barcode", LIBRARY_BARCODE)
            if cb == barcode:
                hist[r] += n_r
            elif cb != LIBRARY_BARCODE:
                fallback[r] += n_r
    return dict(hist if hist else fallback)


def analytical_saturation_from_histogram(
    hist_or_path: Mapping[int, int] | Path,
    fractions: Sequence[float] = (0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0),
) -> dict[str, Any]:
    """Compute exact `<50 ms` analytical rarefaction (`p <= 1`) and 2x-capped Good-Toulmin (`1 < p <= 2`)."""
    hist = load_library_histogram_tsv(hist_or_path) if isinstance(hist_or_path, Path) else {int(k): int(v) for k, v in hist_or_path.items()}
    total_reads = sum(r * n_r for r, n_r in hist.items())
    total_molecules = sum(hist.values())
    singletons = int(hist.get(1, 0))
    saturation = (1.0 - (total_molecules / total_reads)) if total_reads > 0 else 0.0

    curve: list[dict[str, Any]] = []
    for p in fractions:
        if p < 0.0:
            raise ValueError(f"Depth fraction p must be >= 0, got {p}")
        if p <= 1.0:
            exp_mols = sum(n_r * (1.0 - ((1.0 - p) ** r)) for r, n_r in hist.items())
            kind = "measured"
        else:
            t = p - 1.0
            if t > 1.0 + 1e-12:
                raise ValueError(f"Good-Toulmin projection beyond 2x depth (fraction={p}) is unbiased only for p <= 2.0.")
            delta = sum(n_r * ((-1.0) ** (r + 1)) * (t**r) for r, n_r in hist.items())
            exp_mols = float(total_molecules) + delta
            kind = "projected_good_toulmin"
        curve.append({"fraction": float(p), "kind": kind, "expected_molecules": float(exp_mols)})

    return {
        "total_reads": total_reads,
        "unique_molecules": total_molecules,
        "singletons": singletons,
        "sequencing_saturation": saturation,
        "new_molecules_per_100_reads": (100.0 * singletons / total_reads) if total_reads > 0 else 0.0,
        "curve": curve,
    }


# ---------------------------------------------------------------------------
# 4. NovaSeq Phred-Independent Poly-G R2 Dark-Cycle & Empty-Construct QC_FLAGS.tsv
# ---------------------------------------------------------------------------


def _hamming_le(seq: str, motif: str, max_dist: int = 2) -> bool:
    if len(seq) != len(motif):
        return False
    dist = 0
    for a, b in zip(seq, motif):
        if a != b:
            dist += 1
            if dist > max_dist:
                return False
    return True


def _iter_fastq(
    path: Path,
    max_reads: int = 10_000,
    *,
    reservoir_sample: bool = False,
    seed: int = 20261212,
    max_scan_reads: int = 80_000,
) -> Iterable[tuple[str, str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        if not reservoir_sample:
            n = 0
            while n < max_reads:
                hdr = fh.readline()
                if not hdr:
                    break
                seq = fh.readline().rstrip("\r\n").upper()
                plus = fh.readline()
                qual = fh.readline().rstrip("\r\n")
                if not plus.startswith("+") or len(seq) != len(qual):
                    raise ValueError(f"Malformed FASTQ record at read {n + 1} in {path}")
                yield hdr.rstrip("\r\n"), seq, qual
                n += 1
            return

        rng = random.Random(seed)
        reservoir: list[tuple[str, str, str]] = []
        scan_cap = max(max_reads, max_scan_reads)
        seen = 0
        while seen < scan_cap:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline().rstrip("\r\n").upper()
            plus = fh.readline()
            qual = fh.readline().rstrip("\r\n")
            if not plus.startswith("+") or len(seq) != len(qual):
                raise ValueError(f"Malformed FASTQ record at read {seen + 1} in {path}")
            item = (hdr.rstrip("\r\n"), seq, qual)
            if len(reservoir) < max_reads:
                reservoir.append(item)
            else:
                j = rng.randint(0, seen)
                if j < max_reads:
                    reservoir[j] = item
            seen += 1
        yield from reservoir


def _sample_paired_or_single_fastq_sequences(
    fastq_1: Path,
    fastq_2: Path | None = None,
    *,
    max_reads: int = 10_000,
    seed: int = 20261212,
    max_scan_reads: int = 80_000,
) -> list[tuple[str, str | None]]:
    """Deterministically reservoir-sample `(r1_seq, r2_seq)` pairs across up to `max_scan_reads` records."""
    if fastq_2 is None or not fastq_2.is_file():
        return [
            (seq, None) for _h, seq, _q in _iter_fastq(fastq_1, max_reads=max_reads, reservoir_sample=True, seed=seed, max_scan_reads=max_scan_reads)
        ]

    opener1 = gzip.open if str(fastq_1).endswith(".gz") else open
    opener2 = gzip.open if str(fastq_2).endswith(".gz") else open
    rng = random.Random(seed)
    reservoir: list[tuple[str, str | None]] = []
    scan_cap = max(max_reads, max_scan_reads)
    seen = 0
    with (
        opener1(fastq_1, "rt", encoding="utf-8", errors="replace") as f1,
        opener2(fastq_2, "rt", encoding="utf-8", errors="replace") as f2,
    ):
        while seen < scan_cap:
            h1 = f1.readline()
            h2 = f2.readline()
            if not h1 or not h2:
                break
            s1 = f1.readline().rstrip("\r\n").upper()
            p1 = f1.readline()
            q1 = f1.readline().rstrip("\r\n")
            s2 = f2.readline().rstrip("\r\n").upper()
            p2 = f2.readline()
            q2 = f2.readline().rstrip("\r\n")
            if not p1.startswith("+") or len(s1) != len(q1) or not p2.startswith("+") or len(s2) != len(q2):
                raise ValueError(f"Malformed paired FASTQ record at read {seen + 1} in {fastq_1} / {fastq_2}")
            pair = (s1, s2)
            if len(reservoir) < max_reads:
                reservoir.append(pair)
            else:
                j = rng.randint(0, seen)
                if j < max_reads:
                    reservoir[j] = pair
            seen += 1
    return reservoir


def is_polyg_dark_cycle_read(seq: str, min_g_frac: float = 0.80, min_g_run: int = 20) -> bool:
    """Detect NovaSeq 2-colour dark-cycle poly-G R2 sequence directly, independent of Phred quality."""
    up = seq.strip().upper()
    if not up:
        return False
    g_frac = up.count("G") / len(up)
    if g_frac >= min_g_frac:
        return True
    tail = up[-min(len(up), 50) :]
    return ("G" * min_g_run) in tail and g_frac >= 0.65


def is_empty_construct_r1(
    seq: str,
    *,
    min_insert_bases: int = 20,
    max_hamming: int = 2,
) -> bool:
    """Detect empty constructs / adapter dimers on R1 (`SK521_4` failure mode).

    Flags an R1 read as an empty construct when:
      1. Tn5 Mosaic End (`AGATGTGTATAAGAGACAG`) appears in R1 with fewer than `min_insert_bases`
         of genomic insert downstream (or followed immediately by poly-G / adapter read-through), OR
      2. The read is too short (`< 75 nt`) to carry the carmack barcode + UMI + ME + genomic insert, OR
      3. Neither `carmack_custom_seq_1_0` (`PRIMER_C` at `[10:32]` / `PRIMER_A` at `[42:64]`) nor
         `carmack_custom_seq_1_0_primd` (`PRIMER_D` at `[0:22]` + `PRIMER_C` at `[32:54]`) is present
         and no genomic insert follows an ME anchor.
    """
    up = seq.strip().upper()
    if len(up) < 75:
        return True

    me_idx = up.find(TN5_ME)
    if me_idx != -1:
        insert = up[me_idx + len(TN5_ME) :]
        non_g_insert = insert.rstrip("G")
        if len(insert) < min_insert_bases or len(non_g_insert) < min_insert_bases:
            return True

    has_1_0 = (len(up) >= 32 and _hamming_le(up[10:32], PRIMER_C, max_hamming)) or (len(up) >= 64 and _hamming_le(up[42:64], PRIMER_A, max_hamming))
    has_primd = len(up) >= 54 and _hamming_le(up[0:22], PRIMER_D, max_hamming) and _hamming_le(up[32:54], PRIMER_C, max_hamming)
    if not (has_1_0 or has_primd) and me_idx == -1:
        return True

    # If primers are intact in 1_0 (`~86 nt` prefix before ME+insert) or 1_0_primd (`~108 nt`),
    # check whether sequence terminates right at the construct boundary without insert.
    min_expected_with_insert = (108 + min_insert_bases) if has_primd else (86 + min_insert_bases)
    return bool((has_1_0 or has_primd) and len(up.rstrip("G")) < min_expected_with_insert and me_idx == -1)


def inspect_fastq_construct_and_polyg(
    sample: str,
    fastq_1: Path,
    fastq_2: Path,
    *,
    max_reads: int = 10_000,
) -> dict[str, Any]:
    """Measure R2 Phred-independent poly-G dark-cycle rate, R2 Q30 share, and R1 empty-construct rate."""
    r1_list = list(_iter_fastq(fastq_1, max_reads=max_reads))
    r2_list = list(_iter_fastq(fastq_2, max_reads=max_reads))
    if len(r1_list) != len(r2_list):
        raise ValueError(f"Sample '{sample}': mate record count mismatch ({len(r1_list)} vs {len(r2_list)})")
    n = len(r1_list)
    if n == 0:
        return {
            "sample": sample,
            "sampled_pairs": 0,
            "r2_polyg_dark_cycle_frac": 0.0,
            "r2_q30_base_frac": 0.0,
            "empty_construct_frac": 0.0,
        }

    polyg_hits = 0
    empty_hits = 0
    q30_bases = 0
    total_r2_bases = 0

    for (_h1, s1, _q1), (_h2, s2, q2) in zip(r1_list, r2_list, strict=True):
        if is_polyg_dark_cycle_read(s2):
            polyg_hits += 1
        if is_empty_construct_r1(s1):
            empty_hits += 1
        total_r2_bases += len(q2)
        q30_bases += sum(1 for ch in q2 if (ord(ch) - 33) >= 30)

    return {
        "sample": sample,
        "sampled_pairs": n,
        "r2_polyg_dark_cycle_frac": polyg_hits / n,
        "r2_q30_base_frac": (q30_bases / total_r2_bases) if total_r2_bases > 0 else 0.0,
        "empty_construct_frac": empty_hits / n,
    }


def parse_arm_gate_tsv(arm_gate_path: Path) -> dict[str, list[dict[str, Any]]]:
    """Parse `pipeline_info/arm_gate.tsv` keyed by `sample`."""
    by_sample: dict[str, list[dict[str, Any]]] = {}
    with open(arm_gate_path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            sample = row["sample"].strip()
            by_sample.setdefault(sample, []).append(
                {
                    "arm": row["arm"].strip(),
                    "tgidx": row["tgidx"].strip(),
                    "reads": int(row["reads"]),
                    "threshold": int(row["threshold"]),
                    "status": row["status"].strip(),
                }
            )
    return by_sample


def audit_samplesheet_hazards(rows: Sequence[Mapping[str, Any]]) -> list[dict[str, str]]:
    """Audit samplesheet / LabStep metadata rows for index collisions and negative-control label contradictions.

    Catches the primary-record hazards surfaced in `SK727` / `SK736` / `SK738`:
      1. Duplicate `(i5, i7)` dual-index pairs within the same sequencing pool or lane (`duplicate_dual_index_pair`).
      2. Samples or conditions named `negative` / `no_ab` / `no-antibody` that still list a target antibody
         such as `CTCF` in `primary_antibody` / `primary-antibody` / `antibody` (`negative_control_carries_antibody`).
    """
    flags: list[dict[str, str]] = []
    index_owners: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    neg_re = re.compile(r"(?:^|[_\s-])(neg|negative|no[_\s-]?ab|no[_\s-]?antibody|igg)(?:$|[_\s-])", re.IGNORECASE)
    non_target_ab = {"", "none", "na", "n/a", "null", "-", "no_ab", "no-antibody", "no antibody", "negative", "control"}

    for row in rows:
        norm = {str(k).strip().lower().replace("-", "_"): str(v or "").strip() for k, v in row.items()}
        sample = norm.get("sample") or norm.get("sample_id") or "unknown_sample"
        cond = norm.get("condition") or norm.get("sample_title") or norm.get("description") or ""
        pool = norm.get("pool") or norm.get("lane") or "default_pool"
        i5 = norm.get("i5") or norm.get("i5_index") or norm.get("index2") or ""
        i7 = norm.get("i7") or norm.get("i7_index") or norm.get("index") or norm.get("index1") or ""
        if i5 and i7:
            index_owners[(pool, i5, i7)].append(sample)

        ab = norm.get("primary_antibody") or norm.get("antibody") or norm.get("target") or ""
        if (neg_re.search(sample) or neg_re.search(cond)) and ab.lower() not in non_target_ab and not neg_re.search(ab):
            flags.append(
                {
                    "sample": sample,
                    "metric": "negative_control_carries_antibody",
                    "value": ab,
                    "threshold": "none",
                    "rule": "negative control lists primary antibody",
                }
            )

    for (_pool, i5, i7), owners in sorted(index_owners.items()):
        uniq_owners = sorted(set(owners))
        if len(uniq_owners) > 1:
            for owner in uniq_owners:
                flags.append(
                    {
                        "sample": owner,
                        "metric": "duplicate_dual_index_pair",
                        "value": f"{i5}+{i7}",
                        "threshold": "unique_per_pool",
                        "rule": f"shared with {','.join(o for o in uniq_owners if o != owner)}",
                    }
                )
    return flags


def evaluate_qc_flags(
    *,
    fastq_qc_by_sample: Mapping[str, Mapping[str, Any]] | None = None,
    arm_gate_by_sample: Mapping[str, Sequence[Mapping[str, Any]]] | None = None,
    rrna_by_sample: Mapping[str, Mapping[str, Any]] | None = None,
    extra_flags: Sequence[Mapping[str, str]] | None = None,
    polyg_max: float = 0.25,
    empty_construct_max: float = 0.50,
    rrna_max: float = 0.50,
) -> list[dict[str, str]]:
    """Evaluate sample-level upstream QC alerts for `QC_FLAGS.tsv`.

    Catches NovaSeq dark-cycle poly-G R2 (`SK462`), empty constructs (`SK521_4`), 0-passing-arm
    silent drops when `--fail_on_no_arms false`, high GTF-independent rRNA load (`SK587`/`SK589`/`SK728`),
    post-`umitools` histogram fallbacks, and samplesheet index/control metadata contradictions.
    """
    flags: list[dict[str, str]] = [dict(f) for f in (extra_flags or ())]
    all_samples = sorted(set(fastq_qc_by_sample or {}) | set(arm_gate_by_sample or {}) | set(rrna_by_sample or {}))

    for sample in all_samples:
        if fastq_qc_by_sample and sample in fastq_qc_by_sample:
            fqc = fastq_qc_by_sample[sample]
            polyg = float(fqc.get("r2_polyg_dark_cycle_frac", 0.0))
            if polyg > polyg_max:
                flags.append(
                    {
                        "sample": sample,
                        "metric": "r2_polyg_dark_cycle_frac",
                        "value": f"{polyg:.4f}",
                        "threshold": f"{polyg_max:.2f}",
                        "rule": "above max",
                    }
                )
            empty_frac = float(fqc.get("empty_construct_frac", 0.0))
            if empty_frac > empty_construct_max:
                flags.append(
                    {
                        "sample": sample,
                        "metric": "empty_construct_frac",
                        "value": f"{empty_frac:.4f}",
                        "threshold": f"{empty_construct_max:.2f}",
                        "rule": "above max",
                    }
                )

        if arm_gate_by_sample and sample in arm_gate_by_sample:
            arms = arm_gate_by_sample[sample]
            if arms and all(str(a.get("status", "")) != "PASS" for a in arms):
                flags.append(
                    {
                        "sample": sample,
                        "metric": "all_arms_failed_gate",
                        "value": "1",
                        "threshold": "0",
                        "rule": "above max",
                    }
                )

        if rrna_by_sample and sample in rrna_by_sample:
            r_entry = rrna_by_sample[sample]
            map_block = r_entry.get("mapped") or {}
            prep_block = r_entry.get("prepared_star_input") or {}
            raw_block = r_entry.get("raw") or {}
            if int(map_block.get("denominator", 0)) > 0:
                denom_block = map_block
            elif int(prep_block.get("denominator", 0)) > 0:
                denom_block = prep_block
            else:
                denom_block = raw_block
            rrna_frac = float(denom_block.get("total_rrna_frac", 0.0))
            if rrna_frac > rrna_max:
                flags.append(
                    {
                        "sample": sample,
                        "metric": "rrna_total_frac",
                        "value": f"{rrna_frac:.4f}",
                        "threshold": f"{rrna_max:.2f}",
                        "rule": "above max",
                    }
                )

    return flags


def write_qc_flags_tsv(flags: Sequence[Mapping[str, str]], out_path: Path) -> Path:
    """Write `QC_FLAGS.tsv` (`sample`, `metric`, `value`, `threshold`, `rule`)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["sample", "metric", "value", "threshold", "rule"])
        for row in flags:
            writer.writerow([row["sample"], row["metric"], row["value"], row["threshold"], row["rule"]])
    return out_path


# ---------------------------------------------------------------------------
# 5. Pinned agentic-lab Contract Bundle Loader, DeliveryManifest@0.1.0 & ExecutionReceipt
# ---------------------------------------------------------------------------

DEFAULT_PINNED_CONTRACTS_DIR = Path(__file__).resolve().parents[1] / "contracts"
PIN_FILENAME = "UPSTREAM_PIN.json"
DEFAULT_BUNDLE_FILENAME = "contracts-and-hazards-v0.1.0.json"
_CONTENT_HASH_RE = re.compile(r"^sha256:[0-9a-f]{64}$")
_COMMIT_SHA_RE = re.compile(r"^[0-9a-f]{7,40}$")
_LOGICAL_URI_RE = re.compile(r"^(rds|onedrive|s3|https)://.+")
_EXPERIMENT_TOKEN_RE = re.compile(r"(?:^|[^A-Za-z0-9])(SK[1-9][0-9]{0,3}|E[1-9][0-9]{1,3})(?:[^0-9]|$)")
_NOVOGENE_BATCH_RE = re.compile(r"\b(X204SC[0-9A-Za-z_-]+)\b")


class ContractPinError(RuntimeError):
    """Raised when the vendored contracts-and-hazards bundle is missing or fails SHA-256 verification."""


def sha256_prefixed(path: Path) -> str:
    """Compute `sha256:<64-hex>` matching `common.schema.json#/$defs/ContentHash`."""
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return f"sha256:{digest}"


def load_pinned_contracts_bundle(contracts_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Load and SHA-256-verify `(bundle_doc, pin_doc)` from `contracts/UPSTREAM_PIN.json`."""
    candidates: list[Path] = []
    if contracts_dir is not None:
        candidates.append(Path(contracts_dir))
    env_dir = os.environ.get("AGENTIC_LAB_CONTRACTS_DIR")
    if env_dir:
        candidates.append(Path(env_dir))
    candidates.append(DEFAULT_PINNED_CONTRACTS_DIR)

    chosen_dir = next((c for c in candidates if (c / PIN_FILENAME).is_file()), None)
    if chosen_dir is None:
        raise ContractPinError(f"Could not locate {PIN_FILENAME} in {[str(c) for c in candidates]}")

    pin_path = chosen_dir / PIN_FILENAME
    pin_doc = json.loads(pin_path.read_text(encoding="utf-8"))
    if pin_doc.get("upstream_repo") != "neurogenomics/agentic-lab":
        raise ContractPinError(f"Unexpected upstream_repo in {pin_path}: {pin_doc.get('upstream_repo')!r}")
    if pin_doc.get("bundle_version") != "0.1.0":
        raise ContractPinError(f"Unexpected bundle_version in {pin_path}: {pin_doc.get('bundle_version')!r}")

    expected_sha = pin_doc.get("bundle_sha256")
    if not isinstance(expected_sha, str) or not _CONTENT_HASH_RE.match(expected_sha):
        raise ContractPinError(f"Invalid bundle_sha256 in {pin_path}: {expected_sha!r}")

    bundle_name = str(pin_doc.get("bundle_file") or DEFAULT_BUNDLE_FILENAME)
    bundle_path = chosen_dir / bundle_name
    if not bundle_path.is_file():
        raise ContractPinError(f"Missing vendored bundle file: {bundle_path}")

    raw_bytes = bundle_path.read_bytes()
    actual_sha = f"sha256:{hashlib.sha256(raw_bytes).hexdigest()}"
    if actual_sha != expected_sha:
        raise ContractPinError(f"Bundle SHA-256 mismatch for {bundle_path}: expected {expected_sha}, got {actual_sha}")

    bundle_doc = json.loads(raw_bytes.decode("utf-8"))
    return bundle_doc, pin_doc


def load_execution_receipt_schemas(contracts_dir: Path | None = None) -> dict[str, dict[str, Any]]:
    """Load `common.schema.json` (from pinned bundle when available) and `execution-receipt.schema.json`."""
    resolved = contracts_dir
    if resolved is None:
        env_dir = os.environ.get("AGENTIC_LAB_CONTRACTS_DIR")
        if env_dir and Path(env_dir).is_dir():
            resolved = Path(env_dir)
    if resolved is not None and (resolved / "execution-receipt.schema.json").is_file():
        return {
            "common.schema.json": json.loads((resolved / "common.schema.json").read_text(encoding="utf-8")),
            "execution-receipt.schema.json": json.loads((resolved / "execution-receipt.schema.json").read_text(encoding="utf-8")),
        }
    out = {k: dict(v) for k, v in EMBEDDED_AGENTIC_LAB_SCHEMAS.items()}
    try:
        bundle_doc, _ = load_pinned_contracts_bundle(contracts_dir=contracts_dir)
        common_pinned = (bundle_doc.get("schemas") or {}).get("common")
        if isinstance(common_pinned, dict):
            out["common.schema.json"] = common_pinned
    except ContractPinError:
        pass
    return out


def validate_execution_receipt(
    receipt: Mapping[str, Any],
    contracts_dir: Path | None = None,
) -> None:
    """Validate `receipt` against Draft-2020-12 `agentic-lab` `execution-receipt.schema.json`."""
    schemas = load_execution_receipt_schemas(contracts_dir=contracts_dir)
    if jsonschema is not None and referencing is not None:
        resources = []
        for fname, doc in schemas.items():
            jsonschema.Draft202012Validator.check_schema(doc)
            res = referencing.Resource.from_contents(doc)
            if "$id" in doc:
                resources.append((doc["$id"], res))
            resources.append((fname, res))
        registry = referencing.Registry().with_resources(resources)
        validator = jsonschema.Draft202012Validator(
            schemas["execution-receipt.schema.json"],
            registry=registry,
            format_checker=jsonschema.Draft202012Validator.FORMAT_CHECKER,
        )
        validator.validate(dict(receipt))
        return

    # Minimal structural guard when jsonschema is absent inside a bare stdlib container
    req = ("schema_version", "request_id", "idempotency_key", "capability", "status", "requested_by", "requested_at")
    for key in req:
        if key not in receipt:
            raise ValueError(f"ExecutionReceipt missing required field {key!r}")
    if receipt["schema_version"] != "0.1.0" or len(str(receipt["idempotency_key"])) < 8:
        raise ValueError("Invalid ExecutionReceipt schema_version or idempotency_key")
    if receipt["status"] in ("authorized", "running", "succeeded", "failed", "unknown") and "approval" not in receipt:
        raise ValueError(f"ExecutionReceipt with status={receipt['status']!r} requires explicit human approval")
    if receipt["status"] == "succeeded":
        for key in ("approval", "code_version", "ended_at"):
            if key not in receipt:
                raise ValueError(f"Succeeded ExecutionReceipt missing required field {key!r}")


def build_execution_receipt(
    *,
    run_id: str,
    code_version: str,
    status: str = "proposed",
    samplesheet: Path | None = None,
    requested_by_id: str = "jacquard-hpc-launcher",
    requested_by_type: str = "service",
    approved_by_id: str | None = None,
    approved_by_name: str | None = None,
    approval_scope: str = "jacquard-upstream-run",
    reference_versions: Mapping[str, str] | None = None,
    output_artifacts: Sequence[tuple[str, str]] | None = None,
    requested_at: str | None = None,
    started_at: str | None = None,
    ended_at: str | None = None,
    failure: str | None = None,
    contracts_dir: Path | None = None,
) -> dict[str, Any]:
    """Construct and schema-validate an `agentic-lab` v0.1.0 `ExecutionReceipt`.

    Never fabricates human sign-off: automated runs omit `approval` (`status='proposed'`), and
    statuses requiring C9 human approval (`authorized`, `running`, `succeeded`, `failed`, `unknown`)
    fail closed unless an explicit human `approved_by_id` is provided.
    """
    if status in ("authorized", "running", "succeeded", "failed", "unknown") and not approved_by_id:
        raise ValueError(
            f"ExecutionReceipt status={status!r} requires an explicit human approved_by_id; "
            "automated pipeline runs must not fabricate human approval (use status='proposed' and DeliveryManifest)."
        )

    now_utc = datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    req_ts = requested_at or started_at or now_utc
    start_ts = started_at or req_ts
    end_ts = ended_at or now_utc

    idem_seed = f"jacquard::{run_id}::{code_version}"
    if samplesheet is not None and samplesheet.is_file():
        ss_hash = sha256_prefixed(samplesheet)
        idem_seed += f"::{ss_hash}"
    else:
        ss_hash = None
    idempotency_key = hashlib.sha256(idem_seed.encode("utf-8")).hexdigest()[:24]

    inputs_list: list[dict[str, Any]] = []
    if samplesheet is not None:
        inp: dict[str, Any] = {
            "name": "samplesheet",
            "source": {"namespace": "jacquard:samplesheet", "native_id": f"{run_id}/samplesheet.csv"},
        }
        if ss_hash is not None:
            inp["content_hash"] = ss_hash
        inputs_list.append(inp)
    else:
        inputs_list.append(
            {
                "name": "run_identifier",
                "value": run_id,
            }
        )

    outputs_list = [{"namespace": ns, "native_id": nid} for ns, nid in (output_artifacts or [("jacquard:run_output", f"{run_id}/{code_version}")])]

    receipt: dict[str, Any] = {
        "schema_version": "0.1.0",
        "request_id": f"jacquard::{run_id}::{code_version}",
        "idempotency_key": idempotency_key,
        "capability": "jacquard.pipeline.run",
        "requested_by": {
            "type": requested_by_type,
            "id": requested_by_id,
            "display_name": "neurogenomics/jacquard upstream runner",
        },
        "requested_at": req_ts,
        "inputs": inputs_list,
        "code_version": code_version,
        "reference_versions": dict(reference_versions or {"pipeline": code_version}),
        "status": status,
        "started_at": start_ts,
        "outputs": outputs_list,
    }
    if approved_by_id:
        approver: dict[str, Any] = {
            "type": "person",
            "id": approved_by_id,
        }
        if approved_by_name:
            approver["display_name"] = approved_by_name
        receipt["approval"] = {
            "approved_by": approver,
            "approved_at": req_ts,
            "scope": approval_scope,
        }
    if status in ("succeeded", "failed", "cancelled"):
        receipt["ended_at"] = end_ts
    if failure:
        receipt["failure"] = failure

    validate_execution_receipt(receipt, contracts_dir=contracts_dir)
    return receipt


def write_execution_receipt_json(
    receipt: Mapping[str, Any],
    out_path: Path,
    contracts_dir: Path | None = None,
) -> Path:
    """Validate and write `<run>.execution_receipt.json`."""
    validate_execution_receipt(receipt, contracts_dir=contracts_dir)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(dict(receipt), indent=2) + "\n", encoding="utf-8")
    return out_path


def _resolve_git_commit_sha(explicit_sha: str | None = None) -> str | None:
    """Resolve 7..40 lowercase hex git commit SHA from explicit flag, repo `.git/`, or `git rev-parse`."""
    if explicit_sha:
        cleaned = explicit_sha.strip().lower()
        if _COMMIT_SHA_RE.match(cleaned):
            return cleaned

    repo_root = Path(__file__).resolve().parents[1]
    git_dir = repo_root / ".git"
    if git_dir.is_dir():
        head_file = git_dir / "HEAD"
        if head_file.is_file():
            head_txt = head_file.read_text(encoding="utf-8").strip()
            if _COMMIT_SHA_RE.match(head_txt.lower()):
                return head_txt.lower()
            if head_txt.startswith("ref: "):
                ref_rel = head_txt[5:].strip()
                ref_file = git_dir / ref_rel
                if ref_file.is_file():
                    ref_sha = ref_file.read_text(encoding="utf-8").strip().lower()
                    if _COMMIT_SHA_RE.match(ref_sha):
                        return ref_sha
    try:
        proc = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
        cand = proc.stdout.strip().lower()
        if _COMMIT_SHA_RE.match(cand):
            return cand
    except OSError:
        return None
    except subprocess.SubprocessError:
        return None
    return None


def _normalize_logical_uri(raw_path_or_uri: str | Path | None, *, fallback_uri: str) -> str:
    """Convert filesystem paths into logical `rds://`, `onedrive://`, `s3://`, or `https://` URIs without host path leaks."""
    if raw_path_or_uri is None:
        return fallback_uri
    raw = str(raw_path_or_uri).strip()
    if not raw:
        return fallback_uri
    if _LOGICAL_URI_RE.match(raw):
        return raw
    norm = raw.replace("\\", "/")
    for marker in ("/rds/general/project/", "/rds/general/ephemeral/"):
        if marker in norm:
            suffix = norm.split(marker, 1)[1].lstrip("/")
            return f"rds://{suffix}" if suffix else fallback_uri
    if "OneDrive" in norm:
        suffix = norm.split("OneDrive", 1)[1].lstrip("/- ")
        return f"onedrive://{suffix}" if suffix else fallback_uri
    return fallback_uri


def _extract_experiment_ids(run_id: str, sample_labels: Iterable[str]) -> list[str]:
    """Extract canonical `SKnnn` / `Ennn` tokens, falling back to `PUBLIC:<sanitized_id>` on synthetic fixtures."""
    found: list[str] = []
    seen: set[str] = set()
    for text in (run_id, *sample_labels):
        for match in _EXPERIMENT_TOKEN_RE.finditer(str(text)):
            tok = match.group(1)
            if tok not in seen:
                seen.add(tok)
                found.append(tok)
    if found:
        return found
    slug = re.sub(r"[^A-Za-z0-9._-]+", "-", run_id.strip()).strip("-") or "synthetic-run"
    return [f"PUBLIC:{slug}"]


def _extract_novogene_batches(texts: Iterable[str]) -> list[str]:
    found: list[str] = []
    seen: set[str] = set()
    for text in texts:
        for match in _NOVOGENE_BATCH_RE.finditer(str(text)):
            tok = match.group(1)
            if tok not in seen:
                seen.add(tok)
                found.append(tok)
    return found


def _parse_numeric_or_str(raw: Any) -> int | float | str:
    txt = str(raw).strip()
    if re.fullmatch(r"-?\d+", txt):
        return int(txt)
    if re.fullmatch(r"-?\d+\.\d+", txt):
        return float(txt)
    return txt or "n/a"


def _qc_flag_severity(code: str) -> str:
    high_codes = {
        "duplicate_dual_index_pair",
        "all_arms_failed_gate",
        "empty_construct_frac",
        "r2_polyg_dark_cycle_frac",
    }
    medium_codes = {
        "negative_control_carries_antibody",
        "rrna_total_frac",
        "post_umitools_histogram_fallback",
        "truncated_stop_after",
    }
    if code in high_codes:
        return "high"
    if code in medium_codes:
        return "medium"
    return "low"


def validate_delivery_manifest(
    manifest_doc: Mapping[str, Any],
    contracts_dir: Path | None = None,
) -> None:
    """Validate `manifest_doc` strictly against pinned `delivery-manifest.schema.json` (`0.1.0`)."""
    doc = dict(manifest_doc)
    bundle_doc: dict[str, Any] | None = None
    try:
        bundle_doc, _ = load_pinned_contracts_bundle(contracts_dir=contracts_dir)
    except ContractPinError:
        if contracts_dir is not None:
            raise

    if bundle_doc is not None and jsonschema is not None and referencing is not None:
        schemas = bundle_doc.get("schemas") or {}
        common_schema = schemas.get("common")
        dm_schema = schemas.get("delivery-manifest")
        if not isinstance(common_schema, dict) or not isinstance(dm_schema, dict):
            raise ContractPinError("Pinned bundle missing 'common' or 'delivery-manifest' schema")
        resources = []
        for alias, sdoc in (
            ("common.schema.json", common_schema),
            ("../../common.schema.json", common_schema),
            ("delivery-manifest.schema.json", dm_schema),
        ):
            jsonschema.Draft202012Validator.check_schema(sdoc)
            res = referencing.Resource.from_contents(sdoc)
            if "$id" in sdoc:
                resources.append((str(sdoc["$id"]), res))
            resources.append((alias, res))
        registry = referencing.Registry().with_resources(resources)
        validator = jsonschema.Draft202012Validator(
            dm_schema,
            registry=registry,
            format_checker=jsonschema.Draft202012Validator.FORMAT_CHECKER,
        )
        validator.validate(doc)

    # Structural Draft-2020-12 & allOf enforcement for minimal container runtimes lacking jsonschema
    req_keys = {
        "schema_version",
        "delivery_id",
        "manifest_source",
        "captured_at",
        "assay",
        "pipeline",
        "reference",
        "locations",
        "experiments",
        "novogene_batches",
        "samplesheet",
        "arm_gate",
        "qc_flags",
        "artifacts",
    }
    missing = req_keys - set(doc.keys())
    if missing:
        raise ValueError(f"DeliveryManifest missing required keys: {sorted(missing)}")
    if doc["schema_version"] != "0.1.0":
        raise ValueError(f"Unsupported DeliveryManifest schema_version: {doc['schema_version']!r}")
    pipe = doc["pipeline"]
    ss = doc["samplesheet"]
    if ss.get("hash_status") == "computed" and not _CONTENT_HASH_RE.match(str(ss.get("content_hash", ""))):
        raise ValueError("DeliveryManifest samplesheet hash_status='computed' requires valid content_hash")
    if ss.get("hash_status") != "computed" and "content_hash" in ss:
        raise ValueError("DeliveryManifest samplesheet must omit content_hash when hash_status != 'computed'")
    if doc["manifest_source"] == "pipeline_emitted" and pipe.get("run_status") == "succeeded":
        if not _COMMIT_SHA_RE.match(str(pipe.get("commit_sha") or "")):
            raise ValueError("pipeline_emitted succeeded DeliveryManifest requires hex commit_sha")
        if ss.get("hash_status") != "computed":
            raise ValueError("pipeline_emitted succeeded DeliveryManifest requires computed samplesheet hash")
        if not doc["artifacts"]:
            raise ValueError("pipeline_emitted succeeded DeliveryManifest requires >=1 artifact")
    if (
        pipe.get("truncation_stage") != "none"
        and pipe.get("run_status") == "succeeded"
        and not any(f.get("code") == "truncated_stop_after" for f in doc["qc_flags"])
    ):
        raise ValueError("Truncated succeeded DeliveryManifest requires qc_flags code='truncated_stop_after'")
    locs = doc["locations"]
    if not _LOGICAL_URI_RE.match(str(locs.get("raw_uri", ""))):
        raise ValueError(f"Invalid raw_uri: {locs.get('raw_uri')!r}")
    if locs.get("processed_uri") is not None and not _LOGICAL_URI_RE.match(str(locs["processed_uri"])):
        raise ValueError(f"Invalid processed_uri: {locs['processed_uri']!r}")


def build_delivery_manifest(
    *,
    delivery_id: str,
    code_version: str,
    manifest_source: str | None = None,
    assay: str | None = None,
    commit_sha: str | None = None,
    pinned_revision: bool = False,
    nextflow_session_id: str | None = None,
    nextflow_version: str | None = None,
    truncation_stage: str = "none",
    star_bam_status: str = "not_applicable",
    run_status: str = "succeeded",
    launched_by_type: str = "service",
    launched_by_id: str = "jacquard-nextflow-runner",
    launched_by_name: str | None = "neurogenomics/jacquard pipeline runner",
    started_at: str | None = None,
    ended_at: str | None = None,
    reference_build_id: str = "unspecified_reference",
    reference_index_digest: str | None = None,
    raw_uri: str | None = None,
    processed_uri: str | None = None,
    experiments: Sequence[str] | None = None,
    novogene_batches: Sequence[str] | None = None,
    samplesheet: Path | None = None,
    sample_count: int = 0,
    arm_gate_by_sample: Mapping[str, Sequence[Mapping[str, Any]]] | None = None,
    qc_flags_rows: Sequence[Mapping[str, str]] | None = None,
    artifact_specs: Sequence[Mapping[str, Any]] | None = None,
    contracts_dir: Path | None = None,
) -> dict[str, Any]:
    """Construct and schema-validate a `DeliveryManifest@0.1.0` document."""
    now_utc = datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    end_ts = ended_at or now_utc
    resolved_sha = _resolve_git_commit_sha(commit_sha)

    has_samplesheet = samplesheet is not None and samplesheet.is_file()
    effective_source = manifest_source
    if effective_source is None:
        if has_samplesheet and resolved_sha is not None and (artifact_specs or ()):
            effective_source = "pipeline_emitted"
        else:
            effective_source = "rds_filesystem_audit"

    ss_block: dict[str, Any] = {
        "hash_status": "computed" if has_samplesheet else "unavailable",
        "sample_count": max(0, int(sample_count)),
    }
    if has_samplesheet and samplesheet is not None:
        ss_block["content_hash"] = sha256_prefixed(samplesheet)

    arm_gate_entries: list[dict[str, Any]] = []
    seen_arms: set[str] = set()
    for sample_lbl in sorted(arm_gate_by_sample or {}):
        for row in (arm_gate_by_sample or {})[sample_lbl]:
            arm_name = str(row["arm"])
            seen_arms.add(arm_name)
            arm_gate_entries.append(
                {
                    "sample_label": sample_lbl,
                    "arm": arm_name,
                    "target_index": str(row["tgidx"]),
                    "reads": int(row["reads"]),
                    "threshold": int(row["threshold"]),
                    "passed": str(row["status"]) == "PASS",
                }
            )

    resolved_assay = assay
    if not resolved_assay:
        if "sctip" in seen_arms and "scrna" in seen_arms:
            resolved_assay = "multiome"
        elif "sctip" in seen_arms:
            resolved_assay = "sctip"
        elif "scrna" in seen_arms:
            resolved_assay = "scrna"
        else:
            resolved_assay = "multiome"

    qc_entries: list[dict[str, Any]] = []
    for frow in qc_flags_rows or ():
        metric_code = str(frow["metric"]).strip() or "qc_flag"
        qc_entries.append(
            {
                "sample_label": str(frow["sample"]).strip() or "_run",
                "code": metric_code,
                "severity": _qc_flag_severity(metric_code),
                "metric": metric_code,
                "observed_value": _parse_numeric_or_str(frow["value"]),
                "threshold": _parse_numeric_or_str(frow["threshold"]),
                "detail": str(frow["rule"]).strip() or "threshold breached",
            }
        )

    launcher_actor: dict[str, Any] = {
        "type": launched_by_type,
        "id": launched_by_id,
    }
    if launched_by_name:
        launcher_actor["display_name"] = launched_by_name

    pipeline_block: dict[str, Any] = {
        "repo": "neurogenomics/jacquard",
        "version": code_version,
        "commit_sha": resolved_sha,
        "pinned_revision": bool(pinned_revision),
        "nextflow_session_id": nextflow_session_id,
        "nextflow_version": nextflow_version,
        "truncation_stage": truncation_stage,
        "star_bam_status": star_bam_status,
        "run_status": run_status,
        "launched_by": launcher_actor,
    }
    if started_at:
        pipeline_block["started_at"] = started_at
    if end_ts:
        pipeline_block["ended_at"] = end_ts

    ref_block: dict[str, Any] = {
        "build_id": reference_build_id.strip() or "unspecified_reference",
        "standin_rrna_prefixes_masked": list(DEFAULT_STANDIN_PREFIXES),
    }
    if reference_index_digest:
        ref_block["index_digest"] = reference_index_digest

    norm_raw_uri = _normalize_logical_uri(raw_uri, fallback_uri=f"rds://deliveries/{delivery_id}/raw")
    norm_proc_uri = _normalize_logical_uri(
        processed_uri,
        fallback_uri=f"rds://deliveries/{delivery_id}/processed/{code_version}",
    )

    manifest_doc: dict[str, Any] = {
        "schema_version": "0.1.0",
        "delivery_id": delivery_id,
        "manifest_source": effective_source,
        "captured_at": end_ts,
        "assay": resolved_assay,
        "pipeline": pipeline_block,
        "reference": ref_block,
        "locations": {
            "raw_uri": norm_raw_uri,
            "processed_uri": norm_proc_uri,
        },
        "experiments": list(experiments) if experiments else _extract_experiment_ids(delivery_id, ()),
        "novogene_batches": list(novogene_batches or ()),
        "samplesheet": ss_block,
        "arm_gate": arm_gate_entries,
        "qc_flags": qc_entries,
        "artifacts": [dict(a) for a in (artifact_specs or ())],
    }

    validate_delivery_manifest(manifest_doc, contracts_dir=contracts_dir)
    return manifest_doc


def write_delivery_manifest_json(
    manifest_doc: Mapping[str, Any],
    out_path: Path,
    contracts_dir: Path | None = None,
) -> Path:
    """Validate and write `delivery_manifest.json`."""
    validate_delivery_manifest(manifest_doc, contracts_dir=contracts_dir)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(dict(manifest_doc), indent=2) + "\n", encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# 6. End-to-End Run Directory Scanner & CLI Entrypoint
# ---------------------------------------------------------------------------


def _load_star_matrix_gene_sums(feature_raw_dir: Path) -> dict[str, float]:
    """Sum gene UMI/read counts across all barcodes from a STARsolo `<Feature>/raw/` directory."""
    features_file = next(
        (p for p in (feature_raw_dir / "features.tsv.gz", feature_raw_dir / "features.tsv") if p.is_file()),
        None,
    )
    mtx_candidates = (
        feature_raw_dir / "umiDedup-Exact.mtx.gz",
        feature_raw_dir / "umiDedup-Exact.mtx",
        feature_raw_dir / "umiDedup-1MM_All.mtx.gz",
        feature_raw_dir / "umiDedup-1MM_All.mtx",
        feature_raw_dir / "matrix.mtx.gz",
        feature_raw_dir / "matrix.mtx",
    )
    mtx_file = next((p for p in mtx_candidates if p.is_file()), None)
    if features_file is None or mtx_file is None:
        return {}

    opener_f = gzip.open if str(features_file).endswith(".gz") else open
    gene_names: list[str] = []
    with opener_f(features_file, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            gene_names.append(parts[1] if len(parts) > 1 and parts[1] else parts[0])

    sums: dict[str, float] = {g: 0.0 for g in gene_names}
    opener_m = gzip.open if str(mtx_file).endswith(".gz") else open
    with opener_m(mtx_file, "rt", encoding="utf-8", errors="replace") as fh:
        header_seen = False
        dims_seen = False
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("%"):
                header_seen = True
                continue
            if not dims_seen:
                dims_seen = True
                _ = header_seen
                continue
            row_s, _col_s, val_s = line.split()[:3]
            gene_idx = int(row_s) - 1
            if 0 <= gene_idx < len(gene_names):
                gname = gene_names[gene_idx]
                sums[gname] = sums.get(gname, 0.0) + float(val_s)
    return sums


def _tally_rrna_from_bam(bam_path: Path, max_reads: int = 50_000) -> Counter[str]:
    """Tally primary mapped STAR alignments into the 4 rRNA buckets."""
    if pysam is None:
        return Counter()
    tally: Counter[str] = Counter()
    seen = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            if read.is_paired and read.is_read1:
                continue
            gene = ""
            for ftag in ("GN", "GX"):
                if read.has_tag(ftag):
                    val = str(read.get_tag(ftag)).strip()
                    if val and val != "-":
                        gene = val
                        break
            rec = {
                "chrom": str(read.reference_name or ""),
                "pos": int(read.reference_start),
                "end": int(read.reference_end or (read.reference_start + 1)),
                "gene": gene,
                "seq": str(read.query_sequence or ""),
                "mapped": True,
            }
            bucket, _ = classify_rrna_record(rec)
            tally[bucket] += 1
            seen += 1
            if seen >= max_reads:
                break
    return tally


def _link_or_copy(src: Path, dst: Path) -> None:
    if dst.exists():
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.symlink(src.resolve(), dst)
    except OSError:
        if src.is_dir():
            shutil.copytree(src, dst)
        else:
            shutil.copy2(src, dst)


def populate_run_dir_from_flat_inputs(
    run_dir: Path,
    *,
    flat_inputs_dir: Path | None = None,
    arm_gate_file: Path | None = None,
) -> None:
    """Arrange Nextflow-staged channel artifacts into `run_dir` layout without racing `publishDir`."""
    run_dir.mkdir(parents=True, exist_ok=True)
    if arm_gate_file is not None and arm_gate_file.is_file():
        _link_or_copy(arm_gate_file, run_dir / "pipeline_info" / "arm_gate.tsv")
    if flat_inputs_dir is None or not flat_inputs_dir.is_dir():
        return

    for entry in sorted(flat_inputs_dir.iterdir()):
        name = entry.name
        if name.startswith(".") or name == "NO_FILE":
            continue
        if entry.is_dir() and name.endswith(".Solo.out"):
            arm_id = name.removesuffix(".Solo.out")
            _link_or_copy(entry, run_dir / "star" / arm_id / name)
        elif name.endswith(".bowtie2.log"):
            arm_id = name.removesuffix(".bowtie2.log")
            _link_or_copy(entry, run_dir / "bowtie2" / arm_id / name)
        elif name.endswith(".tagged.bam"):
            arm_id = name.removesuffix(".tagged.bam")
            _link_or_copy(entry, run_dir / "tagqname" / arm_id / name)
        elif name.endswith(".linear_dedup.bam"):
            arm_id = name.removesuffix(".linear_dedup.bam")
            _link_or_copy(entry, run_dir / "lineardedup" / arm_id / name)
        elif name.endswith(".linear_dedup_stats.txt"):
            arm_id = name.removesuffix(".linear_dedup_stats.txt")
            _link_or_copy(entry, run_dir / "lineardedup" / arm_id / name)
        elif name.endswith(".Aligned.sortedByCoord.out.bam"):
            arm_id = name.removesuffix(".Aligned.sortedByCoord.out.bam")
            _link_or_copy(entry, run_dir / "star" / arm_id / name)
        elif name.endswith((".none.r1.fastq.gz", ".none.r2.fastq.gz")):
            sample = name.split(".none.", 1)[0]
            _link_or_copy(entry, run_dir / "carmack" / "preparereads" / sample / "scrna" / name)
        elif name.endswith(".raw_r1.fastq.gz"):
            sample = name.removesuffix(".raw_r1.fastq.gz")
            _link_or_copy(entry, run_dir / "raw_fastqs" / f"{sample}_R1.fastq.gz")
        elif name.endswith(".raw_r2.fastq.gz"):
            sample = name.removesuffix(".raw_r2.fastq.gz")
            _link_or_copy(entry, run_dir / "raw_fastqs" / f"{sample}_R2.fastq.gz")
        elif name.endswith(".log"):
            arm_id = name.removesuffix(".log")
            _link_or_copy(entry, run_dir / "umitools" / arm_id / name)
        elif name.endswith(".bam"):
            arm_id = name.removesuffix(".bam")
            _link_or_copy(entry, run_dir / "umitools" / arm_id / name)


def _artifact_entry(
    path: Path,
    *,
    role: str,
    sample_label: str,
    relative_path: str,
    target_index: str | None = None,
) -> dict[str, Any]:
    entry: dict[str, Any] = {
        "role": role,
        "sample_label": sample_label,
        "relative_path": relative_path,
        "content_hash": sha256_prefixed(path),
        "size_bytes": int(path.stat().st_size),
    }
    if target_index is not None:
        entry["target_index"] = target_index
    return entry


def run_upstream_qc(
    *,
    run_dir: Path,
    out_dir: Path,
    run_id: str,
    code_version: str = "jacquard_v0.2.0",
    samplesheet: Path | None = None,
    started_at: str | None = None,
    ended_at: str | None = None,
    contracts_dir: Path | None = None,
    max_fastq_reads: int = 10_000,
    min_mapq: int = 30,
    stop_after: str | None = None,
    solo_bam_requested: bool | None = None,
    commit_sha: str | None = None,
    pinned_revision: bool = False,
    nextflow_session_id: str | None = None,
    nextflow_version: str | None = None,
    reference_build_id: str = "unspecified_reference",
    raw_uri: str | None = None,
    processed_uri: str | None = None,
    assay: str | None = None,
    manifest_source: str | None = None,
    launched_by_type: str = "service",
    launched_by_id: str = "jacquard-nextflow-runner",
    launched_by_name: str | None = "neurogenomics/jacquard pipeline runner",
    approved_by_id: str | None = None,
    approved_by_name: str | None = None,
    flat_inputs_dir: Path | None = None,
    arm_gate_file: Path | None = None,
) -> dict[str, Any]:
    """Scan a `jacquard` output directory (plus optional `samplesheet.csv`) and emit all upstream QC contracts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    if flat_inputs_dir is not None or arm_gate_file is not None:
        populate_run_dir_from_flat_inputs(
            run_dir,
            flat_inputs_dir=flat_inputs_dir,
            arm_gate_file=arm_gate_file,
        )
    truncation_stage = (stop_after or "none").strip() or "none"

    fastq_qc_by_sample: dict[str, dict[str, Any]] = {}
    raw_fastqs_by_sample: dict[str, tuple[Path, Path]] = {}
    extra_flags: list[dict[str, str]] = []
    ss_sample_names: list[str] = []
    novogene_texts: list[str] = [run_id]

    if samplesheet is not None and samplesheet.is_file():
        with open(samplesheet, encoding="utf-8") as fh:
            ss_rows = list(csv.DictReader(fh))
        extra_flags.extend(audit_samplesheet_hazards(ss_rows))
        seen_samples: set[str] = set()
        for row in ss_rows:
            sample = row["sample"].strip()
            fq1_str = row.get("fastq_1", "").strip()
            fq2_str = row.get("fastq_2", "").strip()
            novogene_texts.extend([fq1_str, fq2_str])
            if sample and sample not in ss_sample_names:
                ss_sample_names.append(sample)
            if sample in seen_samples:
                continue
            fq1, fq2 = Path(fq1_str), Path(fq2_str)
            if not (fq1.is_file() and fq2.is_file()):
                staged_r1 = run_dir / "raw_fastqs" / f"{sample}_R1.fastq.gz"
                staged_r2 = run_dir / "raw_fastqs" / f"{sample}_R2.fastq.gz"
                if staged_r1.is_file() and staged_r2.is_file():
                    fq1, fq2 = staged_r1, staged_r2
                elif flat_inputs_dir is not None and fq1_str and fq2_str:
                    flat_r1 = flat_inputs_dir / Path(fq1_str).name
                    flat_r2 = flat_inputs_dir / Path(fq2_str).name
                    if flat_r1.is_file() and flat_r2.is_file():
                        fq1, fq2 = flat_r1, flat_r2
            if fq1.is_file() and fq2.is_file():
                raw_fastqs_by_sample[sample] = (fq1, fq2)
                fastq_qc_by_sample[sample] = inspect_fastq_construct_and_polyg(
                    sample,
                    fq1,
                    fq2,
                    max_reads=max_fastq_reads,
                )
                seen_samples.add(sample)

    if truncation_stage != "none":
        extra_flags.append(
            {
                "sample": "_run",
                "metric": "truncated_stop_after",
                "value": truncation_stage,
                "threshold": "none",
                "rule": f"pipeline stopped early at --stop_after {truncation_stage}",
            }
        )

    arm_gate_path = run_dir / "pipeline_info" / "arm_gate.tsv"
    arm_gate_by_sample = parse_arm_gate_tsv(arm_gate_path) if arm_gate_path.is_file() else {}

    # Branch-local read-fate ledgers for every scTIP arm with bowtie2 + umitools logs
    ledgers_written: list[str] = []
    ledger_meta: list[tuple[Path, str, str]] = []
    bowtie2_root = run_dir / "bowtie2"
    if bowtie2_root.is_dir():
        for bt2_log in sorted(bowtie2_root.glob("*/*.bowtie2.log")):
            arm_id = bt2_log.parent.name
            if "." in arm_id:
                sample_name, tgidx = arm_id.rsplit(".", 1)
            else:
                sample_name, tgidx = arm_id, "TGIDX"
            umi_log = run_dir / "umitools" / arm_id / f"{arm_id}.log"
            lin_stats = run_dir / "lineardedup" / arm_id / f"{arm_id}.linear_dedup_stats.txt"
            if umi_log.is_file():
                ledger = build_read_fate_ledger_from_logs(
                    sample=sample_name,
                    tgidx=tgidx,
                    bowtie2_log=bt2_log,
                    umitools_log=umi_log,
                    linear_dedup_stats=lin_stats if lin_stats.is_file() else None,
                    min_mapq=min_mapq,
                )
                l_out = write_read_fate_ledger_tsv(ledger, out_dir / f"{arm_id}.read_fate_ledger.tsv")
                ledgers_written.append(str(l_out))
                ledger_meta.append((l_out, sample_name, tgidx))

    # Target-preserving (`<sample>.<tgidx>.molecule_histogram.tsv`) pre-UMI molecule multiplicity histograms.
    # Priority order:
    #   1. Existing `carmack linear-dedup` histogram in `lineardedup/<arm_id>/`
    #   2. Pre-`umitools` tagged BAM in `tagqname/<arm_id>/`, `bowtie2/<arm_id>/`, or `samtools/<arm_id>/`
    #   3. Post-`umitools` BAM in `umitools/<arm_id>/` ONLY as flagged fallback (`post_umitools_histogram_fallback`)
    histograms_written: list[str] = []
    histogram_meta: list[tuple[Path, str, str, str]] = []
    candidate_arms: set[str] = set()
    for sub_name in ("lineardedup", "tagqname", "bowtie2", "samtools", "umitools"):
        sub_root = run_dir / sub_name
        if sub_root.is_dir():
            for child in sorted(sub_root.iterdir()):
                if child.is_dir():
                    candidate_arms.add(child.name)

    for arm_id in sorted(candidate_arms):
        if "." in arm_id:
            sample_name, tgidx = arm_id.rsplit(".", 1)
        else:
            sample_name, tgidx = arm_id, "TGIDX"
        h_target = out_dir / f"{arm_id}.molecule_histogram.tsv"
        lin_dir = run_dir / "lineardedup" / arm_id
        existing_lin_hist = next(
            (
                p
                for p in (
                    lin_dir / f"{arm_id}.molecule_histogram.tsv",
                    lin_dir / f"{arm_id}_molecule_histogram.tsv",
                )
                if p.is_file()
            ),
            None,
        )
        pre_umi_bam = next(
            (
                p
                for root_name in ("tagqname", "bowtie2", "samtools")
                if (run_dir / root_name / arm_id).is_dir()
                for p in sorted((run_dir / root_name / arm_id).glob("*.bam"))
            ),
            None,
        )
        post_umi_bam = next(
            (p for p in sorted((run_dir / "umitools" / arm_id).glob("*.bam"))) if (run_dir / "umitools" / arm_id).is_dir() else iter(()),
            None,
        )

        wrote_hist = False
        if existing_lin_hist is not None:
            shutil.copyfile(existing_lin_hist, h_target)
            wrote_hist = True
        elif pysam is not None and pre_umi_bam is not None:
            hist = compute_molecule_histogram_from_bam(pre_umi_bam, min_mapq=min_mapq)
            write_molecule_histogram_tsv(hist, h_target)
            wrote_hist = True
        elif pysam is not None and post_umi_bam is not None:
            hist = compute_molecule_histogram_from_bam(post_umi_bam, min_mapq=min_mapq)
            write_molecule_histogram_tsv(hist, h_target)
            wrote_hist = True
            extra_flags.append(
                {
                    "sample": sample_name,
                    "metric": "post_umitools_histogram_fallback",
                    "value": arm_id,
                    "threshold": "pre_umitools_bam",
                    "rule": "post-umitools BAM lacks PCR duplicate multiplicities",
                }
            )

        if wrote_hist:
            histograms_written.append(str(h_target))
            histogram_meta.append((h_target, "molecule_histogram_tip", sample_name, tgidx))
            if lin_dir.is_dir():
                mirror_path = lin_dir / f"{arm_id}.molecule_histogram.tsv"
                if mirror_path.resolve() != h_target.resolve() and not mirror_path.is_file():
                    shutil.copyfile(h_target, mirror_path)

    # GTF-independent 4-bucket rRNA attribution + STAR RNA molecule family histograms for scRNA arms
    rrna_by_sample: dict[str, dict[str, Any]] = {}
    rrna_files_written: list[str] = []
    rrna_meta: list[tuple[Path, str]] = []
    star_solo_dirs: list[Path] = []
    any_star_bam_measured = False
    star_matrix_artifacts: list[tuple[Path, str, str]] = []

    star_root = run_dir / "star"
    if star_root.is_dir():
        for solo_dir in sorted(star_root.glob("*/*.Solo.out")):
            star_solo_dirs.append(solo_dir)
            arm_id = solo_dir.parent.name
            sample_name = arm_id.removesuffix(".none")
            prep_dir = run_dir / "carmack" / "preparereads" / sample_name / "scrna"
            prep_r1 = prep_dir / f"{sample_name}.none.r1.fastq.gz"
            prep_r2 = prep_dir / f"{sample_name}.none.r2.fastq.gz"
            star_bams = sorted(solo_dir.parent.glob("*.bam"))

            # Emit STAR RNA molecule family multiplicity histogram (`<sample>.none.molecule_histogram.tsv`) when BAM exists
            if pysam is not None and star_bams:
                rna_hist = compute_star_rna_molecule_histogram_from_bam(star_bams[0])
                if rna_hist:
                    rna_h_out = write_molecule_histogram_tsv(rna_hist, out_dir / f"{sample_name}.none.molecule_histogram.tsv")
                    histograms_written.append(str(rna_h_out))
                    histogram_meta.append((rna_h_out, "molecule_histogram_rna", sample_name, "NONE"))

            gf_dir = solo_dir / "GeneFull_ExonOverIntron" / "raw"
            if not gf_dir.is_dir():
                gf_dir = solo_dir / "GeneFull" / "raw"
            if gf_dir.is_dir():
                for mtx_name in ("umiDedup-Exact.mtx.gz", "umiDedup-Exact.mtx", "umiDedup-1MM_All.mtx.gz", "matrix.mtx.gz", "matrix.mtx"):
                    cand_mtx = gf_dir / mtx_name
                    if cand_mtx.is_file():
                        star_matrix_artifacts.append((cand_mtx, sample_name, cand_mtx.relative_to(run_dir).as_posix()))
                        break
            gene_sums = _load_star_matrix_gene_sums(gf_dir) if gf_dir.is_dir() else {}
            standin_umis = round(sum(v for g, v in gene_sums.items() if is_standin_rrna_feature(g)))
            non_standin_umis = round(sum(v for g, v in gene_sums.items() if not is_standin_rrna_feature(g)))

            raw_tally: Counter[str] = Counter()
            raw_status = "unmeasured_no_raw_fastq"
            if sample_name in raw_fastqs_by_sample:
                rfq1, rfq2 = raw_fastqs_by_sample[sample_name]
                for s1, s2 in _sample_paired_or_single_fastq_sequences(rfq1, rfq2, max_reads=max_fastq_reads):
                    bucket, _ = classify_rrna_record({"seq": s1, "mate_seq": s2, "mapped": False})
                    raw_tally[bucket] += 1
                raw_status = "measured_raw_fastq"

            prep_tally: Counter[str] | None = None
            prep_status: str | None = None
            if prep_r1.is_file():
                prep_tally = Counter()
                for s1, s2 in _sample_paired_or_single_fastq_sequences(
                    prep_r1,
                    prep_r2 if prep_r2.is_file() else None,
                    max_reads=max_fastq_reads,
                ):
                    bucket, _ = classify_rrna_record({"seq": s1, "mate_seq": s2, "mapped": False})
                    prep_tally[bucket] += 1
                prep_status = "measured_prepared_star_input"

            mapped_tally: Counter[str] = Counter()
            mapped_status = "unmeasured_no_star_bam"
            if pysam is not None and star_bams:
                mapped_tally = _tally_rrna_from_bam(star_bams[0], max_reads=max(max_fastq_reads * 5, 50_000))
                if sum(mapped_tally.values()) > 0:
                    mapped_status = "measured_star_bam"
                    any_star_bam_measured = True

            rrna_res = compute_rrna_4bucket(
                sample=sample_name,
                raw_counts={b: int(raw_tally.get(b, 0)) for b in RRNA_BUCKETS},
                mapped_counts={b: int(mapped_tally.get(b, 0)) for b in RRNA_BUCKETS},
                prepared_counts={b: int(prep_tally.get(b, 0)) for b in RRNA_BUCKETS} if prep_tally is not None else None,
                raw_status=raw_status,
                mapped_status=mapped_status,
                prepared_status=prep_status,
            )
            rrna_res["star_matrix_standin_summary"] = {
                "standin_gene_umis": standin_umis,
                "non_standin_gene_umis": non_standin_umis,
                "standin_umi_share": (standin_umis / (standin_umis + non_standin_umis)) if (standin_umis + non_standin_umis) > 0 else 0.0,
            }
            rrna_by_sample[sample_name] = rrna_res
            r_out = write_rrna_4bucket_tsv(rrna_res, out_dir / f"{sample_name}.rrna_4bucket.tsv")
            rrna_files_written.append(str(r_out))
            rrna_meta.append((r_out, sample_name))

    flags = evaluate_qc_flags(
        fastq_qc_by_sample=fastq_qc_by_sample,
        arm_gate_by_sample=arm_gate_by_sample,
        rrna_by_sample=rrna_by_sample,
        extra_flags=extra_flags,
    )
    qc_flags_path = write_qc_flags_tsv(flags, out_dir / "QC_FLAGS.tsv")

    output_refs: list[tuple[str, str]] = [
        ("jacquard:qc_flags", f"{run_id}/QC_FLAGS.tsv"),
        ("jacquard:delivery_manifest", f"{run_id}/delivery_manifest.json"),
    ]
    for p_str in ledgers_written:
        output_refs.append(("jacquard:read_fate_ledger", f"{run_id}/{Path(p_str).name}"))
    for p_str in histograms_written:
        output_refs.append(("jacquard:molecule_histogram", f"{run_id}/{Path(p_str).name}"))
    for p_str in rrna_files_written:
        output_refs.append(("jacquard:rrna_4bucket", f"{run_id}/{Path(p_str).name}"))

    receipt_status = "succeeded" if approved_by_id else "proposed"
    receipt = build_execution_receipt(
        run_id=run_id,
        code_version=code_version,
        status=receipt_status,
        samplesheet=samplesheet,
        requested_by_id=launched_by_id,
        requested_by_type=launched_by_type,
        approved_by_id=approved_by_id,
        approved_by_name=approved_by_name,
        output_artifacts=output_refs,
        started_at=started_at,
        ended_at=ended_at,
        contracts_dir=contracts_dir,
    )
    receipt_path = write_execution_receipt_json(
        receipt,
        out_dir / f"{run_id}.execution_receipt.json",
        contracts_dir=contracts_dir,
    )

    if truncation_stage != "none" or not star_solo_dirs:
        star_bam_status = "not_applicable"
    elif any_star_bam_measured:
        star_bam_status = "measured"
    elif solo_bam_requested is True:
        star_bam_status = "missing_unexpected"
    else:
        star_bam_status = "not_requested_solo_bam_false"

    artifact_specs: list[dict[str, Any]] = [
        _artifact_entry(
            qc_flags_path,
            role="qc_flags",
            sample_label="_run",
            relative_path="upstream_qc/QC_FLAGS.tsv",
        ),
        _artifact_entry(
            receipt_path,
            role="execution_receipt",
            sample_label="_run",
            relative_path=f"upstream_qc/{receipt_path.name}",
        ),
    ]
    if arm_gate_path.is_file():
        artifact_specs.append(
            _artifact_entry(
                arm_gate_path,
                role="arm_gate",
                sample_label="_run",
                relative_path="pipeline_info/arm_gate.tsv",
            )
        )
    if samplesheet is not None and samplesheet.is_file():
        artifact_specs.append(
            _artifact_entry(
                samplesheet,
                role="samplesheet",
                sample_label="_run",
                relative_path=f"pipeline_info/{samplesheet.name}",
            )
        )
    for l_path, s_name, tgidx in ledger_meta:
        artifact_specs.append(
            _artifact_entry(
                l_path,
                role="read_fate_ledger",
                sample_label=s_name,
                target_index=tgidx,
                relative_path=f"upstream_qc/{l_path.name}",
            )
        )
    for h_path, h_role, s_name, tgidx in histogram_meta:
        artifact_specs.append(
            _artifact_entry(
                h_path,
                role=h_role,
                sample_label=s_name,
                target_index=tgidx,
                relative_path=f"upstream_qc/{h_path.name}",
            )
        )
    for r_path, s_name in rrna_meta:
        artifact_specs.append(
            _artifact_entry(
                r_path,
                role="rrna_4bucket",
                sample_label=s_name,
                target_index="NONE",
                relative_path=f"upstream_qc/{r_path.name}",
            )
        )
    if (run_dir / "lineardedup").is_dir():
        for lin_bam in sorted((run_dir / "lineardedup").glob("*/*.linear_dedup.bam")):
            arm_id = lin_bam.parent.name
            s_name, tgidx = arm_id.rsplit(".", 1) if "." in arm_id else (arm_id, "TGIDX")
            artifact_specs.append(
                _artifact_entry(
                    lin_bam,
                    role="lineardedup_bam",
                    sample_label=s_name,
                    target_index=tgidx,
                    relative_path=lin_bam.relative_to(run_dir).as_posix(),
                )
            )
    for mtx_path, s_name, rel_mtx in star_matrix_artifacts:
        artifact_specs.append(
            _artifact_entry(
                mtx_path,
                role="star_matrix_raw",
                sample_label=s_name,
                target_index="NONE",
                relative_path=rel_mtx,
            )
        )

    known_samples = sorted(
        set(ss_sample_names)
        | set(arm_gate_by_sample.keys())
        | set(rrna_by_sample.keys())
        | {s for _, s, _ in ledger_meta}
        | {s for _, _, s, _ in histogram_meta}
    )
    sample_count = len(ss_sample_names) if ss_sample_names else len(known_samples)
    experiments = _extract_experiment_ids(run_id, known_samples)
    novogene_batches = _extract_novogene_batches(novogene_texts)

    delivery_manifest = build_delivery_manifest(
        delivery_id=run_id,
        code_version=code_version,
        manifest_source=manifest_source,
        assay=assay,
        commit_sha=commit_sha,
        pinned_revision=pinned_revision,
        nextflow_session_id=nextflow_session_id,
        nextflow_version=nextflow_version,
        truncation_stage=truncation_stage,
        star_bam_status=star_bam_status,
        run_status="succeeded",
        launched_by_type=launched_by_type,
        launched_by_id=launched_by_id,
        launched_by_name=launched_by_name,
        started_at=started_at,
        ended_at=ended_at,
        reference_build_id=reference_build_id,
        raw_uri=raw_uri,
        processed_uri=processed_uri,
        experiments=experiments,
        novogene_batches=novogene_batches,
        samplesheet=samplesheet,
        sample_count=sample_count,
        arm_gate_by_sample=arm_gate_by_sample,
        qc_flags_rows=flags,
        artifact_specs=artifact_specs,
        contracts_dir=contracts_dir,
    )
    delivery_manifest_path = write_delivery_manifest_json(
        delivery_manifest,
        out_dir / "delivery_manifest.json",
        contracts_dir=contracts_dir,
    )

    return {
        "run_id": run_id,
        "qc_flags_path": str(qc_flags_path),
        "qc_flags_count": len(flags),
        "ledgers_written": ledgers_written,
        "histograms_written": histograms_written,
        "rrna_files_written": rrna_files_written,
        "execution_receipt_path": str(receipt_path),
        "delivery_manifest_path": str(delivery_manifest_path),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, type=Path, help="jacquard output or staged run directory")
    parser.add_argument("--out-dir", required=True, type=Path, help="Directory to write upstream QC artifacts")
    parser.add_argument("--run-id", required=True, help="Delivery or run identifier (e.g. sctip-30112026-SK728)")
    parser.add_argument("--code-version", default="jacquard_v0.2.0", help="SemVer jacquard tag or version string")
    parser.add_argument("--samplesheet", type=Path, default=None, help="Optional input samplesheet.csv for raw FASTQ QC")
    parser.add_argument("--started-at", default=None, help="ISO-8601 UTC start timestamp")
    parser.add_argument("--ended-at", default=None, help="ISO-8601 UTC completion timestamp")
    parser.add_argument("--contracts-dir", type=Path, default=None, help="Optional path to pinned contracts directory")
    parser.add_argument("--max-fastq-reads", type=int, default=10_000, help="Max raw FASTQ pairs sampled per sample")
    parser.add_argument("--min-mapq", type=int, default=30, help="Minimum MAPQ for molecule histogram counting")
    parser.add_argument(
        "--stop-after",
        default=None,
        choices=["none", "barcodes", "umis", "targets", "readprep", "gate"],
        help="Pipeline --stop_after stage when truncated",
    )
    parser.add_argument(
        "--solo-bam",
        default=None,
        choices=["true", "false"],
        help="Whether --solo_bam was requested on STARsolo",
    )
    parser.add_argument("--commit-sha", default=None, help="Git commit SHA of the pipeline revision")
    parser.add_argument("--pinned-revision", action="store_true", help="Whether the run used an immutable pinned tag/commit")
    parser.add_argument("--nextflow-session-id", default=None, help="Nextflow workflow.sessionId")
    parser.add_argument("--nextflow-version", default=None, help="Nextflow runtime version")
    parser.add_argument("--reference-build", default="unspecified_reference", help="Reference genome build identifier")
    parser.add_argument("--raw-uri", default=None, help="Logical URI (rds://, s3://, onedrive://, https://) for raw delivery")
    parser.add_argument("--processed-uri", default=None, help="Logical URI for processed output directory")
    parser.add_argument("--assay", default=None, help="Explicit assay override for DeliveryManifest")
    parser.add_argument(
        "--manifest-source",
        default=None,
        choices=["pipeline_emitted", "rds_filesystem_audit", "static_inventory_projection"],
        help="DeliveryManifest manifest_source override",
    )
    parser.add_argument("--launched-by-type", default="service", choices=["person", "agent", "service"])
    parser.add_argument("--launched-by-id", default="jacquard-nextflow-runner")
    parser.add_argument("--launched-by-name", default="neurogenomics/jacquard pipeline runner")
    parser.add_argument("--approved-by-id", default=None, help="Explicit human C9 approver ID (never defaulted)")
    parser.add_argument("--approved-by-name", default=None, help="Explicit human C9 approver display name")
    parser.add_argument("--flat-inputs-dir", type=Path, default=None, help="Optional directory of Nextflow-staged channel outputs")
    parser.add_argument("--arm-gate", type=Path, default=None, help="Optional explicit path to arm_gate.tsv")
    args = parser.parse_args(argv)

    solo_bam_bool: bool | None = None
    if args.solo_bam is not None:
        solo_bam_bool = args.solo_bam == "true"

    try:
        run_upstream_qc(
            run_dir=args.run_dir,
            out_dir=args.out_dir,
            run_id=args.run_id,
            code_version=args.code_version,
            samplesheet=args.samplesheet,
            started_at=args.started_at,
            ended_at=args.ended_at,
            contracts_dir=args.contracts_dir,
            max_fastq_reads=args.max_fastq_reads,
            min_mapq=args.min_mapq,
            stop_after=None if args.stop_after in (None, "none") else args.stop_after,
            solo_bam_requested=solo_bam_bool,
            commit_sha=args.commit_sha,
            pinned_revision=bool(args.pinned_revision),
            nextflow_session_id=args.nextflow_session_id,
            nextflow_version=args.nextflow_version,
            reference_build_id=args.reference_build,
            raw_uri=args.raw_uri,
            processed_uri=args.processed_uri,
            assay=args.assay,
            manifest_source=args.manifest_source,
            launched_by_type=args.launched_by_type,
            launched_by_id=args.launched_by_id,
            launched_by_name=args.launched_by_name,
            approved_by_id=args.approved_by_id,
            approved_by_name=args.approved_by_name,
            flat_inputs_dir=args.flat_inputs_dir,
            arm_gate_file=args.arm_gate,
        )
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
