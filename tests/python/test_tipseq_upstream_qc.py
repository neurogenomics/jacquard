"""Unit and integration tests for `bin/tipseq_upstream_qc.py`, STARsolo schema defaults, Imperial HPC layer, and cold-start hygiene."""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import jsonschema
import pysam
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
UPSTREAM_QC_SCRIPT = REPO_ROOT / "bin" / "tipseq_upstream_qc.py"
LAUNCH_HPC_SCRIPT = REPO_ROOT / "scripts" / "launch_imperial_hpc.sh"
LIVE_CONTRACTS_DIR = Path("/tmp/tipseq_ro/agentic_lab_contracts")


def _load_upstream_qc():
    spec = importlib.util.spec_from_file_location("tipseq_upstream_qc", UPSTREAM_QC_SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["tipseq_upstream_qc"] = module
    spec.loader.exec_module(module)
    return module


uqc = _load_upstream_qc()


def _write_fastq_gz(path: Path, records: list[tuple[str, str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for hdr, seq, qual in records:
            fh.write(f"@{hdr}\n{seq}\n+\n{qual}\n")
    return path


def _make_1_0_r1(insert: str, bc1: str = "AAAAAAAAAA", bc2: str = "CCCCCCCCCC", bc3: str = "TTTTTTTTTT", umi: str = "ATCGATCG") -> str:
    # carmack_custom_seq_1_0: BC3(10) + PRIMER_C(22) + BC2(10) + PRIMER_A(22) + BC1(10) + UMI(8) + GGGG + TGIDX(8) + ME(19) + insert
    return f"{bc3}{uqc.PRIMER_C}{bc2}{uqc.PRIMER_A}{bc1}{umi}GGGG{'TATAGCCT'}{uqc.TN5_ME}{insert}"


def _make_primd_r1(insert: str, bc1: str = "AAAAAAAAAA", bc2: str = "CCCCCCCCCC", bc3: str = "TTTTTTTTTT", umi: str = "ATCGATCG") -> str:
    # carmack_custom_seq_1_0_primd: PRIMER_D(22) + BC3(10) + PRIMER_C(22) + BC2(10) + PRIMER_A(22) + insert/ME
    return f"{uqc.PRIMER_D}{bc3}{uqc.PRIMER_C}{bc2}{uqc.PRIMER_A}{bc1}{umi}{uqc.TN5_ME}{insert}"


# ---------------------------------------------------------------------------
# 1. Four-Bucket GTF-Independent rRNA Attribution Tests
# ---------------------------------------------------------------------------


class TestFourBucketRrna:
    def test_standin_contigs_and_genes_detected(self):
        for standin in (
            "FP671120.4",
            "GRCh38_FP671120.4",
            "FP236383.3",
            "MTRNR2L1",
            "MTRNR2L12",
            "AC105402.3",
            "Gm42418",
            "mm10___Gm42418",
            "AY036118",
        ):
            assert uqc.is_standin_rrna_feature(standin) is True
        for non_standin in ("MALAT1", "EEF1A1", "HBG1", "HBG2", "IFITM1", "MT-CO3", "ACTB"):
            assert uqc.is_standin_rrna_feature(non_standin) is False

    def test_full_length_28s_window_coverage_and_paired_mate_detection(self):
        panel_by_id = {eid: seq for eid, _grp, seq in uqc.RRNA_PANEL_ENTRIES}
        hs_28s = panel_by_id["hs_28S"]
        mm_28s = panel_by_id["mm_28S"]
        hs_16s = panel_by_id["hs_MT_RNR2_16S"]

        # PR #64 v1 recognized only 113 / 4,971 65-bp windows of human 28S; full-panel 31-mer screen must recognize >95%
        hs_windows = [hs_28s[idx : idx + 65] for idx in range(len(hs_28s) - 65 + 1)]
        hs_hits = sum(1 for w in hs_windows if uqc.classify_rrna_sequence(w) == "nuclear_45s_5s")
        assert len(hs_windows) >= 4971
        assert hs_hits / len(hs_windows) > 0.95

        mm_windows = [mm_28s[idx : idx + 65] for idx in range(len(mm_28s) - 65 + 1)]
        mm_hits = sum(1 for w in mm_windows if uqc.classify_rrna_sequence(w) == "nuclear_45s_5s")
        assert mm_hits / len(mm_windows) > 0.98

        mt_windows = [hs_16s[idx : idx + 65] for idx in range(0, len(hs_16s) - 65 + 1, 5)]
        assert sum(1 for w in mt_windows if uqc.classify_rrna_sequence(w) == "mt_rrna") / len(mt_windows) > 0.98

        # Paired R1 (construct prefix with no rRNA insert) + R2 (internal 28S window missed by old 14 seeds)
        r1_construct_only = _make_1_0_r1("CTGACTGACTGACTGACTGACTGACTGACTGA")
        r2_internal_28s = hs_28s[2400:2490]
        bucket, is_mapped = uqc.classify_rrna_record({"seq": r1_construct_only, "mate_seq": r2_internal_28s, "mapped": False})
        assert bucket == "nuclear_45s_5s"
        assert is_mapped is False

    def test_gtf_independent_4bucket_partition_on_raw_and_mapped(self, tmp_path: Path):
        # Mix of unannotated chrM 12S/16S, unmapped 45S multimapper sequence, 10x stand-in lncRNA,
        # mitochondrial protein-coding MT-CO3 (chrM:9207, must be non_rrna!), and exonic mRNA.
        panel_by_id = {eid: seq for eid, _grp, seq in uqc.RRNA_PANEL_ENTRIES}
        mt_16s_read = uqc._revcomp(panel_by_id["hs_MT_RNR2_16S"][300:360])
        records = [
            {"chrom": "chrM", "pos": 1000, "end": 1080, "mapped": True, "count": 250},  # MT-RNR1
            {"seq": mt_16s_read, "mapped": False, "count": 50},  # unmapped 16S
            {"chrom": "GL000220.1", "pos": 5000, "mapped": True, "count": 180},  # rDNA contig 45S
            {"seq": "TACCTGGTTGATCCTGCCAGTAGCATATGCTTGTCTCAAAGATTAAGC", "mapped": False, "count": 120},  # unmapped 18S
            {"gene": "FP671120.4", "chrom": "chr21", "pos": 8200000, "mapped": True, "count": 220},  # stand-in
            {"gene": "MTRNR2L8", "chrom": "chr11", "pos": 10500000, "mapped": True, "count": 80},  # NUMT stand-in
            {"gene": "MT-CO3", "chrom": "chrM", "pos": 9300, "end": 9380, "mapped": True, "count": 40},  # coding chrM -> non_rrna
            {"gene": "HBG1", "chrom": "chr11", "pos": 5248000, "mapped": True, "count": 60},  # coding -> non_rrna
        ]

        res = uqc.compute_rrna_4bucket(records, sample="RNA_SAMPLE_A")
        assert res["raw"]["denominator"] == 1000
        assert res["mapped"]["denominator"] == 830

        assert res["raw"]["counts"] == {
            "mt_rrna": 300,
            "nuclear_45s_5s": 300,
            "standin_contigs": 300,
            "non_rrna": 100,
        }
        assert res["mapped"]["counts"] == {
            "mt_rrna": 250,
            "nuclear_45s_5s": 180,
            "standin_contigs": 300,
            "non_rrna": 100,
        }
        assert sum(res["raw"]["fractions"].values()) == pytest.approx(1.0, abs=1e-9)
        assert sum(res["mapped"]["fractions"].values()) == pytest.approx(1.0, abs=1e-9)
        assert res["raw"]["total_rrna_frac"] == pytest.approx(0.90)
        assert res["mapped"]["total_rrna_frac"] == pytest.approx(730 / 830)

        tsv_path = uqc.write_rrna_4bucket_tsv(res, tmp_path / "RNA_SAMPLE_A.rrna_4bucket.tsv")
        rows = list(csv.DictReader(tsv_path.open(encoding="utf-8"), delimiter="\t"))
        assert [r["denominator_kind"] for r in rows] == ["raw", "mapped"]
        assert int(rows[0]["denominator_reads"]) == 1000
        assert int(rows[1]["standin_contigs"]) == 300

    def test_standin_masking_rescues_exonic_sense_ratio(self):
        # When 77% of GeneFull UMIs fall in 10x GTF rRNA stand-in loci, Gene/GeneFull drops from 0.640 to 0.147.
        gene_counts = {"FP671120.4": 0.0, "MTRNR2L1": 20.0, "AC105402.3": 0.0, "HBG1": 320.0, "ACTB": 320.0}
        genefull_counts = {"FP671120.4": 2200.0, "MTRNR2L1": 800.0, "AC105402.3": 500.0, "HBG1": 500.0, "ACTB": 500.0}
        ratios = uqc.compute_masked_exonic_sense_ratio(gene_counts, genefull_counts)
        assert ratios["unmasked_ratio"] == pytest.approx(660.0 / 4500.0, rel=1e-4)  # ~0.1467 (<0.40 -> DNA-like)
        assert ratios["masked_ratio"] == pytest.approx(640.0 / 1000.0, rel=1e-4)  # 0.6400 (>=0.40 -> RNA-like)
        assert ratios["standin_umi_frac"] == pytest.approx(3500.0 / 4500.0, rel=1e-4)

    def test_mapped_exceeding_raw_is_rejected(self):
        with pytest.raises(ValueError, match="exceeds raw denominator"):
            uqc.compute_rrna_4bucket(
                sample="BAD",
                raw_counts={"mt_rrna": 10, "nuclear_45s_5s": 0, "standin_contigs": 0, "non_rrna": 10},
                mapped_counts={"mt_rrna": 15, "nuclear_45s_5s": 0, "standin_contigs": 0, "non_rrna": 10},
            )


# ---------------------------------------------------------------------------
# 2. Branch-Local Read-Fate Conservation Ledger Tests
# ---------------------------------------------------------------------------


class TestReadFateLedger:
    def test_parses_real_bowtie2_umitools_and_lineardedup_logs_with_exact_conservation(self, tmp_path: Path):
        bt2_log = tmp_path / "SAMPLE1.TATAGCCT.bowtie2.log"
        bt2_log.write_text(
            "10000 reads; of these:\n"
            "  10000 (100.00%) were paired; of these:\n"
            "    1500 (15.00%) aligned concordantly 0 times\n"
            "    7600 (76.00%) aligned concordantly exactly 1 time\n"
            "    900 (9.00%) aligned concordantly >1 times\n"
            "85.00% overall alignment rate\n",
            encoding="utf-8",
        )
        umi_log = tmp_path / "SAMPLE1.TATAGCCT.log"
        umi_log.write_text(
            "2026-10-09 10:00:00,000 INFO Reads: Input Reads: 7400\n2026-10-09 10:00:02,000 INFO Number of reads out: 5900\n",
            encoding="utf-8",
        )
        lin_stats = tmp_path / "SAMPLE1.TATAGCCT.linear_dedup_stats.txt"
        lin_stats.write_text(
            "# Carmack version: 0.0.0+9a8e5c4\n"
            "# Linear Dedup Stats\n"
            "Total pairs: 5900\n"
            "Eligible: 5900 (100.00%)\n"
            "Skipped (unmapped): 0 (0.00%)\n"
            "Skipped (non_primary): 0 (0.00%)\n"
            "Skipped (unpaired): 0 (0.00%)\n"
            "Pairs kept: 4200 (71.19%)\n"
            "Pairs removed (duplicates): 1700 (28.81%)\n",
            encoding="utf-8",
        )

        ledger = uqc.build_read_fate_ledger_from_logs(
            sample="SAMPLE1",
            tgidx="TATAGCCT",
            bowtie2_log=bt2_log,
            umitools_log=umi_log,
            linear_dedup_stats=lin_stats,
            raw_pairs=12000,
            arm_reads=10200,
        )
        assert ledger.aligned == 8500
        assert ledger.pre_umi_filtered == 1100  # 900 multimappers + 200 MAPQ<30 unique pairs
        assert ledger.umi_in == 7400
        assert ledger.umi_dedup_removed == 1500
        assert ledger.umi_out == 5900
        assert ledger.linear_dedup_removed == 1700
        assert ledger.linear_dedup_out == 4200

        out_tsv = uqc.write_read_fate_ledger_tsv(ledger, tmp_path / "ledger.tsv")
        rows = list(csv.DictReader(out_tsv.open(encoding="utf-8"), delimiter="\t"))
        assert len(rows) == 1
        assert int(rows[0]["pre_umi_filtered"]) + int(rows[0]["umi_in"]) == int(rows[0]["aligned"])

    def test_conflating_pre_umi_losses_into_umi_dedup_is_rejected(self):
        # Aligned = 1000, umi_in = 880 (so 120 MAPQ<30 filtered), umi_out = 655 (so 225 UMI duplicates).
        # Booking aligned - umi_out = 345 into umi_dedup_removed violates umi_in conservation.
        with pytest.raises(uqc.ReadFateConservationError):
            uqc.validate_read_fate_ledger(
                {
                    "raw_pairs": 1200,
                    "aligned": 1000,
                    "pre_umi_filtered": 120,
                    "umi_in": 880,
                    "umi_dedup_removed": 345,
                    "umi_out": 655,
                    "linear_dedup_out": 500,
                }
            )

    def test_missing_pre_umi_filtered_counter_is_rejected(self):
        with pytest.raises(uqc.ReadFateConservationError, match="pre_umi_filtered"):
            uqc.validate_read_fate_ledger(
                {
                    "raw_pairs": 1200,
                    "aligned": 1000,
                    "umi_in": 880,
                    "umi_dedup_removed": 225,
                    "umi_out": 655,
                    "linear_dedup_out": 500,
                }
            )

    def test_umi_in_exceeding_concordant_unique_at_mapq30_is_rejected(self):
        with pytest.raises(uqc.ReadFateConservationError, match="concordant_unique"):
            uqc.validate_read_fate_ledger(
                {
                    "raw_pairs": 1000,
                    "aligned": 900,
                    "concordant_unique": 700,
                    "concordant_multi": 200,
                    "pre_umi_filtered": 150,
                    "umi_in": 750,
                    "umi_dedup_removed": 150,
                    "umi_out": 600,
                    "linear_dedup_out": 500,
                    "min_mapq": 30,
                }
            )


# ---------------------------------------------------------------------------
# 3. Pre-Dedup Molecule Multiplicity Histogram & <50 ms Saturation Tests
# ---------------------------------------------------------------------------


class TestMoleculeHistogramAndSaturation:
    def test_bam_histogram_and_under_50ms_analytical_saturation(self, tmp_path: Path):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100_000}]}
        bam_path = tmp_path / "sample.bam"

        # Cell CB_A:
        #   (+) cut at 1000 seen 3 times (varying R2 mate starts) -> 1 molecule with r=3
        #   (-) cut at 2049 (reference_start=2000, 50M -> reference_end=2050 -> r1_5prime=2049) seen 2 times -> 1 molecule with r=2
        #   (+) cut at 3000 seen 1 time -> 1 molecule with r=1
        #   MAPQ=10 record at 4000 -> excluded under min_mapq=30
        raw_specs = [
            ("r1", "CB_A", False, 1000, 1200, 60),
            ("r2", "CB_A", False, 1000, 1250, 60),
            ("r3", "CB_A", False, 1000, 1180, 60),
            ("r4", "CB_A", True, 2000, 1850, 60),
            ("r5", "CB_A", True, 2000, 1820, 60),
            ("r6", "CB_A", False, 3000, 3150, 60),
            ("r_lowq", "CB_A", False, 4000, 4150, 10),
            ("r7", "CB_B", False, 1000, 1210, 60),  # distinct cell at same coordinate -> separate molecule r=1
        ]
        records = []
        for qn, cb, is_rev, start, mate_start, mapq in raw_specs:
            seg = pysam.AlignedSegment()
            seg.query_name = qn
            seg.flag = 0x1 | 0x2 | 0x40 | (0x10 if is_rev else 0x20)
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = mapq
            seg.cigarstring = "50M"
            seg.next_reference_id = 0
            seg.next_reference_start = mate_start
            seg.template_length = 200
            seg.query_sequence = "A" * 50
            seg.query_qualities = pysam.qualitystring_to_array("I" * 50)
            seg.set_tag("CB", cb, value_type="Z")
            records.append(seg)
        records.sort(key=lambda r: r.reference_start)

        with pysam.AlignmentFile(str(bam_path), "wb", header=header) as writer:
            for seg in records:
                writer.write(seg)

        per_cb = uqc.compute_molecule_histogram_from_bam(bam_path, min_mapq=30)
        assert dict(per_cb["CB_A"]) == {1: 1, 2: 1, 3: 1}
        assert dict(per_cb["CB_B"]) == {1: 1}

        hist_tsv = uqc.write_molecule_histogram_tsv(per_cb, tmp_path / "sample.molecule_histogram.tsv")
        pooled = uqc.load_library_histogram_tsv(hist_tsv)
        assert pooled == {1: 2, 2: 1, 3: 1}  # 4 unique molecules from 7 eligible reads

        # Verify exact analytical rarefaction formula & <50 ms budget on a large multiplicity spectrum
        large_hist = {r: max(1, 100_000 // (r * r)) for r in range(1, 500)}
        t0 = time.perf_counter()
        sat = uqc.analytical_saturation_from_histogram(large_hist, fractions=(0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0))
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        assert elapsed_ms < 50.0

        by_frac = {pt["fraction"]: pt["expected_molecules"] for pt in sat["curve"]}
        assert by_frac[1.0] == pytest.approx(float(sat["unique_molecules"]), rel=1e-12)
        assert by_frac[0.5] < by_frac[1.0] < by_frac[2.0]

        with pytest.raises(ValueError, match="2x depth"):
            uqc.analytical_saturation_from_histogram(pooled, fractions=(1.0, 2.5))


# ---------------------------------------------------------------------------
# 4. NovaSeq Dark-Cycle Poly-G R2 & Empty-Construct QC_FLAGS.tsv Alerts
# ---------------------------------------------------------------------------


class TestQcFlagsAlerts:
    def test_catches_novaseq_q37_polyg_and_empty_construct_under_fail_on_no_arms_false(self, tmp_path: Path):
        # 1. Dark-cycle poly-G failure mode (SK462 pattern): 95% poly-G R2 with high Phred Q37 ('F')
        valid_r1 = _make_1_0_r1("ACGTACGTACGTACGTACGTACGTACGTACGTACGT")
        polyg_r2 = "G" * 150
        normal_r2 = "ACGT" * 37 + "AC"
        q37_150 = "F" * 150  # Phred+33 = 70 - 33 = Q37!

        polyg_r1_recs = [(f"read{i}/1", valid_r1, "F" * len(valid_r1)) for i in range(100)]
        polyg_r2_recs = [(f"read{i}/2", polyg_r2 if i < 95 else normal_r2, q37_150) for i in range(100)]
        fq1_polyg = _write_fastq_gz(tmp_path / "DARKCYCLE_LIB_R1.fastq.gz", polyg_r1_recs)
        fq2_polyg = _write_fastq_gz(tmp_path / "DARKCYCLE_LIB_R2.fastq.gz", polyg_r2_recs)

        polyg_stats = uqc.inspect_fastq_construct_and_polyg("DARKCYCLE_LIB", fq1_polyg, fq2_polyg)
        assert polyg_stats["r2_q30_base_frac"] == pytest.approx(1.0)
        assert polyg_stats["r2_polyg_dark_cycle_frac"] == pytest.approx(0.95)

        # 2. Empty-construct failure mode (SK521_4 pattern): 97% R1 reads terminate right after Tn5 ME
        empty_r1 = _make_1_0_r1("ACGT")  # only 4 bp after ME (< 20 bp floor)
        empty_r1_recs = [(f"eread{i}/1", empty_r1 if i < 97 else valid_r1, "F" * (len(empty_r1) if i < 97 else len(valid_r1))) for i in range(100)]
        empty_r2_recs = [(f"eread{i}/2", normal_r2, q37_150) for i in range(100)]
        fq1_empty = _write_fastq_gz(tmp_path / "EMPTY_LIB_R1.fastq.gz", empty_r1_recs)
        fq2_empty = _write_fastq_gz(tmp_path / "EMPTY_LIB_R2.fastq.gz", empty_r2_recs)

        empty_stats = uqc.inspect_fastq_construct_and_polyg("EMPTY_LIB", fq1_empty, fq2_empty)
        assert empty_stats["empty_construct_frac"] == pytest.approx(0.97)

        # 3. Clean library control
        clean_r1_recs = [(f"cread{i}/1", valid_r1, "F" * len(valid_r1)) for i in range(100)]
        clean_r2_recs = [(f"cread{i}/2", normal_r2, q37_150) for i in range(100)]
        fq1_clean = _write_fastq_gz(tmp_path / "CLEAN_LIB_R1.fastq.gz", clean_r1_recs)
        fq2_clean = _write_fastq_gz(tmp_path / "CLEAN_LIB_R2.fastq.gz", clean_r2_recs)
        clean_stats = uqc.inspect_fastq_construct_and_polyg("CLEAN_LIB", fq1_clean, fq2_clean)

        # arm_gate.tsv produced when --fail_on_no_arms false: failed samples exit 0 with FAIL rows
        arm_gate = tmp_path / "arm_gate.tsv"
        arm_gate.write_text(
            "sample\tarm\ttgidx\treads\tthreshold\tstatus\n"
            "DARKCYCLE_LIB\tscrna\tNONE\t450\t1000\tFAIL\n"
            "EMPTY_LIB\tscrna\tNONE\t120\t1000\tFAIL\n"
            "EMPTY_LIB\tsctip\tTATAGCCT\t85\t1000\tFAIL_TRIM\n"
            "CLEAN_LIB\tsctip\tTATAGCCT\t25000\t1000\tPASS\n",
            encoding="utf-8",
        )

        flags = uqc.evaluate_qc_flags(
            fastq_qc_by_sample={
                "DARKCYCLE_LIB": polyg_stats,
                "EMPTY_LIB": empty_stats,
                "CLEAN_LIB": clean_stats,
            },
            arm_gate_by_sample=uqc.parse_arm_gate_tsv(arm_gate),
        )
        by_sample_metrics = {(f["sample"], f["metric"]) for f in flags}
        assert ("DARKCYCLE_LIB", "r2_polyg_dark_cycle_frac") in by_sample_metrics
        assert ("DARKCYCLE_LIB", "all_arms_failed_gate") in by_sample_metrics
        assert ("EMPTY_LIB", "empty_construct_frac") in by_sample_metrics
        assert ("EMPTY_LIB", "all_arms_failed_gate") in by_sample_metrics
        assert not any(f["sample"] == "CLEAN_LIB" for f in flags)


# ---------------------------------------------------------------------------
# 5. agentic-lab ExecutionReceipt & End-to-End CLI Tests
# ---------------------------------------------------------------------------


class TestExecutionReceiptAndCli:
    def test_execution_receipt_validates_against_agentic_lab_schema_and_end_to_end_cli(self, tmp_path: Path):
        run_dir = tmp_path / "jacquard_out"
        out_dir = tmp_path / "upstream_qc"
        contracts_dir = LIVE_CONTRACTS_DIR if LIVE_CONTRACTS_DIR.is_dir() else None

        # Raw FASTQs + samplesheet
        valid_r1 = _make_1_0_r1("ACGTACGTACGTACGTACGTACGTACGTACGTACGT")
        normal_r2 = "ACGT" * 37 + "AC"
        fq1 = _write_fastq_gz(tmp_path / "raw" / "LIB1_R1.fastq.gz", [("r1/1", valid_r1, "F" * len(valid_r1)) for _ in range(20)])
        fq2 = _write_fastq_gz(tmp_path / "raw" / "LIB1_R2.fastq.gz", [("r1/2", normal_r2, "F" * len(normal_r2)) for _ in range(20)])
        samplesheet = tmp_path / "samplesheet.csv"
        samplesheet.write_text(f"sample,fastq_1,fastq_2\nLIB1,{fq1},{fq2}\n", encoding="utf-8")

        # Simulated jacquard outputs for LIB1.TATAGCCT + LIB1.none + arm_gate.tsv
        (run_dir / "pipeline_info").mkdir(parents=True)
        (run_dir / "pipeline_info" / "arm_gate.tsv").write_text(
            "sample\tarm\ttgidx\treads\tthreshold\tstatus\nLIB1\tsctip\tTATAGCCT\t5000\t1000\tPASS\nLIB1\tscrna\tNONE\t3000\t1000\tPASS\n",
            encoding="utf-8",
        )

        (run_dir / "bowtie2" / "LIB1.TATAGCCT").mkdir(parents=True)
        (run_dir / "bowtie2" / "LIB1.TATAGCCT" / "LIB1.TATAGCCT.bowtie2.log").write_text(
            "5000 reads; of these:\n"
            "  5000 (100.00%) were paired; of these:\n"
            "    500 (10.00%) aligned concordantly 0 times\n"
            "    4100 (82.00%) aligned concordantly exactly 1 time\n"
            "    400 (8.00%) aligned concordantly >1 times\n",
            encoding="utf-8",
        )

        (run_dir / "umitools" / "LIB1.TATAGCCT").mkdir(parents=True)
        (run_dir / "umitools" / "LIB1.TATAGCCT" / "LIB1.TATAGCCT.log").write_text(
            "INFO Reads: Input Reads: 4000\nINFO Number of reads out: 3200\n",
            encoding="utf-8",
        )
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50_000}]}
        with pysam.AlignmentFile(str(run_dir / "umitools" / "LIB1.TATAGCCT" / "LIB1.TATAGCCT.bam"), "wb", header=header) as bam_w:
            for idx, pos in enumerate((1000, 1000, 2500)):
                seg = pysam.AlignedSegment()
                seg.query_name = f"mol{idx}"
                seg.flag = 0x1 | 0x2 | 0x40 | 0x20
                seg.reference_id = 0
                seg.reference_start = pos
                seg.mapping_quality = 60
                seg.cigarstring = "40M"
                seg.next_reference_id = 0
                seg.next_reference_start = pos + 120
                seg.template_length = 160
                seg.query_sequence = "A" * 40
                seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
                seg.set_tag("CB", "AAACCCGGGTTTAAACCCGGGTTTAAACCC", value_type="Z")
                bam_w.write(seg)

        (run_dir / "lineardedup" / "LIB1.TATAGCCT").mkdir(parents=True)
        (run_dir / "lineardedup" / "LIB1.TATAGCCT" / "LIB1.TATAGCCT.linear_dedup_stats.txt").write_text(
            "Total pairs: 3200\nEligible: 3200 (100.00%)\nPairs kept: 2400 (75.00%)\nPairs removed (duplicates): 800 (25.00%)\n",
            encoding="utf-8",
        )

        gf_raw = run_dir / "star" / "LIB1.none" / "LIB1.none.Solo.out" / "GeneFull_ExonOverIntron" / "raw"
        gf_raw.mkdir(parents=True)
        with gzip.open(gf_raw / "features.tsv.gz", "wt", encoding="utf-8") as fh:
            fh.write("ENSG00000280000\tFP671120.4\tGene Expression\nENSG00000111640\tGAPDH\tGene Expression\n")
        with gzip.open(gf_raw / "umiDedup-Exact.mtx.gz", "wt", encoding="utf-8") as fh:
            fh.write("%%MatrixMarket matrix coordinate integer general\n2 1 2\n1 1 80\n2 1 320\n")

        cli_args = [
            "--run-dir",
            str(run_dir),
            "--out-dir",
            str(out_dir),
            "--run-id",
            "sctip-30112026-TEST",
            "--code-version",
            "jacquard_v0.2.0",
            "--samplesheet",
            str(samplesheet),
            "--started-at",
            "2026-12-10T10:00:00Z",
            "--ended-at",
            "2026-12-10T11:30:00Z",
        ]
        if contracts_dir is not None:
            cli_args.extend(["--contracts-dir", str(contracts_dir)])

        rc = uqc.main(cli_args)
        assert rc == 0

        receipt_path = out_dir / "sctip-30112026-TEST.execution_receipt.json"
        assert receipt_path.is_file()
        receipt_text = receipt_path.read_text(encoding="utf-8")
        assert "nathan-skene" not in receipt_text.lower()
        receipt = json.loads(receipt_text)
        uqc.validate_execution_receipt(receipt, contracts_dir=contracts_dir)
        assert receipt["status"] == "proposed"
        assert "approval" not in receipt
        assert receipt["capability"] == "jacquard.pipeline.run"
        assert receipt["inputs"][0]["content_hash"].startswith("sha256:")

        # Automated runs emit a schema-valid DeliveryManifest@0.1.0 recording succeeded run_status without fake C9 approval
        dm_path = out_dir / "delivery_manifest.json"
        assert dm_path.is_file()
        dm_text = dm_path.read_text(encoding="utf-8")
        assert "nathan-skene" not in dm_text.lower()
        dm = json.loads(dm_text)
        uqc.validate_delivery_manifest(dm)
        assert dm["schema_version"] == "0.1.0"
        assert dm["manifest_source"] == "pipeline_emitted"
        assert dm["pipeline"]["run_status"] == "succeeded"
        assert dm["pipeline"]["truncation_stage"] == "none"
        assert dm["pipeline"]["star_bam_status"] == "not_requested_solo_bam_false"
        assert dm["pipeline"]["launched_by"]["type"] == "service"
        assert dm["samplesheet"]["hash_status"] == "computed"
        assert dm["samplesheet"]["content_hash"] == uqc.sha256_prefixed(samplesheet)
        assert len(dm["arm_gate"]) == 2
        assert any(a["role"] == "molecule_histogram_tip" and a["size_bytes"] > 0 for a in dm["artifacts"])

        assert (out_dir / "LIB1.TATAGCCT.read_fate_ledger.tsv").is_file()
        assert (out_dir / "LIB1.TATAGCCT.molecule_histogram.tsv").is_file()
        assert (run_dir / "lineardedup" / "LIB1.TATAGCCT" / "LIB1.TATAGCCT.molecule_histogram.tsv").is_file()
        assert (out_dir / "LIB1.rrna_4bucket.tsv").is_file()
        assert (out_dir / "QC_FLAGS.tsv").is_file()

        # Without a STAR BAM, mapped denominator must be honestly unmeasured (0), never forged from GeneFull matrix sums
        with (out_dir / "LIB1.rrna_4bucket.tsv").open(encoding="utf-8") as fh:
            rrna_rows = {r["denominator_kind"]: r for r in csv.DictReader(fh, delimiter="\t")}
        assert int(rrna_rows["mapped"]["denominator_reads"]) == 0
        assert rrna_rows["mapped"]["measurement_status"] == "unmeasured_no_star_bam"
        assert int(rrna_rows["raw"]["denominator_reads"]) == 20
        assert rrna_rows["raw"]["measurement_status"] == "measured_raw_fastq"

        # Because only post-umitools BAM was provided (no pre-UMI bowtie2 BAM), QC_FLAGS must warn explicitly
        with (out_dir / "QC_FLAGS.tsv").open(encoding="utf-8") as fh:
            qc_flags = list(csv.DictReader(fh, delimiter="\t"))
        assert any(f["sample"] == "LIB1" and f["metric"] == "post_umitools_histogram_fallback" for f in qc_flags)

        # Requesting status='succeeded' on ExecutionReceipt without explicit human approved_by_id MUST fail closed
        with pytest.raises(ValueError, match="approved_by_id"):
            uqc.build_execution_receipt(run_id="sctip-30112026-TEST", code_version="jacquard_v0.2.0", status="succeeded")

        approved_receipt = uqc.build_execution_receipt(
            run_id="sctip-30112026-TEST",
            code_version="jacquard_v0.2.0",
            status="succeeded",
            approved_by_id="human-reviewer-1",
            contracts_dir=contracts_dir,
        )
        broken = dict(approved_receipt)
        broken.pop("approval")
        with pytest.raises(jsonschema.ValidationError):
            uqc.validate_execution_receipt(broken, contracts_dir=contracts_dir)

    def test_multitarget_pre_umi_histograms_star_rna_families_and_samplesheet_hazards(self, tmp_path: Path):
        run_dir = tmp_path / "jacquard_multi"
        out_dir = tmp_path / "upstream_qc_multi"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50_000}]}

        # Pre-UMI bowtie2 BAMs for TWO targets on the same sample (`LIBM.TATAGCCT` & `LIBM.ATAGAGGC`)
        # proving neither target index is stripped/overwritten and pre-UMI PCR multiplicities (r=3) are preserved!
        for tgidx, cut_pos, copies in (("TATAGCCT", 1200, 3), ("ATAGAGGC", 3400, 2)):
            bt_dir = run_dir / "bowtie2" / f"LIBM.{tgidx}"
            bt_dir.mkdir(parents=True)
            with pysam.AlignmentFile(str(bt_dir / f"LIBM.{tgidx}.bam"), "wb", header=header) as bw:
                for rep in range(copies):
                    seg = pysam.AlignedSegment()
                    seg.query_name = f"pre_{tgidx}_{rep}"
                    seg.flag = 0x1 | 0x2 | 0x40 | 0x20
                    seg.reference_id = 0
                    seg.reference_start = cut_pos
                    seg.mapping_quality = 60
                    seg.cigarstring = "40M"
                    seg.next_reference_id = 0
                    seg.next_reference_start = cut_pos + 150
                    seg.template_length = 190
                    seg.query_sequence = "A" * 40
                    seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
                    seg.set_tag("CB", "CELL_MULTI_1", value_type="Z")
                    bw.write(seg)

        # Prepared STAR-input FASTQs (75% human 28S rRNA) + STAR BAM carrying (CB, GX, UB) PCR duplicates
        panel_by_id = {eid: seq for eid, _grp, seq in uqc.RRNA_PANEL_ENTRIES}
        hs_28s_frag = panel_by_id["hs_28S"][3100:3190]
        coding_frag = "CTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGACTGA"
        prep_dir = run_dir / "carmack" / "preparereads" / "LIBM" / "scrna"
        prep_recs = [(f"p{i}", hs_28s_frag if i < 30 else coding_frag, "F" * (len(hs_28s_frag) if i < 30 else len(coding_frag))) for i in range(40)]
        _write_fastq_gz(prep_dir / "LIBM.none.r1.fastq.gz", prep_recs)

        solo_dir = run_dir / "star" / "LIBM.none" / "LIBM.none.Solo.out"
        (solo_dir / "GeneFull" / "raw").mkdir(parents=True)
        star_bam = run_dir / "star" / "LIBM.none" / "LIBM.none.Aligned.sortedByCoord.out.bam"
        with pysam.AlignmentFile(str(star_bam), "wb", header=header) as sbw:
            for rep in range(4):
                seg = pysam.AlignedSegment()
                seg.query_name = f"rna_dup_{rep}"
                seg.flag = 0x0
                seg.reference_id = 0
                seg.reference_start = 5000
                seg.mapping_quality = 255
                seg.cigarstring = f"{len(coding_frag)}M"
                seg.query_sequence = coding_frag
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(coding_frag))
                seg.set_tag("CB", "CELL_RNA_1", value_type="Z")
                seg.set_tag("GX", "ENSG00000111640", value_type="Z")
                seg.set_tag("UB", "ACGTACGTACGT", value_type="Z")
                sbw.write(seg)

        # Samplesheet with SK736/SK738 index collision + negative control carrying CTCF antibody metadata
        ss_hazard = tmp_path / "samplesheet_hazard.csv"
        ss_hazard.write_text(
            "sample,fastq_1,fastq_2,i5,i7,primary-antibody,condition\n"
            "SK736_7,/nonexistent/a1.fq.gz,/nonexistent/a2.fq.gz,CM_LIB_i5_RNA_1,N701,CTCF,ctcf_rep1\n"
            "SK736_15,/nonexistent/b1.fq.gz,/nonexistent/b2.fq.gz,CM_LIB_i5_RNA_1,N701,CTCF,negative_control\n",
            encoding="utf-8",
        )

        res = uqc.run_upstream_qc(
            run_dir=run_dir,
            out_dir=out_dir,
            run_id="sctip-12122026-MULTI",
            samplesheet=ss_hazard,
        )
        assert (out_dir / "LIBM.TATAGCCT.molecule_histogram.tsv").is_file()
        assert (out_dir / "LIBM.ATAGAGGC.molecule_histogram.tsv").is_file()
        assert (out_dir / "LIBM.none.molecule_histogram.tsv").is_file()
        assert uqc.load_library_histogram_tsv(out_dir / "LIBM.TATAGCCT.molecule_histogram.tsv") == {3: 1}
        assert uqc.load_library_histogram_tsv(out_dir / "LIBM.ATAGAGGC.molecule_histogram.tsv") == {2: 1}
        assert uqc.load_library_histogram_tsv(out_dir / "LIBM.none.molecule_histogram.tsv") == {4: 1}

        with (out_dir / "LIBM.rrna_4bucket.tsv").open(encoding="utf-8") as fh:
            rrna_rows = {r["denominator_kind"]: r for r in csv.DictReader(fh, delimiter="\t")}
        assert int(rrna_rows["prepared_star_input"]["denominator_reads"]) == 40
        assert float(rrna_rows["prepared_star_input"]["frac_nuclear_45s_5s"]) == pytest.approx(0.75)
        assert int(rrna_rows["mapped"]["denominator_reads"]) == 4
        assert float(rrna_rows["mapped"]["frac_non_rrna"]) == pytest.approx(1.0)

        with Path(res["qc_flags_path"]).open(encoding="utf-8") as fh:
            flags = list(csv.DictReader(fh, delimiter="\t"))
        flag_pairs = {(f["sample"], f["metric"]) for f in flags}
        assert ("SK736_7", "duplicate_dual_index_pair") in flag_pairs
        assert ("SK736_15", "duplicate_dual_index_pair") in flag_pairs
        assert ("SK736_15", "negative_control_carries_antibody") in flag_pairs
        assert not any(f["metric"] == "post_umitools_histogram_fallback" for f in flags)


# ---------------------------------------------------------------------------
# 6. STARsolo Schema Defaults, Imperial HPC Launcher & Cold-Start Hygiene Gate Tests
# ---------------------------------------------------------------------------


class TestSchemaImperialHpcAndHygiene:
    def test_nextflow_schema_valid_and_starsolo_defaults_active(self):
        schema_path = REPO_ROOT / "nextflow_schema.json"
        schema = json.loads(schema_path.read_text(encoding="utf-8"))
        jsonschema.Draft202012Validator.check_schema(schema)

        scrna_props = schema["$defs"]["scrna_arm_options"]["properties"]
        assert scrna_props["solo_features"]["default"] == "GeneFull GeneFull_ExonOverIntron"
        assert scrna_props["solo_umi_dedup"]["default"] == "1MM_All Exact NoDedup"

        nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        assert "solo_features              = 'GeneFull GeneFull_ExonOverIntron'" in nf_cfg
        assert "solo_umi_dedup             = '1MM_All Exact NoDedup'" in nf_cfg
        assert "imperial_cx3" in nf_cfg
        assert "imperial_hx2" in nf_cfg

        mod_cfg = (REPO_ROOT / "conf" / "modules.config").read_text(encoding="utf-8")
        assert "--soloUMIdedup ${params.solo_umi_dedup}" in mod_cfg

    def test_imperial_hpc_config_and_jac_env_specs_are_portable(self):
        hpc_cfg = (REPO_ROOT / "conf" / "imperial_hpc.config").read_text(encoding="utf-8")
        assert "EPHEMERAL" in hpc_cfg and "WORK" in hpc_cfg
        assert "TOWER_ACCESS_TOKEN" in hpc_cfg and "TOWER_WORKSPACE_ID" in hpc_cfg
        assert "/home/" not in hpc_cfg

        nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        assert "process.executor                  = 'pbspro'" in nf_cfg
        assert "process.executor                  = 'slurm'" in nf_cfg
        assert "process.stageInMode               = 'copy'" in nf_cfg
        assert "process.stageOutMode              = 'copy'" in nf_cfg
        assert "--gres=scratch:100g" in nf_cfg

        jac_yml = yaml.safe_load((REPO_ROOT / "env" / "jac.yml").read_text(encoding="utf-8"))
        assert jac_yml["name"] == "jac"
        deps = " ".join(jac_yml["dependencies"])
        for pkg in ("python >=3.12", "openjdk", "nextflow", "nf-test", "uv", "just", "rclone >=1.74.4"):
            assert pkg in deps

        pixi_text = (REPO_ROOT / "pixi.toml").read_text(encoding="utf-8")
        for pkg in ("python", "openjdk", "nextflow", "nf-test", "uv", "just", "rclone"):
            assert pkg in pixi_text

    def test_cold_start_hygiene_zero_hiru_paths_or_todo_traps_or_broken_links(self):
        forbidden_patterns = (
            re.compile(r"/home/hiru\b", re.IGNORECASE),
            re.compile(r"/mnt/data/hiru\b", re.IGNORECASE),
            re.compile(r"/Users/nathanskene\b", re.IGNORECASE),
            re.compile(r"TODO nf-core:"),
        )
        skip_dirs = {".git", ".venv", ".nf-test", "work", "__pycache__", ".pytest_cache", ".ruff_cache", "external"}
        this_file = Path(__file__).resolve()

        for path in REPO_ROOT.rglob("*"):
            if any(part in skip_dirs for part in path.parts) or not path.is_file():
                continue
            if (
                path.resolve() == this_file
                or path.name == "ro-crate-metadata.json"
                or path.relative_to(REPO_ROOT).as_posix()
                in {
                    "tests/nextflow.config",
                    ".github/workflows/upstream-qc-and-hygiene.yml",
                }
            ):
                continue
            if path.suffix in {".png", ".svg", ".jar", ".gz", ".bam", ".bai"}:
                continue
            text = path.read_text(encoding="utf-8", errors="ignore")
            for pat in forbidden_patterns:
                assert not pat.search(text), f"Cold-start hygiene violation ({pat.pattern}) in {path.relative_to(REPO_ROOT)}"

        # Verify relative Markdown links across top-level, docs/, and .claude/knowledge/
        link_re = re.compile(r"\[[^\]]+\]\(([^)#]+)(?:#[^)]*)?\)")
        md_files = [
            REPO_ROOT / "README.md",
            REPO_ROOT / "CLAUDE.md",
            REPO_ROOT / "CITATIONS.md",
            *sorted((REPO_ROOT / "docs").glob("*.md")),
            *sorted((REPO_ROOT / ".claude" / "knowledge").glob("*.md")),
        ]
        for md in md_files:
            raw_md = md.read_text(encoding="utf-8")
            stripped_md = re.sub(r"```.*?```", "", raw_md, flags=re.DOTALL)
            for match in link_re.finditer(stripped_md):
                target = match.group(1).strip()
                if not target or target.startswith(("http://", "https://", "mailto:")):
                    continue
                resolved = (md.parent / target).resolve()
                assert resolved.exists(), f"Broken relative link '{target}' in {md.relative_to(REPO_ROOT)}"

    def test_launch_imperial_hpc_dry_run_validates_naming_md5_chemistry_and_semver(self, tmp_path: Path):
        delivery = tmp_path / "sctip-30112026-SK728"
        raw_sub = delivery / "01.RawData" / "SK728_1"
        r1_seq = _make_primd_r1("ACGTACGTACGTACGTACGTACGTACGTACGTACGT")
        r2_seq = "ACGT" * 37 + "AC"
        fq1 = _write_fastq_gz(raw_sub / "SK728_1_L001_R1_001.fastq.gz", [("id1/1", r1_seq, "F" * len(r1_seq)) for _ in range(10)])
        fq2 = _write_fastq_gz(raw_sub / "SK728_1_L001_R2_001.fastq.gz", [("id1/2", r2_seq, "F" * len(r2_seq)) for _ in range(10)])

        md5_1 = hashlib.md5(fq1.read_bytes()).hexdigest()
        md5_2 = hashlib.md5(fq2.read_bytes()).hexdigest()
        (delivery / "01.RawData" / "MD5.txt").write_text(
            f"{md5_1}  SK728_1/{fq1.name}\n{md5_2}  SK728_1/{fq2.name}\n",
            encoding="utf-8",
        )

        env = dict(os.environ)
        env["PYTHON_BIN"] = sys.executable
        outdir_root = tmp_path / "processed"
        res = subprocess.run(
            [
                "bash",
                str(LAUNCH_HPC_SCRIPT),
                "--dry-run",
                "--cluster",
                "hx2",
                "--version-tag",
                "0.2.0",
                "--delivery-dir",
                str(delivery),
                "--outdir-root",
                str(outdir_root),
            ],
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )
        assert res.returncode == 0, res.stderr
        assert "imperial_hx2" in res.stdout
        assert "carmack_custom_seq_1_0_primd" in res.stdout
        assert "jacquard_v0.2.0" in res.stdout

        preflight = json.loads((outdir_root / "sctip-30112026-SK728" / "jacquard_v0.2.0" / "preflight_manifest.json").read_text())
        assert preflight["md5_verified_files"] == 2
        assert preflight["resolved_chemistry"] == "carmack_custom_seq_1_0_primd"

        # Invalid calendar date (31 Feb 2026) must fail preflight immediately
        bad_delivery = tmp_path / "sctip-31022026-BAD"
        bad_delivery.mkdir()
        bad_res = subprocess.run(
            [
                "bash",
                str(LAUNCH_HPC_SCRIPT),
                "--dry-run",
                "--skip-md5",
                "--delivery-dir",
                str(bad_delivery),
                "--outdir-root",
                str(outdir_root),
            ],
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )
        assert bad_res.returncode != 0
        assert "Invalid calendar date" in bad_res.stderr

    def test_vendored_contract_bundle_pin_and_standin_prefix_conformance(self, tmp_path: Path):
        bundle, pin = uqc.load_pinned_contracts_bundle()
        assert pin["upstream_repo"] == "neurogenomics/agentic-lab"
        assert pin["bundle_version"] == "0.1.0"
        assert pin["bundle_sha256"].startswith("sha256:")

        expected_standins = tuple(bundle["assay_hazards"]["canonical_standin_rrna_prefixes"])
        expected_genomes = tuple(bundle["assay_hazards"]["combined_reference_prefixes"])
        assert uqc.DEFAULT_STANDIN_PREFIXES == expected_standins
        assert uqc.DEFAULT_RRNA_STANDIN_PREFIXES == expected_standins
        assert uqc.COMBINED_REFERENCE_PREFIXES == expected_genomes

        loaded_common = uqc.load_execution_receipt_schemas()["common.schema.json"]
        assert loaded_common["$id"] == bundle["schemas"]["common"]["$id"]
        assert set(loaded_common["$defs"]) == set(bundle["schemas"]["common"]["$defs"])

        # Drifted bundle bytes MUST raise ContractPinError
        tampered_dir = tmp_path / "drifted_contracts"
        shutil.copytree(REPO_ROOT / "contracts", tampered_dir)
        bpath = tampered_dir / "contracts-and-hazards-v0.1.0.json"
        bpath.write_text(bpath.read_text(encoding="utf-8") + "\n", encoding="utf-8")
        with pytest.raises(uqc.ContractPinError, match="SHA-256 mismatch"):
            uqc.load_pinned_contracts_bundle(contracts_dir=tampered_dir)

    def test_delivery_manifest_nextflow_flat_staging_truncation_and_wiring(self, tmp_path: Path):
        flat_dir = tmp_path / "staged_files"
        flat_dir.mkdir(parents=True)
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50_000}]}

        # Stage pre-umitools `.tagged.bam` with 3 PCR duplicate reads + STAR BAM + logs + samplesheet
        valid_r1 = _make_1_0_r1("ACGTACGTACGTACGTACGTACGTACGTACGTACGT")
        normal_r2 = "ACGT" * 37 + "AC"
        fq1 = _write_fastq_gz(flat_dir / "SK609_R1.fastq.gz", [("r1/1", valid_r1, "F" * len(valid_r1)) for _ in range(12)])
        fq2 = _write_fastq_gz(flat_dir / "SK609_R2.fastq.gz", [("r1/2", normal_r2, "F" * len(normal_r2)) for _ in range(12)])
        ss = tmp_path / "samplesheet.csv"
        ss.write_text(f"sample,fastq_1,fastq_2\nSK609,s3://mock-bucket/{fq1.name},s3://mock-bucket/{fq2.name}\n", encoding="utf-8")

        arm_gate = tmp_path / "arm_gate.tsv"
        arm_gate.write_text(
            "sample\tarm\ttgidx\treads\tthreshold\tstatus\nSK609\tsctip\tTATAGCCT\t5000\t1000\tPASS\nSK609\tscrna\tNONE\t3000\t1000\tPASS\n",
            encoding="utf-8",
        )

        (flat_dir / "SK609.TATAGCCT.bowtie2.log").write_text(
            "5000 reads; of these:\n"
            "  5000 (100.00%) were paired; of these:\n"
            "    500 (10.00%) aligned concordantly 0 times\n"
            "    4100 (82.00%) aligned concordantly exactly 1 time\n"
            "    400 (8.00%) aligned concordantly >1 times\n",
            encoding="utf-8",
        )
        (flat_dir / "SK609.TATAGCCT.log").write_text(
            "INFO Reads: Input Reads: 4000\nINFO Number of reads out: 3200\n",
            encoding="utf-8",
        )
        with pysam.AlignmentFile(str(flat_dir / "SK609.TATAGCCT.tagged.bam"), "wb", header=header) as bw:
            for rep in range(3):
                seg = pysam.AlignedSegment()
                seg.query_name = f"tag_{rep}"
                seg.flag = 0x1 | 0x2 | 0x40 | 0x20
                seg.reference_id = 0
                seg.reference_start = 1800
                seg.mapping_quality = 60
                seg.cigarstring = "40M"
                seg.next_reference_id = 0
                seg.next_reference_start = 1950
                seg.template_length = 190
                seg.query_sequence = "A" * 40
                seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
                seg.set_tag("CB", "CELL_NF_1", value_type="Z")
                bw.write(seg)

        solo_dir = flat_dir / "SK609.none.Solo.out"
        (solo_dir / "GeneFull_ExonOverIntron" / "raw").mkdir(parents=True)
        with pysam.AlignmentFile(str(flat_dir / "SK609.none.Aligned.sortedByCoord.out.bam"), "wb", header=header) as sbw:
            seg = pysam.AlignedSegment()
            seg.query_name = "star_1"
            seg.flag = 0x0
            seg.reference_id = 0
            seg.reference_start = 2200
            seg.mapping_quality = 255
            seg.cigarstring = "40M"
            seg.query_sequence = "C" * 40
            seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
            seg.set_tag("CB", "CELL_NF_1", value_type="Z")
            seg.set_tag("GX", "ENSG00000111640", value_type="Z")
            seg.set_tag("UB", "ACGTACGT", value_type="Z")
            sbw.write(seg)

        out_nf = tmp_path / "out_nf"
        res_nf = uqc.run_upstream_qc(
            run_dir=tmp_path / "staged_run",
            out_dir=out_nf,
            run_id="sctip-30112026-SK609",
            samplesheet=ss,
            flat_inputs_dir=flat_dir,
            arm_gate_file=arm_gate,
            solo_bam_requested=True,
            commit_sha="b7e6b28",
            reference_build_id="GRCh38-2020-A",
        )
        dm_nf = json.loads(Path(res_nf["delivery_manifest_path"]).read_text(encoding="utf-8"))
        uqc.validate_delivery_manifest(dm_nf)
        assert dm_nf["experiments"] == ["SK609"]
        assert dm_nf["assay"] == "multiome"
        assert dm_nf["pipeline"]["star_bam_status"] == "measured"
        assert dm_nf["pipeline"]["commit_sha"] == "b7e6b28"
        assert uqc.load_library_histogram_tsv(out_nf / "SK609.TATAGCCT.molecule_histogram.tsv") == {3: 1}
        assert not any(f["code"] == "post_umitools_histogram_fallback" for f in dm_nf["qc_flags"])

        # Truncated --stop-after run records truncation_stage and mandatory truncated_stop_after qc_flag
        out_trunc = tmp_path / "out_trunc"
        res_trunc = uqc.run_upstream_qc(
            run_dir=tmp_path / "empty_trunc_run",
            out_dir=out_trunc,
            run_id="sctip-30112026-SK728",
            samplesheet=ss,
            stop_after="readprep",
            commit_sha="b7e6b28",
        )
        dm_trunc = json.loads(Path(res_trunc["delivery_manifest_path"]).read_text(encoding="utf-8"))
        uqc.validate_delivery_manifest(dm_trunc)
        assert dm_trunc["pipeline"]["truncation_stage"] == "readprep"
        assert dm_trunc["pipeline"]["star_bam_status"] == "not_applicable"
        assert any(f["code"] == "truncated_stop_after" for f in dm_trunc["qc_flags"])

        # Removing truncated_stop_after from a succeeded truncated DeliveryManifest MUST fail schema allOf
        bad_trunc = dict(dm_trunc, qc_flags=[f for f in dm_trunc["qc_flags"] if f["code"] != "truncated_stop_after"])
        with pytest.raises((jsonschema.ValidationError, ValueError)):
            uqc.validate_delivery_manifest(bad_trunc)

        # Verify Nextflow module, workflow wiring, and schema defaults
        wf_text = (REPO_ROOT / "workflows" / "jacquard.nf").read_text(encoding="utf-8")
        assert "include { TIPSEQ_UPSTREAM_QC" in wf_text
        assert "TIPSEQ_UPSTREAM_QC(" in wf_text
        assert "params.run_upstream_qc" in wf_text

        nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        assert "run_upstream_qc            = true" in nf_cfg

        nf_schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        assert nf_schema["$defs"]["stage_control_options"]["properties"]["run_upstream_qc"]["default"] is True
