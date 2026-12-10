# neurogenomics/jacquard

[![GitHub Actions CI Status](https://github.com/neurogenomics/jacquard/actions/workflows/nf-test.yml/badge.svg?branch=main)](https://github.com/neurogenomics/jacquard/actions/workflows/nf-test.yml?query=branch%3Amain)
[![GitHub Actions Linting Status](https://github.com/neurogenomics/jacquard/actions/workflows/linting.yml/badge.svg?branch=main)](https://github.com/neurogenomics/jacquard/actions/workflows/linting.yml?query=branch%3Amain)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Version](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fraw.githubusercontent.com%2Fneurogenomics%2Fjacquard%2Fmain%2F.release-please-manifest.json&query=%24%5B'.'%5D&label=version&prefix=v&color=blue)](https://github.com/neurogenomics/jacquard/releases)
[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.1.0-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.1.0)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

> [!WARNING]
> **jacquard is incomplete and under active development.** Its inputs, parameters, outputs and
> defaults may change without notice between versions. For the latest changes, see the
> [`dev`](https://github.com/neurogenomics/jacquard/tree/dev) branch.

## Introduction

**neurogenomics/jacquard** is a bioinformatics pipeline for scMultiome libraries that carry both a
single-cell RNA readout and one or more scTIP target indices in the same pool. It prepares the reads with
[`carmack`](https://github.com/neurogenomics/carmack), splits each sample into one arm per target
index plus an scRNA arm, gates each arm on its read count, and then quantifies the scRNA arm with STARsolo
and aligns and deduplicates every scTIP arm. It produces per-arm count matrices or deduplicated BAMs and a
single MultiQC report over the whole run.

<p align="center">
  <img src="docs/images/jacquard_metro.svg" alt="neurogenomics/jacquard workflow" width="100%">
</p>

1. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
2. Barcode, UMI and target-index extraction, and per-arm read preparation ([`carmack`](https://github.com/neurogenomics/carmack))
3. Arm fan-out and a per-arm read-count gate
4. scRNA arm: per-arm FastQC and quantification ([`STARsolo`](https://github.com/alexdobin/STAR))
5. scTIP arm: adapter trimming against the chemistry's own sequences ([`fastp`](https://github.com/OpenGene/fastp)), per-arm FastQC, alignment ([`bowtie2`](https://bowtie-bio.sourceforge.net/bowtie2/)) and per-cell deduplication, by UMI ([`UMI-tools`](https://github.com/CGATOxford/UMI-tools)) and then by insertion site ([`carmack`](https://github.com/neurogenomics/carmack))
6. Aggregate report ([`MultiQC`](http://multiqc.info/))

### Planned additions

The following are planned but not yet part of the pipeline:

- **Cell calling**, jointly across the scRNA and scTIP arms
- **Peak calling** on the scTIP arms
- **scRNA filtering**: doublet detection, ambient RNA removal and similar clean-up
- **Late-stage QC**

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP2,AEG588A2_S2_L001_R1_001.fastq.gz,AEG588A2_S2_L001_R2_001.fastq.gz
CONTROL_REP2,AEG588A2_S2_L002_R1_001.fastq.gz,AEG588A2_S2_L002_R2_001.fastq.gz
```

Each row is one R1/R2 pair and all three columns are mandatory. Repeat a sample name to list the
flowcell lanes it was sequenced across, as `CONTROL_REP2` does; they are concatenated into one pair
before read preparation — see [usage.md](docs/usage.md) for the full contract.

Now, you can run the pipeline using:

```bash
nextflow run neurogenomics/jacquard \
   -profile <docker/singularity/apptainer/imperial_cx3/imperial_hx2> \
   --input samplesheet.csv \
   --fasta genome.fa \
   --gtf genes.gtf \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

### Imperial College London HPC (CX3 / HX2), RDF-Active & Novogene Quickstart

1. **Create the reproducible `jac` runtime environment** (`python >=3.12`, `openjdk`, `nextflow`, `nf-test`, `uv`, `just`, `rclone >=1.74.4`):

   ```bash
   mamba env create -f env/jac.yml && conda activate jac
   # or with Pixi:
   pixi install && pixi shell
   ```

2. **Preflight and launch a Novogene delivery on CX3 (PBS Pro) or HX2 (Slurm)** via [`scripts/launch_imperial_hpc.sh`](scripts/launch_imperial_hpc.sh), which validates `sctip-<DDMMYYYY>-<name>` folder naming, checks `MD5.txt`, auto-detects `carmack_custom_seq_1_0` vs `carmack_custom_seq_1_0_primd`, tags outputs as `jacquard_v<semver>`, and runs [`bin/tipseq_upstream_qc.py`](bin/tipseq_upstream_qc.py):

   ```bash
   # CX3 (PBS Pro) with optional Seqera Platform monitoring ($TOWER_ACCESS_TOKEN / $TOWER_WORKSPACE_ID):
   scripts/launch_imperial_hpc.sh \
      --cluster cx3 \
      --delivery-dir "$EPHEMERAL/raw/sctip-30112026-SK728" \
      --outdir-root "$EPHEMERAL/processed" \
      --star-index "$WORK/references/GRCh38-2020-A/star" \
      --bowtie2-index "$WORK/references/GRCh38-2020-A/bowtie2"

   # HX2 (Slurm) with worker-local stage-in/stage-out for 1 Mar 2027 non-mounted RDF-Active storage:
   scripts/launch_imperial_hpc.sh \
      --cluster hx2 \
      --rdf-in "rdf-active:neurogenomics-lab/raw/sctip-30112026-SK728" \
      --rdf-out "rdf-active:neurogenomics-lab/processed" \
      --delivery-dir "$WORK/staging/sctip-30112026-SK728" \
      --outdir-root "$WORK/staging/processed" \
      --star-index "$WORK/references/GRCh38-2020-A/star" \
      --bowtie2-index "$WORK/references/GRCh38-2020-A/bowtie2"
   ```

See [usage.md](docs/usage.md#imperial-college-london-hpc-rdf-active-and-novogene-quickstart) and [output.md](docs/output.md#upstream-qc-and-contract-receipts) for full details.

## Credits

neurogenomics/jacquard was originally written by Hiranyamaya (Hiru) Dash and Chris Cheshire, and is maintained by the Skene Lab (UK DRI at Imperial College London) and collaborators.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
