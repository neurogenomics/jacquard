# neurogenomics/jacquard: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

jacquard prepares scMultiome reads with [carmack](https://github.com/neurogenomics/carmack), then fans
each sample out into one **scRNA arm** and one **scTIP arm** per target index found in the library, gating
each arm on its read count before aligning it. See [output.md](output.md) for what each arm writes.

## Samplesheet input

A comma-separated file with three columns and a header row, one row per FastQ pair:

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP2,AEG588A2_S2_L001_R1_001.fastq.gz,AEG588A2_S2_L001_R2_001.fastq.gz
CONTROL_REP2,AEG588A2_S2_L002_R1_001.fastq.gz,AEG588A2_S2_L002_R2_001.fastq.gz
```

| Column    | Description                                                                              |
| --------- | ---------------------------------------------------------------------------------------- |
| `sample`  | Sample name. Repeat it to list one sample's lanes. Cannot contain spaces.                |
| `fastq_1` | Full path to the reads 1 FastQ. Must be gzipped, with extension `.fastq.gz` or `.fq.gz`. |
| `fastq_2` | Full path to the reads 2 FastQ, with the same requirements.                              |

All three columns are **mandatory**. Single-end input is not supported: carmack reads the barcode, UMI and
target index off R1 and carries the raw R2 through to `prepare-reads`, so a row with an empty `fastq_2` is
rejected during schema validation, before any process is submitted.

### Samples sequenced across several lanes

A library split over several flowcell lanes goes in as one row per lane, all carrying the same `sample`
value, as `CONTROL_REP2` does above. The rows are concatenated into a single R1/R2 pair — in the order
they appear in the samplesheet, R1 and R2 alike, so the two files stay mate-synchronised — before read
preparation begins, so barcodes, UMIs and target indices are counted once over the whole library rather
than once per lane. A sample given on a single row is used as it stands and no concatenation runs for it.

A FASTQ belongs to exactly one row: a file listed twice, in either column or under two sample names, is
rejected at validation, since concatenating a lane with itself would double every read count the run
reports, and a repeated R2 would leave the merged R2 out of step with its R1. Every sample whose rows are
merged is named in the run's log, so two libraries given one name by mistake show up there.

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Pipeline parameters

`nextflow run neurogenomics/jacquard --help_full` prints every parameter with its full help text. The
parameters specific to this pipeline are below.

### Read preparation

| Parameter        | Default                  | Description                                                                                                                                                                                         |
| ---------------- | ------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--chemistry`    | `carmack_custom_seq_1_0` | carmack chemistry describing the barcode, UMI and target-index layout of R1. One of `carmack_custom_seq_1_0`, `carmack_custom_seq_1_0_primd`, `hydrop`; the list tracks the vendored carmack build. |
| `--carmack_fast` | `false`                  | Pass `--fast` to `carmack extract-barcodes`, dropping its local-alignment fallback. Faster, at the cost of the barcodes only that stage recovers.                                                   |

### Arm gate

| Parameter           | Default | Description                                                                                                                      |
| ------------------- | ------- | -------------------------------------------------------------------------------------------------------------------------------- |
| `--min_arm_reads`   | `1000`  | Reads an arm must carry to be processed. An arm below the threshold is dropped, not failed — see [Arm gate](output.md#arm-gate). |
| `--fail_on_no_arms` | `false` | Fail the run when every arm of a sample falls below `--min_arm_reads`, instead of dropping that sample and continuing.           |

`--fail_on_no_arms` does not fail fast. A sample's verdict is only complete once its read preparation
has finished, and the check waits for every sample to reach that point, by which time arms that
cleared the gate earlier may already be aligning. Expect it to abort a run partway through rather
than before any alignment work starts; what it buys you is that the failure is reported rather than
left as a sample quietly missing from the results.

### Trimming

| Parameter         | Default | Description                                                                                      |
| ----------------- | ------- | ------------------------------------------------------------------------------------------------ |
| `--skip_trimming` | `false` | Align and quantify the reads `prepare-reads` wrote, untrimmed. Every downstream step still runs. |

Each arm that clears the gate is trimmed with fastp against an adapter FASTA built from the sequences
the selected `--chemistry` declares, in both orientations — read-through reaches R2 as the reverse
complement, and fastp does not reverse-complement a FASTA entry for you. No adapter sequence is ever
configured; a chemistry declaring none falls back to fastp's read-pair overlap detection.

Trimming can leave an arm below `--min_arm_reads`. Such an arm is dropped exactly as the gate drops
one, and its row in `arm_gate.tsv` is **replaced** with a `FAIL_TRIM` verdict carrying the post-trim
count — see [Arm gate](output.md#arm-gate).

### Deduplication

| Parameter             | Default | Description                                                                                         |
| --------------------- | ------- | --------------------------------------------------------------------------------------------------- |
| `--skip_linear_dedup` | `false` | Leave the scTIP arm's alignments as `umi_tools dedup` left them, with no second deduplication pass. |

The scTIP arm deduplicates twice. `umi_tools dedup --paired` keys on the UMI together with the
coordinates of both mates, which collapses PCR duplicates but not the copies linear (T7 IVT)
amplification made of one template: those share R1's 5' end and terminate independently, so they
carry different mate ends and different UMIs and read as distinct molecules, inflating per-cell
signal at each Tn5 insertion site. carmack's `linear-dedup` pass keys on that shared start alone —
per cell, R1's strand-aware fragment position — and keeps the highest-scoring pair of each group.

`--skip_linear_dedup` ends the arm on the `umi_tools` BAM instead, which `samtools stats` then
reports on; the two linear-dedup MultiQC sections are absent — see
[scTIP arm](output.md#sctip-arm).

### scRNA arm

| Parameter             | Default    | Description                                                                                                                                                                                                                                                                                                                                                                                                                  |
| --------------------- | ---------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--solo_features`     | `GeneFull` | Features STARsolo counts UMIs against, space-separated — one or more of `Gene`, `GeneFull`, `GeneFull_ExonOverIntron`, `GeneFull_Ex50pAS`, `SJ`, `Velocyto`, one count matrix each. `GeneFull` counts intronic reads too, which are a large fraction of real signal in Tn5-derived multiome material. `Gene` is always counted alongside whatever is asked for.                                                              |
| `--solo_multimappers` | `Unique`   | How STARsolo counts reads mapping to more than one gene, space-separated: one or more of `Unique`, `Uniform`, `PropUnique`, `EM`, `Rescue`. `Unique` counts only reads that map to one gene. Each other mode shares multimappers out between the genes they hit and adds a `UniqueAndMult-<mode>.mtx` beside the unique matrix. Nuclear RNA carries many intronic reads in repeats and paralogous loci, which `EM` recovers. |
| `--solo_bam`          | `false`    | Also publish a coordinate-sorted, indexed BAM whose records carry `CB`/`UB` (corrected cell barcode and UMI), `CR`/`UR` (as read) and `GX`/`GN` (gene), for genotype demultiplexing and RNA velocity. STAR sorts it in-process, since that is the only way it writes the corrected tags, so it costs extra memory.                                                                                                           |

### References

| Parameter         | Description                                                                                                                                                                                     |
| ----------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--fasta`         | Genome FASTA. The scRNA arm builds its STAR index from this and `--gtf`; the scTIP arm builds its bowtie2 index from this alone.                                                                |
| `--gtf`           | Gene annotation. Required alongside `--fasta` when `--star_index` is not given, since STARsolo can only assign a read to a gene against an annotation.                                          |
| `--star_index`    | Prebuilt STAR index directory; skips index building for the scRNA arm. It must carry the annotation you intend to count against, which STARsolo reads out of the index rather than off `--gtf`. |
| `--bowtie2_index` | Prebuilt bowtie2 index directory — the directory `bowtie2-build` wrote, holding the `*.bt2` files, not a path prefix. Skips index building for the scTIP arm.                                   |

A reference is only demanded by the arm that would use it, and only once that arm has cleared the gate: a
run whose scTIP arms were all dropped needs no bowtie2 index at all.

### Stage control

`--stop_after <stage>` runs the pipeline as far as one stage and then reports. Unset, the whole pipeline
runs. MultiQC assembles a report from whichever stages ran, so every stop point leaves one behind.

| Stage      | Stops after                                                                      |
| ---------- | -------------------------------------------------------------------------------- |
| `barcodes` | `carmack extract-barcodes`                                                       |
| `umis`     | `carmack extract-umis`                                                           |
| `targets`  | `carmack assign-targets`                                                         |
| `readprep` | `carmack prepare-reads`                                                          |
| `gate`     | the arm fan-out and its gate report — no aligner runs, so no reference is needed |

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run neurogenomics/jacquard --input ./samplesheet.csv --outdir ./results --fasta genome.fa --gtf genes.gtf -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run neurogenomics/jacquard -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
fasta: 'genome.fa'
gtf: 'genes.gtf'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull neurogenomics/jacquard
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [neurogenomics/jacquard releases page](https://github.com/neurogenomics/jacquard/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

## Testing the optional native barcode join

The standalone `bin/resync_barcodes.py` accepts `--native PATH` to run the forward-only
read-name join in Blood. The standard workflow continues to use Python. Both paths preserve
the selected barcode records in input order, including their original headers and qualities.
The native path needs a POSIX host with `/dev/fd`, `gzip` and a trusted executable. It uses
two decompression processes and one compressor alongside the join. Allow for these processes
when sizing a job. The native join writes its intermediate FASTQ with `gzip -n -3`.
This trades a larger file for less time compressing reads when most survive trimming.
The Python writer is unchanged. Compare decompressed records because gzip headers and
compression can differ.

Build from the repository root with Blood 0.0.26 and run the cross-checks in the development environment.

```bash
export RESYNC_TEST_BINARY="$PWD/blood/target/resync"
mkdir -p blood/target
(cd blood && blood check && blood lint && blood test && blood build --opt 3 -o "$RESYNC_TEST_BINARY")
python -m pytest lib/core/tests/test_resync_barcodes.py
python bin/resync_barcodes.py --native "$RESYNC_TEST_BINARY" \
    --reads tests/data/scrna_trimmed_r1.fastq.gz \
    --barcodes tests/data/scrna_barcodes.fastq.gz \
    --output blood/target/matched.fastq.gz
```

If the requested program, either decompressor, the join or compression fails, the command
returns an error and leaves the destination untouched. Omit `--native` to use Python.

### Enable the Blood join in a local Docker run

On a Linux amd64 or arm64 Docker engine, run these commands from the repository root.
The build downloads Blood 0.0.26, verifies its checksum and tests the resulting image
against the public fixtures. It prints the path of a Nextflow config under `blood/target/`.

```bash
config=$(blood/build-docker.sh) && nextflow -c "$config" run . -profile test,docker --outdir results
```

Reuse the same `-c "$config"` with your Docker run to select the local image and
`--native /usr/local/bin/resync` for `RESYNCBARCODES`. This replaces any custom
`ext.args`, `beforeScript` and `containerOptions` on that process. The generated tag
`127.0.0.1/jacquard-resync:<image-id-hex>` keeps Nextflow from adding the default
registry. The task checks the local image ID before launch and uses `--pull=never`.
Every worker needs this tag locally. No registry server is needed. Rebuild older
configs and rebuild after changing the Blood source or Dockerfile. Omit the config
to restore the standard Python join.

To test just the configured module, run `blood/test-nextflow.sh "$config"` with Nextflow
and Python 3 available. The script leaves its small test run under `work/`.

## Compare local BAM tagging

For a local Docker comparison, use Docker, Python 3 and Nextflow at the repository root.
Set `runtime_id` to the full `sha256:...` ID of the trusted local image used by your
existing TAGQNAME task. It must match the host architecture and include pysam, gzip and ps.
The builder adds one executable layer and checks that the parent layers match.

```bash
config=$(tools/tagqname/build-docker.sh "${runtime_id:?Set the existing image ID}") && test -s "$config"
```

Without arguments the builder uses a separate test runtime with pysam 0.24.1 from PyPI.
Use that mode for isolated tests only. Even at the same pysam version, changing compression
libraries can change BAM bytes and BAI offsets.

The builder compiles the Blood filter, runs the TAGQNAME module with both implementations
and checks the output BAM and fresh BAI. Use the printed config with `-c "$config"` and
the Docker profile on the same host. It replaces the TAGQNAME image, container options,
before-script hook and `ext.args`. The local image ID is checked and pulls are disabled.
Rebuild after changing the source. Omit the config to use the usual Python implementation.

The optional `--native /usr/local/bin/retag` path accepts a BGZF BAM with a reference
dictionary and printable, nonempty read IDs carrying both CB and UR values. It preserves
the existing CB and UB mapping. It rejects malformed fields, header text or individual
records over 64 MiB, missing completion signals and pre-existing destination indexes.
Keep input and output separate and regenerate the index for each new BAM. Use Python
for other formats. The decoder and filter run alongside the requested compression workers.
Measure CPU time and wall time on representative inputs before choosing this option.
The production image and workflow defaults are unchanged.

## Compare a local Bowtie2 build

For Docker benchmarks, the optional builder uses the original [SIMD changes](https://github.com/BenLangmead/bowtie2/pull/588)
at [a1a9401](https://github.com/BenLangmead/bowtie2/commit/a1a9401bfc955605feb7f36476fbe59bc6a80487).
It builds both index widths with GCC 13.3 and keeps the module's SAMtools and index builder.
It needs Git, Bash, Python 3, Nextflow, Docker with Linux amd64 support and network access for
the source and images. Run it from a checkout of the pipeline.

```bash
config=$(tools/bowtie2/build-docker.sh) && test -s "$config"
```

The builder runs the unmodified alignment process on synthetic pairs in concatenated gzip files.
It checks small and large indexes, input order, mapped positions, the filtered and unfiltered
records and the alignment summary against the normal Docker module. A separate local-mode
test checks a soft-clipped alignment. The script prints a config path only when the checks pass.
The source, build products and test runs stay under `work/`.

For paired reads this image accepts one regular `.gz` file per mate, including concatenated
gzip members. Each file must contain nonempty four-line FASTQ records with matching sequence
and quality lengths and a final newline. The comparison streams each mate through GNU gzip,
checks the record framing and equal mate counts, and waits for both decoders. A checksum
failure can arrive after Bowtie2 has already emitted alignments. Keep the pipeline's Bash
`pipefail` setting so that a failed task cannot publish its partial BAM. Discard any output
in a failed task directory. A complete lane lost from both files still needs an independent
input digest or expected read count to detect it. Single-end and version calls use the
original launcher directly.

To compare the candidate with the standard image, add `-c "$config"` before `run` in the same
Docker invocation. Use separate work and results directories for each run. The config selects
only `BOWTIE2_ALIGN` and replaces its `beforeScript` and `containerOptions`. The task
checks the image ID locally and uses `--pull=never --platform linux/amd64`. Every worker
needs the local `127.0.0.1/jacquard-bowtie2-a1a9401:<image-id-hex>` tag. The numeric
address prevents a default registry prefix. No registry server is needed. Regenerate
older configs before use. Omit the config to restore the normal image.

Check the BAM program header as well as the trace. The selected aligner should run from
`/opt/align-a1a9401/`. A container may put its original conda tools first on the search path.
For paired tasks expect `-1` and `-2` to point to `/proc/self/fd/` streams in the BAM program
header. Input filenames remain in the Nextflow task command. The version string alone
cannot identify a source revision. Check real inputs, downstream
deduplication and total workflow time before selecting a build for production.

## Published Carmack version

The seven modules that use Carmack run the published Python image for
[6a77e9e](https://github.com/neurogenomics/carmack/commit/6a77e9ead26047dac4d5a34049fdfd8835116174).
The image also writes a layout file during read preparation. That file stays in the task
work directory. The workflow still sends the same three read files to the RNA arm and
uses the existing counting settings. The optional native comparison below is separate.

## Compare local Carmack read preparation

For a developer comparison on Linux amd64 or arm64 Docker, use a trusted local runtime built from
[Carmack c961b79](https://github.com/neurogenomics/carmack/commit/c961b797978db4fc3d0c6e9d858dcd63b0403960).
This build checks for a missing or empty UMI on a matched read before dropping an empty
insert. On retained unmatched reads it checks that the barcode sequence and qualities are
ASCII and equal in length. Regenerate your config for this build. Existing configs
continue to select their original image.
The published image and submodule remain the pipeline defaults.
You need Bash, Git, Python 3, Nextflow and local Docker. Use a checkout path containing only
letters, digits, slashes, dots, underscores and hyphens. The build needs network access for
dependencies. Choose `linux/amd64` or `linux/arm64` to match the intended deployment.
Running a different architecture locally requires Docker emulation. Use emulated runs for
output checks only. From the Jacquard root, with a separate Carmack checkout containing that commit:

```bash
set -euo pipefail
platform=linux/amd64
rev=c961b797978db4fc3d0c6e9d858dcd63b0403960
mkdir -p work
build=$(mktemp -d "$PWD/work/runtime.XXXXXXXX")
mkdir "$build/src"
git -C /path/to/carmack archive "$rev" | tar xf - -C "$build/src"
docker build --platform "$platform" --target runtime --build-arg CARMACK_VERSION=0.0.0+c961b79 \
    --label "org.opencontainers.image.revision=$rev" \
    --label org.opencontainers.image.version=0.0.0+c961b79 \
    --iidfile "$build/image.id" "$build/src"
config=$(tools/carmack/compare-docker.sh "$(cat "$build/image.id")" "$platform")
tools/carmack/test-refusals.sh "$config"
```

For an existing trusted build, pass the full local image ID from its build receipt directly
to `tools/carmack/compare-docker.sh`. The optional second argument requires a specific platform.
The script reads the platform from the local image and verifies the running architecture,
the executable digest for that architecture, image labels, installed Python sources, lookup
tables, package version and configured routes. It records the platform beside the config and
uses it for both runs. Compiler changes can change the binary digest. Review and verify a
new build independently before updating the checks.

The command runs the four read preparation modules on the first pair in the public test sheet,
first with native execution disabled and then with a required native command per task. It
compares 32 files after decompressing gzip, sorting JSON keys and omitting generation times.
The comparison rejects an unsupported native route or a request for Python replay.
Only a successful check prints a config path. Keep the adjacent guard scripts in place.

Both comparison runs use Jacquard's default Docker registry, `quay.io`. The script tags
the verified image as `127.0.0.1/jacquard-carmack:<image-id-hex>` and passes `--pull=never`.
The numeric address keeps Nextflow from adding the default registry to the image name.
No registry server is needed. Regenerate older configs before running with the default registry.

Pass `-c "$config"` to a fresh local Nextflow Docker comparison to apply the checked image to
barcode extraction, UMI extraction, target assignment and paired preparation only. This config
replaces any custom container options and before-script hooks on those tasks. It needs the
same local Docker daemon, invoking user and absolute paths. Omit it to restore the published configuration.

### Export local Carmack execution receipts

A single image can run either implementation. Use the following optional step after a
successful guarded comparison, before deleting the task work directories. Use the same
local Docker daemon and keep the original absolute paths. The command inspects Docker
metadata and reads the files left by the tasks. It does not start any tasks or containers.

```bash
trial=$(dirname "$config")
python3 -B tools/carmack/export_receipts.py "$trial/native.tsv" "$config" "$trial/native"
```

For a separate guarded workflow run, supply its original `pipeline_info/execution_trace*.txt`
file and the matching Nextflow work root in place of the first and third arguments. Include
these trace settings in a local config before that run. The standalone comparison already
sets them. An older trace without task identities cannot be reconstructed.

```groovy
trace.raw = false
trace.fields = 'task_id,hash,name,status,container,exit,submit,start,complete,duration,realtime,%cpu,cpus,peak_rss,workdir'
```

The exporter checks the verified config's adjacent guards, live image ID and labels.
The one container declaration, trace and launcher must agree on the full tag.
The exporter also accepts the bare local tag `jacquard-carmack:<image-id-hex>` for the
same revision. Keep historical receipts with their original traces. To check an older
build such as `6b2289e`, use its matching Jacquard checkout, verified config, guards
and local image. Other registry prefixes are rejected. For each
completed read preparation task it checks the task hash against its work directory, the
command, the guarded Docker launch, the local exit code and the native completion marker.
It accepts the direct trace command and Nextflow's shell wrapper that appends the project
`bin` directory to PATH. It checks either a PATH-only helper with `/bin/bash` or the
four environment exports from `nextflow.config` followed by PATH with
`bash -C -e -u -o pipefail`. It checks the task command without running shell text. Other wrappers
remain unsupported. The exporter ignores unrelated processes and skips failed and cached
attempts. A missing marker on a completed task stops the export. An absent receipt gives
no evidence of either backend.

The result is a private file beside the trace named `jacquard-carmack-<trace_sha256>.json`.
It is created once. For a collector expecting `pipeline_info/execution_trace*.txt`, copy the
original `native.tsv` byte for byte as `execution_trace_native.txt` in a fresh restricted
`pipeline_info` directory and keep the receipt beside it. Keep work directories, original
traces and receipts private. The trace contains paths and task labels.

The JSON object contains `schema` (`jacquard-carmack-receipts/v1`), `trace_sha256` (lowercase
hexadecimal SHA-256 of all original trace bytes), `image_id`, `revision` and `receipts`.
Each receipt contains the unscoped `process`, native `command` and `task_key`. The key is the
lowercase hexadecimal SHA-256 of the UTF-8 values of `trace_sha256`, `task_id` and `hash` in
that order, separated by single tab characters with no trailing newline. Join to the exact
trace and unique completed task before counting usage. These checks assume trusted, intact
local work directories. They do not authenticate edited files or verify a production deployment.

### Compare a local Carmack SIF

On Linux amd64 with Python 3.10 or later, Apptainer 1.6.1, user bind mounts and Nextflow, use a trusted SIF
converted from the Linux amd64 build above. Keep the SIF, checkout and work directory
on storage visible to every worker under the same absolute paths. Use the same path
character restrictions as for Docker. Run the comparison on a compute node with two
CPUs available to Nextflow. For example, on the build machine:

```bash
docker save -o "$build/runtime.tar" "$(cat "$build/image.id")"
apptainer build --disable-cache "$build/runtime.sif" "docker-archive:$build/runtime.tar"
sha256sum "$build/runtime.sif"
```

Keep that build digest separately. On the execution host use the absolute SIF path and
the expected 64 lowercase hexadecimal digits from that trusted build receipt. Do not
derive trust from a newly received file. Each conversion can produce different bytes.

```bash
config=$(python3 tools/carmack/compare_apptainer.py "$image" "$sha")
```

The command validates the installed sources, lookup tables, version, native routes and
executable. It compares the four modules with the Python control on the public fixture
using the output rules above. Each task checks the SIF and guard digests before launch.
Add `--abba` to repeat in reverse order. This prints elapsed seconds per Nextflow invocation
and each successive task's duration, realtime and peak RSS to stderr after all checks.
The timing includes Nextflow startup and worker checksum reads. It excludes verification
after each invocation. All passes must match the first Python result.

The comparison publishes the config path only after four execution receipts and 32
matching products. The native guard writes its temporary receipt inside the task
working directory, which must be writable. It removes that file on exit and keeps
the successful command in `.carmack-executed`. Recreate older Docker and Apptainer
comparison configs with this checkout because the exporter checks the guard scripts
against the current source. For historical runs, use their original checkout.

The checksum pass reads the entire SIF on each task and adds I/O.
Keep the generated directory intact. This checks a trusted build for a developer
comparison. A checksum does not authenticate its publisher.

For another comparison, add `-c "$config"` before `run` and use `-profile apptainer`.
The overlay replaces the container, container options and before-script for those four
steps only. Check compatibility with existing profiles and omit the overlay to roll back.
Use a fresh work directory, preserve the trace fields listed above and export before
cleaning the work directory.

```bash
python3 tools/carmack/compare_apptainer.py "$image" "$sha" --export "$trace" "$config" "$work_root"
```

The separate `jacquard-carmack-sif-<trace SHA-256>.json` contains the SIF digest, revision,
trace digest and completed task receipts. Each SIF task key is the lowercase SHA-256 of
the Docker section's task key, a tab and the SIF digest, all in ASCII. The config also
records the Carmack source revision. Keep it with the original trace. It is separate
from Docker receipts and excludes cached tasks. Missing markers, unsupported launchers,
changed guards and existing receipts stop export. Keep the inputs, work files and trace
private.

### Compare two published Carmack releases

Run from the project root on Linux amd64 with Python 3.10 or later, Nextflow and Docker.
Use the same path restrictions as the Docker comparison above. Both manifest digests, image
IDs and full revisions are in `tools/carmack/published.csv`. This comparison holds the original
release at `2a19d26` and the newer one at `6a77e9e`, independently of the pipeline pin.

```bash
python3 -B tools/carmack/published.py --pull
```

Omit `--pull` if both digests are already available. To include the native build, first run
the amd64 Docker comparison above. Supply the trusted config it prints in the same invocation
as the release checks, for example
`python3 -B tools/carmack/published.py --pull --native-config "$config"`.
Only use a config you just generated and verified. Nextflow executes its contents.

Each block runs the first image, the second twice and the first again with two CPUs per task.
The linear module uses the duplicate fixture and checks the nine winning pairs and the index.
A separate block runs the four preparation modules on the first pair of public input files.
Another block runs CHEMISTRYADAPTERS and TAGQNAME against both releases. It compares
the adapter FASTA with the declared sequences and the tagged BAM with the public SAM fixture.
It also checks the reported pysam version. The optional native block compares preparation
using the newer release with the local native build. Each native task must leave the expected
command receipt.

The checks include the CLI version and statistics header on every task. The report comparison
omits only that version line and the generation time. It compares decoded gzip bytes in order,
JSON with sorted keys and other products byte for byte. The newer release adds a layout file.
The check validates its components against upstream read annotations and the barcode stream.
It compares the layout between repeated passes and between builds that produce it. The workflow does not consume this additional file during the comparison.

A successful run saves `measurements.json` in the reported work directory. The lines marked
`VERIFIED` give block, pass, elapsed seconds including Nextflow startup, then each task's
realtime in milliseconds, sampled peak RSS in bytes when available, and file count. Task
timing includes the container and version query. The independent output checks run outside
the timer. Keep the traces with the measurements. These module tests cannot establish
whole-pipeline performance or the behaviour of other inputs. No workflow pin changes.
