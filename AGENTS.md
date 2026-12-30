# neurogenomics/jacquard

scMultiome pipeline, built on the nf-core template (tools 4.1.0).

**Every issue, pull request, commit and review follows
[`docs/CONTRIBUTING.md`](docs/CONTRIBUTING.md) ("Pipeline specific contribution guidelines"); read
it before any change.**

## Environment

The conda env `jac` carries the _runtime_ toolchain; the uv venv `.venv` carries _Python_.

```bash
conda activate jac   # python 3.14, openjdk 25, nextflow 26.04.6, uv, just
just dev             # creates/refreshes .venv and drops you into it
```

## Commands

| Command                  | What it does                                                         |
| ------------------------ | -------------------------------------------------------------------- |
| `just dev`               | Create/refresh `.venv`, install deps + the editable `core` package   |
| `just test`              | Python unit tests (`lib/core/tests`)                                 |
| `just lint` / `just fmt` | black + isort + ruff, check / write                                  |
| `just nf-lint`           | `nf-core pipelines lint`                                             |
| `just nf-test [<path>]`  | nf-test, after `just carmack-image`; pass test paths to run a subset |
| `just carmack-image`     | Check every carmack tag matches the submodule pin, then pull it      |
| `just smoke`             | `nextflow run . -profile test,docker`                                |
| `just sync`              | Pull template updates into the `TEMPLATE` branch                     |

## Layout

- `main.nf`, `workflows/`, `subworkflows/`, `modules/` — the Nextflow pipeline.
- `lib/core/` — the Python package Nextflow processes import as `core`. Installed editable, so
  `package-dir = {"" = "lib"}` in `pyproject.toml` is load-bearing; `lib/core/tests/` guards it.
- `conf/` — profiles and per-module resource config.
- `.claude/knowledge/` — non-obvious tool behaviour, indexed in `INDEX.md`.

## Working notes

- Before writing code, confirm the design with the person directing you; an issue alone is not
  agreement.
- While iterating, run only the nf-tests the change affects, by path. The pipeline tests that
  reach the arms (`tests/default.nf.test`, parts of `tests/arm_gate.nf.test`) and the nf-core STAR
  module tests build a STAR index on every run: run them at most once, at the end, and only when
  the change can move their snapshots.
- After a merge that moves the carmack pin, the snapshot most likely left stale is the one for the
  module the branch adds; the grep in step 4 of `.claude/knowledge/carmack-image-pin.md` finds it.
- `git add -p` is interactive and unavailable; to split one file's hunks across commits, stage a
  filtered patch with `git apply --cached`.

## Local Docker overrides

For the barcode join, BAM tagging, Bowtie2 and Carmack comparisons, test with Jacquard's default
`docker.registry = 'quay.io'` in effect. Prefix local tags with `127.0.0.1/` and include
the full image ID. Nextflow can prefix a bare or plain `localhost/` name with the default
registry. Keep the image ID check and `--pull=never` scoped to each selected task.
Check that an incorrect expected ID stops the launch. Leave production pins unchanged.

## Barcode resynchronisation

The optional standalone Blood join lives in `blood/`. For changes to either implementation
follow the build and parity test commands in `docs/usage.md` with `RESYNC_TEST_BINARY` set.
The native job in `.github/workflows/resync.yml` pins the compiler and checks both paths.
For compressor changes, compare decoded FASTQs and measure compressed size as well as
runtime on inputs with both high and low retention. The native join uses gzip level 3.
For the local Docker override run `config=$(blood/build-docker.sh)` followed by
`blood/test-nextflow.sh "$config"`. Keep the image and generated config out of git.

## BAM tagging

Run `tools/tagqname/build-docker.sh` with Docker and Nextflow. For Python tests, set
`TAGQNAME_TEST_BINARY` to an absolute path to a local build as in the native tagging CI job.
Check the independent tag expectations, malformed input handling and fresh BAM index alongside
the Python comparison. Keep the native switch explicit and the production module pin unchanged.

## Bowtie2 Docker comparison

Run `tools/bowtie2/build-docker.sh` to build and test the optional alignment image. The builder
prints a local Nextflow config path on success. Keep the generated files under `work/` out of
Git. Test both index widths and check the BAM program header before comparing alignment outputs.
Check paired gzip producer failures in the image and verify a failed task publishes no BAM.
The module pin remains the production reference. See `docs/usage.md`.

## Local Carmack comparison

`tools/carmack/compare-docker.sh` takes an explicit local image ID and checks four real modules
against Python before printing a developer config. Run `tools/carmack/test-refusals.sh` on that
config as well. Test `linux/amd64` and `linux/arm64` separately, passing the expected platform
as the second argument to `compare-docker.sh`. On upgrades, verify the installed version,
the executable for each architecture and the shared source tree. Test rejection of the
previous version, a mismatched platform and each disabled route. The published comparison
and receipt exporter must use the same full native revision. Check the manual
`carmack-comparison.yml` build reference on upgrades. Keep generated files under `work/`.
Use the full `127.0.0.1/jacquard-carmack:<image-id-hex>` tag for the four modules.
This comparison does not move the published Carmack pin or change workflow defaults.
See `docs/usage.md`.

## Local execution receipts

Keep the Carmack receipt export optional. Run `python3 -B tools/carmack/test_export_receipts.py`
and the comparison refusal checks on both platforms. Retain trace byte identity, scoped task
checks and rejection of Python-only controls. Do not commit receipts, traces or work directories.

Exercise the direct Docker trace command, the PATH-only wrapper and the exact Jacquard
environment and shell pair. Require the full declared tag to agree with the trace and
launcher. Retain the older bare tag for existing verified comparisons only.
Check the unmodified full workflow trace and retain rejection tests for altered launchers.

## Local Carmack SIF comparison

Keep the native guard's temporary receipt in the task working directory. The host
temporary directory may be absent from a later task's container. Exercise this case
in `tools/carmack/test_guard.py` and regenerate local configs after guard changes.

Use the Linux amd64 Apptainer procedure in docs/usage.md. Test the worker checksum,
changed guard refusals and Docker compatibility with
`python3 -m unittest discover -s tools/carmack`. Keep the public four-module comparison
in the Linux workflow and the SIF and Docker receipt formats separate. Leave the published
pins unchanged when changing developer overrides.

## Published Carmack comparisons

A pipeline upgrade moves all seven module tags, the gitlink and the version assertions
together. Keep the historical pair in `tools/carmack/published.csv` independent of this pin.
Check ordered reads, duplicate winners, tags, matrices and reports before accepting a new
version. Keep the existing RNA channels when resolving a version-only conflict.

For a new comparison pair, verify the release digests, full revisions, product counts and
expected layout differences in `tools/carmack/published.csv` and `published.py`. Run
`python3 -B -m unittest discover -s tools/carmack` and the Linux amd64 comparison in
`docs/usage.md`. Exercise the duplicate winners, barcode stream, tag and adapter checks on all seven modules.
Keep the published control distinct from the Python control inside a native build. Do not
commit measurements or temporary configs.
