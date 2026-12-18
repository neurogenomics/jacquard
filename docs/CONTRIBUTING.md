---
title: Contributing
markdownPlugin: checklist
---

# `neurogenomics/jacquard`: Contributing guidelines

Hi there!
Thanks for taking an interest in improving neurogenomics/jacquard.

This page describes the recommended nf-core way to contribute to both neurogenomics/jacquard and nf-core pipelines in general, including:

- [General contribution guidelines](#general-contribution-guidelines): common procedures or guides across all nf-core pipelines.
- [Pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines): procedures or guides specific to the development conventions of neurogenomics/jacquard.

## General contribution guidelines

### Contribution quick start

To contribute code to any nf-core pipeline:

- [ ] Ensure you have Nextflow, nf-core tools, and nf-test installed. See the [nf-core/tools repository](https://github.com/nf-core/tools) for instructions.
- [ ] Check whether a GitHub [issue](https://github.com/neurogenomics/jacquard/issues) about your idea already exists. If an issue does not exist, create one so that others are aware you are working on it.
- [ ] [Fork](https://help.github.com/en/github/getting-started-with-github/fork-a-repo) the [neurogenomics/jacquard repository](https://github.com/neurogenomics/jacquard) to your GitHub account.
- [ ] Create a branch on your forked repository and make your changes following [pipeline conventions](#pipeline-contribution-conventions) (if applicable).
- [ ] To fix major bugs, name your branch `patch` and follow the [patch release](#patch-release) process.
- [ ] Update relevant documentation within the `docs/` folder, use nf-core/tools to update `nextflow_schema.json`, and update `CITATIONS.md`.
- [ ] Run and/or update tests. See [Testing](#testing) for more information.
- [ ] [Lint](#lint-tests) your code with nf-core/tools.
- [ ] Submit a pull request (PR) against the `dev` branch and request a review.

If you are not used to this workflow with Git, see the [GitHub documentation](https://help.github.com/en/github/collaborating-with-issues-and-pull-requests) or [Git resources](https://try.github.io/) for more information.

### GitHub Codespaces

You can contribute to neurogenomics/jacquard without installing a local development environment on your machine by using [GitHub Codespaces](https://github.com/codespaces).

[GitHub Codespaces](https://github.com/codespaces) is an online developer environment that runs in your browser, complete with VS Code and a terminal.
Most nf-core repositories include a devcontainer configuration, which creates a GitHub Codespaces environment specifically for Nextflow development.
The environment includes pre-installed nf-core tools, Nextflow, and a few other helpful utilities via a Docker container.

To get started, open the repository in [Codespaces](https://github.com/neurogenomics/jacquard/codespaces).

### Testing

Once you have made your changes, run the pipeline with nf-test to test them locally.
For additional information, use the `--verbose` flag to view the Nextflow console log output.

```bash
nf-test test --tag test --profile +docker --verbose
```

If you have added new functionality, ensure you update the test assertions in the `.nf.test` files in the `tests/` directory.
Update the snapshots with the following command:

```bash
nf-test test --tag test --profile +docker --verbose --update-snapshots
```

When you create a pull request with changes, GitHub Actions will run automatic tests.
Pull requests are typically reviewed when these tests are passing.

Two types of tests are typically run:

#### Lint tests

nf-core has a [set of guidelines](https://nf-co.re/docs/specifications/overview) which all pipelines must follow.
To enforce these, run linting with nf-core/tools:

```bash
nf-core pipelines lint <pipeline_directory>
```

If you encounter failures or warnings, follow the linked documentation printed to screen.
For more information about linting tests, see [nf-core/tools API documentation](https://nf-co.re/docs/nf-core-tools/api_reference/latest/pipeline_lint_tests/actions_awsfulltest).

#### Pipeline tests

Each nf-core pipeline should be set up with a minimal set of test data.
GitHub Actions runs the pipeline on this data to ensure it runs through and exits successfully.
If there are any failures then the automated tests fail.
These tests are run with the latest available version of Nextflow and the minimum required version specified in the pipeline code.

### Patch release

> [!WARNING]
> Only in the unlikely event of a release that contains a critical bug.

- [ ] Create a new branch `patch` on your fork based on `upstream/main` or `upstream/master`.
- [ ] Fix the bug and use nf-core/tools to bump the version to the next semantic version, for example, `1.2.3` → `1.2.4`.
- [ ] Open a Pull Request from `patch` directly to `main`/`master` with the changes.

### Pipeline contribution conventions

nf-core semi-standardises how you write code and other contributions to make the neurogenomics/jacquard code and processing logic more understandable for new contributors and to ensure quality.

#### Add a new pipeline step

To contribute a new step to the pipeline, follow the general nf-core coding procedure.
Please also refer to the [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines):

- [ ] Define the corresponding [input channel](#channel-naming-schemes) into your new process from the expected previous process channel.
- [ ] Install a module with nf-core/tools, or write a local module (see [default processes resource requirements](#default-processes-resource-requirements)), and add it to the target `<workflow>.nf`.
- [ ] Define the output channel if needed. Mix the version output channel into `ch_versions` and relevant files into `ch_multiqc`.
- [ ] Add new or updated parameters to `nextflow.config` with a [default value](#default-parameter-values).
- [ ] Add new or updated parameters and relevant help text to `nextflow_schema.json` with [nf-core/tools](#default-parameter-values).
- [ ] Add validation for relevant parameters to the pipeline utilisation section of `utils_nfcore_\_pipeline/main.nf` subworkflow.
- [ ] Perform local tests to validate that the new code works as expected.
  - [ ] If applicable, add a new test in the `tests` directory.
- [ ] Update `usage.md`, `output.md`, and `citation.md` as appropriate.
- [ ] [Lint](#lint-tests) the code with nf-core/tools.
- [ ] Update any diagrams or pipeline images as necessary.
- [ ] Update MultiQC config `assets/multiqc_config.yml` so relevant suffixes, file name cleanup, and module plots are in the appropriate order.
- [ ] If applicable, create a [MultiQC](https://seqera.io/multiqc/) module.
- [ ] Add a description of the output files and, if relevant, images from the MultiQC report to `docs/output.md`.

To update the minimum required Nextflow version, see the [Nextflow version bumping](#nextflow-version-bumping) section below. For more information about pipeline contributions, see [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines).

#### Channel naming schemes

Use the following naming schemes for channels to make the channel flow easier to understand:

- Initial process channel: `ch_output_from_<process>`
- Intermediate and terminal channels: `ch_<previousprocess>_for_<nextprocess>`

#### Default parameter values

Parameters should be initialised and defined with default values within the `params` scope in `nextflow.config`.
They should also be documented in the pipeline JSON schema.

To update `nextflow_schema.json`, run:

```bash
nf-core pipelines schema build
```

The schema builder interface that loads in your browser should automatically update the defaults in the parameter documentation.

#### Default processes resource requirements

If you write a local module, specify a default set of resource requirements for the process.

Sensible defaults for process resource requirements (CPUs, memory, time) should be defined in `conf/base.config`.
Specify these with generic `withLabel:` selectors, so they can be shared across multiple processes and steps of the pipeline.

nf-core provides a set of standard labels that you should follow where possible, as seen in the [nf-core pipeline template](https://github.com/nf-core/tools/blob/main/nf_core/pipeline-template/conf/base.config).
These labels define resource defaults for single-core processes, modules that require a GPU, and different levels of multi-core configurations with increasing memory requirements.

Values assigned within these labels can be dynamically passed to a tool using the `${task.cpus}` and `${task.memory}` Nextflow variables in the `script:` block of a module (see an example in the [modules repository](https://github.com/nf-core/modules/blob/bd1b6a40f55933d94b8c9ca94ec8c1ea0eaf4b82/modules/nf-core/samtools/bam2fq/main.nf#L30)).

#### Nextflow version bumping

If you use a new feature from core Nextflow, bump the minimum required Nextflow version in the pipeline with:

```bash
nf-core pipelines bump-version --nextflow . <min_nf_version>
```

#### Images and figures guidelines

If you update images or graphics, follow the nf-core [style guidelines](https://nf-co.re/docs/community/brand/workflow-schematics).

## Pipeline specific contribution guidelines

jacquard is public and bound for publication and nf-core, so these rules apply to every
contributor, human or agent, and win where they differ from the general guidelines above.
Environment and `just` recipes: [AGENTS.md](../AGENTS.md).

A **blocker** stops a merge; a **release blocker** stops the Release PR.

### 1. Issues and pull requests

- Open an issue with the issue forms and agree the design before writing code. Check open and
  closed issues and PRs first: link work already in flight, and reopen a settled decision only with
  new evidence.
- Branch from `dev` as `<issue#>-short-slug`. Only `dev`, `patch` and the release-please Release PR
  may target `main`.
- One concept per PR, linking its issue with `Closes #N`; no drive-by refactors. The description
  says what changed, why, and how it was tested.
- Merge with a merge commit, never squash or rebase, so every commit reaches release-please.

### 2. Commits and versions

- Subjects follow [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/), with the
  types in `release-please-config.json`. One concept per commit, even within one PR.
- release-please owns the version: never edit `version.txt`, `manifest.version` or `CHANGELOG.md`
  by hand, and never run `nf-core pipelines bump-version` for a release (`dev` keeps the released
  number, with no `dev` suffix).
- **Release blockers:** no `CITATION.cff` with current authors and version, no Zenodo DOI, or an
  output change released under an existing version.

### 3. carmack

- carmack ([neurogenomics/carmack](https://github.com/neurogenomics/carmack)) is the
  `external/carmack` submodule. Behaviour changes land there first; a jacquard PR moves the pin and
  wires the change in.
- The pipeline runs carmack's published image. A bump moves the gitlink and every
  `ghcr.io/neurogenomics/carmack:sha-<7>` tag together, in one commit
  ([procedure](../.claude/knowledge/carmack-image-pin.md)).

### 4. Code, tests and docs

- Customise an nf-core module through `conf/modules.config`; if that is not enough, edit the module
  and record the edit with `nf-core modules patch`. Never leave an unrecorded edit in
  `modules/nf-core/`.
- **Blockers:** a tool missing from `CITATIONS.md`, an unpinned dependency or container, an
  undocumented output, non-public test data.
- A PR that adds, removes or reroutes a process also updates `docs/images/jacquard_metro.mmd` and
  `.svg`.
- Python dependencies live in `pyproject.toml`, never in the conda env; regenerate `uv.lock` with
  `uv lock`, never by hand.
- No monolithic multi-purpose scripts and no silent fallbacks: a missing required input stops the
  run with a clear error. Don't copy data or logic from the project that owns it (chemistry
  sequences belong to carmack).
- Every behaviour change adds or updates a test, and every snapshot change is explained in the PR.
  Tests are behavioural and deterministic: no wall-clock assertions, no grepping config or
  workflow text, no fixtures cut from the output they check.
- Run nf-test as `just nf-test [<path>]`, never bare `nf-test`: the recipe checks and pulls the
  pinned carmack image and runs under Docker, as CI does.

### 5. Comments

A comment stands on its own: give the reason in terms of the chemistry, the data or the tool's
behaviour, and quote the measurement that settled it. Never appeal to context the reader cannot
see (a manual analysis, an earlier pipeline, a PR, issue, review or conversation). For example:

```groovy
// Bad  — the reader cannot check any of this
'--length_required 25',  // the floor the manual scTIP analysis used

// Good — the reason is in the comment
// Below 25 bases a Tn5 insert no longer places uniquely often enough to be worth aligning, so a
// pair trimmed past that floor is dropped rather than carried into bowtie2 as a multi-mapper.
'--length_required 25',
```

### 6. Claims and public-repository hygiene

- Check a claim before stating or repeating it. Measure speed and accuracy end to end on real data
  against `dev`, state the data and hardware, and mark a number you could not reproduce as
  unverified. Docs, PR descriptions and comments match the committed code.
- Nothing private or site-specific anywhere, fixtures, deny-lists, agent files, issues and pasted
  logs included: no personal paths or usernames, HPC site or host names, internal sample or
  delivery identifiers, private repository links, internal tracking codes or agent names. Name
  data by public accession or a generic description, never by an internal ID, and people only to
  credit authorship.
- You are responsible for everything you submit, however it was written: review and understand any
  AI-generated code before opening a PR.
