---
name: toolchain-path-noninteractive
type: how-to
---

# Reaching the `jac` toolchain from a non-interactive shell

`conda activate jac` fails in a non-interactive shell (`CondaError: Run 'conda init' before 'conda
activate'`), so `nextflow`, `nf-test`, `just`, `uv` and `nf-core` are all "not found" despite being
installed. Prefix the portable environment `bin/` directory instead (created from `env/jac.yml` or
`pixi.toml`):

```bash
export PATH="${CONDA_PREFIX:-$MAMBA_ROOT_PREFIX/envs/jac}/bin:$PATH"
```

Alternatively, execute commands directly inside the reproducible Pixi workspace:

```bash
pixi run pytest -v lib/core/tests/ tests/python/
```

`nf-core` lives in the uv venv, not `jac`: `source .venv/bin/activate` for it. `docker` is on the
system PATH already.
