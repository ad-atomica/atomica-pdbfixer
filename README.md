[![PDBFixer Continuous Integration Workflow](https://github.com/openmm/pdbfixer/actions/workflows/CI.yml/badge.svg)](https://github.com/openmm/pdbfixer/actions/workflows/CI.yml)

PDBFixer
========

PDBFixer is an easy to use application for fixing problems in Protein Data Bank files in preparation for simulating them.  It can automatically fix the following problems:

- Add missing heavy atoms.
- Add missing hydrogen atoms.
- Build missing loops.
- Convert non-standard residues to their standard equivalents.
- Select a single position for atoms with multiple alternate positions listed.
- Delete unwanted chains from the model.
- Delete unwanted heterogens.
- Build a water box for explicit solvent simulations.

See our [manual](https://htmlpreview.github.io/?https://github.com/openmm/pdbfixer/blob/master/Manual.html)

## Installation

PDBFixer can be installed with conda or mamba.

```
conda install -c conda-forge pdbfixer
```

Alternatively you can install from source, as described in the manual.

## Local development

With [mise](https://mise.jdx.dev/) installed, run these commands from the repository root.

```sh
mise trust
mise install
mise run setup
mise run test
```

Mise installs `uv`, Ruff, and ty. The setup task uses `uv` to download Python 3.12,
create `.venv`, and install this checkout in editable mode alongside `pytest`
and `setuptools`. To run Python or the CLI directly, activate the environment
first.

```sh
source .venv/bin/activate
python --version
pdbfixer --help
```

Run Ruff and ty through mise. The type checker uses the dependencies in `.venv`.

```sh
mise run format
mise run lint
mise run typecheck
```

Use `mise run format --check` to check formatting without editing files.
Run `mise run fix` to apply Ruff fixes and formatting, then `mise run check` to
verify formatting, lint, and types together.

### Regression benchmark

After `mise run setup`, run all accumulated repair cases from the repository root.

```sh
mise run benchmark              # working tree, including uncommitted changes
mise run benchmark origin/main  # same cases and fixtures against a Git revision
```

Each run prints the measured values and exits nonzero when an outcome gets worse beyond its tolerance or a correctness guarantee breaks. The checkout and revision runs use the same cases and limits. For a fix report, run both commands from the checkout containing the new cases. Use the fix's parent SHA for the before measurement.

Score each numerical outcome against a known-good measurement for that case. For example, the accepted error of the MSE C–ALA N link in `test_link_geometry[incoming-N]` is 0.0012 nm with 0.0001 nm tolerance. An error of 0.0005 nm passes and 0.0020 nm fails. For a bond with a target length, compare its absolute error from the target so a change toward the target from either side passes. Record the accepted error alongside the case. When a change reliably improves that error beyond tolerance, lower the reference in the same PR to protect the gain. Supplied atom coordinates and required topology are correctness guarantees. Minimizer call counts and force settings can change when the output still meets its guarantees.

For each behavior improvement, add at least ten diverse pytest cases under `benchmarks/test_*.py` in the same PR whenever feasible. If fewer cases are feasible, explain the coverage in the fix report. Exercise the affected operation on a reproducible input, record the input's source, and print the measurements with units before asserting the acceptance limits. Store PDB fixtures under `benchmarks/data/`. Pytest discovers new cases automatically. [Example fix report with measurements](docs/2026-11-30-link-bond-terms.md#cumulative-regression-benchmark)

The historical comparison lists each fix's case selector, revisions and pass counts. After adding a fix's row to `COMPARISONS` in `devtools/historical_regressions.py`, regenerate the per-case results with `uv run --no-project --python .venv python devtools/historical_regressions.py`. [Historical comparisons and recorded measurements](docs/2026-12-03-manual-regression-benchmark.md#historical-comparisons)
