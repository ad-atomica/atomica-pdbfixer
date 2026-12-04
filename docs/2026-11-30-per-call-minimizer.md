# Accept a per-call minimizer in addMissingAtoms()

## Intent

`addMissingAtoms()` relaxes new heavy atoms by calling OpenMM's
`LocalEnergyMinimizer.minimize` directly. It does so once after initial
placement and again if clash recovery runs dynamics. Callers cannot choose how
either minimization runs. Atomica's Structural Fix needs its own minimizer at
both points, to check that the movable atoms converged after each
minimization. Atomica adds the same argument through a local patch to
PDBFixer today.

A caller may pass `minimizer`, a callable that receives the OpenMM `Context`
and minimizes it in place. Existing atoms have zero mass and must stay fixed;
`LocalEnergyMinimizer` already leaves zero-mass particles in place. Only new
atoms are copied back, so moving an existing atom would leave new atoms placed
against the wrong anchors. `addMissingAtoms()` ignores the return value and
reads positions from the context after each call. Each new atom that took
part in relaxation receives its position from the callback's last minimum.
Atoms added only to the output topology keep their initial placement.

The callback runs after initial placement and again after clash recovery, if
that runs. It never runs when no atoms are added. Omitting `minimizer`, or
passing `None`, uses `LocalEnergyMinimizer.minimize` with its defaults, so
existing callers get the same coordinates as before.

## References

The fork baseline is `0b3ac2d`, which includes the coordinate copy from PR #8.
Upstream `master` at `ef67825` still calls `LocalEnergyMinimizer.minimize`
directly at both points. The keyword and callback contract match the
`addMissingAtoms()` change in Atomica's local PDBFixer patch, which Atomica's
adapter already calls with `minimizer=`.
[Upstream commit ef67825](https://github.com/openmm/pdbfixer/commit/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a) · [Fork issue #3](https://github.com/ad-atomica/atomica-pdbfixer/issues/3) · [Atomica PR #1671](https://github.com/ad-atomica/atomica/pull/1671)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `feat: accept a per-call minimizer in addMissingAtoms()` | Added an optional `minimizer` argument after `seed` and documented it. Both minimization calls now use it, and `None` selects `LocalEnergyMinimizer.minimize`. Added `pdbfixer/tests/test_minimizer.py` and this report. | Atomica needs to choose how both minimizations run without patching PDBFixer. |

## Reapplying after an upstream update

1. Check whether upstream `addMissingAtoms()` accepts a minimizer. If it does,
   and it runs the callable on the `Context` at every minimization, drop this
   change. Point `test_minimizer.py` and Atomica at the upstream keyword.
2. Otherwise, add `minimizer=None` after `seed` and document it, including
   that zero-mass atoms must stay fixed and the return value is ignored. Under
   `# Do an energy minimization.`, replace `None` with
   `mm.LocalEnergyMinimizer.minimize`. A `None` default matches the method's
   other optional argument, and looking the function up at call time keeps
   working for anything that patches `LocalEnergyMinimizer.minimize`, such as
   the coordinate-copy regression in `test_add_missing_residues.py`.
3. Replace every direct `mm.LocalEnergyMinimizer.minimize(context)` in
   `addMissingAtoms()` with `minimizer(context)`. On this baseline there are
   two: after `context.setPositions(newPositions)`, and after clash recovery
   restores its best state and sets `C` to 1.0. If upstream adds another
   minimization, route it through the callback too and update the docstring
   and the test's expected call count.
4. Keep reading positions with `context.getState(getPositions=True)` after
   each call, because the callback minimizes in place and its return value is
   ignored.

The callback test relies on two fixture paths. Rebuilding the dipeptide's
alanine CB runs only the initial minimization. Inserting an alanine after the
acetyl cap leaves atoms closer than the 0.13 nm clash cutoff, so recovery
runs. If an upstream change to placement or the force field alters either
path, the affected case fails on its call count even when the callback works.
Its assertion message names both causes: a minimization that bypasses the
callback, or a fixture that no longer reaches its path. If the code still
calls the callback at both points, replace the fixture so the placement case
has no clash after its first minimum and the recovery case still has one.

## Verification

The tests use the Reference platform, and the tests that add atoms use seed 1.
`test_omittedMinimizerUsesLocalEnergyMinimizer` checks that omitting the
argument returns the same coordinates as passing
`LocalEnergyMinimizer.minimize`. `test_suppliedMinimizerRunsAtEachMinimization`
calls the saved native minimizer inside the callback and fails if PDBFixer
calls it directly. The callback returns a sentinel and runs once on the
placement path and twice on the recovery path. The test checks that every
relaxed new atom is written to `fixer.positions` at the callback's last
minimum. `test_suppliedMinimizerNotCalledWhenNoAtomsAreAdded` checks that
the callback never runs when nothing is missing.

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q pdbfixer/tests/test_minimizer.py
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

On the baseline, all five tests fail with `TypeError: ... unexpected keyword
argument 'minimizer'`. With the change they pass. We also checked that the
tests catch partial implementations. Inserting an extra native minimization
before the callback at placement failed both callback cases. Inserting it
only after clash recovery failed the `recovery` case. A default limited to
`maxIterations=3` failed both default cases.

Omitting the argument leaves the output unchanged. The script below repairs
the placement and recovery fixtures on the baseline and on this checkout with
seeds 1 and 17. It prints a SHA-256 of the repaired float64 coordinates for
each repair. On Linux x86-64 with Python 3.12.16, NumPy 2.5.5, and OpenMM
8.6.1, the two outputs matched. Seeds 1 and 17 gave the same hash on the
placement path, which runs no dynamics. Run it from this checkout after
`mise run setup`.

```sh
bash -eu <<'SH'
python_bin="$PWD/.venv/bin/python"
base=$(mktemp -d)
trap 'rm -rf "$base"' EXIT
git archive 0b3ac2d pdbfixer | tar -x -C "$base"
cat > "$base/positions.py" <<'PY'
import hashlib
import sys

import numpy as np
from openmm import unit

sys.path.insert(0, "pdbfixer/tests")
from test_minimizer import _missingCB, _missingResidue

import pdbfixer

print(pdbfixer.__file__, file=sys.stderr)
for case, makeFixer in (("placement", _missingCB), ("recovery", _missingResidue)):
    for seed in (1, 17):
        fixer = makeFixer()
        fixer.addMissingAtoms(seed=seed)
        xyz = np.asarray(fixer.positions.value_in_unit(unit.nanometer))
        print(case, seed, hashlib.sha256(xyz.tobytes()).hexdigest())
PY
# -P and PYTHONPATH make Python import the baseline package, not the editable install.
PYTHONPATH="$base" "$python_bin" -P "$base/positions.py" > "$base/baseline.txt"
"$python_bin" -P "$base/positions.py" > "$base/change.txt"
diff "$base/baseline.txt" "$base/change.txt" && cat "$base/change.txt"
SH
```

`OPENMM_CPU_THREADS=2 mise run test` passed all 55 tests. `mise run check`
passed the formatting, lint, and type checks.

### Cumulative regression benchmark

The parent rejected the minimizer keyword in all ten cases. With the fix, complete input, ordinary placement and clash recovery invoked the callback zero, one and two times, respectively. The counts are diagnostic. Each actual minimization must use the supplied callback, and the returned new atoms must match its last minimum within 0.0000001 nm. Explicit defaults matched the omitted argument with zero coordinate difference, and a callback exception preserved the input.

The benchmark passed 0/10 cases on `0b3ac2d` and 10/10 on `62ada07`. [Cases](../benchmarks/test_minimizer.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
