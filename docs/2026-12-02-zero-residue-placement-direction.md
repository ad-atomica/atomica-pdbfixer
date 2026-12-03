# Handle a zero direction when placing missing residues

## Intent

`addMissingAtoms()` must rebuild missing residues when the structure has only
one observed residue. Its center contributes no direction, so normalizing the
sum in `_findUnoccupiedDirection()` previously raised `ZeroDivisionError`.
Contributions can also cancel at the midpoint of an internal gap. This happens
whenever the two flanking residues are the only ones observed, although
floating-point rounding decides whether they cancel exactly.

When the sum is zero, the N and C termini use opposite directions along the x
axis. The existing terminal placement code scales those directions with the
number of residues to insert. This keeps repeated templates from starting on
top of one another. A zero direction at an internal gap places residues along
the line between the two flanking centers. The fallback applies only when the
sum is exactly zero. A sum that is merely close to zero is still normalized as
upstream does, so the arc follows a direction set by rounding error.

## References

The fork baseline is `310ce94` on `main`. Upstream at `ef67825` has the same
unguarded normalization, so the fix and terminal fixtures can also be applied
there. `docs/2026-11-30-relax-inserted-residues.md` records the
`ZeroDivisionError` for a single residue to extend; this change fixes it.
[Fork issue #12](https://github.com/ad-atomica/atomica-pdbfixer/issues/12) · [Upstream commit ef67825](https://github.com/openmm/pdbfixer/commit/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: handle zero direction when placing missing residues` | Guarded normalization in `_findUnoccupiedDirection()` and supplied opposite fallback directions at its terminal callers. Added terminal and internal-gap insertion regressions and this report. | Prevents division by zero. Returning zero at a terminus would make the endpoints coincide, so repeated templates would start at the same positions and produce NaNs during minimization. |

## Reapplying after an upstream update

1. Run the insertion regressions against the updated `addMissingAtoms()`.
   On upstream versions without the fork's `minimizer` argument, use the
   default minimizer and run pytest under the shell's `timeout` (for example
   `timeout 300 .venv/bin/python -m pytest ...`) to catch a stall from
   coincident starting positions.
2. If placement normalizes a zero vector, guard the division in
   `_findUnoccupiedDirection()`. Supply `(-1, 0, 0)` for N-terminal placement
   and `(1, 0, 0)` for C-terminal placement when the sum is zero. Keep the
   existing terminal scaling and normalize nonzero sums as before. Do not
   rely on the callers' `if norm > 0` check instead: skipping the scaling
   for a zero vector leaves the terminal endpoints coincident. With the
   fallback in place that check is always true, as it already was upstream.
3. Check the internal gap caller. When the contributions cancel exactly, a
   zero vector removes the offset from the arc and leaves interpolation between
   the neighboring residue centers.

## Verification

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_add_missing_residues.py
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

The regressions in `pdbfixer/tests/test_add_missing_residues.py` use the
Reference platform, seed 1, and OpenMM 8.6.1.

- Three terminal cases cover one insertion at either terminus and two
  insertions at each terminus of the same observed ALA. Each runs with the
  residue's backbone along the fallback axis and rotated 180 degrees about z.
  One test checks the residues and peptide bonds within 0.02 nm of
  0.1335 nm after minimization. Another checks, before minimization, that
  inserted N-terminal residues lie toward -x of the observed residue and
  C-terminal residues toward +x.
- One internal-gap case observes ALA 1 and ALA 3 on either side of the
  origin with ALA 2 missing, so the contributions cancel exactly. It checks
  that ALA 2 is added with both peptide bonds.

On the baseline, all 13 new cases fail with `ZeroDivisionError`. With the
fix, they pass, and the internal-gap bonds measure 0.128 nm and 0.129 nm.
Supplying `(1, 0, 0)` at both termini fails the placement check for every
case with an N-terminal insertion. Returning zero at both termini fails both
multiple-insertion cases in the minimization test with NaNs. In the
placement test it fails the aligned multiple-insertion case and the rotated
single-insertion cases.

### Cumulative regression benchmark

Eight terminal cases vary orientation, gap length and which ends need residues. Two internal gaps have symmetric anchors. All ten raised ZeroDivisionError on the parent. With the fix the reconstructed peptide distances ranged from 0.1318 to 0.1387 nm, and each bond’s absolute error from 0.1335 nm sets its reference for later runs (0.0001 nm tolerance). The benchmark accepts any placement orientation that yields the requested residues, bonds and equally good or better distances.

The benchmark passed 0/10 cases on `310ce94` and 10/10 on `8acdc9b`. [Cases](../benchmarks/test_gaps.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
