# Copy minimized coordinates to the corresponding rebuilt atom

**Partly superseded.** The [issue #9 fix](2026-11-30-relax-inserted-residues.md)
relaxes every chain that gains atoms. It removes this fix's chain filter from
the coordinate copy, inlines `_hasTemplatedResidue()` back into
`_addAtomsToTopology()`, and keeps `zip(strict=True)`. With it applied, the
regression expects chain A's new atoms to be relaxed, and only step 4 under
"Reapplying after an upstream update" still applies. Measured with seed 1,
the A:MSE1 C to A:ALA2 N distance is 0.50 nm at placement and 0.351 nm after
relaxation without a link bond term, not the 0.51 nm and 0.78 nm below.

## Intent

`addMissingAtoms()` builds one topology for relaxation and another for the
returned structure. Relaxation omits any chain without a templated observed
residue, but the returned structure keeps every chain, including atoms added
to omitted chains. The old positional copy assigns coordinates to the wrong
atoms when an atom added only to the returned structure precedes a relaxed
new atom in the returned list.
Each relaxed atom should receive its own minimized position. Retained atoms
keep their input positions, and atoms added only to the returned structure
keep their initial placement.

Templated residues inserted into an omitted chain stay unrelaxed. When chain
A of the issue fixture was included in relaxation, the soft force field
supplied no bond term between A:MSE1 C and A:ALA2 N. Their distance grew
from 0.51 nm at placement to 0.78 nm after relaxation.
This departs from the issue's first proposed step, which belongs in a
separate fix that also adds that bond term. When no relaxed chain gains
atoms, `addMissingAtoms()` returns before building the returned structure, so
such a residue is not added at all. That predates this fix and is also
tracked in the follow-up issue.
[Follow-up issue #9](https://github.com/ad-atomica/atomica-pdbfixer/issues/9)

## References

The fork baseline is `2b0fe80`, which includes the chirality restraint and
copies coordinates by list position. The issue also reproduces the mismatch
on PDBFixer 1.12. [Fork issue #7](https://github.com/ad-atomica/atomica-pdbfixer/issues/7) · [Upstream release](https://github.com/openmm/pdbfixer/releases/tag/v1.12)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: copy minimized coordinates to the corresponding rebuilt atom` | Name the chain filter `_hasTemplatedResidue()`. Before copying, drop new atoms of chains that relaxation omitted from the returned structure's list, and pair the two lists with `zip(..., strict=True)`. Read the minimized positions from the state once instead of once per copied atom. Add a coordinate-level regression and its `mixed-chain-gaps.pdb` fixture. | New atoms in an omitted chain shifted the positional copy for later chains. |

## Reapplying after an upstream update

1. Run the regression below against the updated `addMissingAtoms()`. If
   upstream relaxes all 18 new atoms, update the test's two chain-membership
   assertions to expect both A and B among the relaxed atoms and an empty
   unrelaxed set. In either case, each relaxed atom should receive its own
   minimized position and each atom added only to the returned structure
   should keep its initial placement.
2. Reapply the fix only if the positional copy assigns one atom's minimized
   position to another. In `addMissingAtoms()`, filter the returned list to
   chains that pass the relaxation filter in `_addAtomsToTopology()` before
   pairing the new atoms.
3. The filter relies on two facts. Within a chain, both builds add the same
   new atoms in the same order, because `heavyAtomsOnly` filters only retained
   atoms. The returned build keeps every chain, so its chain indices match the
   input topology. The strict `zip()` raises if the two lists differ in
   length, even under `python -O`. It does not detect a reordering within a
   chain or misaligned chain indices that leave the counts equal; the
   regression's exact position checks cover those on its fixture.
4. Keep the package's minimum Python version at 3.10 or higher while the
   copy uses `zip(..., strict=True)`. Python 3.10 introduced the `strict`
   argument. This fork declares the minimum with `python_requires` in `setup.py`.

## Verification

Keep the untemplated MSE chain (A) with its missing ALA ahead of the
ACE-capped chain (B) with its two-residue gap. In that order, the old
`zip()` copies the minimized position of B:ALA2 N to A:ALA2 N. With B
first, the loop finishes copying B's coordinates before it reaches A's atoms.

On this fork, the regression reads positions from the OpenMM context
after each minimization and compares every relaxed new
atom's position at the last minimum with its returned position. It checks
that the returned structure contains every original and newly placed atom,
that chain A's new atoms keep their initial placement, and that retained
atoms keep their original coordinates.

```sh
mise run setup
.venv/bin/python -c 'from importlib.metadata import metadata; print(metadata("pdbfixer")["Requires-Python"])'
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_add_missing_residues.py -k corresponding
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

On the baseline, the regression fails because rebuilt atoms in chain B
receive coordinates belonging to other atoms. With the change it passes.
All 50 tests passed, and `mise run check` passed formatting, lint, and type checks.
The package metadata reports `>=3.10`. Installing the wheel on Python 3.9
fails at dependency resolution. All 50 tests passed against the installed
wheel on Python 3.10.22.

### Cumulative regression benchmark

The cases vary chain A's insertion length, chain B's gap and missing heavy atoms, and the presence of spectator chains. They compare each returned atom by identity. Supplied atoms must retain their coordinates exactly. Rebuilt atoms must agree with their source in the current run (the last OpenMM minimum, or their initial placement when omitted from relaxation) to within 0.0000001 nm per coordinate. On the reported mixed-chain input the parent mismatched 18 of 36 coordinates. The fix mismatched zero.

The benchmark passed 2/10 cases on `2b0fe80` and 10/10 on `0b3ac2d`. [Cases](../benchmarks/test_mixed_chains.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
