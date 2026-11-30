# Relax residues inserted into chains without templated residues

## Intent

`addMissingAtoms()` relaxed new heavy atoms in a topology that omitted every
chain without a templated observed residue. The filter ignored residues
scheduled in `missingResidues`. A templated residue inserted into such a
chain, like A:ALA2 after the untemplated A:MSE1 in the issue fixture, kept
its initial placement 0.50 nm from its neighbor. If no relaxed chain gained
atoms, `addMissingAtoms()` returned before building the returned structure,
so the residue was not added at all.

A chain is now relaxed when it has a templated observed residue or residues
scheduled for insertion. `findMissingAtoms()` records missing atoms and
terminals only in templated residues, so every chain that gains atoms is
relaxed, and both topologies that `addMissingAtoms()` builds add the same new
atoms in the same order.

Relaxing these chains relies on the bond term for links to residues without
a `soft.xml` template, from the fix for issue #13. Without it, nothing holds
the inserted residue to its untemplated neighbor during relaxation. A residue
inserted directly before such a neighbor has no bond to it in the topology
at all. Issue #14 tracks that.

## References

The fork baseline is `62ada07` with PR #15 applied. PR #15 adds the link
bond term for issue #13 on top of the per-call minimizer from PR #10.
Upstream `master` at `ef67825` filters chains by observed residues only.
This fix supersedes the chain filter in the coordinate copy from PR #8, and
restores upstream's pairing of the two lists of new atoms, checked with
`zip(strict=True)`.
[Fork issue #9](https://github.com/ad-atomica/atomica-pdbfixer/issues/9) · [Fork issue #7](https://github.com/ad-atomica/atomica-pdbfixer/issues/7) · [Fork issue #13](https://github.com/ad-atomica/atomica-pdbfixer/issues/13) · [Issue #13 report](2026-11-30-link-bond-terms.md) · [Upstream commit ef67825](https://github.com/openmm/pdbfixer/commit/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: relax residues inserted into chains without templated residues` | The chain filter in `_addAtomsToTopology()` also keeps chains with scheduled insertions, and the `omitUnknownMolecules` docstring says so. Removed the PR #8 chain filter from the coordinate copy and inlined its `_hasTemplatedResidue()` helper, which no longer had a second caller. The PR #8 regression now expects chain A to be relaxed and uses the `minimizer` argument. Added two regressions and this report, and marked the PR #8 report as partly superseded. | Inserted residues in such chains were never relaxed, or not added at all. With every chain that gains atoms relaxed, the PR #8 filter could no longer drop any atom. |

## Reapplying after an upstream update

1. Run the regressions below against the updated `addMissingAtoms()`. If
   they pass, upstream already provides the behavior.
2. If the chain-membership or insertion regression fails, make the chain
   filter in `_addAtomsToTopology()` keep chains with entries in
   `missingResidues`. Pair `newAtoms` and `newAtoms2` directly with
   `zip(strict=True)` in the coordinate copy.
3. If only the bond-length regression fails, reapply the issue #13 fix first.
4. The direct pairing assumes that every chain that gains atoms is relaxed.
   Missing atoms and terminals come only from templated residues, and every
   scheduled residue needs a template. `_addMissingResiduesToChain()` raises
   `AttributeError` for a scheduled residue without one, because
   `_getTemplate()` returns `None`. Before this fix, such a residue was
   silently dropped from a chain without a templated observed residue when no
   relaxed chain gained atoms.

## Verification

The regressions use `pdbfixer/tests/data/mixed-chain-gaps.pdb` on the
Reference platform with seed 1.

- One checks that every new atom in chains A and B is relaxed and receives
  its own minimized position.
- One fills only chain A's gap and checks that ALA2 is added. It drops chain
  B's gaps rather than chain B itself, because PDBFixer fails with
  `ZeroDivisionError` when the structure has a single residue to extend.
  That failure also occurs on `62ada07`.
- One checks that the MSE1 C to ALA2 N distance finishes within 0.01 nm of
  0.1335 nm.

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_add_missing_residues.py
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

On the baseline, all three regressions fail. Only chain B is relaxed, ALA2
is missing when only chain A has a gap, and the link stays at 0.503 nm. With
the change, the link finishes at 0.135 nm for seed 1, and at 0.136 and
0.134 nm for seeds 2 and 3. Without the issue #13 term, counting scheduled
residues alone leaves the link at 0.351 nm on both `62ada07` and `2b0fe80`.
