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
scheduled for insertion. Only templated residues gain atoms, and every
residue to insert needs a template, so every chain that gains atoms is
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
| `fix: relax residues inserted into chains without templated residues` | The chain filter in `_addAtomsToTopology()` also keeps chains with nonempty scheduled insertions, and the `omitUnknownMolecules` docstring says so. Removed the PR #8 chain filter from the coordinate copy and inlined its `_hasTemplatedResidue()` helper, which no longer had a second caller. The PR #8 regression now expects chain A to be relaxed and uses the `minimizer` argument. Added five regressions, two trimmed PDB fixtures, and this report. Marked the PR #8 report as partly superseded, and updated the issue #13 regression's comment and report, since chain A is now relaxed without the MSE template. | Inserted residues in such chains were never relaxed, or not added at all. With every chain that gains atoms relaxed, the PR #8 filter could no longer drop any atom. The fixture regressions rule out two simpler filters that build a valid topology but return worse coordinates. |

## Reapplying after an upstream update

1. Run the regressions below against the updated `addMissingAtoms()`. If
   they pass, upstream already provides the behavior.
2. If the chain-membership or insertion regression fails, make the chain
   filter in `_addAtomsToTopology()` keep chains with nonempty entries in
   `missingResidues`. Pair `newAtoms` and `newAtoms2` directly with
   `zip(strict=True)` in the coordinate copy.
3. Keep omitting chains with neither a templated residue nor an insertion.
   Two simpler filters fail the fixture regressions below. Relaxing only
   chains that gain atoms drops the partner of a rebuilt disulfide sulfur.
   Relaxing every chain, for example by calling
   `_addAtomsToTopology(True, False)` for relaxation, freezes the rebuilt
   carbon of a sugar-linked asparagine. If the MSE–ALA link misses its
   peptide length, check for the issue #13 bond term.
4. The direct pairing assumes that every chain that gains atoms is relaxed.
   Missing atoms and terminals come only from templated residues, and every
   scheduled residue needs a template. `_addMissingResiduesToChain()` raises
   `AttributeError` for a scheduled residue without one, because
   `_getTemplate()` returns `None`. Before this fix, such a residue was
   silently dropped from a chain without a templated observed residue when no
   relaxed chain gained atoms.

## Verification

The regressions are in `pdbfixer/tests/test_add_missing_residues.py` and run
on the Reference platform with seed 1. Four use
`pdbfixer/tests/data/mixed-chain-gaps.pdb`.

- One checks that every new atom in chains A and B is relaxed and receives
  its own minimized position.
- One fills only chain A's gap and checks that ALA2 is added. It drops chain
  B's gaps rather than chain B itself, because PDBFixer fails with
  `ZeroDivisionError` when the structure has a single residue to extend.
  That failure also occurs on `62ada07`.
- One checks that the MSE1 C to ALA2 N distance finishes within 0.01 nm of
  the 0.1335 nm link bond length.
- One replaces chain A's insertion with an empty list and checks that the
  relaxation topology still omits chain A, since nothing is inserted.

Two use trimmed PDB fixtures and repair a single side-chain atom. They clear
`missingTerminals`, because the fragments end at cuts through intact chains.

- **Insulin** ([PDB 4INS](https://www.rcsb.org/structure/4INS)). Rebuilding
  Cys B7 SG in residues 6–8 of chains A and B must restore the A7–B7
  disulfide at about 0.20 nm. Chain A gains no atoms. Relaxing only chains
  that gain atoms omits its sulfur from the relaxed system, and the returned
  bond finishes at 0.128 nm.
- **Rhodopsin** ([PDB 1F88](https://www.rcsb.org/structure/1F88)). Rebuilding
  Asn A15 CG next to the attached sugar (chain C, NAG 1) must keep the
  ND2–C1 link and place CG within 0.03 nm of its deposited position.
  Relaxing every chain adds the untemplated sugar chain. Asn A15 then has an
  external bond its `soft.xml` template lacks, so it gets massless `extra_*`
  types, and CG keeps its initial placement 0.043 nm from the deposited
  position instead of 0.002 nm.

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_add_missing_residues.py
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

On the baseline, the first three `mixed-chain-gaps.pdb` regressions fail;
the empty-insertion one passes, since the baseline ignores insertions. Only
chain B is relaxed, ALA2 is missing when only chain A has a gap, and the link
stays at 0.503 nm. With the change, the link finishes at 0.135 nm for seed 1,
and at 0.136 and 0.134 nm for seeds 2 and 3. Without the issue #13 term,
counting scheduled residues alone leaves the link at 0.351 nm. The two
fixture regressions pass both on the baseline and with the change; they
guard the chain filter against the two alternatives in step 3.

### Cumulative regression benchmark

The cases vary which chains gain atoms and which termini receive insertions. For the isolated C-terminal insertion, the parent returned just MSE. The fix returned both residues, with a 0.1323 nm peptide link. The benchmark checks the returned sequence, preservation of supplied atoms and the error in the MSE C–inserted N distance when that link is present. The insulin disulfide and glycosylated asparagine cases check retention of interacting partners.

Checking the actual peptide bonds exposes four N-terminal insertions on the fix revision that lack the incoming bond to MSE. The later [incoming-link fix](2026-12-02-bond-links-into-nonstandard-amino-acids.md) supplies it. The benchmark passed 3/10 cases on `17aea73` and 6/10 on `310ce94`. [Cases](../benchmarks/test_mixed_chains.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
