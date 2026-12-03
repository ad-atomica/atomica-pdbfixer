# Bond new peptide links into nonstandard amino acids

## Intent

`addMissingAtoms()` can create a peptide link into an amino acid that OpenMM
has no bond definitions for, such as MSE. This happens when it inserts a
residue before such an amino acid, or inserts the amino acid itself.
OpenMM's standard bond definitions put each incoming C–N bond on the
following residue. A residue with no definition has no incoming bond, so
neither the relaxation topology nor the returned topology bonds it to the
residue before it. A residue inserted after MSE is already bonded, because
the inserted residue defines its own incoming bond. The deposited bonds
cannot refer to new atoms, and the existing relaxation term needs a topology
bond to act on.

After OpenMM adds its standard bonds, `_addAtomsToTopology()` calls
`_links.findMissingPeptideLinks()`. It checks each pair of adjacent residues
in a chain where at least one residue was inserted and the following residue
has no standard bond definition. It returns a bond from the first residue's
C to the second residue's N when both residues have `C`/`N` and `CA` atoms.
This is the same peptide-backbone check used to place inserted residues. The
shared deduplication step then adds the bond. This covers an inserted
residue before an observed MSE. It also covers a nonstandard residue that is
inserted itself, if its template has been registered. It never bonds two
observed residues, even when an empty insertion separates them.

Only peptide links are handled. Issue #14 asked whether nucleotide O3′–P
links need the same treatment. They are left out of this fix because no
fixture or report has shown a modified nucleotide next to an inserted one.
If one does, `findMissingPeptideLinks()` could also pair `O3'` with `P`.

## References

The fork baseline is `8acdc9b` on `main`. Upstream at `ef67825` has the same
gap. On a GLY1–(GLY2)–MSE3 structure, its `_addAtomsToTopology()` returns no
GLY2 C–MSE3 N bond. The chain relaxation fix keeps the MSE chain in the
minimization, and the link bond term holds the new C–N link.
[Issue #14](https://github.com/ad-atomica/atomica-pdbfixer/issues/14) · [Chain relaxation PR #16](https://github.com/ad-atomica/atomica-pdbfixer/pull/16) · [Link bond term PR #15](https://github.com/ad-atomica/atomica-pdbfixer/pull/15) · [Upstream commit ef67825](https://github.com/openmm/pdbfixer/commit/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: bond new peptide links into nonstandard amino acids` | Added `_links.findMissingPeptideLinks()`, which returns a C–N link between adjacent residues when one of them was inserted and the following one has no OpenMM standard bond definition. `_addAtomsToTopology()` adds these links after the standard bonds. Added the GLY-before-MSE fixture, regressions for an inserted residue before MSE, an inserted nonstandard residue, an empty insertion, and a residue without `CA`, and this report. | The topology bond lets the relaxation system hold the rebuilt peptide link and preserves connectivity in the returned structure. |

## Reapplying after an upstream update

1. Run the regressions below against the updated `addMissingAtoms()`. If
   they pass, upstream already provides the behavior. On versions without
   `minimizer=`, run the tests with the default minimizer.
2. If they fail, call `_links.findMissingPeptideLinks()` in
   `_addAtomsToTopology()` after `createStandardBonds()`, and add its result
   to the heterogen bonds before they are deduplicated. Pass the new topology
   and `existingAtomMap.values()`. Keep the call in the builder used by both
   the relaxation and output topologies.
3. If the bond exists but the distance check fails, check whether the
   relaxation retains the chain and applies a bond term to the pair. The
   topology change alone does not supply force-field parameters.

## Verification

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_add_missing_residues.py \
    -k "nonstandard or across_an_empty_insertion"
mise run check
OPENMM_CPU_THREADS=2 OPENBLAS_NUM_THREADS=1 mise run test
```

The offline fixture takes the MSE coordinates and deposited bonds from
`mixed-chain-gaps.pdb` and places GLY before MSE in `SEQRES`. On the
baseline, the GLY-before-MSE regression finds zero C–N bonds and the distance
is 0.296 nm for seeds 1–3. With the fix, the returned topology has one C–N
bond and the distances are 0.134, 0.137, and 0.135 nm on OpenMM 8.6.1
Reference. The inserted-nonstandard regression also fails on the baseline.
The other two regressions pass on the baseline. They fail if the fix
ignores the observed-pair check or the `CA` check, respectively.

### Cumulative regression benchmark

The cases check both relaxation and returned topology, including consecutive insertions, registered XSE, missing backbone atoms and an empty gap between observed residues. The reported GLY–MSE link count changed from zero to one. All fixed links have the expected adjacent C and N endpoints and occur exactly once.

The benchmark passed 5/11 cases on `8acdc9b` and 11/11 on `a82bf59`. [Cases](../benchmarks/test_links.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
