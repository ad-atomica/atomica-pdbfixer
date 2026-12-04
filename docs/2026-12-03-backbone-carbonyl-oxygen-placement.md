# Place missing backbone carbonyl oxygen from the observed peptide plane

## Intent

Rebuild a missing backbone O on the side of C indicated by its observed Cα and peptide N. A whole-residue template fit can misorient this oxygen even with both anchors available. Keep the template fit when the residue chemistry, supplied bonds or coordinates cannot establish a reliable plane. Preserve the coordinates of all supplied atoms.

## References

The parent is `6d3428a` (PR #62), which restores backbone bonds when converting modified residues. The original finding also reproduced on upstream PDBFixer. [Issue #26](https://github.com/ad-atomica/atomica-pdbfixer/issues/26) · [Conversion, #36](https://github.com/ad-atomica/atomica-pdbfixer/issues/36) · [Registered ether, #42](https://github.com/ad-atomica/atomica-pdbfixer/issues/42) · [Anchor elements, #55](https://github.com/ad-atomica/atomica-pdbfixer/issues/55) · [Coordinate resolution, #57](https://github.com/ad-atomica/atomica-pdbfixer/issues/57) · [Upstream placement](https://github.com/openmm/pdbfixer/blob/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a/pdbfixer/pdbfixer.py#L647-L675)

## Commit rationale

| Commit | Change | Reason |
| --- | --- | --- |
| `fix: place missing backbone oxygen in the peptide plane` | Initialize eligible new oxygens in `addMissingAtoms()` before soft minimization. Include package tests, deposited-site measurements and fallback cases. | A residue fit omits the following atom across the peptide bond. Using that atom improves the starting coordinate when the local chemistry and geometry support it. |

## Reapplying after an upstream update

1. Start from the fitted position produced by `_addAtomsToTopology(True, True)`. Check the full residue template, including its hydrogens. C and CA must be carbons bonded to one another. The oxygen named O must have C as its only neighbor. Any explicit C–O bond order or type must be double. The bundled amino acids omit the order.
2. Identify a unique inter-residue nitrogen named N bonded to the carbon in the relaxation topology, after insertions. Verify the actual C and CA elements. Require both C–CA and C–N in the supplied topology using its old-to-new atom map. This excludes rebuilt anchors and respects edits after conversion. The ordinary topology rebuild can still recreate a deleted standard bond in the returned topology.
3. Reject C–N separations above 0.2 nm. For the vectors from C to CA and N, divide the magnitude of their cross product by the longer bond length to obtain their transverse separation. At or below 0.001 nm (ten PDB coordinate increments), or when a vector has zero length, keep the fitted oxygen.
4. For an eligible site, place O 0.1229 nm from C, opposite the sum of the two unit vectors. Run the existing minimizer and copy its new-atom positions back as usual.

## Verification

Run `mise run check`, `mise run test`, `mise run benchmark 6d3428a` and `mise run benchmark` from the checkout containing the cases. To reproduce the CSV measurements for this PR, run `.venv/bin/python devtools/historical_regressions.py 30`. The offline benchmark used Python 3.12, OpenMM 8.6.1 Reference and seed 42 for oxygen repairs. [Per-case before and after measurements](data/historical-regressions.csv)

| Benchmark group | Parent passed | Fixed passed | What the cases measure |
| --- | ---: | ---: | --- |
| [Deposited oxygen](../benchmarks/test_carbonyl_oxygen.py) | 1/10 | 10/10 | Calmodulin, insulin and villin position, length and both angle errors |
| [Registered oxygen](../benchmarks/test_registered_oxygen.py) | 7/10 | 10/10 | Ether, hydroxyl, peroxide, phosphate and sulfate esters, plus explicit or omitted bond annotations |
| [Anchor elements](../benchmarks/test_anchor_elements.py) | 9/10 | 10/10 | Nine wrong-element substitutions and a linked nitrogen control |
| [Plane resolution](../benchmarks/test_plane_resolution.py) | 7/10 | 10/10 | Seven unresolved geometries and three resolved controls |
| [Supplied bonds](../benchmarks/test_observed_bonds.py) | 6/10 | 10/10 | Deleted bonds, insertion code, reversed link and intact controls |
| [Oxygen after conversion](../benchmarks/test_observed_bonds.py) | 0/5 | 5/5 | TPO, DIL, both conversions, insertion code and a pre-existing link |

The cumulative benchmark went from **145/170** on the parent to **170/170**. On the 524-supplied-atom 1CLL fragment, final Thr26 O error fell from 2.579 Å to 0.052 Å. C–O changed from 1.403 Å to 1.229 Å, and the Cα–C–O and N–C–O angles changed from 31.4° and 81.0° to 123.8° each. All 524 supplied coordinates matched exactly. At insulin Cys6 the parent was closer to the deposit (0.018 Å vs. 0.051 Å). Deposited-site limits use the recorded per-site errors plus 0.001 Å for lengths and positions or 0.1° for angles. Smaller errors are better. [Crystal structure](https://www.rcsb.org/structure/1CLL)

The registered ether retains both 0.143 nm bonds on the parent and fix. In the earlier unguarded placement (`db2300e`), O–CM stretched to 0.274912 nm. A linked carbon named N or a deleted peptide bond used to move the initial O 0.362975 nm. Both now preserve the fitted position exactly. In the almost-straight pair, a 0.002 Å nitrogen perturbation previously separated the initial oxygens by 2.458 Å. Both now keep the same fitted position. The five converted-peptide controls improve from 0.189023 nm to 0.005212 nm final O error.

The benchmarks check exact preservation of supplied coordinates, exact fallback starting positions and required bond endpoints. Registered-oxygen and resolved-bisector errors use reference zero and tolerance 1e-10 nm. The two-residue deposited-position controls use reference 0.00522 nm plus tolerance 0.0001 nm. Smaller errors are better for all three measures.
