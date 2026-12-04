# Restore backbone bonds during amino-acid conversion

## Intent

Restore missing backbone connectivity while the identities of converted residues are available. Preserve supplied coordinates, unrelated edits, chain boundaries and existing bond multiplicity.

## References

The stack parent is `d4be1e8`. [Issue #36](https://github.com/ad-atomica/atomica-pdbfixer/issues/36)

## Commit rationale

| Commit | Change | Reason |
| --- | --- | --- |
| `fix: restore backbone bonds during amino-acid conversion` | Restore destination-template backbone bonds and adjacent peptide links touching converted amino acids. | An input parser can omit standard bonds for the original modified residue name. |

## Reapplying after an upstream update

In `replaceNonstandardResidues()` collect residues converted to protein residues. Match retained backbone atom names and elements to bonds in their destination template. Restore a missing C–N link only within a chain, touching a conversion, between recognized amino acids, within 0.2 nm, and outside scheduled gaps. Deduplicate in either orientation before Modeller copies the surviving atoms.

## Verification

Run `mise run benchmark d4be1e8` and `mise run benchmark` from the checkout with the cases. The cumulative benchmark went from 145/155 to 155/155. Every converted TPO or DIL gained its three retained N–CA, CA–C and C–O bonds exactly once (the parser had omitted them). C–N counts went from 0 to 1 for DIL alone, TPO+DIL, the insertion code and the unrelated deletion. TPO alone and the pre-existing reverse link retained exactly one C–N bond. The separate-chain, distant, scheduled-gap and ligand cases kept zero peptide links. The intact and repaired positive controls gave final Thr26 O error 0.005212 nm (lower is better, reference 0.00522 nm, tolerance 0.0001 nm). All cases compare supplied coordinates exactly. [Cases](../benchmarks/test_conversion_backbone.py)
