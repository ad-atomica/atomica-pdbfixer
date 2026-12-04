# Verify the elements in the observed peptide plane

## Intent

Preserve the fitted oxygen when an observed atom named C, CA or N has the wrong element.

## References

The stack parent is `6f936e4`. [Issue #55](https://github.com/ad-atomica/atomica-pdbfixer/issues/55)

## Commit rationale

| Commit | Change | Reason |
| --- | --- | --- |
| `fix: check the elements of peptide-plane anchors` | Validate each observed atom used for the plane. | Registered templates and input topologies may use arbitrary atom names. |

## Reapplying after an upstream update

In `placeCarbonylOxygens()` require carbon for both C and CA. Filter inter-residue anchors for both the name N and the nitrogen element before requiring a unique partner.

## Verification

Run `mise run benchmark 6f936e4` and `mise run benchmark` from the checkout with the cases. The cumulative result went from 126/135 to 135/135. A 1CLL-derived fragment retains an explicit link into a ligand. The nine substitutions are N→C/O/S, CA→N/O/Ca and C→N/S/O. Each incorrectly moved O by 0.362975 nm before this change and now gives exactly zero initial displacement. The nitrogen control on both revisions remained within 0.00532 nm of the deposited O (smaller is better, reference 0.00522 nm and tolerance 0.0001 nm). Each case checks exact preservation of all supplied coordinates after minimization. [Cases](../benchmarks/test_anchor_elements.py)
