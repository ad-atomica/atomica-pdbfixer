# Honor supplied backbone bonds during oxygen placement

## Intent

Use the plane only when the supplied C–CA and peptide C–N bonds support it. A caller can remove either bond after converting a modified amino acid.

## References

The stack parent is `68cd1f0`. [Issue #36](https://github.com/ad-atomica/atomica-pdbfixer/issues/36)

## Commit rationale

| Commit | Change | Reason |
| --- | --- | --- |
| `fix: honor supplied bonds during carbonyl placement` | Map supplied bonds onto retained atoms in the relaxation topology. | The rebuild can infer a standard bond that the caller removed. |

## Reapplying after an upstream update

Feed the original bond endpoints through the old-to-new atom map returned by `_addAtomsToTopology()`. Use the rebuilt topology to identify a unique nitrogen after insertions and require both frame edges in the supplied bond set. This affects the oxygen initializer. The existing standard topology rebuild can still include a deleted bond in the returned topology.

## Verification

Run `mise run benchmark 68cd1f0` and `mise run benchmark` from the checkout with the cases. The cumulative benchmark went from 160/165 to 165/165. Removing C–N, C–CA, both, C–N after conversion, or C–N with an insertion code previously shifted O by 0.362975 nm. The fitted coordinate is now retained exactly in all five cases. The disconnected ligand also keeps its fitted O on both revisions. Intact, reversed-link, unrelated-cut and converted-intact controls give final O error 0.005212 nm on both revisions (lower is better, reference 0.00522 nm and tolerance 0.0001 nm). Supplied coordinates are checked exactly in all ten cases. [Cases](../benchmarks/test_observed_bonds.py)
