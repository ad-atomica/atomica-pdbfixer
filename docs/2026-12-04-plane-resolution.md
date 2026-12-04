# Use the template oxygen when the peptide plane is poorly resolved

## Intent

Avoid amplifying coordinate rounding into an oxygen flip when Cα, C and N nearly lie on one line.

## References

The stack parent is `a0cb6af`. [Issue #57](https://github.com/ad-atomica/atomica-pdbfixer/issues/57)

## Commit rationale

| Commit | Change | Reason |
| --- | --- | --- |
| `fix: require a resolved plane for carbonyl placement` | Compare the shorter bond’s transverse separation to 0.001 nm. | Normalizing a nearly cancelled bisector can reverse a 0.1229 nm displacement. |

## Reapplying after an upstream update

Before normalizing, divide the cross-product magnitude by the longer observed bond length, or use the equivalent multiplication to handle zero lengths. Fall back for a height at or below 0.001 nm (0.01 Å, ten PDB coordinate increments). This conservative distance cutoff covers both nearly parallel and antiparallel bonds and scales with the actual bond lengths.

## Verification

Run `mise run benchmark a0cb6af` and `mise run benchmark` from the checkout with the cases. The cumulative result went from 138/145 to 145/145. The extended-plus, extended-minus, five-digit, same-direction, long-CN, short-CN and nearly-coincident cases respectively shifted O by 0.345941, 0.190079, 0.346016, 0.335096, 0.345935, 0.190090 and 0.362991 nm before the change. Each now keeps the initial template coordinate exactly. Displacing N by ±0.0001 nm in the extended pair previously separated the initial O positions by 0.245800 nm. The resolved-plus, resolved-minus and right-angle controls stayed on their bisectors (distance error reference zero, tolerance 1e-10 nm, smaller is better). All ten cases check exact retention of supplied coordinates. [Cases](../benchmarks/test_plane_resolution.py)
