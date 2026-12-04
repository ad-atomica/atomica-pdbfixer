# Preserve registered oxygen connectivity during carbonyl placement

## Intent

Keep the fitted template position when a registered O has another bonded neighbor or an explicit bond type or order inconsistent with C=O. Allow the ordinary unannotated backbone carbonyl.

## References

The parent is PR #30 at `db2300e`. [Issue #42](https://github.com/ad-atomica/atomica-pdbfixer/issues/42)

## Commit rationale

| Commit | Change | Reason |
| --- | --- | --- |
| Check oxygen connectivity before carbonyl placement | Inspect bonds incident to O in the registered template. | Once the initializer stretches an ether, the soft minimizer can leave it there. |

## Reapplying after an upstream update

In the template check used by `addMissingAtoms()`, require C as the sole bonded neighbor of O. Preserve the C–CA check and the element identities. Accept unspecified order and type, or double if specified. Inspect the full template so bonded hydrogens remain visible during heavy-atom repair.

## Verification

Run `mise run benchmark db2300e` and `mise run benchmark`. The cumulative result went from 118/125 to 125/125. The benchmark withholds O in a registered derivative of the 1CLL two-residue fragment. [Cases](../benchmarks/test_registered_oxygen.py)

| Cases | Parent initial O error | Fixed initial O error |
| --- | ---: | ---: |
| Ether, hydroxyl, peroxide, phosphate ester, sulfate ester, explicit single order, single type | 0.188556 nm each | < 1e-14 nm each |
| Double order, double type, unspecified carbonyl | < 1e-14 nm each | < 1e-14 nm each |

Smaller errors are better, with reference zero and tolerance 1e-10 nm. The ether retains both 0.143 nm bonds after minimization. The parent stretched O–CM to 0.274912 nm. Supplied coordinates and returned oxygen neighbors are checked exactly, as is the initial template position on fallback.
