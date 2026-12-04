# Verify supplied coordinates after repair

## Intent

A repair must preserve every supplied atom at its original coordinates, including when a rigid translation leaves internal geometry unchanged.

## References

This change builds on `ccb2e07` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #49](https://github.com/ad-atomica/atomica-pdbfixer/issues/49)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `test: verify supplied coordinates across repair benchmarks` | Snapshot supplied positions after masking and compare by atom identity after each previously unchecked end-to-end repair. | Bond lengths, chirality and agreement between two repairs are invariant under common translations. |

## Reapplying after an upstream update

Retain the benchmark’s exact atom-identity comparison in the link, gap, deposited handedness, partner and minimizer cases. Snapshot the position array independently of the input so an in-place edit is also visible.

## Verification

Run the translated-repair cases with pytest. Translating every output position by ±1 nm along each Cartesian axis in the retained-MSE link and aligned-gap repairs was accepted in all 12 combinations. All 12 corruptions now trigger the supplied-atom assertion. The coordinate tolerance is zero. [Regression cases](../benchmarks/test_repair_checks.py)

`mise run benchmark ccb2e07` passed 117 cases and `mise run benchmark` passed 117. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
