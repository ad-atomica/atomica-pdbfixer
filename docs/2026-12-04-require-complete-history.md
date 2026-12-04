# Protect historical measurements from incomplete comparisons

## Intent

Publish history only after both revisions collect the same nonempty set of cases. A partial refresh must also have the history needed to preserve unselected comparisons.

## References

This change builds on `896f5c0` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #44](https://github.com/ad-atomica/atomica-pdbfixer/issues/44)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `fix: reject incomplete benchmark history refreshes` | Validate pytest exits, collection errors, reports, case sets and the input to a partial refresh before opening the CSV for writing. | An empty report on both sides previously replaced valid measurements with zero rows. |

## Reapplying after an upstream update

Keep ordinary pytest assertion failures as valid historical measurements. Reject aborted collection, empty selections, unknown comparisons and a missing unselected comparison. Build all rows before publishing the CSV.

## Verification

The original empty-selector reproduction reduced a temporary CSV from 105 rows to 92. Eleven report/exit combinations now leave the old CSV intact, including an empty run on only the fix side. Three partial-input controls check missing or unknown comparisons. The positive control records a parent assertion failure and a passing fix. [Regression cases](../benchmarks/test_history.py)

`mise run benchmark 896f5c0` passed 167 cases and `mise run benchmark` passed 167. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
