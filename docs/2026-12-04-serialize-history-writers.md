# Serialize historical refreshes and publish complete CSVs

## Intent

One refresh owns the CSV from its initial read through publication. A competing writer gets an actionable error and can retry after the first completes.

## References

This change builds on `d4fb595` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #47](https://github.com/ad-atomica/atomica-pdbfixer/issues/47)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `fix: serialize benchmark history writers and replace atomically` | Acquire a cross-platform filelock before reading history and replace the CSV from a temporary directory on the same filesystem. | A writer could overwrite committed measurements from another process or truncate the CSV before finishing serialization. |

## Reapplying after an upstream update

Use one stable companion lock shared by every writer, including full rebuilds. Keep it through the atomic replacement. Install filelock with the other development dependencies via mise run setup. Preserve the parallel parent/fix runs inside the lock.

## Verification

Before this fix two successful partial refreshes lost all 13 measurements written by the first. Three real-process controls contend with a full refresh, the same PR or another PR. Each now refuses the overlap, and a retry retains measurements from both writers. Four additional cases interrupt serialization or replacement with and without an existing CSV. They preserve the old state and permit retry. These seven cases cover the distinct contention and publication paths. [Regression cases](../benchmarks/test_history.py)

`mise run benchmark d4fb595` passed 189 cases and `mise run benchmark` passed 189. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
