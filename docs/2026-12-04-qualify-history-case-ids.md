# Identify historical cases by pytest node ID

## Intent

Keep each benchmark case and its measurement distinguishable across modules, classes and parameter sets.

## References

This change builds on `6577b80` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #46](https://github.com/ad-atomica/atomica-pdbfixer/issues/46)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `fix: store full pytest node IDs in benchmark history` | Carry item.nodeid through JUnit as a testcase property, validate uniqueness and regenerate the tracked history. | Two results sharing a short method name previously overwrote one another. |

## Reapplying after an upstream update

Keep the collection hook with the current benchmark suite. Record the exact relative pytest node ID rather than inferring paths from JUnit class names. A full history refresh upgrades every legacy short name. A partial refresh preserves historical rows for unselected comparisons.

## Verification

A real pytest run in two modules, at module level and in two classes with two parameter IDs each, produced six passes and six failures. The old parser returned just two passing entries. The new parser returns all twelve outcomes under their exact node IDs. Two additional cases reject duplicate and missing identities without publishing. [Regression cases](../benchmarks/test_history.py)

`mise run benchmark 6577b80` passed 182 cases and `mise run benchmark` passed 182. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
