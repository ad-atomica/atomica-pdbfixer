# Distinguish skipped historical checks from passes

## Intent

Record a skipped check or an expected failure explicitly and flag any fix revision whose evidence is incomplete.

## References

This change builds on `d14ab52` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #45](https://github.com/ad-atomica/atomica-pdbfixer/issues/45)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `fix: preserve skipped and expected-failure history outcomes` | Read the JUnit skipped element, retain its reason alongside captured measurements and report unverified fixes on stderr. | A skipped case never established the benchmark guarantee. |

## Reapplying after an upstream update

Keep the CSV statuses pass, fail, skipped and xfail distinct. When counting passes, use only rows whose result equals pass. Pytest identifies expected failures with skipped type pytest.xfail.

## Verification

Twelve cases cover ordinary skips, expected failures and untyped JUnit skips, on each side of a comparison with and without printed measurements. All twelve formerly counted as passes. Each now retains its status and reason. All six fix-side cases produce an unverified warning. [Regression cases](../benchmarks/test_history.py)

`mise run benchmark d14ab52` passed 179 cases and `mise run benchmark` passed 179. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
