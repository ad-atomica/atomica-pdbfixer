# [Fix title]

## Intent

[Describe the original problem, when it occurs, and the observable behavior a future implementation must preserve.]

## References

[Identify the fork baseline and link the issue and any relevant upstream PR or commit.]

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| [Add one row per commit, including documentation commits] | [Describe the change] | [Explain its purpose] |

## Reapplying after an upstream update

[Name the affected entry point or operation. Explain how to tell whether upstream already provides the intended behavior and the smallest change needed if it does not. Include assumptions a future implementation must respect.]

## Verification

[Give reproducible commands or checks, the expected result, and what you observed on the baseline and with the change.]

[For a behavior improvement, link the regression benchmark cases. Run `mise run benchmark <pre-fix SHA>` and `mise run benchmark` from the checkout containing the cases. Record the before and after measurements with units, which direction is better, the accepted reference and tolerance for each quality metric, any required correctness guarantees, and the outcome of the full benchmark.]
