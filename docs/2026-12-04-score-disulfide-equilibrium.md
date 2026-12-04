# Score the insulin disulfide against the soft force field

## Intent

Score disulfide quality by absolute deviation from the soft.xml S–S equilibrium length of 0.2038 nm. Smaller errors are better.

## References

This change builds on `2bd413e` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #51](https://github.com/ad-atomica/atomica-pdbfixer/issues/51)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `test: use the force field equilibrium for disulfide scoring` | Correct the physical target, set the known-good error from the measured 4INS repair and regenerate its historical measurements. | The old 0.2000 nm target and 0.0040 nm error allowance rewarded a shortened bond. |

## Reapplying after an upstream update

Verify the S–S Bond entry in pdbfixer/soft.xml. Measure the 4INS case on 310ce94, keep its unrounded error to the reported precision and use 0.0001 nm numerical tolerance.

## Verification

The repaired distance was 0.20395544 nm. The old score was 0.00395544 nm and the corrected score is 0.00015544 nm. The acceptance reference is 0.00015544 nm with 0.0001 nm tolerance. The ten scoring controls include equilibrium, offsets on both sides and the erroneous 0.1960 nm example, which changes from accepted to rejected. [Regression cases](../benchmarks/test_repair_checks.py)

`mise run benchmark 2bd413e` passed 152 cases and `mise run benchmark` passed 152. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
