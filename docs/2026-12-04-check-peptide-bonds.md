# Require the returned peptide bonds in chain-relaxation cases

## Intent

Every inserted residue in chain A must be joined to its expected neighbors by C–N bonds in the returned topology.

## References

This change builds on `6dded8b` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #50](https://github.com/ad-atomica/atomica-pdbfixer/issues/50)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `test: check peptide bond endpoints after chain relaxation` | Check consecutive residues against the returned bond set while retaining the existing geometry measurements. | A deleted bond can leave its endpoints the correct distance apart. |

## Reapplying after an upstream update

Use the chain ordered by residue and look up each adjacent pair’s C and N atoms. Check membership in the topology independent of endpoint order, including insertions before and after MSE.

## Verification

The ten missing-edge controls remove one bond without moving either endpoint. All ten damaged outputs passed the previous chain check. All ten are now rejected, including the 0.1323 nm MSE–ALA reproduction. Bond membership is exact. The historical CSV and original report give the rerun results on the two earlier repair revisions. [Regression cases](../benchmarks/test_repair_checks.py)

`mise run benchmark 6dded8b` passed 127 cases and `mise run benchmark` passed 127. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
