# Check insertions requested on the second chain

## Intent

A repair requested on chains A and B must return both insertions and their connecting peptide bonds.

## References

This change builds on `bffecd9` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #50](https://github.com/ad-atomica/atomica-pdbfixer/issues/50)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `test: verify both chains in multi-chain insertion cases` | Verify the complete chain-B sequence and residue IDs, then check adjacent C–N bonds. | Both inserted residues can disappear while chain A still satisfies its geometry check. |

## Reapplying after an upstream update

For the mixed-chain fixture check B2 ALA and B3 VAL between B1 ACE and the original B4 ALA, followed by B5 NME. Apply the topology check to chain B when its gap is requested.

## Verification

Twelve controls delete ALA2, VAL3 or both across four chain-A insertion patterns. Three more remove the upstream, internal or downstream peptide link. The previous check accepted all 15 corruptions. The new check rejects all 15, using exact residue identities and bond endpoints. [Regression cases](../benchmarks/test_repair_checks.py)

`mise run benchmark bffecd9` passed 142 cases and `mise run benchmark` passed 142. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
