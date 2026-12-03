# Check the template bond before placing a backbone oxygen

## Intent

A registered residue can use the name O for a side-chain oxygen. Apply peptide-plane placement only when the selected residue template directly bonds the oxygen named O to the carbon named C. Otherwise use the fitted template coordinates to initialize the atom for relaxation.

## References

The fork introduced peptide-plane placement for issue #26 in PR #30. Its commit `0387e7f` is the baseline for this follow-up. [Issue #26](https://github.com/ad-atomica/atomica-pdbfixer/issues/26) · [PR #30](https://github.com/ad-atomica/atomica-pdbfixer/pull/30) · [Baseline commit](https://github.com/ad-atomica/atomica-pdbfixer/commit/0387e7fab171f59341259a2a38f619d6e281085a)

## Commit rationale

| Commit (subject) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: check the template bond before placing a backbone oxygen` | Check the template for a C–O bond before using the observed peptide plane. Add a regression through `addMissingAtoms()`. | Registered templates define each atom's connectivity and may use different names for backbone and side-chain oxygens. |

## Reapplying after an upstream update

Run the regression against the updated implementation with the test and its two-residue 1CLL fixture present. If the side-chain oxygen moves into the peptide plane, add the bond check where PDBFixer selects the initial position of a missing O. Read the bond from the same template that supplies the missing atom, accepting either order of the bond endpoints.

## Verification

Run the regression after `mise run setup`.

```sh
.venv/bin/python -m pytest -q pdbfixer/tests -k 'sidechain_oxygen_named_O or rebuilds_backbone_oxygen_in_observed_peptide_plane'
```

The side-chain case uses the observed threonine coordinates as a registered template, names the backbone oxygen O1 and the hydroxyl O, then deletes only the hydroxyl. On the OpenMM Reference platform, the final hydroxyl error was 2.331 Å on the baseline and 0.078 Å with the bond check. The two ordinary backbone cases also pass their 0.15 Å tolerance.
