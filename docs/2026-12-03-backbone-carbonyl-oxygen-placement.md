# Place missing backbone carbonyl oxygen from the observed peptide plane

## Intent

When the carbonyl C, its bonded Cα and the next peptide N are supplied, initialize a missing backbone O in that plane. Fitting the entire residue template can put O on the wrong side of C, and soft relaxation can leave it there. Preserve all supplied coordinates and use the residue-template placement when the peptide plane is unavailable.

## References

The fork baseline is `600f491`. The issue includes the original reproduction and identifies the same problem in upstream PDBFixer. [Issue #26](https://github.com/ad-atomica/atomica-pdbfixer/issues/26) · [Upstream placement at `ef67825`](https://github.com/openmm/pdbfixer/blob/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a/pdbfixer/pdbfixer.py#L647-L675)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: place missing backbone oxygen in the peptide plane` | Initialize O from the observed Cα–C–N frame and add an offline regression using Thr26 and Ile27 from calmodulin. | The residue-wide template fit can misorient the carbonyl even when the input fixes the plane. |

## Reapplying after an upstream update

Run the offline regression below through `PDBFixer.addMissingAtoms()` to see whether upstream already preserves the intended geometry. If it fails, change the initial position for a missing backbone O in `_addAtomsToTopology()`. Use the input topology to find the observed C–Cα bond and a unique inter-residue C–N bond. Normalize the C→Cα and C→N vectors and place O 0.123 nm from C opposite their sum. Keep the template position for a degenerate frame, an absent or ambiguous bond, or when a residue will be inserted immediately after C. Also keep that fallback for C–N distances over 0.20 nm, since OpenMM can infer a standard bond across an unresolved gap. The initialized coordinate goes through the existing relaxation.

## Verification

Run `uv run --no-project --python .venv python -m pytest -q pdbfixer/tests/test_find_positions.py -k 'observed_peptide_plane'` after `mise run setup`. The offline fixture contains the heavy atoms of 1CLL chain A Thr26 and Ile27. The two defect cases failed on `600f491` with an O error of 1.890 Å on OpenMM 8.6.1 Reference. With the fix, both pass the 0.15 Å tolerance and check C–O length, both peptide angles and exact preservation of supplied coordinates. The fallback cases exercise an absent peptide bond, a distant or collinear N and an intervening residue insertion. [1CLL crystal structure](https://www.rcsb.org/structure/1CLL)

Running the issue's original chain A residues 5–72 reproduction on OpenMM 8.6.1 CPU with seed 42 reduced the final O error from 2.579 Å to 0.052 Å. The final C–O length was 1.230 Å and both angles at C involving the rebuilt O were 123.8°. [Reproduction](https://github.com/ad-atomica/atomica-pdbfixer/issues/26)
