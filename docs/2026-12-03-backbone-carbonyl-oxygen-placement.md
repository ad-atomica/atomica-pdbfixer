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

The manual benchmark reproduces the original 1CLL chain A residues 5–72 repair offline. From the checkout containing the benchmark, run `mise run benchmark 600f491` and `mise run benchmark 0387e7f`. Both runs used OpenMM 8.6.1 on CPU with one thread and seed 42. [Benchmark case](../benchmarks/test_carbonyl_oxygen.py) · [Original reproduction](https://github.com/ad-atomica/atomica-pdbfixer/issues/26)

| Revision | Thr26 O error | C–O length | Cα–C–O | Ile27 N–C–O | Supplied coordinates preserved | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Parent `600f491` | 2.579 Å | 1.403 Å | 31.4° | 81.0° | 524/524 | Fail |
| Fix `0387e7f` | 0.052 Å | 1.230 Å | 123.8° | 123.8° | 524/524 | Pass |

For each site, the benchmark measures errors from its deposited O position, C–O length and both peptide angles. The limits are the four errors measured on `0387e7f` plus 0.001 Å for positions and lengths or 0.1° for angles. For Thr26, the O position limit is 0.053 Å and all 524 supplied coordinates must be preserved exactly.

### Cumulative regression benchmark

Six calmodulin sites include Gly, Pro and the residue preceding Pro. Two insulin and two villin sites extend the same check to other structures. All ten fixed oxygen errors were 0.016–0.121 Å, and every supplied coordinate was preserved. Insulin Cys6 had a smaller O position error on the parent (0.018 Å) than on the fix (0.050 Å). Its parent also had smaller bond length and angle errors, so it passes on both revisions.

The benchmark passed 1/10 cases on `600f491` and 10/10 on `0387e7f`. [Cases](../benchmarks/test_carbonyl_oxygen.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
