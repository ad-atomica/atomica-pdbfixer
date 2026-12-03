# Run a cumulative benchmark for PDBFixer repairs

## Intent

Each behavior improvement contributes at least ten diverse cases when feasible. The manual benchmark runs all cases, prints the measurements used in fix reports, and accepts any repair that meets its correctness guarantees and matches or improves its reference quality within numerical tolerance.

## References

The benchmark starts on `0387e7f`, the Thr26 carbonyl fix. The first case uses the 525 deposited heavy atoms of 1CLL chain A, author residues 5–72. The fixture contains the corresponding ATOM records from the deposited PDB file, including the Thr26 oxygen withheld at runtime. [Issue #26](https://github.com/ad-atomica/atomica-pdbfixer/issues/26) · [PR #30](https://github.com/ad-atomica/atomica-pdbfixer/pull/30) · [Deposited PDB file](https://files.rcsb.org/download/1CLL.pdb)

## Commit rationale

| Commit (subject) | What changed | Why it was needed |
| --- | --- | --- |
| `test: add a cumulative repair regression benchmark` | Added a manual mise task, measured cases for the fork’s previous improvements, and instructions for extending the benchmark and citing results. | The existing unit test covers a two-residue fragment. The full issue reproduction and future regression cases need a repeatable comparison across revisions. |

## Reapplying after an upstream update

Keep the benchmark command, case files, and fixtures together. Given a revision, the runner extracts `pdbfixer/`, `setup.py` and `setup.cfg` from that revision into a temporary directory. It uses the current checkout's benchmark cases, fixtures and Python environment for both measurements. If upstream changes the package layout, update the extraction and import path, then repeat the comparison below.

## Verification

After `mise run setup`, run `mise run benchmark 600f491` and `mise run benchmark 0387e7f`. The first command exited 1 with an O error of 2.579 Å. The second exited 0 with an O error of 0.052 Å and 524/524 supplied coordinates preserved. Running `mise run benchmark` on the working tree produced the same passing measurements. [Geometry measurements and acceptance limits](2026-12-03-backbone-carbonyl-oxygen-placement.md#verification)

The first numerical references come from `0387e7f`. Each scalar error is checked independently against its recorded value plus one unit of the reported precision (0.001 Å, 0.0001 nm or 0.1°). A smaller error always passes that check. Geometry with an experimental reference uses absolute error from the deposited measurement. New peptide bonds use a C–N target of 0.1335 nm. The copy and callback cases compare rebuilt coordinates to the same run’s minimum within 0.0000001 nm, and require exact preservation of supplied coordinates.

As a check on the scoring, substituting the exact deposited oxygen passed at all ten sites. Moving the rebuilt Thr26 oxygen further from its deposit raised its error from 0.052 to 0.094 Å and failed the 0.053 Å limit.

### Historical comparisons

All 115 cases passed together on the checkout containing the benchmark. Running them against `600f491` passed 106 and failed nine carbonyl cases. Each row below runs just that improvement’s cases against its own parent and fixed revision. Across those separate parent runs, 86 cases reproduced a failure and 29 passed. The per-case data records measurements and any exception that prevented a measurement. [Per-case results](data/historical-regressions.csv)

Run a row by setting pytest's selector before each invocation. For example, the coordinate-copy comparison uses the following commands.

```sh
PYTEST_ADDOPTS="-k test_copy_minimum" mise run benchmark 2b0fe80
PYTEST_ADDOPTS="-k test_copy_minimum" mise run benchmark 0b3ac2d
```

| Improvement | Pytest selector | Parent | Passed | Fix | Passed |
| --- | --- | --- | ---: | --- | ---: |
| [#4 Input and UI error handling](2026-11-26-typed-pdbfixer.md) | `test_input_handling` | `ef67825` | 0/13 | `2c5b006` | 13/13 |
| [#5 Template handedness at placement](2026-11-26-preserve-template-handedness.md) | `test_template_placement` | `f0645fe` | 2/10 | `bdf98bc` | 10/10 |
| [#6 Handedness after relaxation](2026-11-26-rebuilt-chirality-restraint.md) | `test_relaxed_handedness` | `bdf98bc` | 3/11 | `d0099f5` | 11/11 |
| [#8 Copying minimized coordinates](2026-11-27-copy-minimized-coordinates.md) | `test_copy_minimum` | `2b0fe80` | 2/10 | `0b3ac2d` | 10/10 |
| [#10 Per-call minimizer](2026-11-30-per-call-minimizer.md) | `test_minimizer` | `0b3ac2d` | 0/10 | `62ada07` | 10/10 |
| [#15 Bond terms for untemplated links](2026-11-30-link-bond-terms.md) | `test_link_geometry` | `62ada07` | 6/10 | `17aea73` | 10/10 |
| [#16 Chain selection for relaxation](2026-11-30-relax-inserted-residues.md) | `test_chain_relaxation` | `17aea73` | 4/10 | `310ce94` | 10/10 |
| [#19 Zero-direction gap placement](2026-12-02-zero-residue-placement-direction.md) | `test_zero_direction` | `310ce94` | 0/10 | `8acdc9b` | 10/10 |
| [#20 Incoming nonstandard peptide bonds](2026-12-02-bond-links-into-nonstandard-amino-acids.md) | `test_nonstandard_peptide_links` | `8acdc9b` | 5/11 | `a82bf59` | 11/11 |
| [#21 Fork distribution identity](2026-12-03-fork-version-label.md) | `test_distribution` | `a82bf59` | 6/10 | `600f491` | 10/10 |
| [#30 Backbone carbonyl placement](2026-12-03-backbone-carbonyl-oxygen-placement.md) | `test_carbonyl_oxygen` | `600f491` | 1/10 | `0387e7f` | 10/10 |

The measurements used Python 3.12.16, NumPy 2.5.5 and OpenMM 8.6.1 on Linux x86-64. The carbonyl repairs use the CPU platform and seed 42. Other minimized structures use Reference and seed 1. Structure data comes from the checked-in 1CLL, 4INS, 1F88 and 1VII fragments or the fork’s small peptide and mixed-chain fixtures. The input-handling cases use in-memory streams and UI callbacks. The distribution cases build and install the selected revision in temporary directories with the setup environment and network access disabled for uv.
