# Run a cumulative benchmark for PDBFixer repairs

## Intent

Each behavior improvement contributes at least ten diverse cases when feasible. The manual benchmark runs all cases, prints the measurements used in fix reports, and accepts any repair that meets its correctness guarantees and matches or improves its reference quality within numerical tolerance.

## References

The benchmark starts on `600f491`, the fork's `main` after the version label. It measures the fork's ten earlier improvements with offline fixtures. The largest fixture holds the 525 deposited heavy atoms of 1CLL chain A, author residues 5–72, from the deposited PDB file. [Deposited PDB file](https://files.rcsb.org/download/1CLL.pdb)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `test: add a cumulative repair regression benchmark` | Added a manual mise task, measured cases for the fork's previous improvements, a script that regenerates their per-case results, and instructions for extending the benchmark and citing results. | Unit tests check each fix on small fragments at one revision. Future regression cases need a repeatable comparison across revisions. |

## Reapplying after an upstream update

Keep the benchmark command, case files, and fixtures together. The PDB files in `benchmarks/data/` include copies of fixtures from `pdbfixer/tests/data/`, so unit test fixture changes cannot affect these benchmark inputs. Given a revision, the runner extracts `pdbfixer/`, `setup.py` and `setup.cfg` from that revision into a temporary directory and prints the path PDBFixer was imported from. It uses the current checkout's benchmark cases, fixtures and Python environment for both measurements. If upstream changes the package layout, update the extraction and import path, then regenerate the comparison below.

## Verification

After `mise run setup`, `mise run benchmark` passed all 115 cases. `mise run benchmark 600f491` passed 106 and failed nine carbonyl cases, which that revision predates. Each case was measured on its own improvement's fix revision, and the recorded value is its reference. Each scalar error is checked independently against that reference plus one unit of the reported precision (0.001 Å, 0.0001 nm or 0.1°). A smaller error always passes that check. Geometry with an experimental reference uses absolute error from the deposited measurement. New peptide bonds use the soft.xml C–N target of 0.1335 nm. The copy and callback cases compare rebuilt coordinates to the same run's minimum within 0.0000001 nm, and require exact preservation of supplied coordinates.

### Historical comparisons

Each row below runs just that improvement's cases against its own parent and fixed revision. Across those separate parent runs, 124 cases reproduced a failure and 41 passed. A fix measured as the working tree has not merged yet, so its own commit cannot name its SHA. The per-case data records measurements and any exception that prevented a measurement. `devtools/historical_regressions.py` reruns every row and rewrites the data, and `devtools/historical_regressions.py 8` reruns only that PR's row. [Per-case results](data/historical-regressions.csv)

Run a row by hand by setting pytest's selector before each invocation. For example, the coordinate-copy comparison uses the following commands.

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
| [#30 Backbone carbonyl placement](2026-12-03-backbone-carbonyl-oxygen-placement.md) | `test_carbonyl_oxygen` | `600f491` | 1/10 | `db2300e` | 10/10 |
| [#59 Registered oxygen connectivity](2026-12-04-registered-oxygen.md) | `test_registered_oxygen` | `db2300e` | 3/10 | `6f936e4` | 10/10 |
| [#60 Observed anchor elements](2026-12-04-anchor-elements.md) | `test_carbonyl_anchor_elements` | `6f936e4` | 1/10 | `a0cb6af` | 10/10 |
| [#61 Resolved peptide planes](2026-12-04-plane-resolution.md) | `test_plane_resolution` | `a0cb6af` | 3/10 | `d4be1e8` | 10/10 |
| [#62 Converted backbone bonds](2026-12-04-conversion-backbone.md) | `test_conversion_backbone` | `d4be1e8` | 0/10 | `68cd1f0` | 10/10 |
| [#63 Supplied backbone bonds](2026-12-04-observed-bonds.md) | `test_observed_bonds` | `68cd1f0` | 5/10 | working tree | 10/10 |

The measurements used Python 3.12.16, NumPy 2.5.5 and OpenMM 8.6.1 on Linux x86-64. Minimized structures use the Reference platform, with seed 42 for the carbonyl repairs and seed 1 otherwise. Structure data comes from the checked-in 1CLL, 4INS, 1F88 and 1VII fragments or the fork's small peptide and mixed-chain fixtures. The input-handling cases use in-memory streams and UI callbacks. The distribution cases build and install the selected revision in temporary directories with the setup environment and network access disabled for uv.
