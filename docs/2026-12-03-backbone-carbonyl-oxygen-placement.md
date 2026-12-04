# Place missing backbone carbonyl oxygen from the observed peptide plane

## Intent

When the carbonyl C, its Cα and the bonded N of the next residue were all supplied, initialize a missing backbone O in their plane before relaxation. Fitting the entire residue template can put O on the wrong side of C, and soft relaxation can leave it there. Treat O as a backbone oxygen only when its residue template bonds it to C, so a registered residue that names a side-chain oxygen O keeps the template placement. Preserve all supplied coordinates and keep the residue-template placement when the peptide plane is unavailable.

## References

The fork baseline is `600f491`. The issue includes the original reproduction and identifies the same problem in upstream PDBFixer. PR #35 proposed the template bond check as a follow-up; it is part of this fix. [Issue #26](https://github.com/ad-atomica/atomica-pdbfixer/issues/26) · [PR #35](https://github.com/ad-atomica/atomica-pdbfixer/pull/35) · [Upstream placement at `ef67825`](https://github.com/openmm/pdbfixer/blob/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a/pdbfixer/pdbfixer.py#L647-L675)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: place missing backbone oxygen in the peptide plane` | Add `pdbfixer/_carbonyl.py` and call it from `addMissingAtoms()` before the relaxation system is built. Add offline regressions in `pdbfixer/tests/test_carbonyl.py` using Thr26 and Ile27 from calmodulin in `pdbfixer/tests/data/1cll-thr26-ile27.pdb`, and ten benchmark cases in `benchmarks/test_carbonyl_oxygen.py`. | The residue-wide template fit can misorient the carbonyl even when the input fixes the plane. Registered templates define each atom's connectivity and may name a side-chain oxygen O. |

## Reapplying after an upstream update

Run `pdbfixer/tests/test_carbonyl.py` without the `_carbonyl` call (see Verification) to see whether upstream already preserves the intended geometry. If it does not, keep `_carbonyl.py` and its single call in `addMissingAtoms()`, placed after `_addAtomsToTopology(True, True)` and before the relaxation system is built. The fork changes nothing else in `pdbfixer.py` for this fix.

`placeCarbonylOxygens()` takes the relaxation topology, its positions, the new atoms and the template lookup. It reads the peptide bond from that topology, so it agrees with the bonds the relaxation applies. An atom is observed if `_addAtomsToTopology()` did not add it, that is, if it is not in the new atoms. A new O qualifies only if `hasCarbonylFrame()` finds that its residue template bonds the carbon named C to both the oxygen named O and the carbon named CA. A registered template without bonds therefore keeps the template position for every O. The function then requires observed C and CA in the same residue and exactly one inter-residue N bonded to C, and that N observed. It places O `carbonylLength` (the soft.xml C–O length, 0.1229 nm) from C, opposite the sum of the unit vectors from C to CA and to N. It keeps the template position when:

- the next N is new, as when a residue is inserted after C or the N itself is missing;
- C–N is longer than 0.2 nm, since `createStandardBonds()` also bonds observed residues across an unresolved gap;
- CA, C and N are collinear or coincide.

The initialized coordinate goes through the existing relaxation. The second `_addAtomsToTopology(False, False)` call needs no change, because the minimized positions overwrite its new atoms.

## Verification

```sh
mise run setup
OPENMM_CPU_THREADS=2 uv run --no-project --python .venv python -m pytest -q pdbfixer/tests/test_carbonyl.py
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

The offline fixture contains the heavy atoms of 1CLL chain A Thr26 and Ile27. [1CLL crystal structure](https://www.rcsb.org/structure/1CLL) The two `rebuilds_backbone_oxygen` cases rebuild Thr26 O through `addMissingAtoms()`, with sequential numbers and with an insertion code. They check the O error against a 0.15 Å tolerance, the C–O length, both peptide angles at C and exact preservation of supplied coordinates. The six `keeps_template_oxygen` cases check that `placeCarbonylOxygens()` leaves every template position unchanged when the chain ends at Thr26, Ile27 N is missing, Ile27 N is across a gap, CA–C–N is collinear, a Gly is inserted, or a registered modified threonine names its hydroxyl O and its backbone oxygen O1. Further tests check `hasCarbonylFrame()` on those templates and `carbonylLength` against soft.xml.

To reproduce the baseline behavior, disable the placement. The two `rebuilds_backbone_oxygen` cases then fail, with an O error of 1.890 Å on `600f491` with OpenMM 8.6.1 Reference.

```sh
OPENMM_CPU_THREADS=2 uv run --no-project --python .venv python -c "
import sys, pytest
from pdbfixer import _carbonyl
_carbonyl.placeCarbonylOxygens = lambda *args: None
sys.exit(pytest.main(['-q', 'pdbfixer/tests/test_carbonyl.py', '-k', 'rebuilds_backbone_oxygen']))"
```

Removing the observed-N, distance or plane check fails the `insertGlycine`, `moveNitrogenAcrossGap` or `makeNitrogenCollinear` case respectively. Removing the template check fails `nameHydroxylO`, because the hydroxyl moves into the peptide plane.

### Cumulative regression benchmark

The benchmark reproduces the issue's 1CLL chain A residues 5–72 repair offline, withholding one carbonyl O at a time. Six calmodulin sites include Gly, Pro and the residue preceding Pro. Two insulin and two villin sites extend the same check to other structures. From the checkout containing the cases, run `mise run benchmark 600f491` for the parent and `mise run benchmark` for the fix. Both runs used OpenMM 8.6.1 on the Reference platform with one thread and seed 42. [Cases](../benchmarks/test_carbonyl_oxygen.py) · [Original reproduction](https://github.com/ad-atomica/atomica-pdbfixer/issues/26)

| Revision | Thr26 O error | C–O length | Cα–C–O | Ile27 N–C–O | Supplied coordinates preserved | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Parent `600f491` | 2.579 Å | 1.403 Å | 31.4° | 81.0° | 524/524 | Fail |
| Fix | 0.052 Å | 1.229 Å | 123.8° | 123.8° | 524/524 | Pass |

For each site, the benchmark measures errors from its deposited O position, C–O length and both peptide angles. Smaller is better for all four. The references are the errors measured with the fix, and each limit adds 0.001 Å for positions and lengths or 0.1° for angles. For Thr26, the O position limit is 0.053 Å and all 524 supplied coordinates must be preserved exactly.

All ten fixed oxygen errors were 0.015–0.121 Å, and every supplied coordinate was preserved. Insulin Cys6 had a smaller O position error on the parent (0.018 Å) than on the fix (0.051 Å). Its parent also had smaller bond length and angle errors, so it passes on both revisions.

The benchmark passed 1/10 cases on `600f491` and 10/10 with the fix. The full benchmark passed all 115 cases with the fix. [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
