# Give links to residues without a soft.xml template a bond term

## Intent

`addMissingAtoms()` relaxes new heavy atoms with the soft force field in
`soft.xml`. `_createForceField()` gives the atoms of residues that
`soft.xml` has no template for `extra_*` atom types with an empty class.
`soft.xml` assigns bond parameters by class, so a bond between such a
residue and its neighbor got no bond term. The `<Script>` in `soft.xml`
excludes bonded pairs from repulsion, so no force acted on that pair at all,
and a residue rebuilt next to it stayed detached. In the regression below,
the A:MSE1 C to A:ALA2 N distance finished at 0.635, 0.523, and 0.241 nm for
seeds 1–3. A peptide bond is about 0.1335 nm.

During relaxation, every bond between two residues that involves a new atom
and has no bond term now gets one `soft.xml` C–N peptide term: 0.1335 nm
and 10000 kJ/mol/nm². Every such link gets this length, even a nucleotide
O3′–P link whose usual length is about 0.161 nm. New atoms can start at an
arbitrary distance across a link, so an approximate term is better than
none. `addLinkBondTerms()` collects the links in a set, so a link the
topology lists twice would still get one term. The relaxation topology lists
an observed MSE C to ALA N bond twice, for example, as a standard bond and a
copied heterogen bond.

No other bond needs a term. Existing atoms are massless, and
`_createForceField()` gives `extra_*` types zero mass, so every atom of a
residue without a `soft.xml` template stays fixed, including a rebuilt one.
A term between two existing atoms or within such a residue would move
nothing. `addLinkBondTerms()` still skips links without a new atom and
bonds within a residue, so it does not depend on how those masses are
assigned. Issue #9 proposed a term for every bond that involves a new atom;
this fix departs from it only by skipping bonds within a residue. If a later
change gave `extra_*` atoms mass, a C–N length within a residue would
distort bonds such as the 0.195 nm Se–C bond in MSE.

A residue inserted directly before such a residue has no bond to it in the
topology, so this term cannot hold that link. Issue #14 tracks it.

## References

The fork baseline is `62ada07`, which includes the per-call minimizer from
PR #10. Upstream `master` at `ef67825` adds no bond terms after
`createSystem()` and has the same gap. Issue #9 depends on this fix, because
relaxing its chains without the term leaves the inserted residue detached.
[Fork issue #13](https://github.com/ad-atomica/atomica-pdbfixer/issues/13) · [Fork issue #9](https://github.com/ad-atomica/atomica-pdbfixer/issues/9) · [Fork issue #14](https://github.com/ad-atomica/atomica-pdbfixer/issues/14) · [Upstream commit ef67825](https://github.com/openmm/pdbfixer/commit/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `fix: give links to residues without a soft.xml template a bond term` | Added `pdbfixer/_links.py`, whose `addLinkBondTerms()` runs after `createSystem()` in `addMissingAtoms()` and adds one C–N term to each bond between residues that involves a new atom and has none. Added three regressions in `pdbfixer/tests/test_links.py` and this report. | Nothing held a link to a residue without a `soft.xml` template during relaxation, so a residue rebuilt next to it stayed detached. |

## Reapplying after an upstream update

1. Run the regressions below against the updated `addMissingAtoms()`. If
   they pass, upstream already provides the behavior.
2. If the first fails, call
   `_links.addLinkBondTerms(system, newTopology, newAtoms)` after
   `createSystem()` on the soft force field, before creating the context.
   If upstream instead gives the `extra_*` types a class that `soft.xml`
   parameterizes, check that the MSE1 C to ALA2 N bond gets exactly one
   term and drop the call and module.
3. The added term needs no new exclusions. The `<Script>` in `soft.xml`
   already excludes bonded and 1–3 pairs from the soft repulsion, using the
   topology's bonds.

## Verification

The regressions are in `pdbfixer/tests/test_links.py`. The first uses
`pdbfixer/tests/data/mixed-chain-gaps.pdb` on the Reference platform with
seed 1. It registers an MSE template copied from the fixture and deletes its
CE, so MSE gains a rebuilt atom. Before the issue #9 fix, the template was
also what made chain A part of the relaxation. Through the `minimizer`
argument, it checks that no atom pair has two terms, that the MSE1 C to ALA2
N term has the C–N parameters, and that the rebuilt Se–CE bond gets no term.
The second calls `addLinkBondTerms()` on a two-atom topology with one link.
It checks that the link gets a term when it involves a new atom and none
otherwise. The third checks that the term's constants match the C–N bond in
`soft.xml`.

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_links.py
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

On the baseline, the first regression fails because the relaxed system has
no term for the MSE1 C to ALA2 N bond, and that distance finishes at
0.635 nm. With the change, the regressions pass and the distance finishes at
0.135, 0.136, and 0.134 nm for seeds 1–3. Removing any of the three
conditions in `addLinkBondTerms()` fails a regression, though only removing
the check for an existing term changes the relaxed coordinates. The other
two checks guard against the mass assumptions described above.

### Cumulative regression benchmark

The benchmark measures the bonded atoms in the repaired structure. On the single ALA insertion the MSE C–ALA N distance changed from 0.4479 to 0.1323 nm against a target of 0.1335 nm. Cases with retained or withheld atoms use their input bond length as the target. Any force parameters that yield equally good or better bond geometry can pass.

The benchmark passed 6/10 cases on `62ada07` and 10/10 on `17aea73`. [Cases](../benchmarks/test_links.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
