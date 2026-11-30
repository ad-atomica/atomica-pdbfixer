# Give links to residues without a soft.xml template a bond term

## Intent

`addMissingAtoms()` relaxes new heavy atoms with the soft force field in
`soft.xml`. `_createForceField()` gives the atoms of residues that
`soft.xml` has no template for `extra_*` atom types with an empty class.
`soft.xml` assigns bond parameters by class, so a bond between such a
residue and its neighbor got no bond term. The `<Script>` in `soft.xml`
excludes bonded pairs from repulsion, so no force acted on that pair at all,
and a residue rebuilt next to it stayed detached. In a chain of an observed
GLY1, an observed MSE2, and a missing ALA3, with no user templates, the MSE2
C to ALA3 N distance finished at 0.340 nm for seeds 1–3. A peptide bond is
about 0.1335 nm.

During relaxation, every bond between two residues that involves a new atom
and has no bond term now gets one `soft.xml` C–N peptide term: 0.1335 nm
and 10000 kJ/mol/nm². Every such link gets this length, even a nucleotide
O3′–P link whose usual length is about 0.161 nm. New atoms can start at an
arbitrary distance across a link, so an approximate term is better than
none. Links between two existing atoms get no term. Existing atoms are
massless and stay fixed, so a term there would have no effect. The
relaxation topology lists some links twice. An observed MSE C to ALA N bond,
for example, gets both a standard bond and a copied heterogen bond. That link
joins two existing atoms and gets no term. `addLinkBondTerms()` collects the
links in a set, so a link listed twice would still get one term.

Bonds within a residue keep their current treatment. Issue #9 proposed a
term for every bond that involves a new atom. Bonds within a residue start
at their template lengths, and a generic length would distort them, such as
the 0.195 nm Se–C bond in MSE. Giving them a term at their placed length
would change how missing atoms in heterogens relax, which this fix does not
need.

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
| `fix: give links to residues without a soft.xml template a bond term` | Added `pdbfixer/_links.py`, whose `addLinkBondTerms()` runs after `createSystem()` in `addMissingAtoms()` and adds one C–N term to each bond between residues that involves a new atom and has none. Moved the PR #8 regression's fixture loading and atom keying into shared test helpers. Added three regressions and this report. | Nothing held a link to a residue without a `soft.xml` template during relaxation, so a residue rebuilt next to it stayed detached. |

## Reapplying after an upstream update

1. Run the regression below against the updated `addMissingAtoms()`. If it
   passes, upstream already provides the behavior.
2. If it fails, call `_links.addLinkBondTerms(system, newTopology, newAtoms)`
   after `createSystem()` on the soft force field, before creating the
   context. If upstream instead gives the `extra_*` types a class that
   `soft.xml` parameterizes, check that the MSE1 C to ALA2 N bond gets
   exactly one term and drop the call and module.
3. The added term needs no new exclusions. The `<Script>` in `soft.xml`
   already excludes bonded and 1–3 pairs from the soft repulsion, using the
   topology's bonds.

## Verification

The first regression uses `pdbfixer/tests/data/mixed-chain-gaps.pdb` on
the Reference platform with seed 1. It registers an MSE template copied from
the fixture and deletes its CE, so chain A has a templated observed residue
and is relaxed. Through the `minimizer` argument, it checks that no atom
pair has two terms, that the MSE1 C to ALA2 N term has the C–N parameters,
and that the rebuilt Se–CE bond gets no term. The second calls
`addLinkBondTerms()` on a two-atom topology with one link. It checks that
the link gets a term when it involves a new atom and none otherwise. The
third checks that the term's constants match the C–N bond in `soft.xml`.

```sh
mise run setup
OPENMM_CPU_THREADS=2 .venv/bin/python -m pytest -q \
    pdbfixer/tests/test_add_missing_residues.py -k "bond_term or peptide_term"
mise run check
OPENMM_CPU_THREADS=2 mise run test
```

On the baseline, the first regression fails because the relaxed system has
no term for the MSE1 C to ALA2 N bond, and that distance finishes at
0.635 nm.
With the change, the regressions pass and the distance finishes at
0.135 nm. In the GLY1–MSE2–ALA3 chain above, the link finishes at 0.133 nm
for seeds 1–3 instead of 0.340 nm. Removing any of the three conditions in
`addLinkBondTerms()` fails a regression. The conditions skip bonds within a
residue, bonds without a new atom, and pairs that already have a term.
