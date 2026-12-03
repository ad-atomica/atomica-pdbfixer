from collections import Counter

import pytest
from openmm import LocalEnergyMinimizer, app, unit

from benchmarks.quality import check_error
from benchmarks.repair_inputs import delete, load, prepare


def register_mse(fixer, name="MSE"):
    template = app.Modeller(fixer.topology, fixer.positions)
    template.delete([r for r in template.topology.residues() if r.name != "MSE"])
    next(template.topology.residues()).name = name
    fixer.registerTemplate(template.topology, template.positions)


@pytest.mark.parametrize(
    ("insert", "removed", "sites", "baseline_error"),
    [
        ("ALA", "", ("A1:C", "A2:N"), 0.0012),
        ("PRO", "", ("A1:C", "A2:N"), 0.0059),
        ("GLY", "C", ("A1:C", "A2:N"), 0.0013),
        ("SER", "CE", ("A1:C", "A2:N"), 0.0023),
        ("ALA GLY", "", ("A2:C", "A3:N"), 0.0006),
        ("", "CE", ("A1:SE", "A1:CE"), 0.0000),
        ("", "CG", ("A1:CG", "A1:SE"), 0.0000),
        ("GLY", "", ("A1:C", "A1:O"), 0.0000),
        ("ALA", "", ("B4:C", "B5:N"), 0.0000),
        ("GLY", "O", ("A1:C", "A1:O"), 0.0000),
    ],
    ids=[
        "incoming-N",
        "proline-N",
        "both-ends-new",
        "other-MSE-atom-rebuilt",
        "already-typed-new-link",
        "intra-MSE-CE",
        "intra-MSE-CG",
        "retained-intra-MSE",
        "already-typed-observed-link",
        "intra-MSE-O",
    ],
)
def test_link_geometry(insert, removed, sites, baseline_error):
    """Issue #13. Measure the repaired bond, including links without a force-field template."""
    fixer = load("mixed-chain-gaps.pdb")
    register_mse(fixer)

    def site_atoms():
        return {
            f"{a.residue.chain.id}{a.residue.id}:{a.name}": a
            for a in fixer.topology.atoms()
        }

    def length(a, b):
        return unit.norm(
            fixer.positions[a.index] - fixer.positions[b.index]
        ).value_in_unit(unit.nanometer)

    original = site_atoms()
    left, right = sites
    # Withheld and retained bonds have a known length in the input. For an
    # inserted peptide, use the C–N equilibrium distance in the soft force field.
    target = (
        length(original[left], original[right])
        if left in original and right in original
        else 0.1335
    )
    delete(
        fixer,
        [
            a
            for a in fixer.topology.atoms()
            if a.residue.name == "MSE" and a.name == removed
        ],
    )
    prepare(fixer, {(0, 1): insert.split()} if insert else {})
    fixer.addMissingAtoms(seed=1)
    repaired = site_atoms()
    a, b = repaired[left], repaired[right]
    assert frozenset((a, b)) in {frozenset(bond) for bond in fixer.topology.bonds()}
    distance = length(a, b)
    print(f"Bond {sites} length {distance:.4f} nm, target {target:.4f} nm")
    check_error("Bond length (nm)", abs(distance - target), baseline_error, 0.0001)


@pytest.mark.parametrize(
    ("prefix", "suffix", "removed", "expected"),
    [
        ("GLY", "", "", 1),
        ("PRO", "", "", 1),
        ("ALA GLY", "", "", 1),
        ("GLY", "SER", "", 2),
        ("", "ALA", "", 1),
        ("GLY", "", "CA", 0),
        ("GLY", "", "N", 0),
        ("", "ALA", "C", 0),
        ("", "XSE", "", 1),
        ("GLY XSE", "", "", 2),
    ],
    ids=[
        "reported",
        "proline",
        "multi-residue",
        "both-sides",
        "outgoing-standard",
        "missing-alpha-carbon",
        "missing-incoming-N",
        "missing-outgoing-C",
        "inserted-nonstandard",
        "two-nonstandard-neighbors",
    ],
)
def test_nonstandard_peptide_links(prefix, suffix, removed, expected):
    """Issue #14. Count the exact incoming/outgoing bonds at MSE and inserted XSE."""
    fixer = load("gly-before-mse.pdb")
    if "XSE" in prefix + suffix:
        register_mse(fixer, "XSE")
    delete(fixer, [a for a in fixer.topology.atoms() if a.name == removed])
    gaps = {}
    if prefix:
        gaps[0, 0] = prefix.split()
    if suffix:
        gaps[0, 1] = suffix.split()
    prepare(fixer, gaps)
    relaxed, _, _, _ = fixer._addAtomsToTopology(True, True)
    fixer.addMissingAtoms(
        seed=1,
        minimizer=lambda ctx: LocalEnergyMinimizer.minimize(ctx, maxIterations=1000),
    )
    for stage, top in (("Relaxation", relaxed), ("Output", fixer.topology)):
        residues = list(top.residues())
        assert [r.name for r in residues] == prefix.split() + ["MSE"] + suffix.split()
        pairs = Counter()
        for a, b in top.bonds():
            if a.residue == b.residue:
                continue
            left, right = sorted((a, b), key=lambda atom: atom.residue.index)
            if {left.residue.name, right.residue.name}.intersection({"MSE", "XSE"}):
                pairs[
                    (left.residue.index, right.residue.index, left.name, right.name)
                ] += 1
        print(f"{stage} peptide links: {dict(pairs)}")
        assert len(pairs) == expected
        assert all(
            j == i + 1 and (c, n) == ("C", "N") and count == 1
            for (i, j, c, n), count in pairs.items()
        )


def test_nonstandard_peptide_links_empty_observed_gap():
    """An empty gap cannot turn two supplied, unbonded residues into a peptide."""
    fixer = load("1cll-thr26-ile27.pdb")
    _, right = fixer.topology.residues()
    right.name = "XLE"  # No OpenMM standard bond definitions for the following residue.
    delete(
        fixer,
        [bond for bond in fixer.topology.bonds() if bond[0].residue != bond[1].residue],
    )
    prepare(fixer, {(0, 1): []})
    fixer.addMissingAtoms(seed=1)
    count = sum(a.residue != b.residue for a, b in fixer.topology.bonds())
    print(f"Inter-residue bonds across the empty gap: {count}")
    assert count == 0
