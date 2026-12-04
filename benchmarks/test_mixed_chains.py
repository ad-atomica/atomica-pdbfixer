from itertools import pairwise

import numpy as np
import pytest
from openmm import LocalEnergyMinimizer, unit

from benchmarks.quality import check_error
from benchmarks.repair_inputs import (
    PEPTIDE_BOND_LENGTH,
    assert_preserved,
    atom_positions,
    delete_atoms,
    flanking_gaps,
    load,
    positions,
    prepare,
    repair_preserving_coordinates,
)


@pytest.mark.parametrize(
    ("extra", "gap", "mask"),
    [
        ("ALA", "ALA VAL", ""),
        ("GLY", "VAL", ""),
        ("SER THR", "GLY", ""),
        ("ALA", "", "CB"),
        ("GLY", "", "O"),
        ("VAL", "", "O CB"),
        ("ALA", "GLY", "O"),
        ("", "ALA VAL", ""),
        ("", "", "CB"),
        ("GLY ALA", "ALA", "O CB"),
    ],
    ids=[
        "reported",
        "small-gap",
        "long-omitted-gap",
        "side-chain-only",
        "backbone-only",
        "two-atoms",
        "gap-plus-backbone",
        "empty-omitted-gap",
        "spectator-chain",
        "both-chains-multiple",
    ],
)
def test_copy_minimum(extra, gap, mask, monkeypatch):
    """Issue #7. Compare atoms by identity across both topologies and the actual last minimum."""
    fixer = load("mixed-chain-gaps.pdb")
    delete_atoms(fixer, "ALA", mask.split())
    prepare(fixer, {(0, 1): extra.split(), (1, 1): gap.split()} if extra or gap else {})
    supplied = atom_positions(fixer)
    _, placed_xyz, placed, _ = fixer._addAtomsToTopology(False, False)
    expected = positions(placed, placed_xyz)
    _, _, relaxed, _ = fixer._addAtomsToTopology(True, True)
    minimum = {}
    native = LocalEnergyMinimizer.minimize

    def capture(context):
        native(context)
        minimum.update(
            positions(relaxed, context.getState(getPositions=True).getPositions())
        )

    # Every revision minimizes through LocalEnergyMinimizer.minimize by default,
    # including those that predate the minimizer callback.
    monkeypatch.setattr(LocalEnergyMinimizer, "minimize", capture)
    fixer.addMissingAtoms(seed=1)
    assert len(minimum) == len(relaxed) > 0
    expected.update(minimum)
    returned = atom_positions(fixer)
    assert returned.keys() == supplied.keys() | expected.keys()
    assert_preserved(supplied, returned)
    # Compare each new atom to its source within this repair. Its location may
    # change between revisions as placement and minimization improve.
    wrong = sum(
        not np.allclose(returned[k], v, atol=1e-7, rtol=0) for k, v in expected.items()
    )
    print(
        f"{wrong}/{len(returned)} coordinate mismatches; {len(minimum)} atoms minimized"
    )
    assert wrong == 0


def assert_peptide_bonds(topology, residues):
    bonds = {frozenset(bond) for bond in topology.bonds()}
    for left, right in pairwise(residues):
        carbon = next(a for a in left.atoms() if a.name == "C")
        nitrogen = next(a for a in right.atoms() if a.name == "N")
        assert frozenset((carbon, nitrogen)) in bonds, (
            f"Missing peptide bond: {carbon} to {nitrogen}"
        )


@pytest.mark.parametrize(
    ("prefix", "suffix", "other_gap", "link_error"),
    [
        ("", "ALA", False, 0.0012),
        ("", "GLY", True, 0.0027),
        ("GLY", "", False, None),
        ("SER", "", True, None),
        ("", "VAL GLY", False, 0.0057),
        ("GLY ALA", "", False, None),
        ("GLY", "ALA", True, 0.0024),
        ("", "", True, None),
    ],
    ids=[
        "only-chain-gaining-atoms",
        "two-chains",
        "N-terminal",
        "N-terminal-with-other-gap",
        "two-at-C",
        "two-at-N",
        "both-termini",
        "empty-insertion",
    ],
)
def test_chain_relaxation(prefix, suffix, other_gap, link_error):
    """Issue #9. Return the requested insertion on each chain and verify the peptide links."""
    fixer = load("mixed-chain-gaps.pdb")
    # Without residues to insert, keep an empty gap after the observed MSE.
    gaps = flanking_gaps(prefix.split(), suffix.split()) or {(0, 1): []}
    if other_gap:
        gaps[1, 1] = ["ALA", "VAL"]
    prepare(fixer, gaps)
    expected = prefix.split() + ["MSE"] + suffix.split()
    supplied = atom_positions(fixer)
    fixer.addMissingAtoms(seed=1)
    chain_a = [r for r in fixer.topology.residues() if r.chain.id == "A"]
    final_a = [r.name for r in chain_a]
    print(f"Chain A residues: returned {final_a}, expected {expected}")
    assert final_a == expected
    assert_peptide_bonds(fixer.topology, chain_a)
    if other_gap:
        chain_b = [r for r in fixer.topology.residues() if r.chain.id == "B"]
        returned = [(r.id, r.name) for r in chain_b]
        expected_b = [
            ("1", "ACE"),
            ("2", "ALA"),
            ("3", "VAL"),
            ("4", "ALA"),
            ("5", "NME"),
        ]
        assert returned == expected_b, f"Chain B residues: {returned}"
        assert_peptide_bonds(fixer.topology, chain_b)
    xyz = atom_positions(fixer)
    assert_preserved(supplied, xyz)
    if link_error is not None:
        carbon = next(
            v
            for k, v in xyz.items()
            if (k.chain, k.residue, k.atom) == ("A", "MSE", "C")
        )
        nitrogen = next(
            v for k, v in xyz.items() if (k.chain, k.resid, k.atom) == ("A", "2", "N")
        )
        distance = np.linalg.norm(carbon - nitrogen)
        print(f"MSE C–inserted N distance {distance:.4f} nm")
        check_error(
            "MSE C–inserted N (nm)",
            abs(distance - PEPTIDE_BOND_LENGTH),
            link_error,
            0.0001,
        )


def _relaxed_partners(fixture):
    fixer = load(fixture)
    prepare(fixer, {})
    repair_preserving_coordinates(fixer, seed=1)

    def identity(a):
        return a.residue.chain.id, a.residue.id, a.name

    bonds = {frozenset((identity(a), identity(b))) for a, b in fixer.topology.bonds()}
    xyz = {
        identity(a): np.asarray(fixer.positions[a.index].value_in_unit(unit.nanometer))
        for a in fixer.topology.atoms()
    }
    return bonds, xyz


def test_chain_relaxation_disulfide():
    """Keep chain A, which gains no atoms, as the disulfide partner of rebuilt B7 SG."""
    bonds, xyz = _relaxed_partners("4ins-disulfide.pdb")
    site, partner = ("B", "7", "SG"), ("A", "7", "SG")
    assert frozenset((site, partner)) in bonds
    distance = np.linalg.norm(xyz[site] - xyz[partner])
    print(f"4ins-disulfide.pdb S–S distance {distance:.4f} nm")
    check_error("S–S distance (nm)", abs(distance - 0.2038), 0.00015544, 0.0001)


# Deposited 1F88 A:ASN15 CG coordinate, omitted in the checked-in fragment.
DEPOSITED_1F88_ASN15_CG = np.array([3.8407, 0.2253, -2.7128])  # nm


def test_chain_relaxation_glycosylation():
    """Keep the glycan bonded to the rebuilt Asn15 during relaxation."""
    bonds, xyz = _relaxed_partners("1f88-glycosylated-asn.pdb")
    assert frozenset((("A", "15", "ND2"), ("C", "1", "C1"))) in bonds
    error = np.linalg.norm(xyz["A", "15", "CG"] - DEPOSITED_1F88_ASN15_CG)
    print(f"1f88-glycosylated-asn.pdb CG error {error:.4f} nm")
    check_error("CG position (nm)", error, 0.0019, 0.0001)
