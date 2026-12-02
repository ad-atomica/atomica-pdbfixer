import io
from functools import partial
from pathlib import Path

import numpy as np
import pytest
from openmm import LocalEnergyMinimizer, Platform, app, unit

import pdbfixer
from pdbfixer._links import linkBondLength

# SEQRES starts two residues before the first resolved residue (ALA 1), so the
# residues built at the N terminus should be numbered -1 and 0.
PDB = """\
SEQRES   1 A    5  MET GLY ALA VAL GLU
ATOM      1  N   ALA A   1      -1.200   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       1.200   0.400   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.400   1.600   0.000  1.00 20.00           O
ATOM      5  N   VAL A   2       2.600   0.000   0.000  1.00 20.00           N
ATOM      6  CA  VAL A   2       3.800   0.000   0.000  1.00 20.00           C
ATOM      7  C   VAL A   2       5.000   0.400   0.000  1.00 20.00           C
ATOM      8  O   VAL A   2       5.200   1.600   0.000  1.00 20.00           O
ATOM      9  N   GLU A   3       6.400   0.000   0.000  1.00 20.00           N
ATOM     10  CA  GLU A   3       7.600   0.000   0.000  1.00 20.00           C
ATOM     11  C   GLU A   3       8.800   0.400   0.000  1.00 20.00           C
ATOM     12  O   GLU A   3       9.000   1.600   0.000  1.00 20.00           O
TER      13      GLU A   3
END
"""


def test_negative_residue_ids():
    fixer = pdbfixer.PDBFixer(pdbfile=io.StringIO(PDB))
    fixer.findMissingResidues()
    assert fixer.missingResidues == {(0, 0): ["MET", "GLY"]}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=0)
    ids = [residue.id for residue in fixer.topology.residues()]
    assert ids == ["-1", "0", "1", "2", "3"]


# Backbone atoms of one ALA. Rotating it 180 degrees about z puts N on the +x side, opposite the N-terminal fallback direction.
ALA_ATOMS = [
    ("N", -1.2, 0.0),
    ("CA", 0.0, 0.0),
    ("C", 1.2, 0.4),
    ("O", 1.4, 1.6),
    ("CB", 0.0, -1.5),
]


def _pdbLine(serial, name, residueId, x, y):
    return (
        f"ATOM  {serial:5}  {name:<3} ALA A{residueId:4}    "
        f"{x:8.3f}{y:8.3f}{0:8.3f}  1.00 20.00           {name[0]}"
    )


def _parseFixer(pdb):
    return pdbfixer.PDBFixer(
        pdbfile=io.StringIO(pdb), platform=Platform.getPlatformByName("Reference")
    )


def _fixerWithObservedResidues(sequence, residues):
    """Build a fixer for chain A whose SEQRES is sequence and whose observed ALA residues are (id, x offset in angstroms, rotated)."""
    lines = [f"SEQRES   1 A{len(sequence.split()):5}  {sequence}"]
    for residueId, xOffset, rotated in residues:
        sign = -1 if rotated else 1
        for name, x, y in ALA_ATOMS:
            lines.append(
                _pdbLine(len(lines), name, residueId, sign * x + xOffset, sign * y)
            )
    fixer = _parseFixer("\n".join(lines + ["END", ""]))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    return fixer


def _assertPeptideBonds(fixer, residueNames):
    residues = list(fixer.topology.residues())
    assert [residue.name for residue in residues] == residueNames
    assert [residue.id for residue in residues] == [
        str(i) for i in range(1, len(residueNames) + 1)
    ]
    positions = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    bonds = {frozenset((_atomKey(a), _atomKey(b))) for a, b in fixer.topology.bonds()}
    for i in range(1, len(residueNames)):
        carbon, nitrogen = ("A", str(i), "C"), ("A", str(i + 1), "N")
        assert frozenset((carbon, nitrogen)) in bonds
        distance = np.linalg.norm(positions[carbon] - positions[nitrogen])
        assert distance == pytest.approx(linkBondLength, abs=0.02)


# Bound iterations so a test fails promptly if placement produces NaNs.
_boundedMinimize = partial(LocalEnergyMinimizer.minimize, maxIterations=1000)

TERMINAL_CASES = pytest.mark.parametrize(
    ("sequence", "observedId"),
    [
        ("ALA ALA", 1),
        ("GLY ALA", 2),
        ("GLY GLY ALA ALA ALA", 3),
    ],
    ids=["c-terminal", "n-terminal", "multiple-at-both-ends"],
)
ORIENTATIONS = pytest.mark.parametrize(
    "rotated", [False, True], ids=["aligned", "rotated"]
)


@TERMINAL_CASES
@ORIENTATIONS
def test_adds_terminal_residues_to_single_residue_structure(
    sequence, observedId, rotated
):
    fixer = _fixerWithObservedResidues(sequence, [(observedId, 0.0, rotated)])
    fixer.addMissingAtoms(seed=1, minimizer=_boundedMinimize)
    _assertPeptideBonds(fixer, sequence.split())


@TERMINAL_CASES
@ORIENTATIONS
def test_places_single_residue_termini_on_opposite_sides(sequence, observedId, rotated):
    fixer = _fixerWithObservedResidues(sequence, [(observedId, 0.0, rotated)])
    topology, positions, _, _ = fixer._addAtomsToTopology(False, False)

    def centerX(residue):
        return np.mean(
            [
                positions[atom.index].value_in_unit(unit.nanometer)[0]
                for atom in residue.atoms()
            ]
        )

    residues = list(topology.residues())
    observedX = centerX(residues[observedId - 1])
    # Without a neighboring residue, N-terminal residues go toward -x and C-terminal residues toward +x.
    assert all(centerX(residue) < observedX for residue in residues[: observedId - 1])
    assert all(centerX(residue) > observedX for residue in residues[observedId:])


def test_adds_residue_between_the_only_two_observed_residues():
    # The flanking centers are symmetric about the gap midpoint, so their contributions cancel exactly.
    fixer = _fixerWithObservedResidues(
        "ALA ALA ALA", [(1, -3.0, False), (3, 3.0, False)]
    )
    fixer.addMissingAtoms(seed=1, minimizer=_boundedMinimize)
    _assertPeptideBonds(fixer, ["ALA", "ALA", "ALA"])


DATA = Path(__file__).parent / "data"


def _loadFixer(filename):
    return pdbfixer.PDBFixer(
        filename=(DATA / filename).as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )


def _atomKey(atom):
    return atom.residue.chain.id, atom.residue.id, atom.name


def _positionsByAtom(atoms, positions):
    return {
        _atomKey(atom): positions[atom.index].value_in_unit(unit.nanometer)
        for atom in atoms
    }


def _repairChainFragment(filename):
    fixer = _loadFixer(filename)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    # The fragments end at cuts through intact peptides. Repair only the missing side-chain atom.
    fixer.missingTerminals.clear()
    fixer.addMissingAtoms(seed=1)
    bonds = {frozenset((_atomKey(a), _atomKey(b))) for a, b in fixer.topology.bonds()}
    return _positionsByAtom(fixer.topology.atoms(), fixer.positions), bonds


def test_copies_minimized_positions_to_the_corresponding_rebuilt_atoms():
    fixer = _loadFixer("mixed-chain-gaps.pdb")
    fixer.findMissingResidues()
    fixer.findMissingAtoms()

    original = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    _, placedPositions, placedAtoms, _ = fixer._addAtomsToTopology(False, False)
    placed = _positionsByAtom(placedAtoms, placedPositions)
    _, _, relaxedAtoms, _ = fixer._addAtomsToTopology(True, True)
    minimized = {}

    def captureMinimum(context):
        LocalEnergyMinimizer.minimize(context)
        positions = context.getState(getPositions=True).getPositions()
        minimized.update(_positionsByAtom(relaxedAtoms, positions))

    fixer.addMissingAtoms(seed=1, minimizer=captureMinimum)

    returned = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    assert returned.keys() == original.keys() | placed.keys()
    # Chain A precedes chain B and has no templated observed residue.
    assert {chain for chain, _, _ in placed} == {"A", "B"}
    assert minimized.keys() == placed.keys()
    for key, position in minimized.items():
        np.testing.assert_array_equal(returned[key], position, err_msg=str(key))
    for key, position in original.items():
        np.testing.assert_array_equal(returned[key], position, err_msg=str(key))


def test_adds_residue_inserted_into_a_chain_without_templated_residues():
    fixer = _loadFixer("mixed-chain-gaps.pdb")
    fixer.findMissingResidues()
    # Fill only chain A's gap, so no chain with a templated observed residue gains atoms.
    chainA = next(chain.index for chain in fixer.topology.chains() if chain.id == "A")
    fixer.missingResidues = {
        key: names for key, names in fixer.missingResidues.items() if key[0] == chainA
    }
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=1)
    residues = [
        (residue.name, residue.id)
        for residue in fixer.topology.residues()
        if residue.chain.id == "A"
    ]
    assert residues == [("MSE", "1"), ("ALA", "2")]


def test_relaxation_omits_a_chain_with_an_empty_insertion():
    fixer = _loadFixer("mixed-chain-gaps.pdb")
    fixer.findMissingResidues()
    # An empty list inserts nothing, so chain A still has no templated residue.
    chainA = next(chain.index for chain in fixer.topology.chains() if chain.id == "A")
    fixer.missingResidues = {
        key: [] if key[0] == chainA else names
        for key, names in fixer.missingResidues.items()
    }
    fixer.findMissingAtoms()
    relaxedTopology, _, _, _ = fixer._addAtomsToTopology(True, True)
    assert [chain.id for chain in relaxedTopology.chains()] == ["B"]


def test_bonds_inserted_residue_to_its_untemplated_neighbor():
    fixer = _loadFixer("mixed-chain-gaps.pdb")
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=1)
    positions = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    distance = np.linalg.norm(positions["A", "1", "C"] - positions["A", "2", "N"])
    assert distance == pytest.approx(linkBondLength, abs=0.01)


GLY_BEFORE_MSE = (DATA / "gly-before-mse.pdb").read_text()
MSE_RECORDS = "".join(
    line
    for line in GLY_BEFORE_MSE.splitlines(True)
    if line.startswith(("HETATM", "CONECT"))
)


def _linksBetween(topology, residue1, residue2):
    """Return (name in residue1, name in residue2) for each bond between residues given as (chain id, residue id)."""
    links = []
    for atom1, atom2 in topology.bonds():
        for a1, a2 in ((atom1, atom2), (atom2, atom1)):
            if _atomKey(a1)[:2] == residue1 and _atomKey(a2)[:2] == residue2:
                links.append((a1.name, a2.name))
    return links


def test_bonds_residue_inserted_before_nonstandard_amino_acid():
    fixer = _parseFixer(GLY_BEFORE_MSE)
    fixer.findMissingResidues()
    assert fixer.missingResidues == {(0, 0): ["GLY"]}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=1, minimizer=_boundedMinimize)

    assert _linksBetween(fixer.topology, ("A", "1"), ("A", "2")) == [("C", "N")]
    positions = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    distance = np.linalg.norm(positions["A", "1", "C"] - positions["A", "2", "N"])
    assert distance == pytest.approx(linkBondLength, abs=0.01)


def test_does_not_bond_observed_residues_across_an_empty_insertion():
    # Serials start at 9 so they do not clash with the MSE CONECT records.
    ala = [_pdbLine(9 + i, name, 1, x, y) for i, (name, x, y) in enumerate(ALA_ATOMS)]
    fixer = _parseFixer(
        "\n".join(["SEQRES   1 A    2  ALA MSE", *ala, MSE_RECORDS + "END", ""])
    )
    fixer.missingResidues = {(0, 1): []}
    fixer.findMissingAtoms()
    topology, _, _, _ = fixer._addAtomsToTopology(False, False)
    assert _linksBetween(topology, ("A", "1"), ("A", "2")) == []


def test_does_not_bond_inserted_residue_to_a_nonstandard_residue_without_ca():
    fixer = _parseFixer(GLY_BEFORE_MSE.replace(" CA  MSE", " CX  MSE"))
    fixer.findMissingResidues()
    assert fixer.missingResidues == {(0, 0): ["GLY"]}
    fixer.findMissingAtoms()
    topology, _, _, _ = fixer._addAtomsToTopology(False, False)
    assert _linksBetween(topology, ("A", "1"), ("A", "2")) == []


def test_bonds_residue_to_an_inserted_nonstandard_residue():
    fixer = _fixerWithObservedResidues(
        "ALA XSE ALA", [(1, 0.0, False), (3, 7.6, False)]
    )
    assert fixer.missingResidues == {(0, 1): ["XSE"]}
    # XSE is MSE renamed so that findMissingResidues() does not substitute MET.
    template = app.PDBFile(io.StringIO(MSE_RECORDS.replace("MSE", "XSE") + "END\n"))
    fixer.registerTemplate(template.topology, template.positions)
    topology, _, _, _ = fixer._addAtomsToTopology(False, False)
    assert _linksBetween(topology, ("A", "1"), ("A", "2")) == [("C", "N")]
    assert _linksBetween(topology, ("A", "2"), ("A", "3")) == [("C", "N")]


def test_rebuilds_a_disulfide_to_a_chain_with_no_missing_atoms():
    # Relaxing only chains that gain atoms would omit the partner sulfur from the relaxed system.
    positions, bonds = _repairChainFragment("4ins-disulfide.pdb")
    partner = ("A", "7", "SG")
    rebuilt = ("B", "7", "SG")
    assert frozenset((partner, rebuilt)) in bonds
    distance = np.linalg.norm(positions[partner] - positions[rebuilt])
    assert distance == pytest.approx(0.20, abs=0.02)


def test_relaxes_a_rebuilt_carbon_in_a_sugar_linked_asparagine():
    # Relaxing every chain would give the sugar-linked ASN extra_* types, which are massless, so CG would not move.
    positions, bonds = _repairChainFragment("1f88-glycosylated-asn.pdb")
    assert frozenset((("A", "15", "ND2"), ("C", "1", "C1"))) in bonds
    # Position of the omitted CG in deposited 1F88, in nm.
    deposited = [3.8407, 0.2253, -2.7128]
    assert np.linalg.norm(positions["A", "15", "CG"] - deposited) < 0.03
