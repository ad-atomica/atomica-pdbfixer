import io
from pathlib import Path

import numpy as np
from openmm import LocalEnergyMinimizer, Platform, unit

import pdbfixer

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


def test_copies_minimized_positions_to_the_corresponding_rebuilt_atoms(monkeypatch):
    fixer = pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "mixed-chain-gaps.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )
    fixer.findMissingResidues()
    fixer.findMissingAtoms()

    def positionsByAtom(atoms, positions):
        return {
            (atom.residue.chain.id, atom.residue.id, atom.name): positions[
                atom.index
            ].value_in_unit(unit.nanometer)
            for atom in atoms
        }

    original = positionsByAtom(fixer.topology.atoms(), fixer.positions)
    _, placedPositions, placedAtoms, _ = fixer._addAtomsToTopology(False, False)
    placed = positionsByAtom(placedAtoms, placedPositions)
    _, _, relaxedAtoms, _ = fixer._addAtomsToTopology(True, True)
    minimized = {}
    minimize = LocalEnergyMinimizer.minimize

    def captureMinimum(context, *args, **kwargs):
        minimize(context, *args, **kwargs)
        positions = context.getState(getPositions=True).getPositions()
        minimized.update(positionsByAtom(relaxedAtoms, positions))

    monkeypatch.setattr(LocalEnergyMinimizer, "minimize", staticmethod(captureMinimum))
    fixer.addMissingAtoms(seed=1)

    returned = positionsByAtom(fixer.topology.atoms(), fixer.positions)
    assert returned.keys() == original.keys() | placed.keys()
    relaxed = minimized.keys()
    unrelaxed = placed.keys() - relaxed
    # Chain A precedes chain B but has no templated residue, so relaxation omits it.
    assert {chain for chain, _, _ in relaxed} == {"B"}
    assert {chain for chain, _, _ in unrelaxed} == {"A"}
    for key in relaxed:
        np.testing.assert_array_equal(returned[key], minimized[key], err_msg=str(key))
    for key in unrelaxed:
        np.testing.assert_array_equal(returned[key], placed[key], err_msg=str(key))
    for key, position in original.items():
        np.testing.assert_array_equal(returned[key], position, err_msg=str(key))
