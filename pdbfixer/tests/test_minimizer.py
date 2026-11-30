from pathlib import Path

import numpy as np
import pytest
from openmm import LocalEnergyMinimizer, Platform, app, unit

import pdbfixer


def _dipeptide():
    return pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "alanine-dipeptide.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )


def _missingCB():
    """Rebuilding the alanine CB needs only the initial minimization."""
    fixer = _dipeptide()
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete(
        [
            atom
            for atom in modeller.topology.atoms()
            if atom.residue.name == "ALA" and atom.name == "CB"
        ]
    )
    fixer.topology = modeller.topology
    fixer.positions = modeller.positions
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    return fixer


def _missingResidue():
    """An alanine inserted after the acetyl cap still clashes, so recovery minimizes again."""
    fixer = _dipeptide()
    fixer.missingResidues = {(0, 1): ["ALA"]}
    fixer.findMissingAtoms()
    return fixer


def _positionsByAtom(atoms, positions):
    return {
        (atom.residue.index, atom.name): positions[atom.index].value_in_unit(
            unit.nanometer
        )
        for atom in atoms
    }


@pytest.mark.parametrize(
    "makeFixer",
    [
        pytest.param(_missingCB, id="placement"),
        pytest.param(_missingResidue, id="recovery"),
    ],
)
def test_omittedMinimizerUsesLocalEnergyMinimizer(makeFixer):
    default = makeFixer()
    default.addMissingAtoms(seed=1)
    explicit = makeFixer()
    explicit.addMissingAtoms(seed=1, minimizer=LocalEnergyMinimizer.minimize)
    np.testing.assert_array_equal(
        default.positions.value_in_unit(unit.nanometer),
        explicit.positions.value_in_unit(unit.nanometer),
    )


@pytest.mark.parametrize(
    "makeFixer, minimizations",
    [
        pytest.param(_missingCB, 1, id="placement"),
        pytest.param(_missingResidue, 2, id="recovery"),
    ],
)
def test_suppliedMinimizerRunsAtEachMinimization(makeFixer, minimizations, monkeypatch):
    fixer = makeFixer()
    _, _, relaxedAtoms, _ = fixer._addAtomsToTopology(True, True)
    minima = []
    nativeMinimize = LocalEnergyMinimizer.minimize

    def unexpectedNativeMinimize(context):
        pytest.fail("addMissingAtoms called the native minimizer directly")

    def minimizer(context):
        nativeMinimize(context)
        positions = context.getState(getPositions=True).getPositions()
        minima.append(_positionsByAtom(relaxedAtoms, positions))
        return object()  # The callback's return value is ignored.

    monkeypatch.setattr(LocalEnergyMinimizer, "minimize", unexpectedNativeMinimize)
    fixer.addMissingAtoms(seed=1, minimizer=minimizer)

    assert len(minima) == minimizations, (
        "a minimization bypassed the callback, or the fixture no longer reaches this path"
    )
    returned = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    for key, position in minima[-1].items():
        np.testing.assert_array_equal(returned[key], position, err_msg=str(key))


def test_suppliedMinimizerNotCalledWhenNoAtomsAreAdded():
    fixer = _dipeptide()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    calls = []
    fixer.addMissingAtoms(minimizer=calls.append)
    assert calls == []
