"""Offline inputs and atom identities shared by the historical repair cases."""

from pathlib import Path

import numpy as np
from openmm import Platform, app, unit

from pdbfixer import PDBFixer

BENCH_DATA = Path(__file__).parent / "data"
TEST_DATA = BENCH_DATA.parents[1] / "pdbfixer" / "tests" / "data"


def load(name):
    path = BENCH_DATA / name
    if not path.exists():
        path = TEST_DATA / name
    return PDBFixer(
        filename=str(path), platform=Platform.getPlatformByName("Reference")
    )


def delete(fixer, items):
    model = app.Modeller(fixer.topology, fixer.positions)
    model.delete(items)
    fixer.topology, fixer.positions = model.topology, model.positions


def prepare(fixer, gaps):
    fixer.missingResidues = gaps
    fixer.findMissingAtoms()
    fixer.missingTerminals = {}


def key(atom):
    residue = atom.residue
    return (
        residue.chain.id,
        residue.id,
        residue.insertionCode,
        residue.name,
        atom.name,
    )


def positions(atoms, xyz):
    xyz = np.asarray(xyz.value_in_unit(unit.nanometer))
    assert np.isfinite(xyz).all()
    return {key(atom): xyz[atom.index] for atom in atoms}


def atom_positions(fixer):
    return positions(fixer.topology.atoms(), fixer.positions)
