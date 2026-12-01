"""Check a single missing atom in bovine rhodopsin, using PDB entry 1F88.

Run with OpenMM and the PR #16 version of PDBFixer on the Python path:
    python check_linked_asparagine.py /path/to/1F88.pdb

The input is available at https://files.rcsb.org/download/1F88.pdb.
"""

import argparse

import numpy as np
import openmm as mm
from openmm import app, unit

from pdbfixer import PDBFixer


def is_target(atom):
    residue = atom.residue
    return (residue.chain.id, residue.id, residue.name, atom.name) == (
        "A",
        "15",
        "ASN",
        "CG",
    )


def compare(pdb_path, keep_all):
    fixer = PDBFixer(
        filename=pdb_path, platform=mm.Platform.getPlatformByName("Reference")
    )
    (observed,) = (atom for atom in fixer.topology.atoms() if is_target(atom))
    deposited_position = fixer.positions[observed.index]
    model = app.Modeller(fixer.topology, fixer.positions)
    model.delete([observed])
    fixer.topology, fixer.positions = model.topology, model.positions

    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    # Restrict the experiment to this repair while keeping all other observed atoms.
    fixer.missingAtoms = {
        residue: [atom for atom in missing if atom.name == "CG"]
        for residue, missing in fixer.missingAtoms.items()
        if (residue.chain.id, residue.id) == ("A", "15")
    }
    fixer.missingTerminals = {}
    build = fixer._addAtomsToTopology
    if keep_all:
        fixer._addAtomsToTopology = lambda heavyAtomsOnly, omitUnknownMolecules: build(
            heavyAtomsOnly, False
        )
    _, positions, rebuilt, _ = fixer._addAtomsToTopology(True, True)
    (atom,) = rebuilt
    assert is_target(atom)
    initial_position = positions[atom.index]

    def measure_then_minimize(context):
        system = context.getSystem()
        mass = system.getParticleMass(atom.index)
        bonds = next(
            f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce)
        )
        angles = next(
            f for f in system.getForces() if isinstance(f, mm.HarmonicAngleForce)
        )
        bond_terms = sum(
            atom.index in bonds.getBondParameters(i)[:2]
            for i in range(bonds.getNumBonds())
        )
        angle_terms = sum(
            atom.index in angles.getAngleParameters(i)[:3]
            for i in range(angles.getNumAngles())
        )
        print(f"  mass {mass}, {bond_terms} bond terms, {angle_terms} angle terms")
        mm.LocalEnergyMinimizer.minimize(context)

    fixer.addMissingAtoms(seed=1, minimizer=measure_then_minimize)
    (returned,) = (atom for atom in fixer.topology.atoms() if is_target(atom))
    final_position = fixer.positions[returned.index]
    for name, reference in [
        ("movement from initial placement", initial_position),
        ("distance from deposited position", deposited_position),
    ]:
        distance = np.linalg.norm(
            (final_position - reference).value_in_unit(unit.nanometer)
        )
        print(f"  {name} {distance:.6f} nm")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb_path")
    args = parser.parse_args()
    for label, keep_all in [("PR #16", False), ("Keep every chain", True)]:
        print(label)
        compare(args.pdb_path, keep_all)
