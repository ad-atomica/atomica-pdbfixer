"""Offline inputs and atom identities shared by the historical repair cases."""

from io import StringIO
from pathlib import Path
from typing import NamedTuple

import numpy as np
from openmm import LocalEnergyMinimizer, Platform, app, unit

from pdbfixer import PDBFixer

BENCH_DATA = Path(__file__).parent / "data"

# The C-N peptide bond length in soft.xml. The cases keep their own copy because
# revisions before the link-bond fix have no pdbfixer._links to import it from.
PEPTIDE_BOND_LENGTH = 0.1335  # nm


class AtomKey(NamedTuple):
    chain: str
    resid: str
    insertion: str
    residue: str
    atom: str


def load(name):
    return PDBFixer(
        filename=str(BENCH_DATA / name),
        platform=Platform.getPlatformByName("Reference"),
    )


def converted_fragment(first="THR", second="DIL", split=False):
    pdb = (
        (BENCH_DATA / "1cll-thr26-ile27.pdb")
        .read_text()
        .replace("THR", first)
        .replace("ILE", second)
    )
    if split:
        pdb = "\n".join(
            line[:21] + "B" + line[22:]
            if line.startswith("ATOM") and line[22:26].strip() == "27"
            else line
            for line in pdb.splitlines()
        )
    return PDBFixer(
        pdbfile=StringIO(pdb), platform=Platform.getPlatformByName("Reference")
    )


def named(residue):
    return {a.name: a for a in residue.atoms()}


def delete(fixer, items):
    model = app.Modeller(fixer.topology, fixer.positions)
    model.delete(items)
    fixer.topology, fixer.positions = model.topology, model.positions


def delete_atoms(fixer, residue, names):
    """Delete the named atoms from every residue with this name."""
    delete(
        fixer,
        [
            a
            for a in fixer.topology.atoms()
            if a.residue.name == residue and a.name in names
        ],
    )


def prepare(fixer, gaps):
    fixer.missingResidues = gaps
    fixer.findMissingAtoms()
    fixer.missingTerminals = {}


def flanking_gaps(prefix, suffix):
    """Insert residue names before and after the observed residues of chain 0."""
    gaps = {}
    if prefix:
        gaps[0, 0] = list(prefix)
    if suffix:
        gaps[0, 1] = list(suffix)
    return gaps


def bounded_minimizer(context):
    """Bound the real minimization if a regression places residues on top of each other."""
    LocalEnergyMinimizer.minimize(context, maxIterations=1000)


def key(atom):
    residue = atom.residue
    return AtomKey(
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


def assert_preserved(supplied, final):
    """Supplied coordinates are a correctness guarantee, so compare them exactly."""
    assert all(np.array_equal(final[k], v) for k, v in supplied.items())
