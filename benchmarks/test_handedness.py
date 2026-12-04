import numpy as np
import pytest
from openmm import Vec3, unit

from benchmarks.repair_inputs import (
    assert_preserved,
    atom_positions,
    delete,
    load,
    prepare,
    repair_preserving_coordinates,
)


def signed_volume(residue, xyz):
    """Dimensionless triple product of unit vectors about Cα."""
    xyz = np.asarray(xyz.value_in_unit(unit.nanometer))
    atoms = {atom.name: xyz[atom.index] for atom in residue.atoms()}
    vectors = np.array([atoms[name] - atoms["CA"] for name in ("N", "C", "CB")])
    return np.linalg.det(vectors / np.linalg.norm(vectors, axis=1)[:, None])


@pytest.mark.parametrize("resid", [6, 8, 9, 10, 12, 13, 17, 18, 20, 26])
def test_template_placement(resid):
    """Issue #1. Rebuild a side chain from the deposited backbone in 1CLL."""
    fixer = load("1cll-A-5-72.pdb")
    residue = next(r for r in fixer.topology.residues() if int(r.id) == resid)
    expected = signed_volume(residue, fixer.positions)
    delete(fixer, [a for a in residue.atoms() if a.name not in ("N", "CA", "C")])
    prepare(fixer, {})
    # Isolate the fit before the later chirality restraint can correct it.
    topology, xyz, _, _ = fixer._addAtomsToTopology(True, True)
    placed = next(r for r in topology.residues() if int(r.id) == resid)
    volume = signed_volume(placed, xyz)
    print(
        f"1CLL {residue.name}{resid} Cα signed volume: deposited {expected:.3f}, placed {volume:.3f}"
    )
    assert volume * expected > 0


@pytest.mark.parametrize("name", ["ALA", "SER", "VAL", "LEU", "PRO"])
@pytest.mark.parametrize(
    "mirror", [False, True], ids=["L-template", "mirrored-template"]
)
def test_relaxed_handedness(name, mirror):
    """Issue #2. Relax a new center between a cap and an observed alanine."""
    fixer = load("alanine-dipeptide.pdb")
    template = fixer.templates[name]
    if mirror:
        reflected = [
            Vec3(x, y, -z)
            for x, y, z in template.positions.value_in_unit(unit.nanometer)
        ]
        fixer.registerTemplate(template.topology, reflected * unit.nanometer)
    supplied = atom_positions(fixer)
    prepare(fixer, {(0, 1): [name]})
    fixer.addMissingAtoms(seed=1)
    residues = list(fixer.topology.residues())
    assert [r.name for r in residues] == ["ACE", name, "ALA", "NME"]
    volume = signed_volume(residues[1], fixer.positions)
    print(
        f"Inserted {name} Cα signed volume {volume:.3f}, expected sign {'-' if mirror else '+'}"
    )
    assert (-volume if mirror else volume) > 0
    final = atom_positions(fixer)
    assert_preserved(supplied, final)


def test_relaxed_handedness_with_deposited_carbonyl():
    """Four distorted backbone anchors can invert the assembled center even under a proper template rotation."""
    fixer = load("1cll-A-5-72.pdb")

    def thr26(top):
        return next(r for r in top.residues() if r.id == "26")

    residue = thr26(fixer.topology)
    reference = signed_volume(residue, fixer.positions)
    delete(fixer, [a for a in residue.atoms() if a.name not in ("N", "CA", "C", "O")])
    prepare(fixer, {})
    top, xyz, _, _ = fixer._addAtomsToTopology(True, True)
    placed = signed_volume(thr26(top), xyz)
    repair_preserving_coordinates(fixer, seed=1)
    final = signed_volume(thr26(fixer.topology), fixer.positions)
    print(
        f"Thr26 Cα signed volume: deposited {reference:.3f}, placed {placed:.3f}, relaxed {final:.3f}"
    )
    assert final * reference > 0
