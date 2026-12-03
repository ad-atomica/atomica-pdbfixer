from pathlib import Path

import numpy as np
import pytest
from openmm import Platform, Vec3, app, unit

import pdbfixer
from pdbfixer.pdbfixer import Template, _overlayPoints


def _rotation(axis, angle):
    """Return the matrix that rotates by angle (in radians) around axis, which need not be a unit vector."""
    (x, y, z) = np.asarray(axis) / np.linalg.norm(axis)
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.identity(3) + np.sin(angle) * k + (1 - np.cos(angle)) * (k @ k)


@pytest.mark.parametrize(
    "mirror", [np.identity(3), np.diag([1, 1, -1])], ids=["rotated", "mirrored"]
)
def test_overlayPointsRecoversRotation(mirror):
    """Test that _overlayPoints recovers a known rotation and translation, even when a reflection would fit better."""

    # The slab is centered, has principal axes x, y and z, and is thinnest along z, so the best proper rotation
    # from it onto itself, or onto its mirror image through the xy plane, is the identity.  Tilting the slab and
    # rotating its image by a known rotation makes that rotation the exact answer in both cases.  Moving the slab
    # by shift and its image by offset makes -shift and offset the exact translations.

    slab = [(1, 0, 0.1), (-1, 0, 0.1), (0, 2, -0.1), (0, -2, -0.1)]
    tilt = _rotation((1, -2, 0.5), 0.9)
    known = _rotation((1, 2, 3), 0.7)
    shift = np.array([0.3, 0.2, -0.4])
    offset = np.array([0.5, -1, 2])
    points2 = [Vec3(*(tilt @ p + shift)) for p in slab]
    points1 = [Vec3(*(known @ tilt @ mirror @ p + offset)) for p in slab]
    (translate2, rotate, center1) = _overlayPoints(points1, points2)
    assert np.allclose(rotate, known)
    assert np.allclose(translate2, -shift)
    assert np.allclose(center1, offset)


def _alanineHandedness(topology, positions):
    """Return the sign of each alanine's chiral volume, in residue order.

    The chirality report runs this file against a revision without pdbfixer._chirality, so this
    computes the volume itself instead of importing normalizedChiralVolume().
    """
    positions = positions.value_in_unit(unit.nanometer)
    handedness = []
    for residue in topology.residues():
        if residue.name == "ALA":
            pos = {atom.name: positions[atom.index] for atom in residue.atoms()}
            toN = pos["N"] - pos["CA"]
            toC = pos["C"] - pos["CA"]
            toCB = pos["CB"] - pos["CA"]
            handedness.append(np.sign(np.dot(toN, np.cross(toC, toCB))))
    return handedness


def test_findOXTPosition():
    """Test that OXT is added at the correct position."""
    fixer = pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "1BHL.pdb").as_posix()
    )

    # Record the original position of OXT, then delete it.

    originalPos = [
        pos
        for pos, atom in zip(fixer.positions, fixer.topology.atoms())
        if atom.name == "OXT"
    ]
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete([atom for atom in modeller.topology.atoms() if atom.name == "OXT"])
    fixer.topology = modeller.topology
    fixer.positions = modeller.positions

    # Have PDBFixer add it back and make sure it is sufficiently close to the original position.

    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    newPos = [
        pos
        for pos, atom in zip(fixer.positions, fixer.topology.atoms())
        if atom.name == "OXT"
    ]
    assert unit.norm(newPos[0] - originalPos[0]) < 0.01 * unit.nanometer


def _calmodulinPeptide():
    return pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "1cll-thr26-ile27.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )


def _prepareOxygenRepair(fixer, toDelete):
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete(toDelete)
    fixer.topology, fixer.positions = modeller.topology, modeller.positions
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    # The fixture ends at an internal residue of the deposited chain.
    fixer.missingTerminals = {}


@pytest.mark.parametrize("insertionCode", ["", "A"], ids=["consecutive", "insertion"])
def test_rebuilds_backbone_oxygen_in_observed_peptide_plane(insertionCode):
    fixer = _calmodulinPeptide()
    threonine, isoleucine = fixer.topology.residues()
    if insertionCode:
        isoleucine.id = threonine.id
        isoleucine.insertionCode = insertionCode
    oxygen = next(atom for atom in threonine.atoms() if atom.name == "O")
    original = {
        (atom.residue.name, atom.name): fixer.positions[atom.index]
        for atom in fixer.topology.atoms()
    }
    _prepareOxygenRepair(fixer, [oxygen])
    fixer.addMissingAtoms(seed=42)

    repaired = {
        (atom.residue.name, atom.name): fixer.positions[atom.index]
        for atom in fixer.topology.atoms()
    }
    rebuiltO = repaired["THR", "O"]
    assert unit.norm(rebuiltO - original["THR", "O"]) < 0.15 * unit.angstrom
    carbon = repaired["THR", "C"]
    toO = (rebuiltO - carbon).value_in_unit(unit.angstrom)
    assert np.linalg.norm(toO) == pytest.approx(1.23, abs=0.03)
    for anchor in (repaired["THR", "CA"], repaired["ILE", "N"]):
        toAnchor = (anchor - carbon).value_in_unit(unit.angstrom)
        cosine = np.dot(toO, toAnchor) / (
            np.linalg.norm(toO) * np.linalg.norm(toAnchor)
        )
        assert 115 < np.degrees(np.arccos(cosine)) < 130
    del original["THR", "O"]
    del repaired["THR", "O"]
    assert repaired == original


def test_keeps_template_position_for_sidechain_oxygen_named_O():
    fixer = _calmodulinPeptide()
    modifiedThr, ile = fixer.topology.residues()
    modifiedThr.name = "XTH"
    atoms = {atom.name: atom for atom in modifiedThr.atoms()}
    atoms["O"].name = "O1"
    hydroxyl = atoms["OG1"]
    hydroxyl.name = "O"
    expected = fixer.positions[hydroxyl.index]

    template = app.Modeller(fixer.topology, fixer.positions)
    template.delete([ile])
    fixer.registerTemplate(template.topology, template.positions)
    _prepareOxygenRepair(fixer, [hydroxyl])
    fixer.addMissingAtoms(seed=42)

    rebuilt = next(
        atom
        for atom in fixer.topology.atoms()
        if atom.residue.name == "XTH" and atom.name == "O"
    )
    assert unit.norm(fixer.positions[rebuilt.index] - expected) < 0.15 * unit.angstrom


@pytest.mark.parametrize("condition", ["unbonded", "distant", "collinear", "insertion"])
def test_uses_residue_template_without_an_observed_peptide_plane(condition):
    def oxygenStart(condition):
        fixer = _calmodulinPeptide()
        threonine, isoleucine = fixer.topology.residues()
        atoms = {atom.name: atom for atom in threonine.atoms()}
        nitrogen = next(atom for atom in isoleucine.atoms() if atom.name == "N")
        carbon, alphaCarbon = atoms["C"], atoms["CA"]
        toDelete = [atoms["O"]]
        if condition == "terminal":
            toDelete.append(isoleucine)
        elif condition == "unbonded":
            toDelete.append((carbon, nitrogen))
        elif condition == "distant":
            fixer.positions[nitrogen.index] += Vec3(0, 0, 0.5) * unit.nanometer
        elif condition == "collinear":
            center = fixer.positions[carbon.index]
            fixer.positions[nitrogen.index] = (
                2 * center - fixer.positions[alphaCarbon.index]
            )
        elif condition == "insertion":
            isoleucine.id = "28"
        _prepareOxygenRepair(fixer, toDelete)
        if condition == "insertion":
            fixer.missingResidues = {(0, 1): ["GLY"]}

        _, positions, newAtoms, _ = fixer._addAtomsToTopology(True, True)
        (rebuiltO,) = [a for a in newAtoms if a.name == "O" and a.residue.id == "26"]
        return positions[rebuiltO.index]

    assert oxygenStart(condition) == oxygenStart("terminal")


def test_addedCBChirality():
    """Test that missing CB atoms are added with the correct chirality."""
    fixer = pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "1BHL.pdb").as_posix()
    )

    # Record the handedness of every alanine, then delete its CB.

    originalHandedness = _alanineHandedness(fixer.topology, fixer.positions)
    assert len(originalHandedness) > 0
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

    # Have PDBFixer add them back and make sure none of them was built as its mirror image.
    # Adding atoms keeps the residues in the same order, so the lists can be compared directly.

    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    assert _alanineHandedness(fixer.topology, fixer.positions) == originalHandedness


def _mirror(positions):
    return [
        Vec3(x, y, -z) for x, y, z in positions.value_in_unit(unit.nanometer)
    ] * unit.nanometer


def _registeredMirrorFixer(**kwargs):
    """Return a PDBFixer with a mirrored alanine template registered."""
    fixer = pdbfixer.PDBFixer(**kwargs)
    template = fixer.templates["ALA"]
    fixer.registerTemplate(template.topology, _mirror(template.positions))
    return fixer


class _MirrorLookupFixer(pdbfixer.PDBFixer):
    """Supplies a mirrored alanine template only through _getTemplate(), as a subclass can."""

    def _getTemplate(self, name):
        template = super()._getTemplate(name)
        if name != "ALA" or template is None:
            return template
        return Template(template.topology, _mirror(template.positions))


@pytest.mark.parametrize(
    "makeFixer, expectedSign",
    [
        pytest.param(pdbfixer.PDBFixer, 1, id="standard"),
        pytest.param(_registeredMirrorFixer, -1, id="mirrored"),
        pytest.param(_MirrorLookupFixer, -1, id="lookup"),
    ],
)
def test_chiralityDuringMinimization(makeFixer, expectedSign):
    """A rebuilt center follows the selected template through placement and relaxation."""
    fixer = makeFixer(
        filename=(Path(__file__).parent / "data" / "alanine-dipeptide.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )
    retained = _alanineHandedness(fixer.topology, fixer.positions)
    template = fixer._getTemplate("ALA")
    assert template is not None
    assert _alanineHandedness(template.topology, template.positions) == [expectedSign]

    # Insert an alanine between the acetyl cap and the existing alanine, so the rebuilt center comes first.

    expected = [expectedSign] + retained
    fixer.missingResidues = {(0, 1): ["ALA"]}
    fixer.findMissingAtoms()
    topology, positions, _, _ = fixer._addAtomsToTopology(
        heavyAtomsOnly=True, omitUnknownMolecules=True
    )
    assert _alanineHandedness(topology, positions) == expected
    fixer.addMissingAtoms(seed=1)
    assert _alanineHandedness(fixer.topology, fixer.positions) == expected
