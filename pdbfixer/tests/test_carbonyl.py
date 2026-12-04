import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest
from openmm import Platform, Vec3, app, unit

import pdbfixer
from pdbfixer._carbonyl import carbonylLength, hasCarbonylFrame, placeCarbonylOxygens


def _calmodulinPeptide():
    """Return a fixer for the heavy atoms of 1CLL chain A Thr26 and Ile27, with no missing residues."""
    fixer = pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "1cll-thr26-ile27.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )
    fixer.missingResidues = {}
    return fixer


def _atom(fixer, residueName, atomName):
    return next(
        atom
        for atom in fixer.topology.atoms()
        if atom.residue.name == residueName and atom.name == atomName
    )


def _positionsByName(fixer):
    return {
        (atom.residue.name, atom.name): fixer.positions[atom.index]
        for atom in fixer.topology.atoms()
    }


def _threonineO(fixer):
    return _atom(fixer, "THR", "O")


def _threonineTemplate(fixer, rename):
    """Rename threonine atoms in place and return a template of the renamed residue."""
    threonine, isoleucine = fixer.topology.residues()
    for atom in threonine.atoms():
        atom.name = rename.get(atom.name, atom.name)
    template = app.Modeller(fixer.topology, fixer.positions)
    template.delete([isoleucine])
    return pdbfixer.pdbfixer.Template(template.topology, template.positions)


def _deleteAndFindMissingAtoms(fixer, toDelete):
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete(toDelete)
    fixer.topology, fixer.positions = modeller.topology, modeller.positions
    fixer.findMissingAtoms()
    # The fixture ends at an internal residue of the deposited chain.
    fixer.missingTerminals = {}


def _giveSameNumberWithInsertionCode(fixer):
    threonine, isoleucine = fixer.topology.residues()
    isoleucine.id = threonine.id
    isoleucine.insertionCode = "A"


@pytest.mark.parametrize(
    "renumber",
    [
        pytest.param(None, id="sequentialNumbers"),
        pytest.param(_giveSameNumberWithInsertionCode, id="insertionCode"),
    ],
)
def test_rebuilds_backbone_oxygen_in_observed_peptide_plane(renumber):
    fixer = _calmodulinPeptide()
    if renumber is not None:
        renumber(fixer)
    original = _positionsByName(fixer)
    _deleteAndFindMissingAtoms(fixer, [_threonineO(fixer)])
    fixer.addMissingAtoms(seed=42)

    repaired = _positionsByName(fixer)
    rebuiltO = repaired["THR", "O"]
    assert unit.norm(rebuiltO - original["THR", "O"]) < 0.15 * unit.angstrom
    carbon = repaired["THR", "C"]
    toO = (rebuiltO - carbon).value_in_unit(unit.nanometer)
    assert np.linalg.norm(toO) == pytest.approx(carbonylLength, abs=0.003)
    for anchor in (repaired["THR", "CA"], repaired["ILE", "N"]):
        toAnchor = (anchor - carbon).value_in_unit(unit.nanometer)
        cosine = np.dot(toO, toAnchor) / (
            np.linalg.norm(toO) * np.linalg.norm(toAnchor)
        )
        assert 115 < np.degrees(np.arccos(cosine)) < 130
    del original["THR", "O"]
    del repaired["THR", "O"]
    assert repaired == original


def _endChainAtThreonine(fixer):
    _, isoleucine = fixer.topology.residues()
    return [_threonineO(fixer), isoleucine]


def _removePeptideBond(fixer):
    return [_threonineO(fixer), (_atom(fixer, "THR", "C"), _atom(fixer, "ILE", "N"))]


def _removeNitrogen(fixer):
    # The distance check may also reject the rebuilt N, depending on the template.
    return [_threonineO(fixer), _atom(fixer, "ILE", "N")]


def _moveNitrogenAcrossGap(fixer):
    fixer.positions[_atom(fixer, "ILE", "N").index] += Vec3(0, 0, 0.5) * unit.nanometer
    return [_threonineO(fixer)]


def _makeNitrogenCollinear(fixer):
    carbon = fixer.positions[_atom(fixer, "THR", "C").index]
    alphaCarbon = fixer.positions[_atom(fixer, "THR", "CA").index]
    fixer.positions[_atom(fixer, "ILE", "N").index] = 2 * carbon - alphaCarbon
    return [_threonineO(fixer)]


def _insertGlycine(fixer):
    fixer.missingResidues = {(0, 1): ["GLY"]}
    # Renumber Ile so the inserted Gly takes number 27.
    _, isoleucine = fixer.topology.residues()
    isoleucine.id = "28"
    return [_threonineO(fixer)]


def _nameHydroxylO(fixer):
    """Register a modified threonine whose template names its backbone oxygen O1 and its hydroxyl O."""
    modifiedThreonine, _ = fixer.topology.residues()
    modifiedThreonine.name = "XTH"
    hydroxyl = _atom(fixer, "XTH", "OG1")
    template = _threonineTemplate(fixer, {"O": "O1", "OG1": "O"})
    fixer.registerTemplate(template.topology, template.positions)
    return [hydroxyl]


@pytest.mark.parametrize(
    "prepare",
    [
        pytest.param(_endChainAtThreonine, id="endChainAtThreonine"),
        pytest.param(_removePeptideBond, id="removedPeptideBond"),
        pytest.param(_removeNitrogen, id="removeNitrogen"),
        pytest.param(_moveNitrogenAcrossGap, id="moveNitrogenAcrossGap"),
        pytest.param(_makeNitrogenCollinear, id="makeNitrogenCollinear"),
        pytest.param(_insertGlycine, id="insertGlycine"),
        pytest.param(_nameHydroxylO, id="nameHydroxylO"),
    ],
)
def test_keeps_template_oxygen_without_an_observed_peptide_plane(prepare):
    fixer = _calmodulinPeptide()
    _deleteAndFindMissingAtoms(fixer, prepare(fixer))
    topology, positions, newAtoms, observed = fixer._addAtomsToTopology(True, True)
    assert any(atom.name == "O" and atom.residue.index == 0 for atom in newAtoms)
    templatePositions = list(positions)

    bonds = (
        (observed[a], observed[b])
        for a, b in fixer.topology.bonds()
        if a in observed and b in observed
    )
    placeCarbonylOxygens(topology, positions, newAtoms, fixer._getTemplate, bonds)
    assert list(positions) == templatePositions


@pytest.mark.parametrize(
    ("rename", "expected"),
    [
        pytest.param({}, True, id="backbone"),
        pytest.param({"O": "O1", "OG1": "O"}, False, id="hydroxylNamedO"),
        pytest.param({"CA": "CX", "CB": "CA"}, False, id="CANotBondedToC"),
    ],
)
def test_carbonyl_frame_needs_C_bonded_to_O_and_CA(rename, expected):
    assert (
        hasCarbonylFrame(_threonineTemplate(_calmodulinPeptide(), rename)) is expected
    )


def test_no_carbonyl_frame_without_a_template():
    assert not hasCarbonylFrame(None)


def test_carbonyl_length_is_the_soft_force_field_term():
    softXml = ET.parse(Path(pdbfixer.__file__).parent / "soft.xml")
    carbonyl = softXml.find(".//HarmonicBondForce/Bond[@class1='C'][@class2='O']")
    assert carbonyl is not None
    assert float(carbonyl.attrib["length"]) == carbonylLength
