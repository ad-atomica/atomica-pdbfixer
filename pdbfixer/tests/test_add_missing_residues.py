import io
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest
from openmm import (
    HarmonicBondForce,
    LocalEnergyMinimizer,
    Platform,
    System,
    app,
    unit,
)

import pdbfixer
from pdbfixer._links import addLinkBondTerms, linkBondK, linkBondLength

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


def _mixedChainGapsFixer():
    return pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "mixed-chain-gaps.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )


def _atomKey(atom):
    return atom.residue.chain.id, atom.residue.id, atom.name


def _positionsByAtom(atoms, positions):
    return {
        _atomKey(atom): positions[atom.index].value_in_unit(unit.nanometer)
        for atom in atoms
    }


def test_copies_minimized_positions_to_the_corresponding_rebuilt_atoms():
    fixer = _mixedChainGapsFixer()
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
    fixer = _mixedChainGapsFixer()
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


def test_bonds_inserted_residue_to_its_untemplated_neighbor():
    fixer = _mixedChainGapsFixer()
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=1)
    positions = _positionsByAtom(fixer.topology.atoms(), fixer.positions)
    distance = np.linalg.norm(positions["A", "1", "C"] - positions["A", "2", "N"])
    assert distance == pytest.approx(0.1335, abs=0.01)


def _repairChainFragment(filename):
    fixer = pdbfixer.PDBFixer(
        filename=str(Path(__file__).parent / "data" / filename),
        platform=Platform.getPlatformByName("Reference"),
    )
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    # The fragments end at cuts through intact peptides. Repair only the missing side-chain atom.
    fixer.missingTerminals.clear()
    fixer.addMissingAtoms(seed=1)
    bonds = [{_atomKey(a), _atomKey(b)} for a, b in fixer.topology.bonds()]
    return _positionsByAtom(fixer.topology.atoms(), fixer.positions), bonds


def test_rebuilds_a_disulfide_to_a_chain_with_no_missing_atoms():
    positions, bonds = _repairChainFragment("4ins-disulfide.pdb")
    partner = ("A", "7", "SG")
    rebuilt = ("B", "7", "SG")
    assert {partner, rebuilt} in bonds
    distance = np.linalg.norm(positions[partner] - positions[rebuilt])
    assert distance == pytest.approx(0.20, abs=0.02)


def test_relaxes_a_rebuilt_carbon_in_a_sugar_linked_asparagine():
    positions, bonds = _repairChainFragment("1f88-glycosylated-asn.pdb")
    assert {("A", "15", "ND2"), ("C", "1", "C1")} in bonds
    # Position of the omitted CG in deposited 1F88, in nm.
    deposited = [3.8407, 0.2253, -2.7128]
    assert np.linalg.norm(positions["A", "15", "CG"] - deposited) < 0.03


def test_gives_a_link_to_an_untemplated_residue_one_bond_term():
    fixer = _mixedChainGapsFixer()
    # Give MSE a PDBFixer template but not a soft.xml one, so its deleted CE is rebuilt.
    template = app.Modeller(fixer.topology, fixer.positions)
    template.delete([r for r in template.topology.residues() if r.name != "MSE"])
    fixer.registerTemplate(template.topology, template.positions)
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete([atom for atom in modeller.topology.atoms() if atom.name == "CE"])
    fixer.topology = modeller.topology
    fixer.positions = modeller.positions
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    relaxedTopology, _, _, _ = fixer._addAtomsToTopology(True, True)
    atoms = {_atomKey(atom): atom.index for atom in relaxedTopology.atoms()}
    terms = []

    def captureBondTerms(context):
        if not terms:
            force = next(
                f
                for f in context.getSystem().getForces()
                if isinstance(f, HarmonicBondForce)
            )
            terms.extend(force.getBondParameters(i) for i in range(force.getNumBonds()))
        LocalEnergyMinimizer.minimize(context)

    fixer.addMissingAtoms(seed=1, minimizer=captureBondTerms)
    parameters = {frozenset(term[:2]): term[2:] for term in terms}
    assert len(parameters) == len(terms)
    link = parameters[frozenset((atoms["A", "1", "C"], atoms["A", "2", "N"]))]
    assert link[0].value_in_unit(unit.nanometer) == pytest.approx(linkBondLength)
    assert link[1].value_in_unit(
        unit.kilojoules_per_mole / unit.nanometer**2
    ) == pytest.approx(linkBondK)
    # The rebuilt Se-CE bond inside MSE gets no term.
    assert frozenset((atoms["A", "1", "SE"], atoms["A", "1", "CE"])) not in parameters


def test_link_bond_terms_need_a_new_atom():
    # The relaxation topology repeats some links between existing atoms, such as an observed MSE C to ALA N bond.
    # Existing atoms stay fixed, so those links get no term.
    topology = app.Topology()
    chain = topology.addChain()
    carbon = topology.addAtom(
        "C", app.element.carbon, topology.addResidue("MSE", chain)
    )
    nitrogen = topology.addAtom(
        "N", app.element.nitrogen, topology.addResidue("ALA", chain)
    )
    topology.addBond(carbon, nitrogen)

    def countTerms(newAtoms):
        system = System()
        system.addParticle(0.0)
        system.addParticle(0.0)
        force = HarmonicBondForce()
        system.addForce(force)
        addLinkBondTerms(system, topology, newAtoms)
        return force.getNumBonds()

    assert countTerms([nitrogen]) == 1
    assert countTerms([]) == 0


def test_link_bond_term_is_the_soft_force_field_peptide_term():
    softXml = ET.parse(Path(pdbfixer.__file__).parent / "soft.xml")
    peptide = softXml.find(".//HarmonicBondForce/Bond[@class1='C'][@class2='N']")
    assert peptide is not None
    assert float(peptide.attrib["length"]) == linkBondLength
    assert float(peptide.attrib["k"]) == linkBondK
