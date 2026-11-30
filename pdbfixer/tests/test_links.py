import xml.etree.ElementTree as ET
from pathlib import Path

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


def test_gives_a_link_to_an_untemplated_residue_one_bond_term():
    fixer = pdbfixer.PDBFixer(
        filename=(Path(__file__).parent / "data" / "mixed-chain-gaps.pdb").as_posix(),
        platform=Platform.getPlatformByName("Reference"),
    )
    # Give MSE a PDBFixer template but not a soft.xml one, and rebuild its CE.  Chain A then has a templated
    # observed residue, so relaxation includes it.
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
    atoms = {
        (atom.residue.chain.id, atom.residue.id, atom.name): atom.index
        for atom in relaxedTopology.atoms()
    }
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
