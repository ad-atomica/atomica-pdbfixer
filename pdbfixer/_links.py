"""Hold new atoms to residues without a soft force field template during relaxation.

Here a link is any bond between two residues, including a peptide bond.  _createForceField()
types the atoms of a residue that soft.xml has no template for as extra_* types with an empty
class.  soft.xml assigns bond parameters by class, so a link to such a residue gets no bond term.
The soft.xml <Script> excludes bonded pairs from repulsion, so no force acts on the link at all.

Every link that involves a new atom and has no bond term gets the soft.xml C-N peptide term,
even one with another natural length, such as a nucleotide O3'-P link (about 0.161 nm).  New
atoms can start at an arbitrary distance across a link, so an approximate term is better than
none.  Bonds within a residue are left alone, since new atoms start at their template lengths.
"""

from __future__ import annotations

from collections.abc import Iterable

import openmm as mm
from openmm import app

# <Bond class1="C" class2="N" length="0.1335" k="10000"/> in soft.xml.

linkBondLength = 0.1335  # nm
linkBondK = 10000  # kJ/mol/nm^2


def addLinkBonds(
    system: mm.System, topology: app.Topology, newAtoms: Iterable[app.topology.Atom]
) -> None:
    """Give each link that involves a new atom and has no bond term one C-N term."""
    force = next(f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce))
    pairsWithTerms = {
        frozenset(force.getBondParameters(i)[:2]) for i in range(force.getNumBonds())
    }
    newAtomSet = set(newAtoms)
    for atom1, atom2 in topology.bonds():
        if atom1.residue == atom2.residue or (
            atom1 not in newAtomSet and atom2 not in newAtomSet
        ):
            continue
        pair = frozenset((atom1.index, atom2.index))
        if pair not in pairsWithTerms:
            force.addBond(atom1.index, atom2.index, linkBondLength, linkBondK)
            pairsWithTerms.add(pair)
