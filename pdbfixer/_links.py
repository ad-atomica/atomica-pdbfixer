"""Hold new atoms to residues without a soft force field template during relaxation.

Here a link is any bond between two residues, including a peptide bond.  _createForceField()
types the atoms of a residue that soft.xml has no template for as extra_* types with an empty
class.  soft.xml assigns bond parameters by class, so a link to such a residue gets no bond term.
The soft.xml <Script> excludes bonded pairs from repulsion, so no force acts on the link at all.

Every link that involves a new atom and has no bond term gets the soft.xml C-N peptide term,
even one with another natural length, such as a nucleotide O3'-P link (about 0.161 nm).  New
atoms can start at an arbitrary distance across a link, so an approximate term is better than
none.

No other bond needs a term.  Existing atoms are massless, and so are new atoms with extra_*
types, so a term between existing atoms or within an untemplated residue would move nothing.
Skipping those bonds keeps this module independent of how addMissingAtoms() and
_createForceField() assign masses.
"""

from __future__ import annotations

from collections.abc import Iterable

import openmm as mm
from openmm import app

# The C-N peptide bond term in soft.xml.

linkBondLength = 0.1335  # nm
linkBondK = 10000  # kJ/mol/nm^2


def addLinkBondTerms(
    system: mm.System, topology: app.Topology, newAtoms: Iterable[app.Atom]
) -> None:
    """Give each link that involves a new atom and has no bond term one C-N term."""
    force = next(f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce))
    pairsWithTerms = {
        frozenset(force.getBondParameters(i)[:2]) for i in range(force.getNumBonds())
    }
    newAtomSet = set(newAtoms)
    links = {
        frozenset((atom1.index, atom2.index))
        for atom1, atom2 in topology.bonds()
        if atom1.residue != atom2.residue
        and (atom1 in newAtomSet or atom2 in newAtomSet)
    }
    for index1, index2 in links - pairsWithTerms:
        force.addBond(index1, index2, linkBondLength, linkBondK)
