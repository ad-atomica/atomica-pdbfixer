"""Start rebuilt backbone carbonyl oxygens in their observed peptide planes.

_addAtomsToTopology() places a missing atom by overlaying the whole residue template on the observed
atoms.  That fit can put a missing O on the wrong side of its C, and the soft relaxation in
addMissingAtoms() can leave it there.  When the C, its CA, and the N bonded to it in the next residue
were all observed, they fix the plane of the carbonyl, so the O starts in that plane instead.

Only an O that its residue template bonds to C, with C also bonded to CA, is a backbone carbonyl
oxygen.  A registered template may name a side-chain oxygen O, and one without bonds keeps every new
O at its fitted template position.

The peptide bond is read from the relaxation topology, so this module uses the bonds that the
relaxation applies.  A residue inserted after C bonds a new N to it, which falls back to the
template position.  createStandardBonds() also bonds observed residues across an unresolved gap, so
a C-N distance longer than maxPeptideLength falls back as well.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterable
from typing import TYPE_CHECKING

import numpy as np
import openmm as mm
from openmm import app, unit

if TYPE_CHECKING:
    from .pdbfixer import Template

# The C-O bond length in soft.xml.

carbonylLength = 0.1229  # nm

# A longer C-N bond spans a gap between observed residues.

maxPeptideLength = 0.2  # nm

# Below this sine of the CA-C-N angle, the three atoms do not define a plane.

minPlaneSine = 1e-6


def hasCarbonylFrame(template: Template | None) -> bool:
    """Return whether a template bonds the carbon named C to both the O and the CA of a backbone."""
    if template is None:
        return False
    partners = {
        (atom2.name, atom2.element)
        for bond in template.topology.bonds()
        for atom1, atom2 in (bond, bond[::-1])
        if (atom1.name, atom1.element) == ("C", app.element.carbon)
    }
    return {("O", app.element.oxygen), ("CA", app.element.carbon)} <= partners


def placeCarbonylOxygens(
    topology: app.Topology,
    positions: unit.Quantity,
    newAtoms: Iterable[app.Atom],
    getTemplate: Callable[[str], Template | None],
) -> None:
    """Move each new O whose observed C, CA, and peptide N define a plane into that plane.

    An atom is observed if it is not in newAtoms.  The O goes carbonylLength from C, opposite the
    sum of the unit vectors from C to CA and to N.  positions is modified in place.  Any other new O
    keeps its position.
    """
    newAtoms = list(newAtoms)
    newAtomSet = set(newAtoms)
    oxygens = [
        atom
        for atom in newAtoms
        if atom.name == "O" and hasCarbonylFrame(getTemplate(atom.residue.name))
    ]
    if not oxygens:
        return
    links = defaultdict(set)
    for atom1, atom2 in topology.bonds():
        if atom1.residue != atom2.residue:
            links[atom1].add(atom2)
            links[atom2].add(atom1)
    for oxygen in oxygens:
        residueAtoms = {atom.name: atom for atom in oxygen.residue.atoms()}
        # missingAtoms is public, so a residue may still lack its template's C or CA.
        carbon, alphaCarbon = residueAtoms.get("C"), residueAtoms.get("CA")
        if (
            carbon is None
            or alphaCarbon is None
            or carbon in newAtomSet
            or alphaCarbon in newAtomSet
        ):
            continue
        nitrogens = [atom for atom in links.get(carbon, ()) if atom.name == "N"]
        if len(nitrogens) != 1 or nitrogens[0] in newAtomSet:
            continue
        cPosition, caPosition, nPosition = np.array(
            [
                positions[atom.index].value_in_unit(unit.nanometer)
                for atom in (carbon, alphaCarbon, nitrogens[0])
            ]
        )
        toCA, toN = caPosition - cPosition, nPosition - cPosition
        lengthCA, lengthN = np.linalg.norm(toCA), np.linalg.norm(toN)
        # The relative cross product also rejects a zero-length vector.
        if (
            lengthN > maxPeptideLength
            or np.linalg.norm(np.cross(toCA, toN)) <= minPlaneSine * lengthCA * lengthN
        ):
            continue
        direction = -(toCA / lengthCA + toN / lengthN)
        oPosition = cPosition + carbonylLength * direction / np.linalg.norm(direction)
        positions[oxygen.index] = mm.Vec3(*oPosition) * unit.nanometer
