"""Start rebuilt backbone carbonyl oxygens in their observed peptide planes.

_addAtomsToTopology() places a missing atom by overlaying the whole residue template on the observed
atoms.  That fit can put a missing O on the wrong side of its C, and the soft relaxation in
addMissingAtoms() can leave it there.  When the C, its CA, and the N bonded to it in the next residue
were all observed, they fix the plane of the carbonyl, so the O starts in that plane instead.

A candidate O must have C as its sole template neighbor, with C also bonded to CA.
A specified C-O bond order must be double.  A registered template may name a side-chain oxygen O, and one without bonds keeps every new
O at its fitted template position.

The relaxation topology identifies the peptide partner after any insertions. Both C–N and C–CA
must also be present in the supplied topology. Standard bonds inferred during the rebuild can
span an unresolved gap or replace a link the caller deliberately removed.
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

# Require a transverse separation of ten 0.001 Å PDB coordinate increments.
# Near an extended CA-C-N angle, rounding can reverse the bisector.

minPlaneHeight = 0.001  # nm


def hasCarbonylFrame(template: Template | None) -> bool:
    """Check the template elements, C–CA bond and terminal carbonyl oxygen."""
    if template is None:
        return False
    atoms = {(a.name, a.element): a for a in template.topology.atoms()}
    carbon = atoms.get(("C", app.element.carbon))
    alphaCarbon = atoms.get(("CA", app.element.carbon))
    oxygen = atoms.get(("O", app.element.oxygen))
    if carbon is None or alphaCarbon is None or oxygen is None:
        return False
    hasCA = hasO = False
    for bond in template.topology.bonds():
        if oxygen in bond:
            if (
                carbon not in bond
                or bond.order not in (None, 2)
                or bond.type not in (None, app.Double)
            ):
                return False
            hasO = True
        elif carbon in bond and alphaCarbon in bond:
            hasCA = True
    return hasCA and hasO


def placeCarbonylOxygens(
    topology: app.Topology,
    positions: unit.Quantity,
    newAtoms: Iterable[app.Atom],
    getTemplate: Callable[[str], Template | None],
    observedBonds: Iterable[tuple[app.Atom, app.Atom]],
) -> None:
    """Move each new O whose observed C, CA, and peptide N define a plane into that plane.

    observedBonds contains supplied bonds mapped to their atoms in the relaxation topology.
    The O goes carbonylLength from C, opposite the
    sum of the unit vectors from C to CA and to N.  positions is modified in place.  Any other new O
    keeps its position.
    """
    oxygens = [
        atom
        for atom in newAtoms
        if atom.name == "O" and hasCarbonylFrame(getTemplate(atom.residue.name))
    ]
    if not oxygens:
        return
    supplied = {frozenset(bond) for bond in observedBonds}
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
            or carbon.element != app.element.carbon
            or alphaCarbon.element != app.element.carbon
            or frozenset((carbon, alphaCarbon)) not in supplied
        ):
            continue
        nitrogens = [
            atom
            for atom in links.get(carbon, ())
            if atom.name == "N" and atom.element == app.element.nitrogen
        ]
        if len(nitrogens) != 1 or frozenset((carbon, nitrogens[0])) not in supplied:
            continue
        cPosition, caPosition, nPosition = np.array(
            [
                positions[atom.index].value_in_unit(unit.nanometer)
                for atom in (carbon, alphaCarbon, nitrogens[0])
            ]
        )
        toCA, toN = caPosition - cPosition, nPosition - cPosition
        lengthCA, lengthN = np.linalg.norm(toCA), np.linalg.norm(toN)
        # Cross-product magnitude divided by the longer bond gives the transverse
        # separation of the shorter bond from its axis. A zero-length bond also fails.
        if lengthN > maxPeptideLength or np.linalg.norm(
            np.cross(toCA, toN)
        ) <= minPlaneHeight * max(lengthCA, lengthN):
            continue
        direction = -(toCA / lengthCA + toN / lengthN)
        oPosition = cPosition + carbonylLength * direction / np.linalg.norm(direction)
        positions[oxygen.index] = mm.Vec3(*oPosition) * unit.nanometer
