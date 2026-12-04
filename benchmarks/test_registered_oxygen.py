"""Use the 1CLL two-residue fragment to build a registered oxygen of known geometry."""

import numpy as np
import pytest
from openmm import Vec3, app, unit

from benchmarks.carbonyl_inputs import repair_oxygen
from benchmarks.quality import check_error
from benchmarks.repair_inputs import delete, load, named


@pytest.mark.parametrize(
    ("partner", "order", "bond_type", "plane"),
    [
        pytest.param("C", None, None, False, id="ether"),
        pytest.param("H", None, None, False, id="hydroxyl"),
        pytest.param("O", None, None, False, id="peroxide"),
        pytest.param("P", None, None, False, id="phosphate-ester"),
        pytest.param("S", None, None, False, id="sulfate-ester"),
        pytest.param(None, 1, None, False, id="explicit-single"),
        pytest.param(None, None, app.Single, False, id="single-type"),
        pytest.param(None, 2, None, True, id="explicit-double"),
        pytest.param(None, None, app.Double, True, id="double-type"),
        pytest.param(None, None, None, True, id="unspecified-carbonyl"),
    ],
)
def test_carbonyl_registered_oxygen(partner, order, bond_type, plane):
    fixer = load("1cll-thr26-ile27.pdb")
    first, second = fixer.topology.residues()
    first.name = "XTH"
    atoms = named(first)
    remove = [(atoms["C"], atoms["O"])]
    if partner:
        remove.append((atoms["CB"], atoms["CG2"]))
    delete(fixer, remove)
    first, second = fixer.topology.residues()
    atoms = named(first)
    carbon, oxygen, other = (atoms[n] for n in ("C", "O", "CG2"))
    fixer.topology.addBond(carbon, oxygen, type=bond_type, order=order)
    xyz = np.array(fixer.positions.value_in_unit(unit.nanometer))
    c = xyz[carbon.index]
    ca = xyz[atoms["CA"].index] - c
    n = xyz[named(second)["N"].index] - c
    normal = np.cross(ca, n)
    target = c + 0.143 * normal / np.linalg.norm(normal)
    fixer.positions[oxygen.index] = Vec3(*target) * unit.nanometer
    if partner:
        partner_length = {"C": 0.143, "H": 0.096, "O": 0.147, "P": 0.161, "S": 0.157}[
            partner
        ]
        other.element = app.Element.getBySymbol(partner)
        fixer.positions[other.index] = (
            Vec3(*(target + partner_length * ca / np.linalg.norm(ca))) * unit.nanometer
        )
        fixer.topology.addBond(oxygen, other)
    template = app.Modeller(fixer.topology, fixer.positions)
    template.delete([second])
    fixer.registerTemplate(template.topology, template.positions)
    fitted, initial, final = repair_oxygen(fixer, oxygen)
    if plane:
        bisector = ca / np.linalg.norm(ca) + n / np.linalg.norm(n)
        target = c - 0.1229 * bisector / np.linalg.norm(bisector)
    else:
        # Compare the returned bonds too, including a template hydrogen omitted during relaxation.
        atoms = named(next(fixer.topology.residues()))
        neighbors = {
            b.name
            for bond in fixer.topology.bonds()
            for a, b in (bond, bond[::-1])
            if a == atoms["O"]
        }
        assert neighbors == ({"C", "CG2"} if partner else {"C"})
    check_error("initial O position (nm)", np.linalg.norm(initial - target), 0, 1e-10)
    if not plane:
        np.testing.assert_array_equal(initial, fitted)
        if partner == "C":
            check_error(
                "final ether O position (nm)", np.linalg.norm(final - target), 0, 1e-10
            )
            endpoint = fixer.positions[atoms["CG2"].index].value_in_unit(unit.nanometer)
            for length in (np.linalg.norm(final - c), np.linalg.norm(final - endpoint)):
                check_error(
                    "registered bond length (nm)", abs(length - 0.143), 0, 1e-10
                )
