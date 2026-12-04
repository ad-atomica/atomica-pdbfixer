"""Perturb Ile27 N transversely to the Thr26 Cα–C axis of the 1CLL fragment."""

import numpy as np
import pytest
from openmm import Vec3, unit

from benchmarks.carbonyl_inputs import repair_oxygen
from benchmarks.quality import check_error
from benchmarks.repair_inputs import load, named


@pytest.mark.parametrize(
    ("along", "offset", "resolved"),
    [
        pytest.param(0.133, 0.0001, False, id="extended-plus"),
        pytest.param(0.133, -0.0001, False, id="extended-minus"),
        pytest.param(0.133, 0.0005, False, id="extended-five-digits"),
        pytest.param(-0.133, -0.0001, False, id="same-direction"),
        pytest.param(0.195, 0.0001, False, id="long-cn"),
        pytest.param(0.10, -0.0001, False, id="short-cn"),
        pytest.param(0.0, 0.0001, False, id="nearly-coincident"),
        pytest.param(0.133, 0.005, True, id="resolved-plus"),
        pytest.param(0.133, -0.005, True, id="resolved-minus"),
        pytest.param(0.0, 0.133, True, id="right-angle"),
    ],
)
def test_carbonyl_plane_resolution(along, offset, resolved):
    fixer = load("1cll-thr26-ile27.pdb")
    first, second = fixer.topology.residues()
    xyz = np.array(fixer.positions.value_in_unit(unit.nanometer))
    c = xyz[named(first)["C"].index]
    ca = xyz[named(first)["CA"].index] - c
    anchor = named(second)["N"]
    axis = -ca / np.linalg.norm(ca)
    n = xyz[anchor.index] - c
    transverse = n - np.dot(n, axis) * axis
    to_n = along * axis + offset * transverse / np.linalg.norm(transverse)
    # Keep the surrounding ligand geometry in the same frame in the +/- pair.
    xyz[[a.index for a in second.atoms()]] += c + along * axis - xyz[anchor.index]
    xyz[anchor.index] = c + to_n
    fixer.positions = [Vec3(*p) for p in xyz] * unit.nanometer
    fitted, initial, _ = repair_oxygen(fixer, named(first)["O"])
    if resolved:
        bisector = ca / np.linalg.norm(ca) + to_n / np.linalg.norm(to_n)
        expected = c - 0.1229 * bisector / np.linalg.norm(bisector)
        check_error(
            "O distance from bisector (nm)",
            np.linalg.norm(initial - expected),
            0,
            1e-10,
        )
    else:
        np.testing.assert_array_equal(initial, fitted)
