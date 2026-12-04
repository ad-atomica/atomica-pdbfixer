"""A registered or edited residue can use an atom name that differs from its element."""

import numpy as np
import pytest
from openmm import app, unit

from benchmarks.carbonyl_inputs import named, repair_oxygen
from benchmarks.quality import check_error
from benchmarks.repair_inputs import load


@pytest.mark.parametrize(
    ("site", "symbol"),
    [
        ("N", "C"),
        ("N", "O"),
        ("N", "S"),
        ("CA", "N"),
        ("CA", "O"),
        ("CA", "Ca"),
        ("C", "N"),
        ("C", "S"),
        ("C", "O"),
        ("N", "N"),
    ],
)
def test_carbonyl_anchor_elements(site, symbol):
    fixer = load("1cll-thr26-ile27.pdb")
    first, second = fixer.topology.residues()
    second.name = "LIG"
    named(second if site == "N" else first)[site].element = app.Element.getBySymbol(
        symbol
    )
    oxygen = named(first)["O"]
    deposited = np.array(fixer.positions[oxygen.index].value_in_unit(unit.nanometer))
    fitted, initial, _ = repair_oxygen(fixer, oxygen)
    if symbol == "N" and site == "N":
        check_error(
            "O error from deposit (nm)",
            np.linalg.norm(initial - deposited),
            0.00522,
            0.0001,
        )
    else:
        np.testing.assert_array_equal(initial, fitted)
