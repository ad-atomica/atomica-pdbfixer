"""Negative controls for the repair benchmark's correctness checks."""

import pytest
from openmm import Vec3, unit

from benchmarks.test_gaps import test_zero_direction_termini as run_gap_case
from benchmarks.test_links import test_link_geometry as run_link_case
from pdbfixer import PDBFixer


@pytest.mark.parametrize("axis", [0, 1, 2])
@pytest.mark.parametrize("shift", [-1, 1])
@pytest.mark.parametrize("case", ["retained-link", "aligned-gap"])
def test_translated_repair(monkeypatch, axis, shift, case):
    repair = PDBFixer.addMissingAtoms

    def translated(fixer, **kwargs):
        repair(fixer, **kwargs)
        offset = [0, 0, 0]
        offset[axis] = shift
        xyz = fixer.positions.value_in_unit(unit.nanometer)
        fixer.positions = [p + Vec3(*offset) for p in xyz] * unit.nanometer

    monkeypatch.setattr(PDBFixer, "addMissingAtoms", translated)
    with pytest.raises(AssertionError, match="Supplied atom changed"):
        if case == "retained-link":
            run_link_case("GLY", "", ("A1:C", "A1:O"), 0.0)
        else:
            run_gap_case("", "ALA", 1, (0.0005,))
