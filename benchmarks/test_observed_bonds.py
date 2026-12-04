"""The oxygen initializer must use bonds present in both supplied and rebuilt topologies."""

import numpy as np
import pytest
from openmm import unit

from benchmarks.carbonyl_inputs import repair_oxygen
from benchmarks.quality import check_error
from benchmarks.repair_inputs import converted_fragment, delete, load, named


@pytest.mark.parametrize(
    ("case", "plane"),
    [
        ("removed-cn", False),
        ("removed-ca-c", False),
        ("both-removed", False),
        ("converted-then-cut", False),
        ("ligand-cut", False),
        ("insertion-code-cut", False),
        ("intact", True),
        ("reversed-link", True),
        ("unrelated-cut", True),
        ("converted-intact", True),
    ],
)
def test_carbonyl_observed_bonds(case, plane):
    fixer = load("1cll-thr26-ile27.pdb")
    left, right = fixer.topology.residues()
    if case.startswith("converted"):
        right.name = "DIL"
        delete(fixer, [(named(left)["C"], named(right)["N"])])
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        left, right = fixer.topology.residues()
    if case == "ligand-cut":
        right.name = "LIG"
    if case == "insertion-code-cut":
        right.id = left.id
        right.insertionCode = "A"
    a, b = named(left), named(right)
    cn = (a["C"], b["N"])
    cut = []
    if case in (
        "removed-cn",
        "both-removed",
        "converted-then-cut",
        "ligand-cut",
        "insertion-code-cut",
        "reversed-link",
    ):
        cut.append(cn)
    if case in ("removed-ca-c", "both-removed"):
        cut.append((a["CA"], a["C"]))
    if case == "unrelated-cut":
        cut.append((b["CB"], b["CG1"]))
    delete(fixer, cut)
    left, right = fixer.topology.residues()
    if case == "reversed-link":
        fixer.topology.addBond(named(right)["N"], named(left)["C"])
    oxygen = named(left)["O"]
    deposited = np.array(fixer.positions[oxygen.index].value_in_unit(unit.nanometer))
    fitted, initial, final = repair_oxygen(fixer, oxygen)
    if plane:
        check_error(
            "final O error (nm)", np.linalg.norm(final - deposited), 0.00522, 0.0001
        )
    else:
        np.testing.assert_array_equal(initial, fitted)


@pytest.mark.parametrize(
    ("first", "second", "edit"),
    [
        ("TPO", "ILE", None),
        ("THR", "DIL", None),
        ("TPO", "DIL", None),
        ("THR", "DIL", "insertion-code"),
        ("THR", "DIL", "existing-link"),
    ],
)
def test_carbonyl_after_conversion(first, second, edit):
    fixer = converted_fragment(first, second)
    left, right = fixer.topology.residues()
    if edit == "insertion-code":
        right.id = left.id
        right.insertionCode = "A"
    elif edit == "existing-link":
        fixer.topology.addBond(named(right)["N"], named(left)["C"])
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    oxygen = named(next(fixer.topology.residues()))["O"]
    reference = np.array(fixer.positions[oxygen.index].value_in_unit(unit.nanometer))
    _, _, final = repair_oxygen(fixer, oxygen)
    check_error(
        "final O error (nm)", np.linalg.norm(final - reference), 0.00522, 0.0001
    )
