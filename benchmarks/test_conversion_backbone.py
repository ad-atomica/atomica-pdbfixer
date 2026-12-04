"""Read 1CLL with modified residue names so OpenMM parses the pre-conversion bonds."""

from io import StringIO

import numpy as np
import pytest
from openmm import Platform, Vec3, unit

from benchmarks.carbonyl_inputs import named, repair_oxygen
from benchmarks.repair_inputs import BENCH_DATA, atom_positions, delete
from pdbfixer import PDBFixer


def converted_fragment(first="THR", second="DIL", split=False):
    pdb = (
        (BENCH_DATA / "1cll-thr26-ile27.pdb")
        .read_text()
        .replace("THR", first)
        .replace("ILE", second)
    )
    if split:
        pdb = "\n".join(
            line[:21] + "B" + line[22:]
            if line.startswith("ATOM") and line[22:26].strip() == "27"
            else line
            for line in pdb.splitlines()
        )
    return PDBFixer(
        pdbfile=StringIO(pdb), platform=Platform.getPlatformByName("Reference")
    )


@pytest.mark.parametrize(
    ("first", "second", "edit", "link"),
    [
        ("TPO", "ILE", "none", True),
        ("THR", "DIL", "none", True),
        ("TPO", "DIL", "none", True),
        ("THR", "DIL", "insertion-code", True),
        ("THR", "DIL", "separate-chains", False),
        ("THR", "DIL", "far", False),
        ("THR", "DIL", "scheduled-gap", False),
        ("LIG", "DIL", "none", False),
        ("THR", "DIL", "existing-link", True),
        ("THR", "DIL", "unrelated-deletion", True),
    ],
)
def test_conversion_backbone(first, second, edit, link):
    fixer = converted_fragment(first, second, edit == "separate-chains")
    left, right = fixer.topology.residues()
    c, n = named(left)["C"], named(right)["N"]
    fixer.missingResidues = {}
    if edit == "existing-link":
        fixer.topology.addBond(n, c)
    elif edit == "unrelated-deletion":
        delete(fixer, [(named(left)["CA"], c)])
    elif edit == "insertion-code":
        right.id = left.id
        right.insertionCode = "A"
    elif edit == "far":
        fixer.positions[n.index] += Vec3(0, 0, 1) * unit.nanometer
    elif edit == "scheduled-gap":
        fixer.missingResidues = {(0, 1): ["GLY"]}
    before = {k[0:3] + (k.atom,): p for k, p in atom_positions(fixer).items()}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    after = {k[0:3] + (k.atom,): p for k, p in atom_positions(fixer).items()}
    assert after.keys() == before.keys()
    assert all(np.array_equal(after[k], p) for k, p in before.items())
    left, right = [named(r) for r in fixer.topology.residues()]
    bonds = [frozenset(b) for b in fixer.topology.bonds()]
    count = bonds.count(frozenset((left["C"], right["N"])))
    print(f"converted C–N link count {count}, expected {int(link)}")
    assert count == int(link)
    for atoms, changed in ((left, first == "TPO"), (right, second == "DIL")):
        if changed:
            for a, b in (("N", "CA"), ("CA", "C"), ("C", "O")):
                assert bonds.count(frozenset((atoms[a], atoms[b]))) == 1
    if edit == "unrelated-deletion":
        assert frozenset((left["C"], left["CA"])) not in bonds
    if link and edit != "unrelated-deletion":
        o = left["O"]
        reference = np.array(fixer.positions[o.index].value_in_unit(unit.nanometer))
        _, _, final = repair_oxygen(fixer, o)
        error = np.linalg.norm(final - reference)
        print(f"final O error {error:.6f} nm")
        assert error <= 0.00522 + 0.0001
