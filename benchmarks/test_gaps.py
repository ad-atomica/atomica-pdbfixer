from io import StringIO
from itertools import pairwise

import numpy as np
import pytest
from openmm import LocalEnergyMinimizer, Platform, unit

from benchmarks.quality import check_error
from benchmarks.repair_inputs import prepare
from pdbfixer import PDBFixer

# Use the fork's single-alanine gap geometry with half-angstrom coordinates.
# Two translated copies give cancelling directions about the internal gap.
ATOMS = [
    ("N", -1.5, 0),
    ("CA", 0, 0),
    ("C", 1.5, 0.5),
    ("O", 1.5, 1.5),
    ("CB", 0, -1.5),
]


def observed_alanines(observations):
    lines = []
    for resid, offset, sign in observations:
        for name, x, y in ATOMS:
            lines.append(
                f"ATOM  {len(lines) + 1:5} {name:4} ALA A{resid:4}    "
                f"{offset + sign * x:8.3f}{sign * y:8.3f}{0.0:8.3f}  1.00  0.00           {name[0]}"
            )
    return PDBFixer(
        pdbfile=StringIO("\n".join([*lines, "END", ""])),
        platform=Platform.getPlatformByName("Reference"),
    )


@pytest.mark.parametrize(
    ("before", "after", "orientation", "bond_errors"),
    [
        ("", "ALA", 1, (0.0005,)),
        ("GLY", "", 1, (0.0010,)),
        ("GLY", "", -1, (0.0018,)),
        ("", "GLY", -1, (0.0027,)),
        ("SER GLY", "", 1, (0.0007, 0.0005)),
        ("", "ALA GLY", -1, (0.0036, 0.0019)),
        ("GLY", "ALA", 1, (0.0014, 0.0012)),
        ("GLY GLY", "ALA ALA", -1, (0.0008, 0.0028, 0.0037, 0.0017)),
    ],
    ids=[
        "C-aligned",
        "N-aligned",
        "N-reversed",
        "C-reversed",
        "long-N",
        "long-C",
        "both",
        "both-long",
    ],
)
def test_zero_direction_termini(before, after, orientation, bond_errors):
    prefix, suffix = before.split(), after.split()
    fixer = observed_alanines([(1 + len(prefix), 0, orientation)])
    gaps = {}
    if prefix:
        gaps[0, 0] = prefix
    if suffix:
        gaps[0, 1] = suffix
    prepare(fixer, gaps)
    check_gap_repair(fixer, prefix + ["ALA"] + suffix, bond_errors)


@pytest.mark.parametrize(
    ("gap", "bond_errors"),
    [(["GLY"], (0.0006, 0.0012)), (["ALA", "GLY"], (0.0020, 0.0017, 0.0052))],
    ids=["one-between-anchors", "two-between-anchors"],
)
def test_zero_direction_internal(gap, bond_errors):
    fixer = observed_alanines([(1, -3, 1), (2 + len(gap), 3, 1)])
    prepare(fixer, {(0, 1): gap})
    check_gap_repair(fixer, ["ALA", *gap, "ALA"], bond_errors)


def check_gap_repair(fixer, sequence, bond_errors):
    # Bound the real minimization if a regression places residues on top of each other.
    fixer.addMissingAtoms(
        seed=1,
        minimizer=lambda ctx: LocalEnergyMinimizer.minimize(ctx, maxIterations=1000),
    )
    residues = list(fixer.topology.residues())
    assert [r.name for r in residues] == sequence
    assert [r.id for r in residues] == [str(i + 1) for i in range(len(sequence))]
    xyz = np.asarray(fixer.positions.value_in_unit(unit.nanometer))
    assert np.isfinite(xyz).all()
    bonds = {frozenset((a, b)) for a, b in fixer.topology.bonds()}
    distances = []
    for left, right in pairwise(residues):
        c = next(a for a in left.atoms() if a.name == "C")
        n = next(a for a in right.atoms() if a.name == "N")
        assert frozenset((c, n)) in bonds
        distances.append(np.linalg.norm(xyz[c.index] - xyz[n.index]))
    print(f"Rebuilt peptide bond lengths (nm): {np.round(distances, 4)}")
    for i, (distance, baseline) in enumerate(
        zip(distances, bond_errors, strict=True), 1
    ):
        check_error(f"Peptide {i} C–N (nm)", abs(distance - 0.1335), baseline, 0.0001)
