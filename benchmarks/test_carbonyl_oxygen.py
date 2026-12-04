from typing import NamedTuple

import numpy as np
import pytest
from openmm import app

from benchmarks.quality import check_error
from benchmarks.repair_inputs import atom_positions, delete, key, load, prepare


class CarbonylErrors(NamedTuple):
    """Errors from the deposited structure: O position and C–O length (Å), both angles (°)."""

    position: float
    length: float
    ca_angle: float
    n_angle: float


def angle(u, v):
    cosine = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


@pytest.mark.parametrize(
    ("fixture", "resid", "reference"),
    [
        ("1cll-A-5-72.pdb", 26, CarbonylErrors(0.052, 0.001, 1.5, 1.6)),
        ("1cll-A-5-72.pdb", 10, CarbonylErrors(0.020, 0.009, 0.8, 0.8)),
        ("1cll-A-5-72.pdb", 22, CarbonylErrors(0.041, 0.012, 0.6, 0.5)),
        ("1cll-A-5-72.pdb", 23, CarbonylErrors(0.067, 0.019, 2.1, 2.1)),
        ("1cll-A-5-72.pdb", 42, CarbonylErrors(0.025, 0.017, 0.8, 0.8)),
        ("1cll-A-5-72.pdb", 43, CarbonylErrors(0.034, 0.021, 1.2, 1.2)),
        ("4ins-disulfide.pdb", 6, CarbonylErrors(0.051, 0.037, 1.6, 1.6)),
        ("4ins-disulfide.pdb", 7, CarbonylErrors(0.121, 0.019, 5.1, 5.0)),
        ("test.pdb", 46, CarbonylErrors(0.026, 0.016, 0.0, 0.0)),
        ("test.pdb", 50, CarbonylErrors(0.015, 0.014, 0.0, 0.0)),
    ],
    ids=[
        "1CLL-Thr26",
        "1CLL-Ala10",
        "1CLL-Asp22",
        "1CLL-Gly23",
        "1CLL-prePro42",
        "1CLL-Pro43",
        "4INS-Cys6",
        "4INS-Cys7",
        "1VII-Asp46",
        "1VII-Val50",
    ],
)
def test_carbonyl_oxygen(fixture, resid, reference):
    """Issue #26. Withhold one carbonyl O from an observed peptide plane."""
    fixer = load(fixture)
    delete(
        fixer,
        [
            a
            for a in fixer.topology.atoms()
            if a.residue.chain.id != "A" or a.element == app.element.hydrogen
        ],
    )
    (oxygen,) = [
        a for a in fixer.topology.atoms() if (a.residue.id, a.name) == (str(resid), "O")
    ]
    target = key(oxygen)
    supplied = atom_positions(fixer)
    deposited_o = 10 * supplied.pop(target)
    delete(fixer, [oxygen])
    # Withhold only the target O, including on cut chain fragments.
    prepare(fixer, {})
    fixer.addMissingAtoms(seed=42)

    final = atom_positions(fixer)
    rebuilt_o = 10 * final.pop(target)
    assert final.keys() == supplied.keys()
    preserved = sum(np.array_equal(final[k], v) for k, v in supplied.items())
    angstroms = {(k.resid, k.atom): 10 * v for k, v in final.items()}
    carbon = angstroms[str(resid), "C"]
    to_o = rebuilt_o - carbon
    to_deposited = deposited_o - carbon
    to_ca = angstroms[str(resid), "CA"] - carbon
    to_n = angstroms[str(resid + 1), "N"] - carbon
    error = np.linalg.norm(rebuilt_o - deposited_o)
    length = np.linalg.norm(to_o)
    ca_angle = angle(to_ca, to_o)
    n_angle = angle(to_n, to_o)
    print(
        f"{fixture} A:{resid} O error {error:.3f} Å | C–O {length:.3f} Å | "
        f"Cα–C–O {ca_angle:.1f}° | N–C–O {n_angle:.1f}° | "
        f"supplied coordinates preserved {preserved}/{len(supplied)}"
    )
    assert preserved == len(supplied)
    check_error("O position (Å)", error, reference.position, 0.001)
    check_error(
        "C–O length (Å)",
        abs(length - np.linalg.norm(to_deposited)),
        reference.length,
        0.001,
    )
    check_error(
        "Cα–C–O (°)",
        abs(ca_angle - angle(to_ca, to_deposited)),
        reference.ca_angle,
        0.1,
    )
    check_error(
        "N–C–O (°)", abs(n_angle - angle(to_n, to_deposited)), reference.n_angle, 0.1
    )
