import numpy as np
import pytest
from openmm import Platform, app, unit

from benchmarks.quality import check_error
from benchmarks.repair_inputs import BENCH_DATA, TEST_DATA, delete, prepare
from pdbfixer import PDBFixer


def coordinates(fixer):
    """Index the single-chain fixture by author residue number and atom name."""
    (chain,) = fixer.topology.chains()
    assert chain.id == "A"
    xyz = np.asarray(fixer.positions.value_in_unit(unit.angstrom))
    positions = {
        (atom.residue.id, atom.name): xyz[atom.index] for atom in fixer.topology.atoms()
    }
    assert len(positions) == fixer.topology.getNumAtoms()
    return positions


def angle(u, v):
    cosine = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


@pytest.mark.parametrize(
    ("path", "resid", "baseline"),
    [
        # Errors vs deposit at 0387e7f: O position (Å), C–O (Å), and both angles (°).
        (BENCH_DATA / "1cll-A-5-72.pdb", 26, (0.052, 0.000, 1.5, 1.6)),
        (BENCH_DATA / "1cll-A-5-72.pdb", 10, (0.020, 0.008, 0.8, 0.8)),
        (BENCH_DATA / "1cll-A-5-72.pdb", 22, (0.041, 0.011, 0.6, 0.5)),
        (BENCH_DATA / "1cll-A-5-72.pdb", 23, (0.067, 0.018, 2.1, 2.1)),
        (BENCH_DATA / "1cll-A-5-72.pdb", 42, (0.024, 0.016, 0.8, 0.8)),
        (BENCH_DATA / "1cll-A-5-72.pdb", 43, (0.034, 0.020, 1.2, 1.2)),
        (TEST_DATA / "4ins-disulfide.pdb", 6, (0.050, 0.036, 1.6, 1.6)),
        (TEST_DATA / "4ins-disulfide.pdb", 7, (0.121, 0.018, 5.1, 5.0)),
        (TEST_DATA / "test.pdb", 46, (0.026, 0.017, 0.0, 0.0)),
        (TEST_DATA / "test.pdb", 50, (0.016, 0.015, 0.0, 0.0)),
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
def test_carbonyl_oxygen(path, resid, baseline):
    """Issue #26. Withhold one carbonyl O from an observed peptide plane."""
    fixer = PDBFixer(filename=str(path), platform=Platform.getPlatformByName("CPU"))
    delete(
        fixer,
        [
            a
            for a in fixer.topology.atoms()
            if a.residue.chain.id != "A" or a.element == app.element.hydrogen
        ],
    )
    target = (str(resid), "O")
    supplied = coordinates(fixer)
    reference = supplied.pop(target)
    if path.parent == BENCH_DATA:
        assert len(supplied) == 524

    oxygen = next(
        atom
        for atom in fixer.topology.atoms()
        if (atom.residue.id, atom.name) == target
    )
    delete(fixer, [oxygen])
    # Withhold only the target O, including on cut chain fragments.
    prepare(fixer, {})
    fixer.addMissingAtoms(seed=42)

    repaired = coordinates(fixer)
    rebuilt = repaired.pop(target)
    assert repaired.keys() == supplied.keys()
    preserved = sum(np.array_equal(repaired[key], pos) for key, pos in supplied.items())
    error = np.linalg.norm(rebuilt - reference)
    carbon = repaired[str(resid), "C"]
    toO = rebuilt - carbon
    length = np.linalg.norm(toO)
    to_ca = repaired[str(resid), "CA"] - carbon
    to_n = repaired[str(resid + 1), "N"] - carbon
    caAngle = angle(to_ca, toO)
    nAngle = angle(to_n, toO)
    print(
        f"{path.stem} A:{resid} O error {error:.3f} Å | C–O {length:.3f} Å | "
        f"Cα–C–O {caAngle:.1f}° | N–C–O {nAngle:.1f}° | "
        f"supplied coordinates preserved {preserved}/{len(supplied)}"
    )
    assert preserved == len(supplied)
    deposited = reference - carbon
    check_error("O position (Å)", error, baseline[0], 0.001)
    check_error(
        "C–O length (Å)", abs(length - np.linalg.norm(deposited)), baseline[1], 0.001
    )
    check_error("Cα–C–O (°)", abs(caAngle - angle(to_ca, deposited)), baseline[2], 0.1)
    check_error("N–C–O (°)", abs(nAngle - angle(to_n, deposited)), baseline[3], 0.1)
