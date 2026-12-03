from inspect import signature

import numpy as np
import pytest
from openmm import LocalEnergyMinimizer, unit

from benchmarks.quality import check_error
from benchmarks.repair_inputs import atom_positions, delete, load, positions, prepare


@pytest.mark.parametrize(
    ("extra", "gap", "mask"),
    [
        ("ALA", "ALA VAL", ""),
        ("GLY", "VAL", ""),
        ("SER THR", "GLY", ""),
        ("ALA", "", "CB"),
        ("GLY", "", "O"),
        ("VAL", "", "O CB"),
        ("ALA", "GLY", "O"),
        ("", "ALA VAL", ""),
        ("", "", "CB"),
        ("GLY ALA", "ALA", "O CB"),
    ],
    ids=[
        "reported",
        "small-gap",
        "long-omitted-gap",
        "side-chain-only",
        "backbone-only",
        "two-atoms",
        "gap-plus-backbone",
        "empty-omitted-gap",
        "spectator-chain",
        "both-chains-multiple",
    ],
)
def test_copy_minimum(extra, gap, mask, monkeypatch):
    """Issue #7. Compare atoms by identity across both topologies and the actual last minimum."""
    fixer = load("mixed-chain-gaps.pdb")
    delete(
        fixer,
        [
            a
            for a in fixer.topology.atoms()
            if a.residue.name == "ALA" and a.name in mask.split()
        ],
    )
    prepare(fixer, {(0, 1): extra.split(), (1, 1): gap.split()} if extra or gap else {})
    supplied = atom_positions(fixer)
    _, placed_xyz, placed, _ = fixer._addAtomsToTopology(False, False)
    expected = positions(placed, placed_xyz)
    _, _, relaxed, _ = fixer._addAtomsToTopology(True, True)
    minimum = {}
    native = LocalEnergyMinimizer.minimize

    def capture(context):
        native(context)
        minimum.update(
            positions(relaxed, context.getState(getPositions=True).getPositions())
        )

    if "minimizer" in signature(fixer.addMissingAtoms).parameters:
        fixer.addMissingAtoms(seed=1, minimizer=capture)
    else:
        # The original copy fix predates the public minimizer callback.
        monkeypatch.setattr(LocalEnergyMinimizer, "minimize", capture)
        fixer.addMissingAtoms(seed=1)
    assert len(minimum) == len(relaxed) > 0
    expected.update(minimum)
    returned = atom_positions(fixer)
    assert returned.keys() == supplied.keys() | expected.keys()
    assert all(np.array_equal(returned[k], v) for k, v in supplied.items())
    # Compare each new atom to its source within this repair. Its location may
    # change between revisions as placement and minimization improve.
    wrong = sum(
        not np.allclose(returned[k], v, atol=1e-7, rtol=0) for k, v in expected.items()
    )
    print(
        f"{wrong}/{len(returned)} coordinate mismatches; {len(minimum)} atoms minimized"
    )
    assert wrong == 0


@pytest.mark.parametrize(
    ("prefix", "suffix", "other_gap", "link_error"),
    [
        ("", "ALA", False, 0.0012),
        ("", "GLY", True, 0.0027),
        ("GLY", "", False, None),
        ("SER", "", True, None),
        ("", "VAL GLY", False, 0.0057),
        ("GLY ALA", "", False, None),
        ("GLY", "ALA", True, 0.0024),
        ("", "", True, None),
    ],
    ids=[
        "only-chain-gaining-atoms",
        "two-chains",
        "N-terminal",
        "N-terminal-with-other-gap",
        "two-at-C",
        "two-at-N",
        "both-termini",
        "empty-insertion",
    ],
)
def test_chain_relaxation(prefix, suffix, other_gap, link_error):
    """Issue #9. Return the requested insertion and link geometry on chain A."""
    fixer = load("mixed-chain-gaps.pdb")
    gaps = {(0, 0): prefix.split()} if prefix else {}
    if suffix or not prefix:
        gaps[0, 1] = suffix.split()
    if other_gap:
        gaps[1, 1] = ["ALA", "VAL"]
    prepare(fixer, gaps)
    expected = prefix.split() + ["MSE"] + suffix.split()
    supplied = atom_positions(fixer)
    fixer.addMissingAtoms(seed=1)
    final_a = [r.name for r in fixer.topology.residues() if r.chain.id == "A"]
    print(f"Chain A residues: returned {final_a}, expected {expected}")
    assert final_a == expected
    xyz = atom_positions(fixer)
    assert all(np.array_equal(xyz[k], v) for k, v in supplied.items())
    if link_error is not None:
        carbon = next(
            v
            for (chain, _, _, name, atom), v in xyz.items()
            if (chain, name, atom) == ("A", "MSE", "C")
        )
        nitrogen = next(
            v
            for (chain, resid, _, _, atom), v in xyz.items()
            if (chain, resid, atom) == ("A", "2", "N")
        )
        distance = np.linalg.norm(carbon - nitrogen)
        print(f"MSE C–inserted N distance {distance:.4f} nm")
        check_error("MSE C–inserted N (nm)", abs(distance - 0.1335), link_error, 0.0001)


@pytest.mark.parametrize(
    ("fixture", "site", "partner", "atom", "distance", "baseline_error"),
    [
        ("4ins-disulfide.pdb", ("B", "7", "SG"), ("A", "7", "SG"), "SG", 0.20, 0.0040),
        (
            "1f88-glycosylated-asn.pdb",
            ("A", "15", "ND2"),
            ("C", "1", "C1"),
            "CG",
            0.0,
            0.0019,
        ),
    ],
    ids=["disulfide-partner", "glycosylated-asparagine"],
)
def test_chain_relaxation_partners(
    fixture, site, partner, atom, distance, baseline_error
):
    fixer = load(fixture)
    prepare(fixer, {})
    fixer.addMissingAtoms(seed=1)

    def identity(a):
        return a.residue.chain.id, a.residue.id, a.name

    bonds = {frozenset((identity(a), identity(b))) for a, b in fixer.topology.bonds()}
    assert frozenset((site, partner)) in bonds
    xyz = {
        identity(a): fixer.positions[a.index].value_in_unit(unit.nanometer)
        for a in fixer.topology.atoms()
    }
    # Deposited 1F88 A:ASN15 CG coordinate in nm, omitted in the checked-in fragment.
    reference = xyz[partner] if atom == "SG" else [3.8407, 0.2253, -2.7128]
    measured = np.linalg.norm(np.asarray(xyz[site[:2] + (atom,)]) - reference)
    print(
        f"{fixture} {'S–S distance' if atom == 'SG' else 'CG error'} {measured:.4f} nm"
    )
    check_error(
        "Partner geometry (nm)", abs(measured - distance), baseline_error, 0.0001
    )
