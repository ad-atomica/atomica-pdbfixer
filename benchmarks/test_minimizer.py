import numpy as np
import pytest
from openmm import LocalEnergyMinimizer

from benchmarks.repair_inputs import atom_positions, delete, load, positions, prepare


def repair_input(mask, insert):
    fixer = load("alanine-dipeptide.pdb")
    delete(
        fixer,
        [
            a
            for a in fixer.topology.atoms()
            if a.residue.name == "ALA" and a.name in mask
        ],
    )
    prepare(fixer, {(0, 1): ["ALA"]} if insert else {})
    return fixer


@pytest.mark.parametrize(
    ("mask", "insert"),
    [
        ((), False),
        (("CB",), False),
        (("O",), False),
        (("O", "CB"), False),
        ((), True),
    ],
    ids=["complete", "side-chain", "backbone", "two-atoms", "clash-recovery"],
)
def test_per_call_minimizer(mask, insert, monkeypatch):
    fixer = repair_input(mask, insert)
    supplied = atom_positions(fixer)
    _, _, new_atoms, _ = fixer._addAtomsToTopology(True, True)
    minima = []
    native = LocalEnergyMinimizer.minimize

    def bypassed(*args, **kwargs):
        pytest.fail("Native minimization bypassed the supplied callback")

    def minimize(context):
        native(context)
        state = context.getState(getPositions=True)
        minima.append(positions(new_atoms, state.getPositions()))
        return "ignored"

    monkeypatch.setattr(LocalEnergyMinimizer, "minimize", bypassed)
    fixer.addMissingAtoms(seed=1, minimizer=minimize)
    final = atom_positions(fixer)
    print(f"Callback calls {len(minima)} for {len(new_atoms)} rebuilt atoms")
    assert bool(minima) == bool(new_atoms)
    last = minima[-1] if minima else {}
    assert final.keys() == supplied.keys() | last.keys()
    assert all(np.array_equal(final[k], v) for k, v in supplied.items())
    assert all(np.allclose(final[k], v, atol=1e-7, rtol=0) for k, v in last.items())


@pytest.mark.parametrize("insert", [False, True], ids=["placement", "recovery"])
@pytest.mark.parametrize("option", ["none", "native"])
def test_minimizer_default_equivalence(insert, option):
    default, explicit = (repair_input(["CB"], insert) for _ in range(2))
    default.addMissingAtoms(seed=1)
    callback = None if option == "none" else LocalEnergyMinimizer.minimize
    explicit.addMissingAtoms(seed=1, minimizer=callback)
    left, right = atom_positions(default), atom_positions(explicit)
    assert left.keys() == right.keys()
    difference = max(np.abs(xyz - right[key]).max() for key, xyz in left.items())
    print(f"Maximum coordinate difference from default {difference:.6g} nm")
    assert difference <= 1e-7


def test_minimizer_exception_leaves_input_intact():
    fixer = repair_input(["CB"], False)
    before = atom_positions(fixer)

    def stop(context):
        raise RuntimeError("stop minimization")

    with pytest.raises(RuntimeError, match="stop minimization"):
        fixer.addMissingAtoms(seed=1, minimizer=stop)
    after = atom_positions(fixer)
    print(f"Callback error propagated; retained {len(after)} input atoms")
    assert after.keys() == before.keys()
    assert all(np.array_equal(after[k], v) for k, v in before.items())
