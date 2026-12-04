"""Measure the oxygen initializer and the result of the ordinary soft minimization."""

import numpy as np
from openmm import LocalEnergyMinimizer, unit

from benchmarks.repair_inputs import (
    assert_preserved,
    atom_positions,
    delete,
    key,
    prepare,
)


def named(residue):
    return {a.name: a for a in residue.atoms()}


def repair_oxygen(fixer, oxygen):
    target = key(oxygen)
    delete(fixer, [oxygen])
    prepare(fixer, {})
    supplied = atom_positions(fixer)
    _, fitted, new, _ = fixer._addAtomsToTopology(True, True)
    (rebuilt,) = new
    assert key(rebuilt) == target
    template = np.array(fitted[rebuilt.index].value_in_unit(unit.nanometer))
    starts = []

    def minimize(context):
        state = context.getState(getPositions=True)
        starts.append(
            np.array(state.getPositions()[rebuilt.index].value_in_unit(unit.nanometer))
        )
        LocalEnergyMinimizer.minimize(context)

    fixer.addMissingAtoms(seed=42, minimizer=minimize)
    final = atom_positions(fixer)
    position = final.pop(target)
    assert final.keys() == supplied.keys()
    assert_preserved(supplied, final)
    print(f"initial O shift {np.linalg.norm(starts[0] - template):.6f} nm")
    return template, starts[0], position
