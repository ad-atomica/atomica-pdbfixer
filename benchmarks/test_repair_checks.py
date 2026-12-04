"""Negative controls for the repair benchmark's correctness checks."""

import numpy as np
import pytest
from openmm import Vec3, unit

from benchmarks import test_mixed_chains as mixed_chains
from benchmarks.repair_inputs import delete
from benchmarks.test_gaps import test_zero_direction_termini as run_gap_case
from benchmarks.test_links import test_link_geometry as run_link_case
from benchmarks.test_mixed_chains import test_chain_relaxation as run_chain_case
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


@pytest.mark.parametrize(
    ("prefix", "suffix", "edge"),
    [
        ("", "ALA", 0),
        ("", "GLY", 0),
        ("GLY", "", 0),
        ("SER", "", 0),
        ("", "VAL GLY", 0),
        ("", "VAL GLY", 1),
        ("GLY ALA", "", 0),
        ("GLY ALA", "", 1),
        ("GLY", "ALA", 0),
        ("GLY", "ALA", 1),
    ],
)
def test_missing_peptide_edge(monkeypatch, prefix, suffix, edge):
    repair = PDBFixer.addMissingAtoms

    def detached(fixer, **kwargs):
        repair(fixer, **kwargs)
        residues = list(next(fixer.topology.chains()).residues())
        left, right = residues[edge : edge + 2]
        (bond,) = [
            b
            for b in fixer.topology.bonds()
            if {b[0].residue, b[1].residue} == {left, right}
        ]
        delete(fixer, [bond])

    monkeypatch.setattr(PDBFixer, "addMissingAtoms", detached)
    with pytest.raises(AssertionError, match="Missing peptide bond"):
        run_chain_case(prefix, suffix, False, None)


@pytest.mark.parametrize(
    "prefix,suffix", [("", "GLY"), ("SER", ""), ("GLY", "ALA"), ("", "")]
)
@pytest.mark.parametrize("missing", [("2",), ("3",), ("2", "3")])
def test_lost_second_chain_residues(monkeypatch, prefix, suffix, missing):
    repair = PDBFixer.addMissingAtoms

    def omit(fixer, **kwargs):
        repair(fixer, **kwargs)
        removed = [
            r
            for r in fixer.topology.residues()
            if r.chain.id == "B" and r.id in missing
        ]
        assert len(removed) == len(missing)
        delete(fixer, removed)

    monkeypatch.setattr(PDBFixer, "addMissingAtoms", omit)
    with pytest.raises(AssertionError, match="Chain B residues"):
        run_chain_case(prefix, suffix, True, None)


@pytest.mark.parametrize("edge", [("1", "2"), ("2", "3"), ("3", "4")])
def test_detached_second_chain_insertion(monkeypatch, edge):
    repair = PDBFixer.addMissingAtoms

    def detach(fixer, **kwargs):
        repair(fixer, **kwargs)
        (bond,) = [
            b
            for b in fixer.topology.bonds()
            if all(a.residue.chain.id == "B" for a in b)
            and {a.residue.id for a in b} == set(edge)
        ]
        delete(fixer, [bond])

    monkeypatch.setattr(PDBFixer, "addMissingAtoms", detach)
    with pytest.raises(AssertionError, match="Missing peptide bond"):
        run_chain_case("", "GLY", True, None)


@pytest.mark.parametrize(
    ("offset", "accepted"),
    [
        (0, True),
        (0.0001, True),
        (-0.0001, True),
        (0.0002, True),
        (-0.0002, True),
        (0.0003, False),
        (-0.0003, False),
        (-0.0038, False),
        (-0.0078, False),
        (0.001, False),
    ],
)
def test_disulfide_scoring(monkeypatch, offset, accepted):
    # Independent oracle from the soft.xml sulfur-sulfur equilibrium term (nm).
    site, partner = ("B", "7", "SG"), ("A", "7", "SG")
    xyz = {partner: np.zeros(3), site: np.array([0.2038 + offset, 0, 0])}
    monkeypatch.setattr(
        mixed_chains,
        "_relaxed_partners",
        lambda fixture: ({frozenset((site, partner))}, xyz),
    )
    if accepted:
        mixed_chains.test_chain_relaxation_disulfide()
    else:
        with pytest.raises(AssertionError, match="S–S distance"):
            mixed_chains.test_chain_relaxation_disulfide()
