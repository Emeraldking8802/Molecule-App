"""Geometry rules with real models and two controlled optimizer edge cases."""
import itertools
import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemistry.errors import ChemistryError
from chemistry.service import dispatch

SEED = 12648430


def model(name):
    return dispatch("generate_3d", {"input": name, "input_kind": "name", "seed": SEED})


def separation(atoms):
    points = [[atom[k] for k in ("x", "y", "z")] for atom in atoms]
    assert all(math.isfinite(v) for p in points for v in p)
    return min(math.dist(a, b) for a, b in itertools.combinations(points, 2))


def test_G1_water_has_a_usable_model():
    data = model("water")
    atoms = data["atoms"]
    assert sorted(a["element"] for a in atoms) == ["H", "H", "O"]
    assert len({a["index"] for a in atoms}) == 3
    assert data["conformer"]["optimization_status"] == 0
    assert data["conformer"]["method"] and data["conformer"]["seed"] == SEED
    assert separation(atoms) > 0.25  # Only a gross-overlap screen.


def test_G2_salt_keeps_two_labeled_ions_in_2d():
    data = dispatch("generate_2d", {"input": "sodium chloride", "input_kind": "name"})
    assert sorted((a["element"], a["formal_charge"]) for a in data["atoms"]) == [
        ("Cl", -1), ("Na", 1)
    ]
    assert data["bonds"] == []
    assert len({(a["x"], a["y"]) for a in data["atoms"]}) == 2


@pytest.mark.parametrize("name", ["sodium chloride", "calcium chloride", "calcium carbonate"])
def test_G3_no_combined_3d_for_disconnected_ions(name):
    try:
        result = model(name)
    except ChemistryError as exc:
        assert exc.code in {"DISCONNECTED_FRAGMENTS", "DISCONNECTED_STRUCTURE", "UNDEFINED_SPACING"}
        return
    pytest.fail(f"Combined model returned for {name}. Closest pair {separation(result['atoms']):.4f} Å",
                pytrace=False)


def test_G4_no_ambiguous_salt_file():
    # The old app has a second route to coordinates through its SDF exporter.
    try:
        result = dispatch("export", {"input": "sodium chloride", "input_kind": "name", "format": "sdf"})
    except ChemistryError as exc:
        assert exc.code in {"DISCONNECTED_FRAGMENTS", "DISCONNECTED_STRUCTURE",
                            "UNDEFINED_SPACING", "INVALID_EXPORT_FORMAT"}
        return
    mol = Chem.MolFromMolBlock(result["content"], removeHs=False)
    assert mol is not None
    pytest.fail(f"SDF export included {len(Chem.GetMolFrags(mol))} disconnected fragments", pytrace=False)


@pytest.fixture
def optimizer(monkeypatch):
    """Real embedding, forced two candidates, only the optimizer results are invented."""
    embed = AllChem.EmbedMultipleConfs
    calls = []

    def two(mol, numConfs, params):
        params.pruneRmsThresh = -1
        return embed(mol, numConfs=2, params=params)

    def supply(results):
        def optimize(mol, **kwargs):
            assert mol.GetNumConformers() == len(results) == 2
            calls.append(results)
            return results
        monkeypatch.setattr(AllChem, "MMFFOptimizeMoleculeConfs", optimize)

    monkeypatch.setattr(AllChem, "EmbedMultipleConfs", two)
    yield supply
    assert len(calls) == 1, "The optimizer fixture was not exercised"


def test_G5_only_rank_converged_candidates(optimizer):
    optimizer([(1, -10.0), (0, 2.0)])
    result = model("water")
    assert result["conformer"]["optimization_status"] == 0, "Selected lower, unconverged energy"


def test_G6_no_converged_candidate_withholds_3d(optimizer):
    optimizer([(1, -10.0), (1, 2.0)])
    try:
        model("water")
    except ChemistryError as exc:
        assert exc.code in {"NO_CONFORMER_CONVERGED", "OPTIMIZATION_NOT_CONVERGED"}
        return
    pytest.fail("Returned 3D coordinates despite zero converged candidates", pytrace=False)
