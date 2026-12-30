"""V2 boundary checks against the live JSON contract and the actual packaged helper."""
import json
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

import pytest

from chemistry import geometry
from chemistry.errors import ChemistryError
from chemistry.protocol import reply
from chemistry.service import dispatch


def lookup(text, kind="auto"):
    return dispatch("resolve", {"input": text, "input_kind": kind})


def test_comparison_has_real_groups_and_distinct_drawings():
    first, second = lookup("C₃H₆O")["candidates"]
    assert [first["name"], second["name"]] == ["Acetone", "Propanal"]
    assert "ketone" in first["groups"] and "aldehyde" in second["groups"]
    for mol in first, second:
        assert len(mol["carbonyl"]) == 2
        assert mol["highlightSvg"] != mol["svg"]
        for svg in (mol["highlightSvg"], mol["svg"]):
            assert ET.fromstring(svg).tag == "{http://www.w3.org/2000/svg}svg"
        model = dispatch("geometry", {"smiles": mol["smiles"]})
        i, j = mol["carbonyl"]
        assert {model["atoms"][k]["element"] for k in (i, j)} == {"C", "O"}
        assert any({b["begin"], b["end"]} == {i, j} and b["order"] == 2 for b in model["bonds"])


def test_different_interpretations_stay_separate():
    assert lookup("CO")["kind"] == "ambiguous"
    assert lookup("CO", "formula")["candidates"][0]["name"] == "Carbon monoxide"
    assert lookup("CO", "smiles")["selected"]["name"] == "Methanol"
    assert lookup("Co")["counts"] == {"Co": 1}
    assert lookup("CCO")["kind"] == "ambiguous"
    assert lookup("CCO", "smiles")["selected"]["name"] == "Ethanol"
    assert lookup("CH₃COOH")["selected"]["name"] == "Acetic acid"
    assert lookup("CH₃COOH", "formula")["kind"] == "composition"


@pytest.mark.parametrize("text,counts,charge", [
    ("Ca(OH)₂", {"Ca": 1, "O": 2, "H": 2}, 0),
    ("CO3-2", {"C": 1, "O": 3}, -2),
    ("CO3^2-", {"C": 1, "O": 3}, -2),
    ("Al₂(SO₄)₃", {"Al": 2, "S": 3, "O": 12}, 0),
    ("Fe³⁺", {"Fe": 1}, 3),
    ("O₂⁻", {"O": 2}, -1),
])
def test_grouped_and_charged_formulas(text, counts, charge):
    result = lookup(text, "formula")
    assert (result["counts"], result["charge"]) == (counts, charge)
    assert result["kind"] == "composition" and "selected" not in result


@pytest.mark.parametrize("text", ["H2O!", "CO²", "Fe3+", "C₃H0", "H01", "(OH)0", "()", "C99999999",
                                  "H2O)", "O(OH", "Na+ + Cl-", "NaCl.3H2O", "1O", "C₆H₆⚠"])
def test_invalid_formula_never_falls_through_to_partial_smiles(text):
    with pytest.raises(ChemistryError):
        lookup(text)


@pytest.mark.parametrize("text", ["CCO ethanol", "CO₂", "C*O", "[13CH4]", "C[CH2:1]C", "O |notes|"])
def test_only_supported_smiles_are_accepted(text):
    with pytest.raises(ChemistryError):
        lookup(text, "smiles")


def test_restore_uses_stored_model_and_discards_untrusted_svg(monkeypatch):
    mol = lookup("water")["selected"]
    saved = dispatch("geometry", {"smiles": mol["smiles"]})
    expected = json.dumps(saved, sort_keys=True)
    monkeypatch.setattr(geometry, "generate", lambda *args: pytest.fail("Unexpected model regeneration"))
    restored = dispatch("restore", {**mol, "svg": "untrusted", "geometry": saved})
    assert restored == mol
    assert json.dumps(saved, sort_keys=True) == expected


@pytest.mark.parametrize("field,value", [
    ("index", 1), ("index", False), ("element", "C"), ("x", float("nan")),
    ("x", 9999999), ("y", "0.5"), ("z", None), ("z", True),
])
def test_restore_validates_coordinates_and_atom_ids(field, value):
    model = dispatch("geometry", {"smiles": "O"})
    model["atoms"][0][field] = value
    with pytest.raises(ChemistryError, match="Saved coordinates"):
        dispatch("restore", {"name": "Water", "smiles": "O", "geometry": model})


def test_restore_rejects_mismatched_graph_bonds_and_overlaps():
    with pytest.raises(ChemistryError):
        dispatch("restore", {"name": "Acetone", "smiles": "CCC=O", "geometry": None})
    model = dispatch("geometry", {"smiles": "O"})
    payload = {"name": "Water", "smiles": "O", "geometry": model}
    model["bonds"][0]["order"] = 2
    with pytest.raises(ChemistryError):
        dispatch("restore", payload)
    model["bonds"][0]["order"] = 1
    for key in "xyz":
        model["atoms"][1][key] = model["atoms"][0][key]
    with pytest.raises(ChemistryError):
        dispatch("restore", payload)


@pytest.mark.parametrize("seed", [True, -1, 2**31, 5.4, "0"])
def test_invalid_seed_never_reaches_embedding(seed):
    with pytest.raises(ChemistryError):
        dispatch("geometry", {"smiles": "O", "seed": seed})


@pytest.mark.parametrize("request_data", [
    None, [], {"v": True, "id": "x", "command": "health"},
    {"v": 1, "id": "", "command": "health"},
    {"v": 1, "id": "x", "command": "health", "payload": []},
    {"v": 1, "id": "x", "command": "unexpected"},
    {"v": 1, "id": "x", "command": "geometry", "payload": {"smiles": 2}},
])
def test_bad_requests_return_an_actionable_error(request_data):
    result = reply(request_data)
    assert result["ok"] is False and result["error"]["code"] != "INTERNAL_ERROR"
    assert result["error"]["message"]


def test_packaged_catalog_roundtrip_without_system_python(tmp_path):
    """Two clean process starts. Inherit no Python environment or developer PATH."""
    helper = os.environ.get("MW_TEST_SIDECAR")
    if not helper:
        pytest.skip("Set MW_TEST_SIDECAR to run packaged catalog checks")
    exe = Path(helper).resolve()
    env = {k: v for k, v in os.environ.items() if k.upper() in {"SYSTEMROOT", "WINDIR"}}
    env.update(PATH="", USERPROFILE=str(tmp_path), TEMP=str(tmp_path), TMP=str(tmp_path),
               APPDATA=str(tmp_path), LOCALAPPDATA=str(tmp_path))

    def batch(requests):
        lines = [json.dumps({"v": 1, "id": key, "command": command, "payload": payload},
                            ensure_ascii=False) for key, command, payload in requests]
        proc = subprocess.run([str(exe)], input=("\n".join(lines) + "\n").encode("utf-8"),
                              cwd=tmp_path, env=env, capture_output=True, check=True, timeout=120,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        replies = [json.loads(line) for line in proc.stdout.splitlines()]
        assert [r["id"] for r in replies] == [r[0] for r in requests]
        return replies

    catalog = dispatch("library")
    assert len(catalog) == 100
    first = batch([(e["name"], "geometry", {"smiles": e["smiles"]}) for e in catalog])
    reopen = []
    for item, response in zip(catalog, first, strict=True):
        if "." in item["smiles"]:
            assert not response["ok"] and response["error"]["code"] == "DISCONNECTED_FRAGMENTS"
            continue
        assert response["ok"], response
        reopen.append((item["name"], "restore", {**item, "geometry": response["data"]}))
    assert len(reopen) == 91
    # Reopening checks IDs and the original graph, including aromatic bond orders.
    for result, (_, _, original) in zip(batch(reopen), reopen, strict=True):
        assert result["ok"], result
        assert result["data"]["smiles"] == original["smiles"]
