"""Independent display-label expectations for every distinct input in the legacy picker."""
from collections import Counter
import json
from pathlib import Path
import re

import pytest
from rdkit import Chem

from chemistry.service import dispatch

ROOT = Path(__file__).resolve().parents[1]
CASES = json.loads((ROOT / "tests" / "presets.json").read_text(encoding="utf-8"))
LABELS = [row for row in CASES if not row["input"].startswith("smiles:")]


def expected(row):
    """Read only the exact legacy label format, independent of the workbench parser."""
    if row["input"].startswith("smiles:"):
        return {"C": 2, "H": 8, "N": 1}, 1
    value = row["label"].translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
    charge = 0
    for suffix, signed in [("²⁻", -2), ("⁺", 1), ("⁻", -1)]:
        if value.endswith(suffix):
            charge = signed
            value = value.removesuffix(suffix)
            break
    assert re.fullmatch(r"(?:[A-Z][a-z]?[0-9]*)+", value)
    counts = Counter()
    for symbol, n in re.findall(r"([A-Z][a-z]?)([0-9]*)", value):
        counts[symbol] += int(n or 1)
    return dict(counts), charge


def original_graph(row):
    return Chem.MolToSmiles(Chem.MolFromSmiles(row["smiles"]), isomericSmiles=True)


def checked_name(row):
    answer = dispatch("resolve", {"input": row["input"]})
    assert answer["kind"] == "selected"
    mol = answer["selected"]
    assert (mol["counts"], mol["charge"]) == expected(row)
    assert mol["smiles"] == original_graph(row)
    assert mol["svg"].startswith("<svg") and "<path" in mol["svg"]
    return mol


def checked_formula(row):
    answer = dispatch("resolve", {"input": row["label"]})
    assert "selected" not in answer
    assert (answer["counts"], answer["charge"]) == expected(row)
    mode_choice = answer["kind"] == "ambiguous"
    if mode_choice:
        assert row["label"] == "CO"
        answer = dispatch("resolve", {"input": "CO", "input_kind": "formula"})
    assert answer["kind"] == "composition"
    assert "selected" not in answer
    options = answer["candidates"]
    assert original_graph(row) in {mol["smiles"] for mol in options}
    assert all((mol["counts"], mol["charge"]) == expected(row) for mol in options)
    return mode_choice, options


@pytest.mark.parametrize("row", CASES, ids=[r["input"] for r in CASES])
def test_legacy_preset(row):
    checked_name(row)


@pytest.mark.parametrize("row", LABELS, ids=[r["input"] for r in LABELS])
def test_legacy_formula(row):
    checked_formula(row)


def identity_report():
    notes = []
    states = Counter()
    for row in CASES:
        mol = checked_name(row)
        if row in LABELS:
            mode_choice, options = checked_formula(row)
            match = ", ".join(o["name"] for o in options)
            if mode_choice:
                match = "Choose Formula or SMILES. Formula offers " + match
                states["ambiguous"] += 1
            else:
                states[len(options)] += 1
        else:
            match = "Explicit SMILES example"
        counts, charge = expected(row)
        atoms = " ".join(f"{key}×{counts[key]}" for key in sorted(counts))
        notes.append(f"| {row['input']} | {mol['name']} | {row['label']} | {atoms} | {charge:+d} | {match} |")
    return "\n".join([
        "# Molecular identity checks",
        "",
        f"All {len(CASES)} original inputs resolved to their recorded molecular graphs. "
        f"All {len(LABELS)} formula rows matched the intended element counts and charge. "
        "These counts include repeated formulas attached to different named entries.",
        "",
        f"- {states[1]} rows returned one local candidate requiring selection.",
        f"- {states[2]} rows returned two candidates requiring selection.",
        f"- {states['ambiguous']} row asked for an input mode before structure selection.",
        "- The charged SMILES example uses a display string, so its original SMILES value is tested directly.",
        "",
        "## Scope",
        "",
        "Each row checks the saved library graph after RDKit canonicalization, the 2D rendering, "
        "the atom counts and the net charge. A second lookup uses the displayed formula. "
        "This verifies consistency with the original catalog. It cannot establish that an "
        "unspecified stereoisomer is biologically active, that a compound is stable, or that "
        "the local candidates exhaust all possible structures.",
        "",
        "The original estrogen alias refers to estradiol, one member of a class. Hydrochloric "
        "acid displays molecular hydrogen chloride without solvent. Glucose is represented by "
        "a cyclic scaffold with unspecified stereochemistry. These distinctions appear in the "
        "engine warnings. Parentheses allow grouped formulas. For polyvalent ions, use Fe³⁺ "
        "or Fe^3+ to distinguish charge from atom count. Explicit SMILES is limited to unmapped "
        "atoms with no isotope labels. 3D is restricted to connected, supported structures.",
        "",
        "The reviewed mappings retain the original names and aliases. Oxygen, nitrogen, "
        "hydrogen, ethane and dimethyl ether extend the catalog to 100 distinct graphs. "
        "The latter enables a second comparison with ethanol.",
        "",
        "## Results",
        "",
        "| Original input | Display name | Original label | Checked counts | Net charge | Matches in the local library |",
        "| --- | --- | --- | --- | ---: | --- |",
        *notes,
        "",
        "Regenerate from the source root with \u0060python -m tests.test_presets\u0060. "
        "The regression suite compares this document with the current results.",
        "",
    ])


def test_identity_report_is_current():
    assert len(CASES) == len({row["input"] for row in CASES}) == 92
    assert len(LABELS) == 91
    assert (ROOT / "docs" / "identity.md").read_text(encoding="utf-8") == identity_report()


if __name__ == "__main__":
    (ROOT / "docs" / "identity.md").write_text(identity_report(), encoding="utf-8")
