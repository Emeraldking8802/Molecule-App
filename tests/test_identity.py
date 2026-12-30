"""Expected chemistry and resolution rules. Never derive expectations from app presets."""
from collections import Counter
import re

import pytest
from rdkit import Chem

from chemistry.errors import ChemistryError
from chemistry.service import dispatch


def graph(smiles):
    # Compare connectivity independent of atom order and explicit normal hydrogens.
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None and mol.GetNumAtoms(), f"Invalid molecular graph {smiles!r}"
    return Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)


def counts(formula):
    """Read just the simple Hill formulas used in these fixtures. No app parser."""
    match = re.fullmatch(r"((?:[A-Z][a-z]?(?:[1-9][0-9]*)?)+)(?:[+-]\d*)?", formula)
    assert match, f"Missing or malformed result formula {formula!r}"
    total = Counter()
    for symbol, number in re.findall(r"([A-Z][a-z]?)(\d*)", match[1]):
        total[symbol] += int(number or 1)
    return dict(total)


def lookup(text, mode="auto"):
    """Map the service boundary here when the v2 resolver replaces analyze."""
    try:
        return dispatch("analyze", {"input": text, "input_kind": mode})
    except ChemistryError as error:
        pytest.fail(f"{mode} {text!r} rejected with {error.code}: {error.message}", pytrace=False)


def check_composition(result, expected, charge=0):
    analysis = result["analysis"]
    observed = analysis["formula"], analysis["net_charge"]
    assert (counts(observed[0]), observed[1]) == (expected, charge), (
        f"Expected {expected}, charge {charge}. Received {observed[0]}, charge {observed[1]}"
    )


# Correct composition and the user's right to choose are separate checks.
@pytest.mark.parametrize("text,expected,charge", [
    ("CO2", {"C": 1, "O": 2}, 0),
    ("CO₂", {"C": 1, "O": 2}, 0),
    ("O3", {"O": 3}, 0),
    ("O₃", {"O": 3}, 0),
    ("CO₃²⁻", {"C": 1, "O": 3}, -2),
    ("NH₄⁺", {"N": 1, "H": 4}, 1),
], ids=["CO2-ascii", "CO2-subscript", "O3-ascii", "O3-subscript", "carbonate", "ammonium"])
def test_I1_composition(text, expected, charge):
    check_composition(lookup(text), expected, charge)


def check_choices(result, expected, required):
    """Candidate SMILES are supplied by the app. Never reinfer them here."""
    check_composition(result, expected)
    choices = {graph(item["canonical_smiles"]) for item in result.get("candidates", [])}
    selected = result.get("canonical_smiles")
    missing = {graph(s) for s in required} - choices
    assert not missing and selected is None, (
        f"Missing candidate graphs {sorted(missing)}. Premature selection {selected!r}"
    )


@pytest.mark.parametrize("ascii_form,unicode_form,expected,known", [
    ("CO2", "CO₂", {"C": 1, "O": 2}, "O=C=O"),
    ("O3", "O₃", {"O": 3}, "[O-][O+]=O"),
], ids=["carbon-dioxide", "ozone"])
def test_I1_same_candidates(ascii_form, unicode_form, expected, known):
    a, b = lookup(ascii_form), lookup(unicode_form)
    for result in (a, b):
        check_choices(result, expected, [known])
    assert {graph(c["canonical_smiles"]) for c in a["candidates"]} == {
        graph(c["canonical_smiles"]) for c in b["candidates"]
    }


@pytest.mark.parametrize("text,mode", [
    ("C3H6O", "auto"), ("C₃H₆O", "auto"), ("C3H6O", "formula"),
], ids=["ascii", "subscript", "explicit-formula"])
def test_I2_choose_isomer(text, mode):
    result = lookup(text, mode)
    assert result["analysis"]["molar_mass"] == pytest.approx(58.08, abs=0.01)
    check_choices(result, {"C": 3, "H": 6, "O": 1}, ["CC(=O)C", "CCC=O"])


@pytest.mark.parametrize("text,mode,smiles,formula,group", [
    ("acetone", "name", "CC(=O)C", "C3H6O", "ketone"),
    ("propanal", "name", "CCC=O", "C3H6O", "aldehyde"),
    ("acetic acid", "auto", "CC(=O)O", "C2H4O2", "carboxylic acid"),
    ("CH3COOH", "auto", "CC(=O)O", "C2H4O2", "carboxylic acid"),
    ("CO", "smiles", "CO", "CH4O", "alcohol"),
    ("CCO", "smiles", "CCO", "C2H6O", "alcohol"),
    ("sodium chloride", "name", "[Na+].[Cl-]", "NaCl", None),
], ids=["I2-acetone", "I2-propanal", "I3-acid-name", "I3-acid-alias",
        "I4-methanol", "I4-ethanol", "I5-sodium-chloride"])
def test_selected_identity(text, mode, smiles, formula, group):
    result = lookup(text, mode)
    check_composition(result, counts(formula))
    assert graph(result["canonical_smiles"]) == graph(smiles)
    if group:
        assert group in {g["name"] for g in result["analysis"]["functional_groups"]}
    if mode == "smiles":
        assert result["input_kind"] == "smiles"


def test_I3_formula_is_not_condensed_alias():
    check_choices(lookup("C2H4O2"), {"C": 2, "H": 4, "O": 2}, ["CC(=O)O"])


@pytest.mark.parametrize("text", ["CO", "CCO"])
def test_I4_ask_for_interpretation(text):
    result = lookup(text)
    # A warning attached to an already drawn structure is too late.
    options = set(result.get("interpretations", []))
    selected = result.get("canonical_smiles")
    assert selected is None and {"formula", "smiles"} <= options, (
        f"Expected a choice before selection. Received {selected!r} "
        f"with options {sorted(options)}"
    )


def test_I4_case_sensitive_cobalt():
    check_composition(lookup("Co"), {"Co": 1})


def test_I5_oxygen_is_neutral():
    check_composition(lookup("O2"), {"O": 2})


def test_I5_salt_formula_offers_ions():
    check_choices(lookup("NaCl"), {"Na": 1, "Cl": 1}, ["[Na+].[Cl-]"])


@pytest.mark.parametrize("text,mode", [
    ("H0", "auto"), ("notamolecule", "name"), ("CO2???", "auto"),
    ("CCO trailing-junk", "smiles"), ("H2O ->", "formula"), ("", "auto"),
], ids=["zero-count", "unknown-name", "junk", "smiles-suffix", "unsupported-arrow", "blank"])
def test_I6_reject_invalid_input(text, mode):
    try:
        result = dispatch("analyze", {"input": text, "input_kind": mode})
    except ChemistryError as exc:
        assert exc.code in {
            "INVALID_INPUT", "INVALID_FORMULA", "INVALID_PAYLOAD", "UNKNOWN_NAME",
            "EMPTY_INPUT", "INVALID_SMILES", "UNSUPPORTED_SYNTAX", "INVALID_COUNT",
        }, f"Expected an input-specific problem. Got {exc.code}: {exc.message}"
        assert exc.message.strip()
    else:
        pytest.fail(f"Accepted {text!r} as {result['analysis']['formula']!r}", pytrace=False)


def test_I6_composition_without_inventing_bonds():
    # The original offline library has no C4H10 preset. A future library may add one.
    result = lookup("C4H10", "formula")
    check_composition(result, {"C": 4, "H": 10})
    selected = result.get("canonical_smiles")
    assert selected is None, "Formula alone selected an unrequested graph"
