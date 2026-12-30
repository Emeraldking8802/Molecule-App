"""Resolve text and enumerate reviewed structures, without inventing bonds."""
from collections import defaultdict
from dataclasses import dataclass
import re

from rdkit import Chem, rdBase

from .catalog import CONDENSED_ALIASES, STRUCTURES
from .errors import ChemistryError
from .formula import Composition, SUBSCRIPTS, parse_formula

SMILES_CHARS = re.compile(r"[A-Za-z0-9@/\\%=#$+\-.:()[\]]+")
MAX_INPUT = 512
CUSTOM_NAME = "Custom structure"


def read_smiles(text: str) -> Chem.Mol:
    """Require a complete, single SMILES string. RDKit otherwise accepts trailing names."""
    if not isinstance(text, str) or not 0 < len(text) <= MAX_INPUT or not SMILES_CHARS.fullmatch(text):
        raise ChemistryError("INVALID_SMILES", "Enter one complete SMILES string without spaces or a title.")
    options = Chem.SmilesParserParams()
    options.allowCXSMILES = False
    options.parseName = False
    try:
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(text, options)
    except (ValueError, RuntimeError, OverflowError):
        mol = None
    if mol is None or not mol.GetNumAtoms():
        raise ChemistryError("INVALID_SMILES", "Check atom symbols, valences, brackets and ring closures.")
    if mol.GetNumAtoms() > 128 or sum(a.GetTotalNumHs() + 1 for a in mol.GetAtoms()) > 256:
        raise ChemistryError("UNSUPPORTED_SYNTAX", "Use up to 128 SMILES atoms and 256 atoms including hydrogen.")
    if any(a.GetIsotope() or a.GetAtomMapNum() or not a.GetAtomicNum() for a in mol.GetAtoms()):
        raise ChemistryError("UNSUPPORTED_SYNTAX", "Mapped atoms, isotopes and placeholders are unsupported.")
    if any(b.GetBondTypeAsDouble() not in {1, 1.5, 2, 3} for b in mol.GetBonds()):
        raise ChemistryError("UNSUPPORTED_SYNTAX", "Use single, double, triple or aromatic bonds.")
    return mol


@dataclass(frozen=True)
class Entry:
    name: str
    smiles: str
    composition: Composition

    def record(self) -> dict:
        return {"name": self.name, "formula": self.composition.formula,
                "smiles": self.smiles, "charge": self.composition.charge}


def _catalog():
    names, graphs, formulas = {}, {}, defaultdict(list)
    for name, raw, aliases in STRUCTURES:
        mol = read_smiles(raw)
        smiles = Chem.MolToSmiles(mol)
        composition = Composition.from_molecule(mol)
        if smiles in graphs or composition != Composition.from_molecule(read_smiles(smiles)):
            raise RuntimeError(f"Check catalog entry {name}")
        entry = Entry(name, smiles, composition)
        graphs[smiles] = entry
        for spelling in (name, *aliases):
            key = spelling.casefold()
            if key in names:
                raise RuntimeError(f"Duplicate catalog name {spelling}")
            names[key] = entry
        formulas[composition].append(entry)
    return names, graphs, formulas


BY_NAME, BY_GRAPH, BY_FORMULA = _catalog()


def identify(text: str) -> Entry:
    mol = read_smiles(text)
    smiles = Chem.MolToSmiles(mol)
    if smiles in BY_GRAPH:
        return BY_GRAPH[smiles]
    if len(smiles) > MAX_INPUT:
        raise ChemistryError("INVALID_SMILES", "The canonical SMILES is too long for a saved model.")
    return Entry(CUSTOM_NAME, smiles, Composition.from_molecule(mol))


def canonical_molecule(smiles: str) -> Chem.Mol:
    # All atom indices are assigned by reading the same canonical SMILES every time.
    mol = read_smiles(smiles)
    if Chem.MolToSmiles(mol) != smiles:
        raise ChemistryError("INVALID_INPUT", "Select a structure before opening its model.")
    return mol


def selection(text: str, mode: str) -> tuple[str, Composition, list[Entry]]:
    """Return a selected entry, formula candidates or an unresolved input mode."""
    if not isinstance(text, str) or not text.strip():
        raise ChemistryError("EMPTY_INPUT", "Enter a name, formula or SMILES.")
    if len(text) > MAX_INPUT:
        raise ChemistryError("INVALID_INPUT", f"Enter up to {MAX_INPUT} characters.")
    text = text.strip()
    name = text.casefold()
    if mode == "auto" and name.startswith("smiles:"):
        text, mode = text[7:].strip(), "smiles"
    if mode == "smiles":
        entry = identify(text)
        return "selected", entry.composition, [entry]
    if mode not in ("name", "formula", "auto"):
        raise ChemistryError("INVALID_INPUT", "Choose Auto, Name, Formula or SMILES.")
    if mode != "formula" and name in BY_NAME:
        entry = BY_NAME[name]
        return "selected", entry.composition, [entry]
    if mode == "name":
        raise ChemistryError("UNKNOWN_NAME", "No matching local name. Try a formula or use SMILES.")
    alias = CONDENSED_ALIASES.get(text.translate(SUBSCRIPTS))
    if mode == "auto" and alias:
        entry = BY_NAME[alias]
        return "selected", entry.composition, [entry]
    if mode == "auto" and text[0].islower():
        raise ChemistryError("UNKNOWN_NAME", "No matching name. Check capitalization or choose SMILES.")
    if mode == "auto" and any(ch in text for ch in "[]#=@/\\"):
        raise ChemistryError("INVALID_INPUT", "For an explicit structure, choose SMILES and look up again.")
    composition = parse_formula(text)
    if mode == "auto" and text.isascii():
        try:
            alternate = identify(text)
        except ChemistryError:
            pass
        else:
            if alternate.composition != composition or alternate not in BY_FORMULA.get(composition, []):
                return "ambiguous", composition, []
    return "composition", composition, BY_FORMULA.get(composition, [])
