"""Composition is a count of elements and a charge, independent of connectivity."""
from collections import Counter
from dataclasses import dataclass
import re

from rdkit import Chem

from .errors import ChemistryError

TABLE = Chem.GetPeriodicTable()
ELEMENTS = {TABLE.GetElementSymbol(n) for n in range(1, 119)}
SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
SUPERSCRIPTS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")
TOKEN = re.compile(r"([A-Z][a-z]?|\(|\))([0-9]*)")
# Keep familiar inorganic and ion labels in the UI. Other formulas use Hill order.
DISPLAY = {
    "ClNa": "NaCl", "ClK": "KCl", "CaCl2": "CaCl2", "CCaO3": "CaCO3",
    "CuO4S": "CuSO4", "MgO4S": "MgSO4", "CHNaO3": "NaHCO3", "HNaO": "NaOH",
    "ClH": "HCl", "H2O4S": "H2SO4", "H3N": "NH3", "H4N": "NH4", "HO": "OH",
    "H4N2": "N2H4", "CHN": "HCN", "O2S": "SO2", "O3S": "SO3",
}


@dataclass(frozen=True)
class Composition:
    elements: tuple[tuple[str, int], ...]
    charge: int = 0

    @classmethod
    def from_molecule(cls, molecule: Chem.Mol):
        atoms = Counter(a.GetSymbol() for a in Chem.AddHs(molecule).GetAtoms())
        return cls(tuple(sorted(atoms.items())), Chem.GetFormalCharge(molecule))

    @property
    def formula(self) -> str:
        atoms = dict(self.elements)
        if "C" in atoms:
            symbols = [s for s in ("C", "H") if s in atoms] + sorted(atoms.keys() - {"H", "C"})
        else:
            symbols = sorted(atoms)
        hill = "".join(s + (str(atoms[s]) if atoms[s] != 1 else "") for s in symbols)
        return DISPLAY.get(hill, hill)

    @property
    def label(self) -> str:
        if not self.charge:
            return self.formula
        number = f"^{abs(self.charge)}" if abs(self.charge) != 1 else ""
        return self.formula + number + ("+" if self.charge > 0 else "-")

    def data(self) -> dict:
        mass = sum(TABLE.GetAtomicWeight(symbol) * n for symbol, n in self.elements)
        return {"formula": self.formula, "mass": round(mass, 6),
                "charge": self.charge, "counts": dict(self.elements)}


def _charge(text: str) -> tuple[str, int]:
    """Read charge before translating counts so CO₃²⁻ cannot become CO32-."""
    text = text.replace("−", "-")
    super_match = re.search(r"[⁰¹²³⁴⁵⁶⁷⁸⁹]*[⁻⁺]$", text)
    caret = re.search(r"\^([0-9]*)([-+])$", text)
    signed = re.search(r"([-+])([0-9]*)$", text)
    if super_match:
        suffix = super_match[0].translate(SUPERSCRIPTS)
        position, digits, sign = super_match.start(), suffix[:-1], suffix[-1]
    elif caret:
        position, digits, sign = caret.start(), caret[1], caret[2]
    elif signed:
        position, digits, sign = signed.start(), signed[2], signed[1]
        if not digits and re.fullmatch(r"[A-Z][a-z]?[0-9]+", text[:position]):
            raise ChemistryError("INVALID_FORMULA", "Use an explicit charge such as Fe^3+ or Fe³⁺. "
                                 "Use a subscript for an atom count, as in O₂⁻.")
    else:
        return text, 0
    if digits.startswith("0") or len(digits) > 2:
        raise ChemistryError("INVALID_FORMULA", "Give a nonzero charge such as CO₃²⁻ or CO3^2-.")
    magnitude = int(digits or 1)
    return text[:position], magnitude if sign == "+" else -magnitude


def parse_formula(text: str) -> Composition:
    value, charge = _charge(text)
    value = value.translate(SUBSCRIPTS)
    stack = [Counter()]
    pos = 0
    while pos < len(value):
        token = TOKEN.match(value, pos)
        if not token:
            raise ChemistryError("INVALID_FORMULA", f"Check formula near character {pos + 1}. "
                                 "Use element symbols, counts, parentheses and one final charge.")
        part, digits = token.groups()
        if digits.startswith("0") or len(digits) > 5:
            raise ChemistryError("INVALID_COUNT", "Each atom count must be between 1 and 99,999.")
        count = int(digits or "1")
        if part == "(":
            if digits or len(stack) >= 5:
                raise ChemistryError("INVALID_FORMULA", "Use up to four nested groups with counts after each group.")
            stack.append(Counter())
        elif part == ")":
            if len(stack) == 1 or not stack[-1]:
                raise ChemistryError("INVALID_FORMULA", "Check for empty or unmatched parentheses.")
            group = stack.pop()
            stack[-1].update({key: n * count for key, n in group.items()})
        elif part in ELEMENTS:
            stack[-1][part] += count
        else:
            raise ChemistryError("INVALID_FORMULA", f"Unknown element {part}. Check upper and lower case.")
        if sum(stack[-1].values()) > 100_000:
            raise ChemistryError("INVALID_COUNT", "This workbench supports formulas up to 100,000 atoms.")
        pos = token.end()
    if len(stack) != 1 or not stack[0]:
        raise ChemistryError("INVALID_FORMULA", "Enter a complete formula and close any parentheses.")
    return Composition(tuple(sorted(stack[0].items())), charge)
