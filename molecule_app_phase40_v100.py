"""
Simple Molecule Builder and Viewer (Phase 15 - Stereochemistry Experimental)

Key fixes vs original:
- Correct handling of "higher-level" molecules by adding lightweight *structure templates*
  for common organic names (e.g., propanal, acetone) instead of forcing a single-central-atom model.
- More stable 2D placement:
  - Organic carbon chains are laid out as a backbone, then substituents are placed per-atom.
  - Generic molecules fall back to a breadth-first "radial" layout around a chosen root.
- Lone pairs are computed using an octet-style heuristic (bonding electrons -> lone pairs).

Notes / scope:
- This is still a lightweight educational visualizer, not a full cheminformatics engine:
  no rings, no stereochemistry, no aromaticity, no resonance, no charges, no parentheses parsing.
"""

from __future__ import annotations

PHASE1_VERSION="v70"  # phase23

import math
import re
from collections import defaultdict, deque
import random
import json
import os
from dataclasses import dataclass, field
from typing import Dict, List, Tuple, Optional

try:
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
except Exception:  # tkinter may be unavailable in some environments
    tk = None
    ttk = None
    filedialog = None
    messagebox = None



# --------------------- SMILES (basic) parsing for Phase 4 ---------------------
# This is a deliberately small subset:
# - atoms: organic subset (B C N O P S F Cl Br I), aromatic lowercase mapped to uppercase
# - bonds: -, =, # (single/double/triple); default single
# - branches: (...)
# - ring closures: digits 1-9 (single bond unless bond symbol before digit)
# - bracket atoms: [Cl], [NH4+], etc. (we read the element; we ignore charge/stereo)
_SMILES_ORGANIC = set(["B","C","N","O","P","S","F","Cl","Br","I"])
def _smiles_read_element(s: str, i: int):
    # Returns (symbol, new_i) or (None, i)
    if i >= len(s):
        return None, i
    ch = s[i]
    # bracket
    if ch == "[":
        j = s.find("]", i+1)
        if j == -1:
            raise ValueError("Unclosed bracket atom in SMILES.")
        inner = s[i+1:j]
        # element is leading capital or aromatic lower
        m = re.match(r"([A-Z][a-z]?|[bcnops])", inner)
        if not m:
            raise ValueError(f"Unsupported bracket atom in SMILES: [{inner}]")
        sym = m.group(1)
        if sym.islower():
            sym = sym.upper()
        return sym, j+1
    # two-letter halogens
    if i+1 < len(s) and s[i:i+2] in ("Cl","Br"):
        return s[i:i+2], i+2
    # aromatic single-letter
    if ch in "bcnops":
        return ch.upper(), i+1
    # single-letter element
    if ch.isalpha():
        return ch.upper(), i+1
    return None, i

def build_from_smiles(smiles: str) -> Molecule:
    smiles = smiles.strip()
    if smiles.lower().startswith("smiles:"):
        smiles = smiles.split(":",1)[1].strip()
    if not smiles:
        raise ValueError("Empty SMILES.")
    atoms: list[Atom] = []
    bonds: list[tuple[int,int,int]] = []
    stack: list[int] = []
    ring: dict[str, tuple[int,int]] = {}  # digit -> (atom_index, pending_bond_order)
    cur = None
    pending_bond = 1
    i = 0
    while i < len(smiles):
        ch = smiles[i]
        if ch.isspace():
            i += 1
            continue
        if ch in "-=#":
            pending_bond = {"-":1,"=":2,"#":3}[ch]
            i += 1
            continue
        if ch == "(":
            if cur is None:
                raise ValueError("Branch '(' with no current atom.")
            stack.append(cur)
            i += 1
            continue
        if ch == ")":
            if not stack:
                raise ValueError("Unmatched ')' in SMILES.")
            cur = stack.pop()
            i += 1
            continue
        if ch.isdigit():
            if cur is None:
                raise ValueError("Ring digit with no current atom.")
            d = ch
            if d in ring:
                other, bo = ring.pop(d)
                bo_use = pending_bond if pending_bond != 1 else bo
                bonds.append((other, cur, bo_use))
            else:
                ring[d] = (cur, pending_bond)
            pending_bond = 1
            i += 1
            continue
        # atom
        sym, ni = _smiles_read_element(smiles, i)
        if sym is None:
            raise ValueError(f"Unsupported SMILES character: '{ch}' at {i}")
        if sym not in PERIODIC_TABLE:
            raise ValueError(f"Element '{sym}' not supported in this app.")
        atoms.append(Atom(sym))
        new_idx = len(atoms)-1
        if cur is not None:
            bonds.append((cur, new_idx, pending_bond))
        cur = new_idx
        pending_bond = 1
        i = ni
    if stack:
        raise ValueError("Unmatched '(' in SMILES.")
    if ring:
        raise ValueError("Unclosed ring digit(s) in SMILES.")
    mol = Molecule(atoms=atoms, bonds=bonds)
    # Add implicit H to satisfy typical bond valence for common atoms.
    # This keeps SMILES input usable even when H is omitted (normal SMILES behavior).
    _add_implicit_hydrogens(mol)
    # Improve bond orders where neutral valence deficits remain (e.g., 'C=O' inferred sometimes).
    repair_neutral_valence(mol)
    return mol

def _add_implicit_hydrogens(mol: Molecule) -> None:
    # compute current bond order sum per atom
    n = len(mol.atoms)
    bos = [0]*n
    for a,b,o in mol.bonds:
        bos[a] += o
        bos[b] += o
    new_bonds = []
    for idx, atom in enumerate(mol.atoms):
        sym = atom.symbol
        if sym == "H":
            continue
        target = _target_bond_valence(sym)
        deficit = target - bos[idx]
        # heuristic: do not auto-H halogens beyond 0, and do not exceed 4 added H
        if deficit <= 0:
            continue
        if sym in ("F","Cl","Br","I"):
            continue
        deficit = min(deficit, 4)
        for _ in range(deficit):
            mol.atoms.append(Atom("H"))
            h_idx = len(mol.atoms)-1
            new_bonds.append((idx, h_idx, 1))
    mol.bonds.extend(new_bonds)


# --------------------- Periodic table (subset, extendable) ------------------
# "valence" here is valence electrons for the octet heuristic; "bond_valence" is typical bonding capacity.
PERIODIC_TABLE: Dict[str, Dict] = {
    "H":  {"Z": 1,  "mass": 1.008,  "en": 2.20, "valence": 1, "bond_valence": 1},
    "C":  {"Z": 6,  "mass": 12.011, "en": 2.55, "valence": 4, "bond_valence": 4},
    "N":  {"Z": 7,  "mass": 14.007, "en": 3.04, "valence": 5, "bond_valence": 3},
    "O":  {"Z": 8,  "mass": 15.999, "en": 3.44, "valence": 6, "bond_valence": 2},
    "F":  {"Z": 9,  "mass": 18.998, "en": 3.98, "valence": 7, "bond_valence": 1},
    "P":  {"Z": 15, "mass": 30.974, "en": 2.19, "valence": 5, "bond_valence": 5},
    "S":  {"Z": 16, "mass": 32.06,  "en": 2.58, "valence": 6, "bond_valence": 6},
    "Cl": {"Z": 17, "mass": 35.45,  "en": 3.16, "valence": 7, "bond_valence": 1},
    "Br": {"Z": 35, "mass": 79.904, "en": 2.96, "valence": 7, "bond_valence": 1},
    "I":  {"Z": 53, "mass": 126.90, "en": 2.66, "valence": 7, "bond_valence": 1},

    "Li": {"Z": 3, "mass": 6.94, "en": 0.98, "valence": 1, "bond_valence": 1},
    "Na": {"Z": 11, "mass": 22.99, "en": 0.93, "valence": 1, "bond_valence": 1},
    "K": {"Z": 19, "mass": 39.098, "en": 0.82, "valence": 1, "bond_valence": 1},
    "Mg": {"Z": 12, "mass": 24.305, "en": 1.31, "valence": 2, "bond_valence": 2},
    "Ca": {"Z": 20, "mass": 40.078, "en": 1.0, "valence": 2, "bond_valence": 2},
    "Al": {"Z": 13, "mass": 26.982, "en": 1.61, "valence": 3, "bond_valence": 3},
    "Fe": {"Z": 26, "mass": 55.845, "en": 1.83, "valence": 2, "bond_valence": 2},
    "Cu": {"Z": 29, "mass": 63.546, "en": 1.9, "valence": 2, "bond_valence": 2},
    "Zn": {"Z": 30, "mass": 65.38, "en": 1.65, "valence": 2, "bond_valence": 2},
    "Ag": {"Z": 47, "mass": 107.8682, "en": 1.93, "valence": 1, "bond_valence": 1},
}



# --------------------- Data classes ---------------------------------------
@dataclass
class Atom:
    """Lightweight atom container used throughout the app.

    Defaults are intentional: some helper parsers create Atom(symbol) and fill
    index/bonds later.
    """
    symbol: str
    index: int = -1
    bonds: List[Tuple[int, int]] = field(default_factory=list)  # (neighbor_index, bond_order)
    charge: int = 0  # formal charge, if known/assigned
    valence: Optional[int] = None  # typical valence target (optional hint)
    lone_pairs: int = 0
    pos: Tuple[float, float] = (0.0, 0.0)

    @property
    def element(self) -> str:
        # Some older code paths refer to atom.element
        return self.symbol


@dataclass
class Molecule:
    atoms: List[Atom]
    bonds: List[Tuple[int, int, int]]  # i, j, order
    formula: Dict[str, int]
    name_hint: Optional[str] = None
    warnings: List[str] = field(default_factory=list)
    net_charge: int = 0
    formal_charges: Dict[int, int] = field(default_factory=dict)
    formal_charge_sum: int = 0
# --------------------- Helper utilities ---------------------
def add_bond(atoms, bonds, i: int, j: int, order: int = 1) -> None:
    """Add a bond to the bond list and update each Atom's neighbor list.

    bonds: list of (i, j, order)
    atoms[k].bonds: list of (neighbor_index, bond_order)
    """
    bonds.append((i, j, int(order)))
    atoms[i].bonds.append((j, int(order)))
    atoms[j].bonds.append((i, int(order)))

def estimate_formal_charge(atom: Atom) -> Optional[int]:
    """Estimate formal charge using a simple Lewis-style electron bookkeeping.

    formal_charge = valence_electrons - (nonbonding_electrons + bonding_electrons/2)

    Notes:
    - This is a *visual/educational* estimate and will be unreliable for metals,
      resonance-stabilized ions, radicals, and hypervalent species.
    - Uses PERIODIC_TABLE['valence'] as valence electron count.
    """
    sym = getattr(atom, "symbol", None)
    if not sym or sym not in PERIODIC_TABLE:
        return None
    ve = PERIODIC_TABLE[sym].get("valence", None)
    if ve is None:
        return None
    lp = int(getattr(atom, "lone_pairs", 0) or 0)
    nonbond = 2 * lp
    bonding = 0
    for _nb, order in getattr(atom, "bonds", []) or []:
        try:
            bonding += int(order) * 2
        except Exception:
            bonding += 2
    fc = ve - (nonbond + bonding / 2.0)
    # round to nearest int (should be integer in this simplified model)
    return int(round(fc))

# --------------------- Formula parsing ------------------------------------

_ELEMENT_RE = re.compile(r"([A-Z][a-z]?)(\d*)")

# common name -> formula shortcuts (expandable)
NAME_TO_FORMULA = {
    "water": "H2O",
    "ammonia": "NH3",
    "methane": "CH4",
    "formaldehyde": "CH2O",
    "propanal": "C3H6O",
    "acetone": "C3H6O",
    "hydroxide": "OH-",
    "ammonium": "NH4+",
    "ammonium ion": "NH4+",
    "nitrate": "NO3-",
    "sulfate": "SO4-2",
    "carbonate": "CO3-2",
}

def _formula_read_number(s: str, i: int) -> tuple[int, int]:
    j = i
    while j < len(s) and s[j].isdigit():
        j += 1
    if j == i:
        return 1, i
    return int(s[i:j]), j

def _formula_read_element(s: str, i: int) -> tuple[str, int]:
    if i >= len(s) or not s[i].isalpha() or not s[i].isupper():
        raise ValueError(f"Expected an element symbol at position {i}.")
    # element is capital + optional lowercase
    sym = s[i]
    if i + 1 < len(s) and s[i + 1].islower():
        sym = s[i:i+2]
        i += 2
    else:
        i += 1
    if sym not in PERIODIC_TABLE:
        raise ValueError(f"Unknown element symbol: {sym}")
    return sym, i

def _parse_formula_segment(seg: str) -> dict[str, int]:
    # stack of count dicts for parentheses
    stack: list[defaultdict[str, int]] = [defaultdict(int)]
    i = 0
    while i < len(seg):
        ch = seg[i]
        if ch.isspace():
            i += 1
            continue
        if ch == "(":
            stack.append(defaultdict(int))
            i += 1
            continue
        if ch == ")":
            if len(stack) == 1:
                raise ValueError("Unmatched ')' in formula.")
            grp = stack.pop()
            i += 1
            mult, i = _formula_read_number(seg, i)
            for sym, cnt in grp.items():
                stack[-1][sym] += cnt * mult
            continue
        if ch.isupper():
            sym, i = _formula_read_element(seg, i)
            mult, i = _formula_read_number(seg, i)
            stack[-1][sym] += mult
            continue
        # We intentionally do not support brackets/charges in Phase 28 (handled later).
        raise ValueError(f"Unsupported character '{ch}' in formula at position {i}.")
    if len(stack) != 1:
        raise ValueError("Unmatched '(' in formula.")
    return dict(stack[0])

def parse_formula_advanced(formula: str) -> dict[str, int]:
    s = formula.strip().replace("·", ".")
    if not s:
        raise ValueError("Could not parse formula.")
    parts = [p for p in s.split(".") if p.strip()]
    total: defaultdict[str, int] = defaultdict(int)

    for part in parts:
        part = part.strip()
        # Allow leading multiplier on hydrate/adduct segments, e.g., "5H2O"
        mult, j = _formula_read_number(part, 0)
        rest = part[j:].strip()
        if not rest:
            raise ValueError("Dot segment missing formula after multiplier.")
        seg_counts = _parse_formula_segment(rest)
        for sym, cnt in seg_counts.items():
            total[sym] += cnt * mult

    return dict(total)

def parse_formula(user_text: str) -> tuple[dict[str, int], str | None]:
    """Parse a chemical formula.

    Phase 28 upgrade:
    - Supports parentheses, including nested groups: Ca(OH)2, Al2(SO4)3, (NH4)2SO4
    - Supports dot hydrates/adducts using '.' or '·': CuSO4·5H2O
    """
    s = user_text.strip()
    key = s.lower()
    name_hint = None
    if key in NAME_TO_FORMULA:
        name_hint = key
        s = NAME_TO_FORMULA[key]

    # Use advanced parser; fall back to legacy flat parsing only if needed
    try:
        counts = parse_formula_advanced(s)
    except Exception:
        matches = _ELEMENT_RE.findall(s)
        if not matches:
            raise ValueError("Could not parse formula.")
        counts2: dict[str, int] = defaultdict(int)
        for sym, cnt in matches:
            if sym not in PERIODIC_TABLE:
                raise ValueError(f"Unknown element symbol: {sym}")
            counts2[sym] += int(cnt) if cnt else 1
        counts = dict(counts2)

    return counts, name_hint

# common name -> formula shortcuts (expandable)
NAME_TO_FORMULA = {
    "water": "H2O",
    "ammonia": "NH3",
    "methane": "CH4",
    "formaldehyde": "CH2O",
    "propanal": "C3H6O",
    "acetone": "C3H6O",
}

def formula_to_string(counts: Dict[str, int]) -> str:
    """Render a formula string using a simple Hill-style ordering."""
    if not counts:
        return ""
    has_c = 'C' in counts and counts.get('C', 0) > 0
    parts = []
    if has_c:
        # C then H then others alphabetically
        for sym in ['C', 'H']:
            n = counts.get(sym, 0)
            if n:
                parts.append(sym + (str(n) if n != 1 else ""))
        for sym in sorted(k for k in counts.keys() if k not in ('C','H')):
            n = counts.get(sym, 0)
            if n:
                parts.append(sym + (str(n) if n != 1 else ""))
    else:
        for sym in sorted(counts.keys()):
            n = counts.get(sym, 0)
            if n:
                parts.append(sym + (str(n) if n != 1 else ""))
    return "".join(parts)

def molecular_mass(counts: Dict[str, int]) -> float:
    return sum(PERIODIC_TABLE[sym]["mass"] * c for sym, c in counts.items())


# --------------------- Structure templates --------------------------------

# --------------------- Charge parsing (Phase 33) ---------------------
def _parse_charge_suffix(s: str) -> tuple[str, int]:
    """Split an input like 'SO4-2', 'SO4^2-' or 'NH4+' into ('SO4', -2).

    Supported suffix styles (unicode minus '−' accepted):
      - Single sign:      NO3-   -> -1
      - Sign then digits: SO4-2  -> -2
      - Caret digits sign: SO4^2- -> -2
      - Repeated signs:   CO3--  -> -2

    If no charge suffix is present, returns (s, 0).
    """
    st = (s or "").strip().replace('−', '-').replace('–', '-')

    # caret form: BODY^2- or BODY^3+
    m = re.match(r"^(.*)\^(\d+)([\+\-])\s*$", st)
    if m:
        body, mag, sign = m.group(1).strip(), int(m.group(2)), m.group(3)
        return body, (mag if sign == '+' else -mag)

    # sign then digits: BODY-2 or BODY+3
    m = re.match(r"^(.*?)([\+\-])(\d+)\s*$", st)
    if m:
        body, sign, mag = m.group(1).strip(), m.group(2), int(m.group(3))
        return body, (mag if sign == '+' else -mag)

    # repeated signs at end: BODY-- or BODY+++
    m = re.match(r"^(.*?)([\+\-]{2,})\s*$", st)
    if m:
        body, signs = m.group(1).strip(), m.group(2)
        if set(signs) == {'+'}:
            return body, len(signs)
        if set(signs) == {'-'}:
            return body, -len(signs)
        # mixed signs -> not a charge suffix
        return st, 0

    # single sign: BODY+ or BODY-
    m = re.match(r"^(.*?)([\+\-])\s*$", st)
    if m:
        body, sign = m.group(1).strip(), m.group(2)
        return body, (1 if sign == '+' else -1)

    return st, 0

def parse_formula_with_charge(user_text: str) -> tuple[dict[str, int], str | None, int]:
    """Parse formula (with Phase 28 parentheses/hydrates) and an optional net charge suffix."""
    base, net_q = _parse_charge_suffix(user_text)
    counts, name_hint = parse_formula(base)
    return counts, name_hint, net_q

def build_from_template(name: str) -> Molecule:
    """
    Purpose-built connectivity for a few common names where the raw formula is ambiguous
    (e.g., C3H6O could be propanal or acetone).
    """
    if name == "water":
        # O with two H
        atoms = [Atom("O", 0, []), Atom("H", 1, []), Atom("H", 2, [])]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 1)
        add_bond(atoms, bonds, 0, 2, 1)
        counts = {"H": 2, "O": 1}
        return Molecule(atoms, bonds, counts, name_hint=name)

    if name == "ammonia":
        atoms = [Atom("N", 0, [])] + [Atom("H", i, []) for i in range(1, 4)]
        bonds: List[Tuple[int, int, int]] = []
        for i in range(1, 4):
            add_bond(atoms, bonds, 0, i, 1)
        counts = {"H": 3, "N": 1}
        return Molecule(atoms, bonds, counts, name_hint=name)

    if name == "methane":
        atoms = [Atom("C", 0, [])] + [Atom("H", i, []) for i in range(1, 5)]
        bonds: List[Tuple[int, int, int]] = []
        for i in range(1, 5):
            add_bond(atoms, bonds, 0, i, 1)
        counts = {"H": 4, "C": 1}
        return Molecule(atoms, bonds, counts, name_hint=name)

    if name == "formaldehyde":
        # H2C=O
        atoms = [Atom("C", 0, []), Atom("O", 1, []), Atom("H", 2, []), Atom("H", 3, [])]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 2)
        add_bond(atoms, bonds, 0, 2, 1)
        add_bond(atoms, bonds, 0, 3, 1)
        counts = {"C": 1, "H": 2, "O": 1}
        return Molecule(atoms, bonds, counts, name_hint=name)

    if name == "propanal":
        # CH3-CH2-CH=O (aldehyde): terminal carbonyl, extra H on carbonyl carbon
        atoms: List[Atom] = []
        # backbone C0-C1-C2, O3
        atoms.append(Atom("C", 0, []))
        atoms.append(Atom("C", 1, []))
        atoms.append(Atom("C", 2, []))
        atoms.append(Atom("O", 3, []))
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 1)
        add_bond(atoms, bonds, 1, 2, 1)
        add_bond(atoms, bonds, 2, 3, 2)  # carbonyl

        # Add hydrogens: C0=3, C1=2, C2=1 (aldehyde H)
        h_start = 4
        for _ in range(3):
            atoms.append(Atom("H", len(atoms), []))
            add_bond(atoms, bonds, 0, len(atoms)-1, 1)
        for _ in range(2):
            atoms.append(Atom("H", len(atoms), []))
            add_bond(atoms, bonds, 1, len(atoms)-1, 1)
        atoms.append(Atom("H", len(atoms), []))
        add_bond(atoms, bonds, 2, len(atoms)-1, 1)

        counts = {"C": 3, "H": 6, "O": 1}
        return Molecule(atoms, bonds, counts, name_hint=name)

    if name == "acetone":
        # (CH3)2C=O (ketone): carbonyl on middle carbon
        atoms: List[Atom] = []
        atoms.append(Atom("C", 0, []))
        atoms.append(Atom("C", 1, []))  # carbonyl carbon
        atoms.append(Atom("C", 2, []))
        atoms.append(Atom("O", 3, []))
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 1)
        add_bond(atoms, bonds, 1, 2, 1)
        add_bond(atoms, bonds, 1, 3, 2)

        # Hydrogens: C0=3, C2=3
        for _ in range(3):
            atoms.append(Atom("H", len(atoms), []))
            add_bond(atoms, bonds, 0, len(atoms)-1, 1)
        for _ in range(3):
            atoms.append(Atom("H", len(atoms), []))
            add_bond(atoms, bonds, 2, len(atoms)-1, 1)

        counts = {"C": 3, "H": 6, "O": 1}
        return Molecule(atoms, bonds, counts, name_hint=name)

    raise ValueError(f"No template available for '{name}'.")


# --------------------- Generic bonding model (fallback) --------------------



# --------------------- Ion templates (Phase 33) ---------------------
def build_from_ion_template(counts: dict[str, int], net_charge: int) -> Optional[Molecule]:
    """Return a purpose-built molecule for common intro-chem ions.

    This improves structural correctness where a pure 'bag of atoms' builder is ambiguous.
    Only triggers when the formula AND net charge match.
    """
    # Helper to compare formula counts exactly
    def eq(target: dict[str, int]) -> bool:
        return all(counts.get(k, 0) == v for k, v in target.items()) and all(target.get(k, 0) == v for k, v in counts.items())

    # Hydroxide: OH-
    if net_charge == -1 and eq({"O": 1, "H": 1}):
        atoms = [Atom("O", 0, []), Atom("H", 1, [])]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="hydroxide")
        mol.net_charge = net_charge
        return mol

    # Ammonium: NH4+
    if net_charge == +1 and eq({"N": 1, "H": 4}):
        atoms = [Atom("N", 0, [])] + [Atom("H", i, []) for i in range(1, 5)]
        bonds: List[Tuple[int, int, int]] = []
        for i in range(1, 5):
            add_bond(atoms, bonds, 0, i, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="ammonium")
        mol.net_charge = net_charge
        return mol

    # Hydronium: H3O+
    if net_charge == +1 and eq({"O": 1, "H": 3}):
        atoms = [Atom("O", 0, [])] + [Atom("H", i, []) for i in range(1, 4)]
        bonds: List[Tuple[int, int, int]] = []
        for i in range(1, 4):
            add_bond(atoms, bonds, 0, i, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="hydronium")
        mol.net_charge = net_charge
        return mol

    # Nitrate: NO3-
    # Canonical Lewis: one N=O, two N-O(-)
    if net_charge == -1 and eq({"N": 1, "O": 3}):
        atoms = [Atom("N", 0, []), Atom("O", 1, []), Atom("O", 2, []), Atom("O", 3, [])]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 2)
        add_bond(atoms, bonds, 0, 2, 1)
        add_bond(atoms, bonds, 0, 3, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="nitrate")
        mol.net_charge = net_charge
        return mol

    # Carbonate: CO3^2-
    # Canonical: one C=O, two C-O(-)
    if net_charge == -2 and eq({"C": 1, "O": 3}):
        atoms = [Atom("C", 0, []), Atom("O", 1, []), Atom("O", 2, []), Atom("O", 3, [])]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 2)
        add_bond(atoms, bonds, 0, 2, 1)
        add_bond(atoms, bonds, 0, 3, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="carbonate")
        mol.net_charge = net_charge
        return mol

    # Sulfate: SO4^2-
    # Canonical: two S=O, two S-O(-)
    if net_charge == -2 and eq({"S": 1, "O": 4}):
        atoms = [Atom("S", 0, [])] + [Atom("O", i, []) for i in range(1, 5)]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 2)
        add_bond(atoms, bonds, 0, 2, 2)
        add_bond(atoms, bonds, 0, 3, 1)
        add_bond(atoms, bonds, 0, 4, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="sulfate")
        mol.net_charge = net_charge
        return mol

    # Phosphate: PO4^3-
    # Canonical: one P=O, three P-O(-)
    if net_charge == -3 and eq({"P": 1, "O": 4}):
        atoms = [Atom("P", 0, [])] + [Atom("O", i, []) for i in range(1, 5)]
        bonds: List[Tuple[int, int, int]] = []
        add_bond(atoms, bonds, 0, 1, 2)
        add_bond(atoms, bonds, 0, 2, 1)
        add_bond(atoms, bonds, 0, 3, 1)
        add_bond(atoms, bonds, 0, 4, 1)
        mol = Molecule(atoms, bonds, dict(counts), name_hint="phosphate")
        mol.net_charge = net_charge
        return mol

    return None
def build_generic_molecule(counts: Dict[str, int]) -> Molecule:
    """
    Phase 2 generic builder: generate multiple plausible connectivities and choose the
    best one via a small scoring function (still rule-based, not molecule-specific).

    Goals:
    - Avoid impossible neutral structures (e.g., O with 1 single bond and 3 lone pairs unless no alternative)
    - Prefer common functional groups when supported by formula (e.g., carbonyl when DoU suggests unsaturation)
    - Keep a carbon backbone when carbon is present; avoid hetero-hetero chains in organics
    """

    # -------------------- helpers --------------------
    def target_bond_valence(sym: str) -> int:
        # "Typical" neutral bond order targets (not formal charge aware)
        if sym == 'H':
            return 1
        if sym in ('F', 'Cl', 'Br', 'I'):
            return 1
        if sym == 'O':
            return 2
        if sym == 'N':
            return 3
        if sym == 'C':
            return 4
        # allow expanded octet elements to use their PERIODIC_TABLE valence if provided
        if sym in ('S', 'P'):
            return 6
        return PERIODIC_TABLE.get(sym, {}).get('valence', 4)

    def degree_of_unsaturation(c: int, h: int, n: int, x: int) -> float:
        # DoU = (2C + 2 + N - H - X) / 2
        return (2*c + 2 + n - h - x) / 2.0

    def build_atoms_from_counts() -> List[Atom]:
        atoms: List[Atom] = []
        for sym, n in counts.items():
            for _ in range(n):
                atoms.append(Atom(symbol=sym, index=len(atoms), bonds=[]))
        return atoms

    def add_bond(atoms: List[Atom], bonds: List[Tuple[int,int,int]], i: int, j: int, order: int):
        if i == j:
            return
        # ensure no duplicate; if exists, upgrade
        for k, (a,b,o) in enumerate(bonds):
            if (a==i and b==j) or (a==j and b==i):
                if order > o:
                    bonds[k] = (a,b,order)
                    # update atom lists
                    atoms[i].bonds = [(nb, order if nb==j else o2) for (nb,o2) in atoms[i].bonds]
                    atoms[j].bonds = [(nb, order if nb==i else o2) for (nb,o2) in atoms[j].bonds]
                return
        bonds.append((i,j,order))
        atoms[i].bonds.append((j,order))
        atoms[j].bonds.append((i,order))

    def bond_order_sum(a: Atom) -> int:
        return sum(o for (_,o) in a.bonds)

    def has_h_neighbor(atoms: List[Atom], idx: int) -> bool:
        return any(atoms[nb].symbol=='H' for (nb,_) in atoms[idx].bonds)

    def _draw_molecule_global(self, mol):
        self.canvas.delete("all")
        # Precompute screen coordinates once for consistent drawing and label placement
        coords_screen = {k: self._to_screen(mol.atoms[k].pos[0], mol.atoms[k].pos[1]) for k in range(len(mol.atoms))}
        neighbor_map = {k: [] for k in range(len(mol.atoms))}
        bond_boxes = []

        # cache screen-space hit targets for atom picking (Phase 11)
        self._atom_screen = {}
        
        # bonds
        for (i, j, o) in mol.bonds:
            # Phase 34: resonance rendering override (drawing-only)
            try:
                if getattr(self, 'var_show_resonance', None) is not None and self.var_show_resonance.get():
                    forms = getattr(mol, 'resonance_forms', None)
                    if forms:
                        idx = int(getattr(self, 'resonance_index', 0)) % len(forms)
                        fmap = forms[idx]
                        key = (i, j) if i < j else (j, i)
                        if key in fmap:
                            o = fmap[key]
            except Exception:
                pass
            neighbor_map[i].append(j)
            neighbor_map[j].append(i)
            sxi, syi = coords_screen[i]
            sxj, syj = coords_screen[j]
        
            w = max(1, 2 * self.scale)
            bond_boxes.append(_segment_bbox(sxi, syi, sxj, syj, pad=(w * 0.5 + 6.0)))
            if o == 1:
                self.canvas.create_line(sxi, syi, sxj, syj, width=w)
            elif o == 2:
                # draw double bond as two parallel lines
                dx = syj - syi
                dy = sxi - sxj
                d = math.hypot(dx, dy) or 1.0
                ox, oy = (dx / d) * 4, (dy / d) * 4
                self.canvas.create_line(sxi + ox, syi + oy, sxj + ox, syj + oy, width=w)
                self.canvas.create_line(sxi - ox, syi - oy, sxj - ox, syj - oy, width=w)
        
        # aromatic ring circles (heuristic; toggleable)
        try:
            if getattr(self, 'var_show_aromatic', None) is not None and self.var_show_aromatic.get():
                cache = getattr(mol, '_render_cache', {}) or {}
                aromatic = cache.get('aromatic_cycles', [])
                for cyc in aromatic:
                    pts = [self._to_screen(mol.atoms[k].pos[0], mol.atoms[k].pos[1]) for k in cyc]
                    if not pts:
                        continue
                    cx = sum(p[0] for p in pts) / len(pts)
                    cy = sum(p[1] for p in pts) / len(pts)
                    r = sum(math.hypot(p[0]-cx, p[1]-cy) for p in pts) / len(pts)
                    r *= 0.45  # inner circle
                    w = max(1, 1.5 * self.scale)
                    self.canvas.create_oval(cx-r, cy-r, cx+r, cy+r, width=w)
        except Exception:
            pass

        # atoms + lone pairs
        show_labels = bool(self.var_show_labels.get()) if hasattr(self, 'var_show_labels') else True
        avoid_labels = bool(self.var_avoid_label_overlap.get()) if hasattr(self, 'var_avoid_label_overlap') else True
        label_items = []  # list of (atom_index, label_text)

        for idx, atom in enumerate(mol.atoms):
            # Skeletal mode: hide hydrogens attached to carbon and hide carbon labels
            if getattr(self, 'skeletal', False):
                if atom.symbol == 'H':
                    # skip H if it is bonded to carbon
                    if any(mol.atoms[nb].symbol == 'C' for nb, _ in atom.bonds):
                        continue
            x, y = atom.pos
            sx, sy = coords_screen[idx]
        
            # lone pairs (improvement):
            # - never draw on H
            # - place in unoccupied electron-domain directions using 2D VSEPR templates
            if atom.symbol != "H" and atom.lone_pairs > 0:
                lp_angles = _lone_pair_angles_2d(mol, atom)
                for ang in lp_angles:
                    # draw each lone pair as TWO close dots (reads as a "pair")
                    sep = math.radians(10)
                    for delta in (-sep / 2, sep / 2):
                        lx, ly = self._to_screen(
                            x + 16 * math.cos(ang + delta),
                            y + 16 * math.sin(ang + delta),
                        )
                        self.canvas.create_oval(lx - 2, ly - 2, lx + 2, ly + 2, fill="gray", outline="")
        
            # atom (skeletal-aware)
            if getattr(self, 'skeletal', False) and atom.symbol == 'C':
                # In skeletal mode, carbon is implicit: draw a small vertex dot without a label.
                r = 5 * self.scale
                item = self.canvas.create_oval(sx - r, sy - r, sx + r, sy + r, fill="black", outline="", tags=("atom", f"atom_{idx}"))
                self._atom_screen[idx] = (sx, sy, r, item)
            else:
                r = 16 * self.scale
                item = self.canvas.create_oval(sx - r, sy - r, sx + r, sy + r, fill="lightblue", outline="", tags=("atom", f"atom_{idx}"))
                self._atom_screen[idx] = (sx, sy, r, item)
            if show_labels and label:
                label_items.append((idx, label))
        
        # info
        


        # Draw labels after atoms/bonds so they stay readable; optionally avoid overlaps.
        if show_labels and label_items:
            font_px = max(8, int(10 * max(min(self.scale, 2.0), 0.6)))
            base_r = max(10.0, 24.0 * self.scale)
            if avoid_labels:
                placed = _place_labels_greedy(label_items, coords_screen, neighbor_map, bond_boxes, base_r, font_px)
            else:
                placed = {i: (coords_screen[i][0], coords_screen[i][1], None) for (i, _t) in label_items}
            for i, ttxt in label_items:
                if i in placed:
                    lx, ly, _bb = placed[i]
                else:
                    lx, ly = coords_screen[i]
                self.canvas.create_text(lx, ly, text=ttxt, font=("Segoe UI", font_px), tags=("mol","label", f"atom_{i}"))
    def compute_lone_pairs_neutral(atoms: List[Atom]):
        # hydrogen: 0; carbon: 0 (neutral-only model)
        for a in atoms:
            if a.symbol in ('H', 'C'):
                a.lone_pairs = 0
                continue
            # default octet/duet model for common main-group
            if a.symbol in ('F','Cl','Br','I'):
                # halogens: 3 lone pairs when single-bonded
                a.lone_pairs = 3 if bond_order_sum(a) <= 1 else max(0, 4 - bond_order_sum(a))
                continue
            if a.symbol == 'O':
                # oxygen: 2 lone pairs when valence satisfied
                # If it ends up single-bonded without H, that implies charge; still show 3 but penalize in scoring.
                bo = bond_order_sum(a)
                if bo >= 2:
                    a.lone_pairs = 2
                elif bo == 1:
                    a.lone_pairs = 2 if has_h_neighbor(atoms, a.index) else 3
                else:
                    a.lone_pairs = 4
                continue
            if a.symbol == 'N':
                bo = bond_order_sum(a)
                a.lone_pairs = 1 if bo <= 3 else 0
                continue
            # fallback
            bo = bond_order_sum(a)
            tv = target_bond_valence(a.symbol)
            a.lone_pairs = max(0, (tv - bo)//2)

    def score_candidate(atoms: List[Atom], bonds: List[Tuple[int,int,int]]) -> float:
        # Lower is better.
        score = 0.0
        def bond_sum(idx:int)->int:
            return sum(o for (_,o) in atoms[idx].bonds)

        # valence deviation penalties
        for a in atoms:
            tv = target_bond_valence(a.symbol)
            bo = bond_order_sum(a)
            if a.symbol == 'H':
                score += 5.0 * abs(tv - bo)
            elif a.symbol == 'C':
                score += 3.0 * abs(4 - bo)
            elif a.symbol == 'O':
                score += 2.0 * abs(2 - bo)
            elif a.symbol == 'N':
                score += 1.5 * abs(3 - bo)
            else:
                score += 1.0 * abs(tv - bo)

        # penalize hetero-hetero bonds in organics
        if counts.get('C',0) > 0:
            for (i,j,o) in bonds:
                si=atoms[i].symbol; sj=atoms[j].symbol
                if si!='C' and sj!='C' and (si!='H' and sj!='H'):
                    score += 10.0

        # implied-charge oxygen penalty (O single-bonded without H)
        for a in atoms:
            if a.symbol == 'O':
                bo = bond_order_sum(a)
                if bo == 1 and not has_h_neighbor(atoms, a.index):
                    score += 8.0

        # bonus for having at least one carbonyl when DoU suggests it
        c = counts.get('C',0)
        h = counts.get('H',0)
        n = counts.get('N',0)
        x = sum(counts.get(sym,0) for sym in ('F','Cl','Br','I'))
        dou = degree_of_unsaturation(c,h,n,x)
        has_carbonyl = any(
            (atoms[i].symbol=='C' and atoms[j].symbol=='O' and o>=2) or (atoms[i].symbol=='O' and atoms[j].symbol=='C' and o>=2)
            for (i,j,o) in bonds
        )

        if counts.get('O',0) > 0 and dou >= 1.0:
            if has_carbonyl:
                score -= 3.0

                # Prefer terminal carbonyl placement when multiple isomers are possible (aldehyde vs ketone).
                carbonyl_c = None
                for (i, j, o) in bonds:
                    if o < 2:
                        continue
                    si = atoms[i].symbol
                    sj = atoms[j].symbol
                    if (si == 'C' and sj == 'O') or (si == 'O' and sj == 'C'):
                        carbonyl_c = i if si == 'C' else j
                        break
                if carbonyl_c is not None:
                    c_neighbors = sum(1 for (nb, _) in atoms[carbonyl_c].bonds if atoms[nb].symbol == 'C')
                    if c_neighbors == 1:
                        score -= 1.0
                    if any(atoms[nb].symbol == 'H' for (nb, _) in atoms[carbonyl_c].bonds):
                        score -= 0.5
            else:
                score += 6.0

        # prefer using hydrogens on heteroatoms when available (alcohol/amine) if no carbonyl required
        if counts.get('O',0) > 0 and dou < 1.0:
            for a in atoms:
                if a.symbol=='O' and has_h_neighbor(atoms, a.index):
                    score -= 0.5

        return score


    # -------------------- candidate generation --------------------
    atoms_base = build_atoms_from_counts()

    # Inorganic / no-carbon fallback: the isomer/functional-group scoring below is aimed at organics.
    if counts.get('C', 0) == 0:
        atoms = atoms_base
        bonds: List[Tuple[int,int,int]] = []

        heavy = [a.index for a in atoms if a.symbol != 'H']
        if not heavy:
            # Only hydrogens: degenerate, keep unbonded
            return Molecule(atoms=atoms, bonds=bonds, formula=counts)

        central = heavy[0]
        # connect other heavy atoms to central
        for idx in heavy[1:]:
            add_bond(atoms, bonds, central, idx, 1)

        def cap(idx: int) -> int:
            return max(0, target_bond_valence(atoms[idx].symbol) - bond_order_sum(atoms[idx]))

        # attach hydrogens to heavy atoms with capacity, prefer central first
        h_ids = [a.index for a in atoms if a.symbol == 'H']
        for hi in h_ids:
            placed = False
            for host in [central] + [x for x in heavy if x != central]:
                if cap(host) > 0:
                    add_bond(atoms, bonds, host, hi, 1)
                    placed = True
                    break
            if not placed:
                add_bond(atoms, bonds, central, hi, 1)

        compute_lone_pairs_neutral(atoms)
        return Molecule(atoms=atoms, bonds=bonds, formula=counts)


    # Build index buckets
    c_idx = [a.index for a in atoms_base if a.symbol=='C']
    o_idx = [a.index for a in atoms_base if a.symbol=='O']
    n_idx = [a.index for a in atoms_base if a.symbol=='N']
    h_idx = [a.index for a in atoms_base if a.symbol=='H']
    hal_idx = [a.index for a in atoms_base if a.symbol in ('F','Cl','Br','I')]
    other_heavy = [a.index for a in atoms_base if a.symbol not in ('H','C','O','N','F','Cl','Br','I')]

    c = counts.get('C',0); h = counts.get('H',0); n = counts.get('N',0); x = sum(counts.get(sym,0) for sym in ('F','Cl','Br','I'))
    dou = degree_of_unsaturation(c,h,n,x)

    # candidate parameterization
    carbonyl_positions: List[Optional[int]] = [None]
    if c > 0 and len(o_idx) > 0 and dou >= 1.0:
        # try placing carbonyl on each carbon; terminal preference will be handled by scoring via H availability
        carbonyl_positions = c_idx[:]  # indices in atom list

    # For O==1 and dou==0, allow ether candidate (O bridging two carbons) if C>=2
    allow_ether = (c >= 2 and len(o_idx)==1 and dou < 1.0)

    best: Optional[Tuple[float, Molecule]] = None

    def build_candidate(carbonyl_c: Optional[int], ether_bridge: bool) -> Molecule:
        atoms = [Atom(symbol=a.symbol, index=a.index, bonds=[], lone_pairs=0, pos=(0.0,0.0)) for a in atoms_base]
        bonds: List[Tuple[int,int,int]] = []

        # 1) Carbon backbone (chain)
        if len(c_idx) >= 2:
            for a,b in zip(c_idx, c_idx[1:]):
                add_bond(atoms, bonds, a, b, 1)

        # 2) Attach "other heavy" and halogens as substituents to carbons (first carbon with capacity)
        # (Keep Phase 1 behavior: keep simple and avoid heavy-heavy chains when possible)
        def cap(idx: int) -> int:
            return max(0, target_bond_valence(atoms[idx].symbol) - bond_order_sum(atoms[idx]))

        # Attach halogens
        for hx in hal_idx:
            for ci in c_idx or [0]:
                if cap(ci) > 0:
                    add_bond(atoms, bonds, ci, hx, 1)
                    break

        # Attach other heavy atoms (non C/O/N/halogens) to first carbon with capacity
        for ox in other_heavy:
            for ci in c_idx or [0]:
                if cap(ci) > 0:
                    add_bond(atoms, bonds, ci, ox, 1)
                    break

        # 3) Oxygen handling
        used_o = set()

        if allow_ether and ether_bridge:
            # Make ether: C–O–C using the only oxygen, between two terminal carbons
            oi = o_idx[0]
            if len(c_idx) >= 2:
                add_bond(atoms, bonds, c_idx[0], oi, 1)
                add_bond(atoms, bonds, c_idx[-1], oi, 1)
                used_o.add(oi)

        # carbonyl oxygen (if requested)
        if carbonyl_c is not None and len(o_idx) > 0:
            # pick first unused oxygen for carbonyl
            oi = next((k for k in o_idx if k not in used_o), None)
            if oi is not None:
                add_bond(atoms, bonds, carbonyl_c, oi, 2)
                used_o.add(oi)

        # attach remaining oxygens as single bonds to carbons (will become -OH if H available)
        for oi in o_idx:
            if oi in used_o:
                continue
            # attach to a carbon with capacity; prefer same carbonyl carbon's neighbor? simple: any carbon with cap>0
            attached = False
            for ci in c_idx or [0]:
                if cap(ci) > 0:
                    add_bond(atoms, bonds, ci, oi, 1)
                    attached = True
                    break
            if not attached and c_idx:
                add_bond(atoms, bonds, c_idx[0], oi, 1)

        # 4) Nitrogen handling (simple: attach to carbon, then later H fills)
        for ni in n_idx:
            # if already connected (unlikely), skip
            if bond_order_sum(atoms[ni]) > 0:
                continue
            for ci in c_idx or [0]:
                if cap(ci) > 0:
                    add_bond(atoms, bonds, ci, ni, 1)
                    break

        # 5) Hydrogen filling:
        available_H = h_idx[:]

        # fill carbon valence first
        for ci in c_idx:
            while available_H and cap(ci) > 0:
                hi = available_H.pop(0)
                add_bond(atoms, bonds, ci, hi, 1)

        # then put H on O/N if they have capacity (alcohol/amine)
        # (Do not protonate carbonyl oxygen; already has bond order 2 typically)
        for oi in o_idx:
            if not available_H:
                break
            if bond_order_sum(atoms[oi]) == 1 and not has_h_neighbor(atoms, oi) and cap(oi) > 0:
                hi = available_H.pop(0)
                add_bond(atoms, bonds, oi, hi, 1)

        for ni in n_idx:
            while available_H and cap(ni) > 0:
                hi = available_H.pop(0)
                add_bond(atoms, bonds, ni, hi, 1)

        # any leftover H: attach to first carbon (rare)
        for hi in list(available_H):
            if c_idx:
                add_bond(atoms, bonds, c_idx[0], hi, 1)
            else:
                add_bond(atoms, bonds, 0, hi, 1)

        # compute lone pairs (neutral heuristic)
        compute_lone_pairs_neutral(atoms)

        return Molecule(atoms=atoms, bonds=bonds, formula=counts)

    # Create candidates
    ether_options = [False, True] if allow_ether else [False]

    for ether_bridge in ether_options:
        for carbonyl_c in carbonyl_positions:
            mol = build_candidate(carbonyl_c, ether_bridge)
            sc = score_candidate(mol.atoms, mol.bonds)
            # Deterministic tie-break: prefer lower score, then lexicographically smallest canonical signature.
            sig = (
                tuple(a.symbol for a in mol.atoms),
                tuple(sorted((min(i, j), max(i, j), int(o)) for (i, j, o) in mol.bonds)),
            )
            if best is None or sc < best[0] or (sc == best[0] and sig < best[1]):
                best = (sc, sig, mol)

    assert best is not None
    return best[2]


def assign_lone_pairs(mol: Molecule) -> None:
    """Assign lone pairs using a simple neutral-main-group heuristic.

    This intentionally avoids giving carbon lone pairs in neutral organic-style
    structures (a common failure mode of pure octet counting when the bonding
    model under-fills carbon with H).
    """
    for a in mol.atoms:
        sym = a.symbol
        if sym == "H":
            a.lone_pairs = 0
            continue

        bonding_e = sum(order * 2 for _, order in a.bonds)  # 2 electrons per bond order

        # Never place lone pairs on carbon in this simplified neutral model.
        if sym == "C":
            a.lone_pairs = 0
            continue

        # Default to octet for common 2nd-row main-group elements.
        target = 8

        remaining = max(0, target - bonding_e)
        lp = remaining // 2

        # Cap by typical maximum lone pairs in simple neutral species
        # (keeps things visually reasonable without charges/resonance).
        if sym in ("O", "S", "Se", "Te"):
            lp = min(lp, 3)
        elif sym in ("N", "P", "As", "Sb", "Bi"):
            lp = min(lp, 2)
        elif sym in ("F", "Cl", "Br", "I"):
            lp = min(lp, 3)

        a.lone_pairs = int(lp)

# --------------------- Neutral valence repair (pre-lone-pairs) ----------------



# --------------------- Formal charges (Phase 33) ---------------------
VALENCE_ELECTRONS: Dict[str, int] = {
    # main-group (intro-chem)
    "H": 1,
    "C": 4,
    "N": 5,
    "O": 6,
    "F": 7,
    "P": 5,
    "S": 6,
    "Cl": 7,
    "Br": 7,
    "I": 7,
    "B": 3,
    "Si": 4,
    # common anions/cations may include these; keep mapping conservative
}

def assign_formal_charges(mol: Molecule) -> None:
    """Compute formal charges from bond orders and lone pairs.

    Uses Lewis-style bookkeeping:
        FC = V - (N + B/2)
    where V = valence electrons, N = nonbonding electrons, B = bonding electrons.

    In terms of our representation:
        N = 2*lone_pairs
        B/2 = sum(bond_order)  (because each bond order corresponds to one shared pair)
    """
    fc_map: Dict[int, int] = {}
    total = 0
    for i, a in enumerate(mol.atoms):
        V = VALENCE_ELECTRONS.get(a.symbol)
        if V is None:
            # default to 0; also keeps metals from breaking the UI.
            fc = 0
        else:
            nonbonding = 2 * int(getattr(a, "lone_pairs", 0) or 0)
            bond_order_sum = sum(int(o) for (_nb, o) in (getattr(a, "bonds", []) or []))
            fc = int(V - (nonbonding + bond_order_sum))
        a.charge = fc
        fc_map[i] = fc
        total += fc

    mol.formal_charges = fc_map
    mol.formal_charge_sum = total

    # If the user specified a net charge, warn on mismatch.
    net_q = int(getattr(mol, "net_charge", 0) or 0)
    if net_q != 0 and total != net_q:
        mol.warnings.append(f"Formal charge sum ({total:+d}) does not match requested net charge ({net_q:+d}).")
def _target_bond_valence(sym: str) -> int:
    """
    Typical neutral 'bond valence' targets for a simplified intro-chem model.
    This is *not* formal valence electrons; it is the expected total bond order.
    """
    if sym == "H":
        return 1
    if sym == "C":
        return 4
    if sym == "N":
        return 3
    if sym == "O":
        return 2
    if sym in ("F", "Cl", "Br", "I"):
        return 1
    # fall back to periodic table hint if present
    bv = PERIODIC_TABLE.get(sym, {}).get("bond_valence")
    if isinstance(bv, int):
        return bv
    # conservative default
    return max(1, min(4, int(PERIODIC_TABLE.get(sym, {}).get("valence", 2) or 2)))

def _bond_order_sum(atom: Atom) -> int:
    return int(sum(order for _, order in atom.bonds))

def _set_bond_order(mol: Molecule, i: int, j: int, new_order: int) -> None:
    # update mol.bonds
    for k, (a, b, o) in enumerate(mol.bonds):
        if (a == i and b == j) or (a == j and b == i):
            mol.bonds[k] = (a, b, new_order)
            break
    # update per-atom adjacency
    ai = mol.atoms[i]
    aj = mol.atoms[j]
    ai.bonds = [(nb, (new_order if nb == j else o)) for (nb, o) in ai.bonds]
    aj.bonds = [(nb, (new_order if nb == i else o)) for (nb, o) in aj.bonds]

def repair_neutral_valence(mol: Molecule, max_iters: int = 32) -> None:
    """
    Attempt a light-weight neutral-valence 'repair' by upgrading bond orders where
    it reduces valence deficits. This prevents common artifacts like under-bonded
    carbons (which would otherwise force nonsensical carbon lone pairs).
    """
    # Allowed pairs for upgrading (kept conservative)
    allow = {
        ("C", "C"), ("C", "O"), ("C", "N"),
        ("N", "O"), ("S", "O"), ("P", "O"),
    }

    def cap(idx: int) -> int:
        a = mol.atoms[idx]
        return _target_bond_valence(a.symbol) - _bond_order_sum(a)

    for _ in range(max_iters):
        caps = {a.index: cap(a.index) for a in mol.atoms}
        improved = False

        # prioritize fixing carbon deficits first
        carbon_def = [i for i,a in enumerate(mol.atoms) if a.symbol=="C" and caps[a.index] > 0]
        # iterate bonds; upgrade if both endpoints have capacity and pair allowed
        for (i, j, order) in list(mol.bonds):
            if order >= 3:
                continue
            si = mol.atoms[i].symbol
            sj = mol.atoms[j].symbol
            pair = (si, sj) if (si, sj) in allow else (sj, si) if (sj, si) in allow else None
            if pair is None:
                continue
            if caps[i] <= 0 or caps[j] <= 0:
                continue

            # heuristics: prefer upgrades that involve a carbon with deficit
            if carbon_def and (i not in carbon_def and j not in carbon_def):
                continue

            # do not make O exceed typical valence target
            if si == "O" and _bond_order_sum(mol.atoms[i]) + 1 > _target_bond_valence("O"):
                continue
            if sj == "O" and _bond_order_sum(mol.atoms[j]) + 1 > _target_bond_valence("O"):
                continue

            _set_bond_order(mol, i, j, order + 1)
            improved = True
            break  # recompute caps after each change

        if not improved:
            break

    # record warnings for any remaining glaring deficits
    for a in mol.atoms:
        if a.symbol == "C":
            deficit = _target_bond_valence("C") - _bond_order_sum(a)
            if deficit > 0:
                mol.warnings.append(f"Carbon {a.index} under-bonded by {deficit} (structure may require charge/radical or different isomer).")

# --------------------- Placement ------------------------------------------
def place_organic_backbone(mol: Molecule) -> None:
    """
    Improved 2D placement for organic molecules.

    Strategy:
    1) Identify a carbon backbone (longest-ish chain) and place it on the x-axis.
    2) Place substituents around each backbone atom using simple electron-domain directions.
    3) Recursively place remaining neighbors.
    4) Run a small force-directed relaxation to reduce overlaps while keeping bond lengths stable.
    """
    atoms = mol.atoms
    if not atoms:
        return

    # --- helpers ---
    def is_heavy(idx: int) -> bool:
        return atoms[idx].symbol != "H"

    def heavy_neighbors(idx: int):
        return [nb for nb, _ in atoms[idx].bonds if is_heavy(nb)]

    def bond_order_sum(idx: int) -> int:
        return sum(order for _, order in atoms[idx].bonds)

    def ideal_dirs_for_domains(dom: int):
        """Return a list of direction angles (radians) for a given electron-domain count.

        These are simple 2D projections intended to be *readable* and broadly VSEPR-consistent.
        - 2: linear
        - 3: trigonal planar
        - 4: tetrahedral (projected as an 'X' / square for clarity)
        - 5: trigonal bipyramidal (evenly spaced in 2D)
        - 6: octahedral (evenly spaced in 2D)
        """
        if dom <= 1:
            return [0.0]
        if dom == 2:
            return [0.0, math.pi]
        if dom == 3:
            return [0.0, 2*math.pi/3, 4*math.pi/3]
        if dom == 4:
            return [math.pi/4, 3*math.pi/4, 5*math.pi/4, 7*math.pi/4]
        if dom == 5:
            return [0.0, 2*math.pi/5, 4*math.pi/5, 6*math.pi/5, 8*math.pi/5]
        # dom >= 6
        return [0.0, math.pi/3, 2*math.pi/3, math.pi, 4*math.pi/3, 5*math.pi/3]

    def angle_of(vx, vy):
        return math.atan2(vy, vx)

    def norm(vx, vy):
        d = (vx*vx + vy*vy) ** 0.5
        if d < 1e-6:
            return 0.0, 0.0, 1e-6
        return vx/d, vy/d, d

    def add_vec(x, y, ang, r):
        return (x + r*math.cos(ang), y + r*math.sin(ang))

    # --- identify backbone (prefer carbon chain) ---
    c_idx = [i for i,a in enumerate(atoms) if a.symbol == "C"]
    if not c_idx:
        # fall back to generic placement if no carbon
        place_generic_bfs(mol)
        return

    # Choose a start carbon: prefer terminal (1 heavy neighbor)
    terminals = [i for i in c_idx if len([nb for nb in heavy_neighbors(i) if atoms[nb].symbol=="C"]) <= 1]
    start = terminals[0] if terminals else c_idx[0]

    # Walk a chain greedily through carbon-carbon bonds to build a backbone
    chain = [start]
    prev = None
    cur = start
    while True:
        nxts = [nb for nb in heavy_neighbors(cur) if atoms[nb].symbol=="C" and nb != prev]
        if not nxts:
            break
        # choose the next with the most carbon neighbors (keeps us on main chain)
        nxts.sort(key=lambda j: len([x for x in heavy_neighbors(j) if atoms[x].symbol=="C"]), reverse=True)
        nxt = nxts[0]
        if nxt in chain:
            break
        chain.append(nxt)
        prev, cur = cur, nxt
        if len(chain) > len(c_idx) + 5:
            break

    # If chain is very short, just include all carbons in index order (better than nothing)
    if len(chain) < min(3, len(c_idx)):
        chain = c_idx[:]

    # --- initial positions: backbone on x axis ---
    x0, y0 = 250.0, 250.0
    bond_len = 110.0
    for k, ci in enumerate(chain):
        atoms[ci].pos = (x0 + k*bond_len, y0)

    placed = set(chain)

    # --- place substituents around backbone, reserving left/right for backbone bonds ---
    for k, ci in enumerate(chain):
        cx, cy = atoms[ci].pos
        # determine backbone bond directions present at this carbon
        occupied = []
        if k > 0:
            occupied.append(math.pi)  # left
        if k < len(chain)-1:
            occupied.append(0.0)      # right

        # electron domains: neighbors + lone pairs (approx; lone_pairs set later, but carbon will be 0 here)
        domains = max(2, len(atoms[ci].bonds) + atoms[ci].lone_pairs)  # carbon is at least sp3-ish in this simplified view
        dirs = ideal_dirs_for_domains(domains)
        # prefer up/down first so chains don't overlap
        preference = [math.pi/2, -math.pi/2, math.pi/3, -math.pi/3, 2*math.pi/3, -2*math.pi/3] + dirs

        # place heavy neighbors (non-backbone) first, then H
        nbs = [(nb, order) for nb, order in atoms[ci].bonds if nb not in chain]
        nbs.sort(key=lambda t: 0 if atoms[t[0]].symbol!="H" else 1)
        for nb, order in nbs:
            if nb in placed:
                continue
            # pick an angle not too close to occupied
            chosen = None
            for ang in preference:
                ok = True
                for occ in occupied:
                    # angular separation at least ~35 degrees
                    da = abs((ang-occ + math.pi)%(2*math.pi) - math.pi)
                    if da < math.radians(35):
                        ok = False
                        break
                if ok:
                    chosen = ang
                    break
            if chosen is None:
                chosen = random.choice(preference)
            atoms[nb].pos = add_vec(cx, cy, chosen, bond_len*0.9)
            placed.add(nb)
            occupied.append(chosen)

    # --- recursively place remaining heavy atoms (e.g., O connected to C, and their Hs) ---
    def place_from(parent: int, child: int):
        px, py = atoms[parent].pos
        cx, cy = atoms[child].pos
        # direction from parent->child is already defined
        vx, vy, _ = norm(cx-px, cy-py)
        base_ang = angle_of(vx, vy)

        occupied = []  # occupied absolute angles around this child

        # electron domains = bonded regions (one per neighbor) + lone pairs
        domains = max(2, len(atoms[child].bonds) + atoms[child].lone_pairs)
        template = ideal_dirs_for_domains(domains)

        # direction from child back to parent
        back_ang = base_ang + math.pi

        def wrap(a: float) -> float:
            return (a + math.pi) % (2*math.pi) - math.pi

        # rotate template so one slot points toward the parent
        best_k = min(range(len(template)), key=lambda k: abs(wrap(template[k] - back_ang)))
        rot = back_ang - template[best_k]
        allowed = [wrap(rot + t) for t in template]

        # mark the parent direction as occupied
        occupied.append(wrap(back_ang))

        # mark any *already placed* neighbors (rare) as occupied too
        for nb, _order in atoms[child].bonds:
            if nb == parent:
                continue
            if nb in placed:
                nx, ny = atoms[nb].pos
                ang = math.atan2(ny - cy, nx - cx)
                occupied.append(wrap(ang))

        def angle_sep(a: float, b: float) -> float:
            return abs(wrap(a - b))

        def pick_angle() -> float:
            # choose the allowed direction farthest (in minimum separation) from occupied
            best_ang = None
            best_score = -1.0
            for ang in allowed:
                score = min((angle_sep(ang, occ) for occ in occupied), default=math.pi)
                if score > best_score:
                    best_score = score
                    best_ang = ang
            # fallback
            return best_ang if best_ang is not None else back_ang + math.pi/2
        for nb, order in atoms[child].bonds:
            if nb == parent or nb in placed:
                continue
            chosen = pick_angle()
            # ensure we don't stack angles too close (35°); if too close, nudge to next best
            if any(angle_sep(chosen, occ) < math.radians(35) for occ in occupied):
                # remove the chosen from consideration temporarily
                tmp_allowed = allowed[:]
                if chosen in tmp_allowed:
                    tmp_allowed.remove(chosen)
                best_ang = None
                best_score = -1.0
                for ang in tmp_allowed:
                    score = min((angle_sep(ang, occ) for occ in occupied), default=math.pi)
                    if score > best_score:
                        best_score = score
                        best_ang = ang
                if best_ang is not None:
                    chosen = best_ang

            r = bond_len*0.75 if atoms[nb].symbol != "H" else bond_len*0.55
            atoms[nb].pos = add_vec(cx, cy, chosen, r)
            placed.add(nb)
            occupied.append(chosen)
            place_from(child, nb)

    # seed recursion from backbone
    for ci in chain:
        for nb, order in atoms[ci].bonds:
            if nb in placed:
                continue
            atoms[nb].pos = (atoms[ci].pos[0], atoms[ci].pos[1] + bond_len*0.75)
            placed.add(nb)
            place_from(ci, nb)

    # Place anything still unplaced near the center
    for i,a in enumerate(atoms):
        if a.pos == (0.0,0.0):
            a.pos = (x0, y0 + 200)

    # --- relaxation to reduce overlaps ---
    def relax(iterations=120):
        target = bond_len*0.9
        repel_dist = 85.0
        step = 0.06
        # precompute bond set
        bond_set = set()
        for i,a in enumerate(atoms):
            for nb, order in a.bonds:
                if i < nb:
                    bond_set.add((i, nb, order))

        pos = [list(a.pos) for a in atoms]
        for it in range(iterations):
            fx = [0.0]*len(atoms)
            fy = [0.0]*len(atoms)

            # springs for bonds
            for i,j,order in bond_set:
                xi, yi = pos[i]
                xj, yj = pos[j]
                vx, vy, d = norm(xj-xi, yj-yi)
                desired = target * (0.9 if order==2 else 1.0)
                k = 0.8
                diff = d - desired
                fx_i = k * diff * vx
                fy_i = k * diff * vy
                fx[i] += fx_i; fy[i] += fy_i
                fx[j] -= fx_i; fy[j] -= fy_i

            # repulsion for close non-bonded
            for i in range(len(atoms)):
                xi, yi = pos[i]
                for j in range(i+1, len(atoms)):
                    if any(nb==j for nb,_ in atoms[i].bonds):
                        continue
                    xj, yj = pos[j]
                    vx, vy, d = norm(xj-xi, yj-yi)
                    if d < repel_dist:
                        k = 1200.0
                        mag = k / max(d*d, 25.0)
                        fx[i] -= mag * vx
                        fy[i] -= mag * vy
                        fx[j] += mag * vx
                        fy[j] += mag * vy

            # integrate
            for i in range(len(atoms)):
                pos[i][0] += step * fx[i]
                pos[i][1] += step * fy[i]

        for i,a in enumerate(atoms):
            a.pos = (pos[i][0], pos[i][1])

    relax()

    # Phase 4: reduce edge crossings (best-effort)
    try:
        backbone = set(chain)
        mol._backbone = backbone

        # For large molecules, pin only backbone endpoints so the chain can still flex
        # enough to "uncross" itself. Pinning every backbone atom can freeze crossings.
        heavy_count = sum(1 for a in mol.atoms if getattr(a, "symbol", None) != "H")
        if heavy_count > 25:
            pinned = _backbone_endpoints(mol, backbone) or backbone
        else:
            pinned = backbone

        reduce_edge_crossings(mol, iterations=260, pinned=pinned)
        # adjacency used by force_relax
        adj = {i: [] for i in range(len(mol.atoms))}
        for a, b, _o in mol.bonds:
            adj[a].append(b)
            adj[b].append(a)
        force_relax(mol, adj, iterations=220, pinned=pinned)

        # Optional: deeper untangling pass (more iterations / smaller steps).
        if getattr(mol, "_deep_untangle", False):
            reduce_edge_crossings(mol, iterations=700, pinned=pinned)
            force_relax(mol, adj, iterations=520, pinned=pinned)
    except Exception:
        pass



# -------------------- Phase 4: layout quality helpers (edge crossing reduction) --------------------

def _ccw(ax, ay, bx, by, cx, cy):
    """Return True if points A,B,C are in counterclockwise order."""
    return (cy - ay) * (bx - ax) > (by - ay) * (cx - ax)


def _segments_intersect(a, b, c, d):
    """Proper segment intersection test (excluding colinear overlaps)."""
    ax, ay = a
    bx, by = b
    cx, cy = c
    dx, dy = d
    # Fast bbox reject
    if max(ax, bx) < min(cx, dx) or max(cx, dx) < min(ax, bx) or max(ay, by) < min(cy, dy) or max(cy, dy) < min(ay, by):
        return False
    # General position test
    ab_c = _ccw(ax, ay, bx, by, cx, cy)
    ab_d = _ccw(ax, ay, bx, by, dx, dy)
    cd_a = _ccw(cx, cy, dx, dy, ax, ay)
    cd_b = _ccw(cx, cy, dx, dy, bx, by)
    return (ab_c != ab_d) and (cd_a != cd_b)



def reduce_edge_crossings(mol: Molecule, iterations: int = 250, pinned: Optional[set] = None) -> None:
    """
    Heuristic crossing reduction for the current 2D embedding.
    - 'pinned' nodes are treated as immovable anchors (e.g., backbone/longest-chain).
    - Heavy atoms are allowed to move (slightly) to resolve crossings; H moves more.
    """
    if not mol.bonds or not mol.atoms:
        return

    pinned = pinned or set()

    # Build segments list once (endpoints are indices into mol.atoms)
    segs = [(a, b) for (a, b, order) in mol.bonds]

    def ccw(ax, ay, bx, by, cx, cy):
        return (cy - ay) * (bx - ax) > (by - ay) * (cx - ax)

    def intersect(a, b, c, d):
        if a in (c, d) or b in (c, d):
            return False
        ax, ay = mol.atoms[a].pos
        bx, by = mol.atoms[b].pos
        cx, cy = mol.atoms[c].pos
        dx, dy = mol.atoms[d].pos
        return (ccw(ax, ay, cx, cy, dx, dy) != ccw(bx, by, cx, cy, dx, dy) and
                ccw(ax, ay, bx, by, cx, cy) != ccw(ax, ay, bx, by, dx, dy))

    def w(i: int) -> float:
        # movement weight: hydrogens move most, heavy atoms move some, pinned move none
        if i in pinned:
            return 0.0
        sym = getattr(mol.atoms[i], "symbol", "?")
        return 1.0 if sym == "H" else 0.35

    # Nudge magnitude (scaled as we iterate)
    for it in range(iterations):
        moved = False
        step = 0.55 * (1.0 - (it / max(1, iterations)))
        # Early exit if no crossings this round
        any_cross = False

        for (a, b) in segs:
            for (c, d) in segs:
                if (a, b) == (c, d):
                    continue
                if intersect(a, b, c, d):
                    any_cross = True
                    # Pull the two segments apart by moving endpoints away from the intersection zone
                    ax, ay = mol.atoms[a].pos
                    bx, by = mol.atoms[b].pos
                    cx, cy = mol.atoms[c].pos
                    dx, dy = mol.atoms[d].pos

                    # Use midpoints as a crude "intersection region"
                    m1x, m1y = (ax + bx) / 2.0, (ay + by) / 2.0
                    m2x, m2y = (cx + dx) / 2.0, (cy + dy) / 2.0
                    vx, vy = (m1x - m2x), (m1y - m2y)
                    norm = math.hypot(vx, vy) + 1e-9
                    vx, vy = vx / norm, vy / norm

                    for i, sgn in ((a, +1), (b, +1), (c, -1), (d, -1)):
                        wi = w(i)
                        if wi <= 0:
                            continue
                        px, py = mol.atoms[i].pos
                        mol.atoms[i].pos = (px + sgn * vx * step * wi, py + sgn * vy * step * wi)
                        moved = True

        if not any_cross and not moved:
            break


def force_relax(mol: Molecule, adj: Dict[int, List[Tuple[int, int]]], iterations: int = 220, pinned: Optional[set] = None) -> None:
    """
    Force-directed relaxation (springs + repulsion + mild gravity) on current 2D positions.
    Intended as a post-pass to improve readability; keeps 'pinned' anchors fixed.
    """
    n = len(mol.atoms)
    if n <= 1:
        return
    pinned = pinned or set()

    # Parameterize by size
    area = max(1.0, float(n) * 22.0)
    k = math.sqrt(area / float(n))  # ideal distance
    step0 = 0.9

    def movable_weight(i: int) -> float:
        if i in pinned:
            return 0.0
        sym = getattr(mol.atoms[i], "symbol", "?")
        return 1.0 if sym == "H" else 0.45

    # Unique undirected edge list
    edges = []
    seen = set()
    for a, nbrs in adj.items():
        for b, order in nbrs:
            if a == b:
                continue
            key = (a, b) if a < b else (b, a)
            if key in seen:
                continue
            seen.add(key)
            edges.append(key)

    for it in range(iterations):
        t = step0 * (1.0 - it / max(1, iterations))

        disp = [(0.0, 0.0) for _ in range(n)]

        # Repulsion
        for i in range(n):
            xi, yi = mol.atoms[i].pos
            for j in range(i + 1, n):
                xj, yj = mol.atoms[j].pos
                dx = xi - xj
                dy = yi - yj
                dist = math.hypot(dx, dy) + 1e-9
                f = (k * k) / dist
                rx = (dx / dist) * f
                ry = (dy / dist) * f
                di = disp[i]
                dj = disp[j]
                disp[i] = (di[0] + rx, di[1] + ry)
                disp[j] = (dj[0] - rx, dj[1] - ry)

        # Springs
        for a, b in edges:
            ax, ay = mol.atoms[a].pos
            bx, by = mol.atoms[b].pos
            dx = ax - bx
            dy = ay - by
            dist = math.hypot(dx, dy) + 1e-9
            f = (dist * dist) / k
            sx = (dx / dist) * f
            sy = (dy / dist) * f
            da = disp[a]
            db = disp[b]
            disp[a] = (da[0] - sx, da[1] - sy)
            disp[b] = (db[0] + sx, db[1] + sy)

        # Centroid gravity to prevent drift
        cx = sum(a.pos[0] for a in mol.atoms) / n
        cy = sum(a.pos[1] for a in mol.atoms) / n

        for i in range(n):
            wi = movable_weight(i)
            if wi <= 0:
                continue
            x, y = mol.atoms[i].pos
            dx, dy = disp[i]
            dx += (cx - x) * 0.06
            dy += (cy - y) * 0.06

            norm = math.hypot(dx, dy)
            if norm > 1e-9:
                dx = (dx / norm) * min(norm, t) * wi
                dy = (dy / norm) * min(norm, t) * wi
                mol.atoms[i].pos = (x + dx, y + dy)

def _heavy_backbone_path(mol: Molecule) -> set[int]:
    """Return a set of heavy-atom indices forming an approximate 'backbone' path.

    Purpose: when doing crossing-reduction for large molecules, we want to keep the
    main chain relatively stable while allowing side-chains and hydrogens to move.
    We approximate the backbone as the diameter path of the heavy-atom graph.
    """
    if not getattr(mol, "atoms", None):
        return set()
    n = len(mol.atoms)
    heavy = [i for i,a in enumerate(mol.atoms) if getattr(a, "symbol", None) != "H"]
    if len(heavy) <= 2:
        return set(heavy)

    # build heavy adjacency
    adj = {i: [] for i in heavy}
    for a,b,order in getattr(mol, "bonds", []):
        if a in adj and b in adj:
            adj[a].append(b); adj[b].append(a)

    def bfs_far(src: int):
        from collections import deque
        q=deque([src])
        dist={src:0}
        parent={src:-1}
        while q:
            u=q.popleft()
            for v in adj.get(u,[]):
                if v not in dist:
                    dist[v]=dist[u]+1
                    parent[v]=u
                    q.append(v)
        if not dist:
            return src, parent
        far=max(dist, key=lambda k: dist[k])
        return far, parent

    start = heavy[0]
    u,_ = bfs_far(start)
    v,parent = bfs_far(u)

    # reconstruct u->v path
    path=set()
    cur=v
    while cur!=-1 and cur in parent:
        path.add(cur)
        cur=parent[cur]
    # ensure u included
    path.add(u)
    return path


def _backbone_endpoints(mol: Molecule, backbone: set[int]) -> set[int]:
    """Return 1-2 endpoint atoms from a backbone set (heavy-atom path).

    We treat endpoints as backbone atoms that have only one neighbor *within the backbone*.
    If that fails (e.g., cycle), we fall back to two far-ish atoms from the backbone.
    """
    if not backbone:
        return set()
    # build backbone-induced adjacency
    badj = {i: [] for i in backbone}
    for a, b, order in getattr(mol, "bonds", []):
        if a in badj and b in badj:
            badj[a].append(b)
            badj[b].append(a)

    endpoints = [i for i, nbrs in badj.items() if len(nbrs) <= 1]
    if len(endpoints) >= 2:
        return set(endpoints[:2])
    if len(endpoints) == 1:
        # choose a second as the farthest by BFS over backbone graph
        from collections import deque
        src = endpoints[0]
        q = deque([src])
        dist = {src: 0}
        while q:
            u = q.popleft()
            for v in badj.get(u, []):
                if v not in dist:
                    dist[v] = dist[u] + 1
                    q.append(v)
        far = max(dist, key=lambda k: dist[k]) if dist else src
        return {src, far}

    # No endpoints found (likely a cycle). Pick two atoms that are far-ish.
    bb = list(backbone)
    if len(bb) == 1:
        return {bb[0]}
    # crude: pick atom and farthest-by-euclid
    a0 = bb[0]
    ax, ay = getattr(mol.atoms[a0], "pos", (0.0, 0.0))
    far = a0
    best = -1.0
    for j in bb[1:]:
        bx, by = getattr(mol.atoms[j], "pos", (0.0, 0.0))
        d2 = (bx - ax) ** 2 + (by - ay) ** 2
        if d2 > best:
            best = d2
            far = j
    return {a0, far}




def count_edge_crossings(mol: Molecule) -> int:
    edges = [(i, j) for (i, j, _o) in mol.bonds]
    n = 0
    for e1 in range(len(edges)):
        a, b = edges[e1]
        pa = mol.atoms[a].pos
        pb = mol.atoms[b].pos
        for e2 in range(e1 + 1, len(edges)):
            c, d = edges[e2]
            if a in (c, d) or b in (c, d):
                continue
            pc = mol.atoms[c].pos
            pd = mol.atoms[d].pos
            if _segments_intersect(pa, pb, pc, pd):
                n += 1
    return n


def _force_directed_improve(mol: Molecule, restarts: int = 6, iters: int = 260) -> None:
    """Force-directed post-layout used only to improve readability (reduce overlaps/crossings).

    We keep chemistry out of this: it's strictly a 2D graph drawing improvement pass.
    """
    import random, math

    if len(mol.atoms) <= 2 or len(mol.bonds) == 0:
        return

    # If there are no crossings and the drawing already has good spread, skip.
    base_cross = count_edge_crossings(mol)
    if base_cross == 0 and len(mol.atoms) < 30:
        return

    # Snapshot original positions
    orig = [a.pos for a in mol.atoms]

    def score() -> float:
        # primary: crossings; secondary: overlaps; tertiary: extreme edge lengths
        cross = count_edge_crossings(mol)
        # overlap penalty
        overlap = 0.0
        for i in range(len(mol.atoms)):
            xi, yi = mol.atoms[i].pos
            for j in range(i + 1, len(mol.atoms)):
                xj, yj = mol.atoms[j].pos
                d2 = (xi - xj) ** 2 + (yi - yj) ** 2
                if d2 < 28.0 ** 2:
                    overlap += (28.0 ** 2 - d2)
        # edge length variance-ish
        lens = []
        for (u, v, _o) in mol.bonds:
            xu, yu = mol.atoms[u].pos
            xv, yv = mol.atoms[v].pos
            lens.append(math.hypot(xu - xv, yu - yv))
        if lens:
            m = sum(lens) / len(lens)
            var = sum((L - m) ** 2 for L in lens) / len(lens)
        else:
            var = 0.0
        return cross * 1_000_000.0 + overlap * 8.0 + var * 2.0

    best_positions = orig
    best_score = float('inf')

    # Precompute adjacency for forces
    adj = [[] for _ in mol.atoms]
    for (u, v, _o) in mol.bonds:
        adj[u].append(v)
        adj[v].append(u)

    # Preferred bond length
    k = 70.0

    for r in range(restarts):
        # start from original + jitter (more jitter for later restarts)
        jitter = 6.0 + r * 3.0
        for i, a in enumerate(mol.atoms):
            ox, oy = orig[i]
            a.pos = (ox + random.uniform(-jitter, jitter), oy + random.uniform(-jitter, jitter))

        for _ in range(iters):
            disp = [(0.0, 0.0) for _ in mol.atoms]

            # repulsion
            for i in range(len(mol.atoms)):
                xi, yi = mol.atoms[i].pos
                dx_sum = 0.0
                dy_sum = 0.0
                for j in range(len(mol.atoms)):
                    if i == j:
                        continue
                    xj, yj = mol.atoms[j].pos
                    dx = xi - xj
                    dy = yi - yj
                    d2 = dx * dx + dy * dy + 1e-9
                    f = (k * k) / d2
                    dx_sum += (dx / math.sqrt(d2)) * f
                    dy_sum += (dy / math.sqrt(d2)) * f
                disp[i] = (disp[i][0] + dx_sum, disp[i][1] + dy_sum)

            # attraction along edges
            for u in range(len(mol.atoms)):
                xu, yu = mol.atoms[u].pos
                for v in adj[u]:
                    if v < u:
                        continue
                    xv, yv = mol.atoms[v].pos
                    dx = xu - xv
                    dy = yu - yv
                    dist = math.hypot(dx, dy) + 1e-9
                    f = (dist * dist) / k
                    fx = (dx / dist) * f
                    fy = (dy / dist) * f
                    dux, duy = disp[u]
                    dvx, dvy = disp[v]
                    disp[u] = (dux - fx, duy - fy)
                    disp[v] = (dvx + fx, dvy + fy)

            # crossing-avoidance: if edges cross, apply a small perpendicular push to endpoints.
            # This is an extra heuristic (not physical) that helps large/loopy molecules (e.g., peptides).
            crossings = 0
            edges = [(u,v) for (u,v,_o) in mol.bonds]
            for e1 in range(len(edges)):
                a,b = edges[e1]
                pa = mol.atoms[a].pos; pb = mol.atoms[b].pos
                for e2 in range(e1+1, len(edges)):
                    c,d = edges[e2]
                    if a in (c,d) or b in (c,d):
                        continue
                    pc = mol.atoms[c].pos; pd = mol.atoms[d].pos
                    if _segments_intersect(pa, pb, pc, pd):
                        crossings += 1
                        # push endpoints along normals
                        ax, ay = pa; bx, by = pb
                        cx, cy = pc; dx, dy = pd
                        # normal for segment ab
                        nabx, naby = (-(by-ay), (bx-ax))
                        lab = math.hypot(nabx, naby) + 1e-9
                        nabx, naby = nabx/lab, naby/lab
                        # normal for segment cd
                        ncdx, ncdy = (-(dy-cy), (dx-cx))
                        lcd = math.hypot(ncdx, ncdy) + 1e-9
                        ncdx, ncdy = ncdx/lcd, ncdy/lcd
                        push = 18.0
                        dux, duy = disp[a]; disp[a] = (dux + nabx*push, duy + naby*push)
                        dux, duy = disp[b]; disp[b] = (dux + nabx*push, duy + naby*push)
                        dvx, dvy = disp[c]; disp[c] = (dvx - ncdx*push, dvy - ncdy*push)
                        dvx, dvy = disp[d]; disp[d] = (dvx - ncdx*push, dvy - ncdy*push)
            # slightly reduce temperature if we are still crossing a lot
            if crossings > 0:
                pass


            # mild gravity to keep things centered
            cx = sum(a.pos[0] for a in mol.atoms) / len(mol.atoms)
            cy = sum(a.pos[1] for a in mol.atoms) / len(mol.atoms)

            temp = max(3.0, 14.0 * (1.0 - (_ / max(1, iters))))
            for i, a in enumerate(mol.atoms):
                dx, dy = disp[i]
                # gravity
                gx = -(a.pos[0] - cx) * 0.03
                gy = -(a.pos[1] - cy) * 0.03
                dx += gx
                dy += gy
                d = math.hypot(dx, dy) + 1e-9
                # limit movement
                step = min(temp, d)
                a.pos = (a.pos[0] + (dx / d) * step, a.pos[1] + (dy / d) * step)

        # Final crossing push pass
        reduce_edge_crossings(mol, iterations=260, step=0.55)

        s = score()
        if s < best_score:
            best_score = s
            best_positions = [a.pos for a in mol.atoms]

    # apply best
    for a, p in zip(mol.atoms, best_positions):
        a.pos = p

def place_generic_bfs(mol: Molecule) -> None:
    """
    Generic layout for non-organic or unknown structures.
    Places nodes in rings around a chosen root using BFS layering.
    """
    atoms = mol.atoms
    if not atoms:
        return

    # pick root: first non-H if possible
    root = 0
    for a in atoms:
        if a.symbol != "H":
            root = a.index
            break

    atoms[root].pos = (250.0, 250.0)

    placed = {root}
    q = deque([(root, 0, None)])  # (idx, depth, parent)
    layer_counts: Dict[int, int] = defaultdict(int)

    while q:
        idx, depth, parent = q.popleft()
        # neighbors to place
        nbs = [nb for nb, _ in atoms[idx].bonds if nb not in placed]
        if not nbs:
            continue

        layer = depth + 1
        layer_counts[layer] += len(nbs)

        # spread around a circle dependent on layer
        r = 95.0 + 45.0 * layer
        base_angle = 0.0
        if parent is not None:
            # bias away from parent direction
            px, py = atoms[parent].pos
            x, y = atoms[idx].pos
            base_angle = math.atan2(y - py, x - px)

        for k, nb in enumerate(nbs):
            ang = base_angle + (2 * math.pi) * (k / max(1, len(nbs)))
            x, y = atoms[idx].pos
            atoms[nb].pos = (x + r * math.cos(ang), y + r * math.sin(ang))
            placed.add(nb)
            q.append((nb, layer, idx))

    # any unplaced nodes (rare): drop near root
    for a in atoms:
        if a.pos == (0.0, 0.0):
            a.pos = (250.0 + (a.index % 5) * 25.0, 250.0 + (a.index // 5) * 25.0)


def place_atoms(mol: Molecule) -> None:
    # High-value special cases where a generic graph layout is visually misleading.
    # Water: bent (~104.5°), not linear.
    is_water_like = (
        mol.formula.get("H", 0) == 2
        and mol.formula.get("O", 0) == 1
        and sum(mol.formula.values()) == 3
    )
    if is_water_like:
        O = next((a for a in mol.atoms if a.symbol == "O"), None)
        hs = [a for a in mol.atoms if a.symbol == "H"]
        if O is not None and len(hs) >= 2:
            O.pos = (250.0, 250.0)
            r = 95.0
            theta = math.radians(104.5)
            # Center the "bend" to the left so the molecule doesn't look like a straight line.
            a1 = math.pi - theta / 2
            a2 = math.pi + theta / 2
            hs[0].pos = (O.pos[0] + r * math.cos(a1), O.pos[1] + r * math.sin(a1))
            hs[1].pos = (O.pos[0] + r * math.cos(a2), O.pos[1] + r * math.sin(a2))
        return

    # Try organic backbone placement first when carbon count is >= 2
    if sum(1 for a in mol.atoms if a.symbol == "C") >= 2:
        place_organic_backbone(mol)

        # Improve readability for large/complex graphs (crossing reduction / decluttering)
        _force_directed_improve(mol, restarts=(10 if len(mol.atoms)>=40 else 6), iters=(420 if len(mol.atoms)>=40 else 260))
    else:
        place_generic_bfs(mol)

    # Phase 13: extra backbone-pinned crossing reduction for very large molecules.
    # This is primarily for long chains/peptides where random initial 2D projection can
    # create persistent crossings.
    if len(mol.atoms) >= 30:
        try:
            pinned = _heavy_backbone_path(mol)
            if pinned:
                reduce_edge_crossings(mol, iterations=(520 if len(mol.atoms) < 80 else 340), step=0.65, pinned=pinned)
                # final gentle polish pass
                reduce_edge_crossings(mol, iterations=140, step=0.35, pinned=pinned)
        except Exception:
            pass


# --------------------- Property calculations ------------------------------
def compute_dipole_approx(mol: Molecule) -> float:
    # approximate dipole as vector sum of bond dipoles: (EN_diff) * unit_vector
    vx = 0.0
    vy = 0.0
    for (i, j, order) in mol.bonds:
        ai = mol.atoms[i]
        aj = mol.atoms[j]
        en_i = PERIODIC_TABLE.get(ai.symbol, {}).get("en", 0.0) or 0.0
        en_j = PERIODIC_TABLE.get(aj.symbol, {}).get("en", 0.0) or 0.0
        en_diff = en_j - en_i

        xi, yi = ai.pos
        xj, yj = aj.pos
        dx = xj - xi
        dy = yj - yi
        d = math.hypot(dx, dy)
        if d == 0:
            continue
        ux, uy = dx / d, dy / d
        mag = abs(en_diff) * order
        vx += mag * ux
        vy += mag * uy
    return math.hypot(vx, vy)

def can_hydrogen_bond(mol: Molecule) -> bool:
    # donor: H bonded to N/O/F; acceptor: N/O/F with lone pairs
    for a in mol.atoms:
        if a.symbol in ("N", "O", "F"):
            if a.lone_pairs > 0:
                return True
            for nb, _ in a.bonds:
                if mol.atoms[nb].symbol == "H":
                    return True
    return False


# --------------------- Phase 7: Layered layout to reduce edge crossings ---------------------

def _pick_layout_root(mol: Molecule) -> int:
    """Pick a reasonable root for layout: first non-H, else 0."""
    for a in mol.atoms:
        if a.symbol != "H":
            return a.index
    return 0

def _is_tree_graph(mol: Molecule) -> bool:
    n = len(mol.atoms)
    m = len(mol.bonds)
    if n <= 1:
        return True
    # Connectedness check (ignoring H still matters, but keep it simple)
    adj = build_adjacency(mol)
    seen = set()
    stack = [0]
    while stack:
        u = stack.pop()
        if u in seen:
            continue
        seen.add(u)
        for v,_ in adj.get(u,[]):
            if v not in seen:
                stack.append(v)
    connected = (len(seen) == n)
    return connected and (m == n - 1)

def _find_small_cycles_undirected(adj: dict, max_len: int = 8):
    """Return a list of simple cycles (as lists of vertex indices) up to max_len.

    This is a lightweight, general-purpose cycle finder intended for drawing/layout,
    not for rigorous chemical perception. It is kept conservative for speed and
    to avoid duplicate cycles.
    """
    cycles = []
    seen = set()

    # adjacency as sets for quick membership
    adj_sets = {u: set(vs) for u, vs in adj.items()}

    def canon(cyc):
        # canonical rotation + direction (smallest tuple)
        n = len(cyc)
        # ensure cycle is closed? assume not; make it not closed
        seq = list(cyc)
        # rotate so smallest node first
        mins = min(range(n), key=lambda i: seq[i])
        r1 = tuple(seq[mins:] + seq[:mins])
        r2 = tuple(reversed(r1))
        return min(r1, r2)

    for start in sorted(adj_sets.keys()):
        stack = [(start, [start])]
        while stack:
            u, path = stack.pop()
            if len(path) > max_len:
                continue
            for v in adj_sets.get(u, ()):
                if v == start and len(path) >= 3:
                    cyc = path[:]  # do not repeat start
                    key = canon(cyc)
                    if key not in seen:
                        seen.add(key)
                        cycles.append(list(key))
                    continue
                if v in path:
                    continue
                # enforce an ordering constraint to reduce duplicates:
                # don't visit nodes smaller than start, so start is minimal in cycle
                if v < start:
                    continue
                stack.append((v, path + [v]))
    return cycles




def detect_cycles(mol: "Molecule", max_cycle_len: int = 8):
    """Compatibility helper.

    Older phases referenced `detect_cycles()`. The current renderer/cache uses
    `_find_small_cycles_undirected()` on an adjacency list. This wrapper keeps
    those call sites working.

    Returns a list of cycles, each as a list of atom indices.
    """
    try:
        adj = build_adjacency(mol)
    except Exception:
        # build minimal adjacency from bonds
        adj = {i: [] for i in range(len(getattr(mol, "atoms", [])))}
        for a, b, _o in getattr(mol, "bonds", []) or []:
            adj[a].append(b); adj[b].append(a)
    return _find_small_cycles_undirected(adj, max_len=int(max_cycle_len))

def _bond_order_map(mol: Molecule) -> dict[frozenset[int], int]:
    """Return a map {frozenset({i,j}): order} for quick bond-order lookup."""
    m = {}
    for i, j, o in getattr(mol, 'bonds', []):
        key = frozenset((int(i), int(j)))
        # keep the max in case duplicates appear
        m[key] = max(int(o), int(m.get(key, 0)))
    return m

def _is_aromatic_cycle(mol: Molecule, cycle: list[int]) -> bool:
    """Heuristic aromaticity for 6-membered rings: alternating single/double."""
    if len(cycle) != 6:
        return False
    # require mostly sp2-like elements (C/N/others allowed but keep simple)
    for idx in cycle:
        sym = getattr(mol.atoms[idx], 'symbol', getattr(mol.atoms[idx], 'element', ''))
        if sym not in ('C', 'N', 'O', 'S', 'P'):
            return False
    bo = _bond_order_map(mol)
    orders = []
    for a, b in zip(cycle, cycle[1:] + cycle[:1]):
        orders.append(bo.get(frozenset((a, b)), 1))
    if all(o == 1 for o in orders) or all(o == 2 for o in orders):
        return False
    # check alternation 1/2
    ok1 = all(orders[i] == (1 if i % 2 == 0 else 2) for i in range(6))
    ok2 = all(orders[i] == (2 if i % 2 == 0 else 1) for i in range(6))
    return ok1 or ok2

def _pick_best_cycle(cycles):
    """Prefer 6- and 5-member rings (typical in many drawings)."""
    if not cycles:
        return None
    pref = {6: 0, 5: 1, 7: 2, 4: 3, 3: 4, 8: 5}
    def score(cyc):
        return (pref.get(len(cyc), 99), len(cyc))
    return sorted(cycles, key=score)[0]



def _cycle_overlap(a: list[int], b: list[int]) -> float:
    sa, sb = set(a), set(b)
    if not sa or not sb:
        return 0.0
    return len(sa & sb) / float(min(len(sa), len(sb)))

def _cycle_pref_key(mol: Molecule, cyc: list[int]) -> tuple:
    """Sort key: prefer aromatic-ish 6/5, then other mid rings, then shorter/longer."""
    n = len(cyc)
    # detect aromatic if all bonds along cycle are order 1.5 or aromatic flag (best-effort)
    aromatic = 0
    try:
        idx_set = set(cyc)
        # consecutive edges
        for i in range(n):
            u = cyc[i]
            v = cyc[(i + 1) % n]
            bo = None
            for a, b, order in mol.bonds:
                if (a == u and b == v) or (a == v and b == u):
                    bo = order
                    break
            if bo is None:
                aromatic = 0
                break
            if abs(float(bo) - 1.5) < 1e-6:
                aromatic = 1
            elif int(bo) != 1:
                aromatic = 0
                break
    except Exception:
        aromatic = 0

    pref = {6: 0, 5: 1, 7: 2, 4: 3, 8: 4, 3: 5}.get(n, 99)
    return (0 if aromatic else 1, pref, n)

def _pick_ring_seeds(mol: Molecule, cycles: list[list[int]], max_rings: int = 3) -> list[list[int]]:
    """Pick a small set of cycles that are likely to represent 'rings' for layout seeding.

    We avoid picking cycles that heavily overlap, so fused systems still get a sensible
    primary ring seed plus at most a couple secondary anchors.
    """
    if not cycles:
        return []
    cycles_sorted = sorted(cycles, key=lambda c: _cycle_pref_key(mol, c))
    chosen: list[list[int]] = []
    for cyc in cycles_sorted:
        if len(chosen) >= max_rings:
            break
        if all(_cycle_overlap(cyc, ch) < 0.6 for ch in chosen):
            chosen.append(cyc)
    if not chosen:
        chosen = [sorted(cycles, key=len)[0]]
    return chosen

def layered_layout(mol: Molecule, layer_sep: float = 90.0, node_sep: float = 70.0) -> None:
    '''
    A fast, readable 2D layout that:
      1) Seeds ring atoms onto regular polygons (multiple ring seeds supported)
      2) Builds BFS layers outward from those seeds (or from a backbone root)
      3) Applies a light force-directed refinement with edge-crossing penalties
    '''
    adj = build_adjacency(mol)
    n = len(mol.atoms)

    # --- 1) pick ring seeds (if any) ---
    cycles = detect_cycles(mol, max_cycle_len=9)
    ring_seeds = _pick_ring_seeds(mol, cycles, max_rings=3)
    ring_nodes: set[int] = set()
    for cyc in ring_seeds:
        ring_nodes |= set(cyc)

    # Choose a root. If we have ring nodes, layout is ring-anchored. Otherwise, pick a "center" heavy atom.
    root = None
    if ring_nodes:
        root = next(iter(sorted(ring_nodes)))
    else:
        heavy = [i for i, a in enumerate(mol.atoms) if a.symbol != "H"]
        root = heavy[0] if heavy else 0

    # --- 2) BFS layering ---
    from collections import deque
    layer = {root: 0}
    parent = {root: None}
    q = deque([root])

    # multi-source: if ring seeds exist, seed all ring nodes at layer 0
    if ring_nodes:
        layer = {}
        parent = {}
        q = deque()
        for r in sorted(ring_nodes):
            layer[r] = 0
            parent[r] = None
            q.append(r)

    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in layer:
                layer[v] = layer[u] + 1
                parent[v] = u
                q.append(v)

    # Anything disconnected: place far away as additional components
    max_layer = max(layer.values()) if layer else 0
    for i in range(n):
        if i not in layer:
            max_layer += 2
            layer[i] = max_layer
            parent[i] = None

    # Group nodes by layer
    layers: dict[int, list[int]] = {}
    for i, L in layer.items():
        layers.setdefault(L, []).append(i)

    # --- 3) initial coordinates (simple layered) ---
    pos: dict[int, list[float]] = {}

    # Layer 0: distribute along x
    layer0 = sorted(layers.get(0, []))
    for idx, node in enumerate(layer0):
        pos[node] = [(idx - (len(layer0) - 1) / 2.0) * node_sep, 0.0]

    # Subsequent layers: spread children under parents
    for L in sorted(k for k in layers.keys() if k != 0):
        nodes = sorted(layers[L])
        # group by parent
        groups: dict[Optional[int], list[int]] = {}
        for node in nodes:
            groups.setdefault(parent.get(node), []).append(node)

        # allocate x around parent x
        for p, children in groups.items():
            base_x = 0.0
            if p is not None and p in pos:
                base_x = pos[p][0]
            for j, node in enumerate(sorted(children)):
                x = base_x + (j - (len(children) - 1) / 2.0) * node_sep * 0.85
                y = L * layer_sep
                pos[node] = [x, y]

    # --- 4) override ring seed positions with regular polygons ---
    if ring_seeds:
        # establish initial ring centers based on current pos (or default)
        centers: list[list[float]] = []
        radii: list[float] = []
        for cyc in ring_seeds:
            xs, ys = [], []
            for node in cyc:
                if node in pos:
                    xs.append(pos[node][0])
                    ys.append(pos[node][1])
            cx = (sum(xs) / len(xs)) if xs else 0.0
            cy = (sum(ys) / len(ys)) if ys else 0.0
            centers.append([cx, cy])
            radius = max(60.0, node_sep * len(cyc) / (2.0 * math.pi))
            radii.append(radius)

        # separate ring centers to avoid overlap (coarse repulsion)
        for _ in range(40):
            moved = False
            for i in range(len(centers)):
                for j in range(i + 1, len(centers)):
                    dx = centers[j][0] - centers[i][0]
                    dy = centers[j][1] - centers[i][1]
                    dist = math.hypot(dx, dy) + 1e-6
                    target = (radii[i] + radii[j]) * 1.35
                    if dist < target:
                        push = (target - dist) * 0.35
                        ux, uy = dx / dist, dy / dist
                        centers[i][0] -= ux * push
                        centers[i][1] -= uy * push
                        centers[j][0] += ux * push
                        centers[j][1] += uy * push
                        moved = True
            if not moved:
                break

        # lay each ring as a polygon about its center
        for cyc, (cx, cy), radius in zip(ring_seeds, centers, radii):
            cyc = list(cyc)
            k = len(cyc)
            # modest rotation: aromatic-like rings look nicer rotated
            angle0 = -math.pi / 2.0
            if k == 6:
                angle0 += math.pi / 6.0
            for t, node in enumerate(cyc):
                ang = angle0 + (2.0 * math.pi * t) / k
                pos[node] = [cx + radius * math.cos(ang), cy + radius * math.sin(ang)]

    # --- 5) attach any remaining nodes without coords (fallback) ---
    for i in range(n):
        if i not in pos:
            pos[i] = [0.0, layer.get(i, 0) * layer_sep]

    # write into mol
    for i in range(n):
        mol.atoms[i].x, mol.atoms[i].y = pos[i][0], pos[i][1]

    # --- 6) reduce crossings and refine ---
    pinned = set(ring_nodes) if ring_nodes else set()
    reduce_edge_crossings(mol, iterations=220, pinned=pinned)
    _force_directed_improve(mol, iterations=180, pinned=pinned)
    reduce_edge_crossings(mol, iterations=160, pinned=pinned)


def place_atoms_phase7(mol: Molecule) -> None:
    """
    Phase 7 placement policy:
    - Small molecules: keep prior organic/BFS/ring heuristics
    - Large molecules: prefer layered layout (reduces crossings significantly for peptide-like graphs)
    - Always finish with force-directed refinement (bounded cost)
    """
    n = len(mol.atoms)
    if n <= 1:
        return

    # Use layered layout for larger graphs or when crossings are likely.
    # Keep it simple: if > 24 atoms OR not a tree, start layered.
    if n > 24 or (not _is_tree_graph(mol)):
        layered_layout(mol)
    else:
        place_atoms(mol)  # existing phase 6 logic

    # Final readability improvements
    try:
        _force_directed_improve(mol, restarts=4 if n < 60 else 2, iters=220 if n < 60 else 140)
    except Exception:
        pass


# --------------------- VSEPR geometry reporting (Phase 4) ---------------------
_VSEPR_TABLE = {
    2: ("linear", "linear", "180°"),
    3: ("trigonal planar", {0: ("trigonal planar","120°"), 1: ("bent","<120°")}, None),
    4: ("tetrahedral", {0: ("tetrahedral","109.5°"), 1: ("trigonal pyramidal","~107°"), 2: ("bent","~104.5°")}, None),
    5: ("trigonal bipyramidal", {0: ("trigonal bipyramidal","90°/120°"), 1: ("seesaw","<90°/<120°"), 2: ("T-shaped","~90°"), 3: ("linear","180°")}, None),
    6: ("octahedral", {0: ("octahedral","90°"), 1: ("square pyramidal","<90°"), 2: ("square planar","90°")}, None),
}


def build_adjacency(mol):
    """Return adjacency dict: atom_index -> list of (neighbor_index, bond_order)."""
    adj = {i: [] for i in range(len(mol.atoms))}
    for i, j, order in getattr(mol, "bonds", []):
        # be tolerant: some code may store as dict or Bond objects
        try:
            oi = int(i); oj = int(j); oo = int(order)
        except Exception:
            continue
        adj[oi].append((oj, oo))
        adj[oj].append((oi, oo))
    return adj



# -------------------------
# Formal charge + resonance
# -------------------------

_VALENCE_ELECTRONS = {
    "H": 1,
    "B": 3,
    "C": 4,
    "N": 5,
    "O": 6,
    "F": 7,
    "P": 5,
    "S": 6,
    "Cl": 7,
    "Br": 7,
    "I": 7,
}

def compute_formal_charges(mol):
    """Compute per-atom formal charges from current bonds + lone pairs.
    FC = valence_e - (nonbonding_e + bonding_e/2)
       = valence_e - (2*lone_pairs + sum(bond_order))
    Returns dict idx->int (missing elements default to 0).
    """
    adj = build_adjacency(mol)
    charges = {}
    for idx, atom in enumerate(getattr(mol, "atoms", [])):
        sym = getattr(atom, "symbol", None) or getattr(atom, "element", None) or ""
        ve = _VALENCE_ELECTRONS.get(sym, None)
        if ve is None:
            charges[idx] = 0
            continue
        lp = 0
        try:
            lp = int(getattr(mol, "lone_pairs", {}).get(idx, (sym, 0))[1])
        except Exception:
            lp = 0
        bond_order_sum = 0
        for (nbr, order) in adj.get(idx, []):
            try:
                bond_order_sum += int(order)
            except Exception:
                pass
        fc = int(round(ve - (2 * lp + bond_order_sum)))
        charges[idx] = fc
    return charges
def charge_to_superscript(fc: int) -> str:
    """Return a Unicode superscript string for a formal charge (e.g., -1 -> ⁻, +2 -> ⁺²)."""
    if not fc:
        return ""
    sup_digits = {0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹"}
    sign = "⁺" if fc > 0 else "⁻"
    mag = abs(int(fc))
    if mag == 1:
        return sign
    parts = [sign]
    for ch in str(mag):
        parts.append(sup_digits.get(int(ch), ch))
    return "".join(parts)


# -----------------------------
# Chemistry depth: hybridization + partial charges
# -----------------------------

_PAULING_EN = {
    "H": 2.20, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "P": 2.19, "S": 2.58, "Cl": 3.16, "Br": 2.96, "I": 2.66,
    "B": 2.04, "Si": 1.90, "Se": 2.55,
}

def compute_hybridization(mol):
    """Return dict atom_index -> hybridization label using steric number.

    Steric number ~= (#sigma bonds) + (lone pairs).
    Multiple bonds count as one sigma domain.
    """
    adj = build_adjacency(mol)
    hyb = {}
    for i, atom in enumerate(mol.atoms):
        if atom.symbol == "H":
            hyb[i] = ""
            continue
        neighbors = adj.get(i, [])
        sigma = len(neighbors)
        lp = int(mol.lone_pairs.get(i, 0))
        steric = sigma + lp
        if steric == 2:
            label = "sp"
        elif steric == 3:
            label = "sp2"
        elif steric == 4:
            label = "sp3"
        elif steric == 5:
            label = "sp3d"
        elif steric == 6:
            label = "sp3d2"
        elif steric <= 1:
            label = ""
        else:
            label = f"SN{steric}"
        hyb[i] = label
    return hyb


def compute_partial_charges(mol, scale=0.10):
    """Heuristic partial charge estimate from electronegativity differences.

    Not a quantum calculation. Useful for educational intuition only.
    """
    q = {i: 0.0 for i in range(len(mol.atoms))}
    for a, b, order in mol.bonds:
        ea = _PAULING_EN.get(mol.atoms[a].symbol)
        eb = _PAULING_EN.get(mol.atoms[b].symbol)
        if ea is None or eb is None:
            continue
        diff = ea - eb
        # If diff > 0, atom a is more electronegative => a gets negative partial charge.
        delta = scale * diff * float(order)
        q[a] += -delta
        q[b] += +delta
    for k in q:
        if abs(q[k]) < 1e-6:
            q[k] = 0.0
    return q


def detect_resonance_groups(mol):
    """Very lightweight resonance heuristic.
    We flag centers that have 2+ equivalent neighbors (same element) where
    one bond is double and the others are single (e.g., NO3-, SO3, carboxylates).
    Returns list of dicts: {center, neighbors, forms}.
    """
    adj = build_adjacency(mol)
    groups = []
    atoms = getattr(mol, "atoms", [])
    for c in range(len(atoms)):
        # group neighbors by element
        by_el = {}
        for (nbr, order) in adj.get(c, []):
            el = getattr(atoms[nbr], "symbol", "") or getattr(atoms[nbr], "element", "")
            by_el.setdefault(el, []).append((nbr, int(order)))
        for el, lst in by_el.items():
            if len(lst) < 2:
                continue
            orders = [o for (_, o) in lst]
            if 2 in orders and 1 in orders:
                dbl = [n for (n, o) in lst if o == 2]
                sgl = [n for (n, o) in lst if o == 1]
                # require at least one single AND one double among equivalent atoms
                if dbl and sgl:
                    groups.append({
                        "center": c,
                        "neighbors": [n for (n, _) in lst],
                        "forms": len(lst),
                        "element": el,
                    })
    # de-duplicate identical groups
    uniq = {}
    for g in groups:
        key = (g["center"], tuple(sorted(g["neighbors"])))
        uniq[key] = g
    return list(uniq.values())

def vsepr_electron_geometry(domains: int) -> str:
    """Return the electron-domain geometry from the steric number (bonding regions + lone pairs)."""
    d = int(domains)
    if d <= 0:
        return "unknown"
    return {
        1: "linear (degenerate)",
        2: "linear",
        3: "trigonal planar",
        4: "tetrahedral",
        5: "trigonal bipyramidal",
        6: "octahedral",
        7: "pentagonal bipyramidal",
    }.get(d, f"unknown ({d} domains)")


def vsepr_molecular_shape(domains: int, lone_pairs: int) -> str:
    """Return the molecular shape (approx.) given total domains and lone pairs.
    This is a heuristic VSEPR mapping; unusual hypervalent/ionic cases may differ.
    """
    d = int(domains)
    e = max(0, int(lone_pairs))

    # Common central-atom VSEPR cases
    if d == 2:
        return "linear"
    if d == 3:
        return {0: "trigonal planar", 1: "bent"}.get(e, "bent (rare)")
    if d == 4:
        return {0: "tetrahedral", 1: "trigonal pyramidal", 2: "bent"}.get(e, "bent/linear (rare)")
    if d == 5:
        return {
            0: "trigonal bipyramidal",
            1: "seesaw",
            2: "T-shaped",
            3: "linear",
        }.get(e, "linear/unknown (rare)")
    if d == 6:
        return {
            0: "octahedral",
            1: "square pyramidal",
            2: "square planar",
            3: "T-shaped (rare)",
            4: "linear (rare)",
        }.get(e, "unknown (rare)")
    if d == 7:
        return {
            0: "pentagonal bipyramidal",
            1: "pentagonal pyramidal",
            2: "pentagonal planar (rare)",
        }.get(e, "unknown (rare)")

    return f"unknown ({d} domains, {e} lone pairs)"

def vsepr_summary(mol: Molecule, *, compact: bool | None = None, max_lines: int = 80) -> list[str]:
    """Summarize VSEPR domains + shapes.

    Domain count = (number of bonded atoms) + (lone pairs on central atom).

    For large molecules, a compact mode is used by default to avoid flooding the UI:
    we prefer hetero atoms and carbons in "interesting" bonding environments (multiple bonds,
    non-tetrahedral coordination, etc.). This is strictly a reporting choice and does not
    affect the underlying structure.
    """
    adj = build_adjacency(mol)

    # Auto-compact for large molecules unless explicitly overridden.
    if compact is None:
        compact = len(mol.atoms) > 40

    # Precompute bond-order / degree metrics.
    deg = [0] * len(mol.atoms)
    max_bo = [0] * len(mol.atoms)
    for i, atom in enumerate(mol.atoms):
        deg[i] = len({j for (j, _o) in adj[i] if j != i})
        max_bo[i] = 0 if not adj[i] else max([o for (_j, o) in adj[i]] or [0])

    def is_interesting(i: int) -> bool:
        a = mol.atoms[i]
        if a.symbol == "H":
            return False
        if a.symbol != "C":
            return True  # hetero atoms always included
        # Carbons with multiple bonds, odd degree, or nonzero lone pairs are interesting.
        if max_bo[i] >= 2:
            return True
        if deg[i] != 4:
            return True
        if int(getattr(a, "lone_pairs", 0) or 0) != 0:
            return True
        return False

    # Choose which atoms to report.
    indices: list[int] = []
    if compact:
        indices = [i for i in range(len(mol.atoms)) if is_interesting(i)]
        # If compact selection is too small (e.g., hydrocarbons), fall back to all non-H.
        if len(indices) < 6:
            indices = [i for i, a in enumerate(mol.atoms) if a.symbol != "H"]
    else:
        indices = [i for i, a in enumerate(mol.atoms) if a.symbol != "H"]

    lines: list[str] = []
    truncated = 0

    for idx, i in enumerate(indices):
        if len(lines) >= max_lines:
            truncated = len(indices) - idx
            break

        atom = mol.atoms[i]
        bonded_count = deg[i]
        lp = int(getattr(atom, "lone_pairs", 0) or 0)
        domains = bonded_count + lp

        geom = vsepr_electron_geometry(domains)
        shape = vsepr_molecular_shape(domains, lp)

        # AXE notation (A = central atom, X = bonded atoms, E = lone pairs)
        axe = f"AX{bonded_count}E{lp}" if lp else f"AX{bonded_count}"

        lines.append(
            f"Atom {i} ({atom.symbol}): {axe}  domains={domains}  e-geom={geom}  shape={shape}"
        )

    if truncated > 0:
        lines.append(f"... ({truncated} more atoms omitted; disable compact VSEPR to show all)")

    return lines
def build_molecule(user_text: str) -> Molecule:
    ut = (user_text or "").strip()

    # Phase 4: allow SMILES input (prefix with 'smiles:' or include typical SMILES punctuation).
    # Important: formulas can now contain parentheses and charge suffixes (+/-), so we keep SMILES detection conservative.
    looks_like_smiles = ut.lower().startswith("smiles:") or any(c in ut for c in ("=","#","[","]","@",":","/","\\"))
    if looks_like_smiles:
        mol = build_from_smiles(ut)
        assign_lone_pairs(mol)
        assign_formal_charges(mol)
        place_atoms_phase7(mol)
        return mol

    counts, name_hint, net_q = parse_formula_with_charge(ut)

    # Prefer a purpose-built ion template when the net charge is explicitly specified
    # and the formula is one of the common intro-chem ions.
    ion_mol = build_from_ion_template(counts, net_q) if net_q != 0 else None
    if ion_mol is not None:
        mol = ion_mol
    elif name_hint is not None:
        mol = build_from_template(name_hint)
        mol.net_charge = net_q
    else:
        mol = build_generic_molecule(counts)
        mol.net_charge = net_q

    repair_neutral_valence(mol)
    assign_lone_pairs(mol)
    assign_formal_charges(mol)
    place_atoms_phase7(mol)
    return mol
# --------------------- UI -------------------------------------------------

# --------------------- Lone-pair rendering helpers -------------------------
def _template_angles_for_regions(regions: int) -> List[float]:
    """Return a set of 'electron domain' angles (in radians) for 2D rendering."""
    regions = max(1, min(int(regions), 6))
    if regions == 2:
        deg = [0, 180]
    elif regions == 3:
        deg = [90, 210, 330]
    elif regions == 4:
        # tetrahedral projection (keeps lone pairs away from bonds nicely in 2D)
        deg = [45, 135, 225, 315]
    elif regions == 5:
        # trigonal bipyramidal projection (approx)
        deg = [90, 162, 234, 306, 18]
    else:  # 6
        deg = [0, 60, 120, 180, 240, 300]
    return [math.radians(d) for d in deg]

def _lone_pair_angles_2d(mol: Molecule, atom: Atom) -> List[float]:
    """
    Compute preferred angles to draw lone pairs, trying to occupy electron-domain
    directions not already occupied by bonds.
    """
    # If no position, nothing to do
    x, y = atom.pos
    if (x, y) == (0.0, 0.0) or atom.lone_pairs <= 0:
        return []

    bond_angles: List[float] = []
    for nb, _ in atom.bonds:
        nx, ny = mol.atoms[nb].pos
        if (nx, ny) == (0.0, 0.0):
            continue
        bond_angles.append(math.atan2(ny - y, nx - x))

    regions = len(set(nb for nb,_ in atom.bonds)) + atom.lone_pairs
    templates = _template_angles_for_regions(regions)

    # assign each bond to nearest available template angle (greedy)
    used = set()
    for ba in bond_angles:
        best_t = None
        best_d = None
        for t in templates:
            if t in used:
                continue
            # circular distance
            d = abs((ba - t + math.pi) % (2*math.pi) - math.pi)
            if best_d is None or d < best_d:
                best_d = d
                best_t = t
        if best_t is not None:
            used.add(best_t)

    remaining = [t for t in templates if t not in used]
    # If we somehow have fewer remaining than lone pairs, fall back to "away from neighbors"
    if len(remaining) < atom.lone_pairs:
        vx, vy = 0.0, 0.0
        for nb,_ in atom.bonds:
            nx, ny = mol.atoms[nb].pos
            vx += (x - nx)
            vy += (y - ny)
        base = math.atan2(vy, vx) if (vx != 0.0 or vy != 0.0) else 0.0
        remaining = [base + (k - (atom.lone_pairs - 1)/2) * math.radians(35) for k in range(atom.lone_pairs)]

    return remaining[: atom.lone_pairs]


# --- drawing helper moved to module scope (fix for NameError) ---
def _draw_molecule_global(self, mol):
    """Render the molecule onto the Tk canvas.

    In skeletal mode:
    - Carbon atoms are implicit (no 'C' label, small vertex dot).
    - Hydrogens attached to carbon are hidden (and their bonds are hidden).
    - Hetero atoms (non-C, non-hidden H) remain explicit.
    """
    self.canvas.delete("all")

    skeletal = bool(self.var_skeleton.get()) if getattr(self, 'var_skeleton', None) is not None else bool(getattr(self, 'skeletal', False))

    # Cached stereochemistry (computed in _prepare_render_cache)
    cache = getattr(mol, "_render_cache", {}) or {}
    stereo_bonds = dict(cache.get("stereo_bonds", {}) or {})
    stereocenters = set((cache.get("chiral_centers", {}) or {}).keys())


    # Precompute hidden atoms in skeletal mode
    hidden = set()
    if skeletal:
        for idx, atom in enumerate(mol.atoms):
            if atom.symbol != "H":
                continue
            # Hide H if it is bonded to carbon
            if any(mol.atoms[nb].symbol == "C" for nb, _ in atom.bonds):
                hidden.add(idx)

    # Helper: carbonyl carbon should be labeled in skeletal mode
    def is_carbonyl_carbon(i: int) -> bool:
        a = mol.atoms[i]
        if a.symbol != "C":
            return False
        for nb, order in a.bonds:
            if order >= 2 and mol.atoms[nb].symbol in ("O", "S"):
                return True
        return False

    # --- bonds (skip bonds to hidden atoms) ---
    for (i, j, o) in mol.bonds:
        if skeletal and (i in hidden or j in hidden):
            continue

        xi, yi = mol.atoms[i].pos
        xj, yj = mol.atoms[j].pos
        sxi, syi = self._to_screen(xi, yi)
        sxj, syj = self._to_screen(xj, yj)

        w = max(1, 2 * self.scale)

        if o == 1:
            self.canvas.create_line(sxi, syi, sxj, syj, width=w)
            continue

        # Multi-bonds: offset perpendicular to the bond direction
        vx = sxj - sxi
        vy = syj - syi
        d = math.hypot(vx, vy) or 1.0
        # perpendicular unit
        px = -vy / d
        py =  vx / d
        sep = 4.0  # pixels at scale=1

        if o == 2:
            ox, oy = px * sep, py * sep
            self.canvas.create_line(sxi + ox, syi + oy, sxj + ox, syj + oy, width=w)
            self.canvas.create_line(sxi - ox, syi - oy, sxj - ox, syj - oy, width=w)
        elif o >= 3:
            ox, oy = px * sep, py * sep
            self.canvas.create_line(sxi, syi, sxj, syj, width=w)
            self.canvas.create_line(sxi + ox, syi + oy, sxj + ox, syj + oy, width=w)
            self.canvas.create_line(sxi - ox, syi - oy, sxj - ox, syj - oy, width=w)
        else:
            self.canvas.create_line(sxi, syi, sxj, syj, width=w)

    # --- atoms + lone pairs ---
    for idx, atom in enumerate(mol.atoms):
        if skeletal and idx in hidden:
            continue

        x, y = atom.pos
        sx, sy = self._to_screen(x, y)

        # Lone pairs:
        # - never on H
        # - place in unoccupied electron-domain directions using 2D VSEPR templates
        if atom.symbol != "H" and getattr(atom, "lone_pairs", 0) > 0:
            lp_angles = _lone_pair_angles_2d(mol, atom)
            for ang in lp_angles:
                # draw each lone pair as TWO close dots (reads as a "pair")
                sep_ang = math.radians(10)
                for delta in (-sep_ang / 2, sep_ang / 2):
                    lx, ly = self._to_screen(
                        x + 16 * math.cos(ang + delta),
                        y + 16 * math.sin(ang + delta),
                    )
                    self.canvas.create_oval(lx - 2, ly - 2, lx + 2, ly + 2, fill="gray", outline="")

        # Atom drawing (skeletal-aware)
        if skeletal and atom.symbol == "C" and not is_carbonyl_carbon(idx):
            # implicit carbon vertex
            r = 5 * self.scale
            self.canvas.create_oval(sx - r, sy - r, sx + r, sy + r, fill="black", outline="")
            continue

        # explicit atom
        r = 16 * self.scale
        self.canvas.create_oval(sx - r, sy - r, sx + r, sy + r, fill="lightblue", outline="")

        label = atom.symbol
        show_charges = bool(getattr(self, 'var_show_charges', None) and self.var_show_charges.get())
        show_hybrid = bool(getattr(self, 'var_show_hybrid', None) and self.var_show_hybrid.get())
        show_partial = bool(getattr(self, 'var_show_partial', None) and self.var_show_partial.get())
        cache = getattr(self, '_render_cache', {}) or {}
        if show_charges and isinstance(cache, dict):
            # Phase 35: show per-resonance-form charges in Resonance/Learning mode (display-only)
            fc = int(cache.get('formal_charges', {}).get(idx, 0) or 0)
            try:
                if getattr(self, 'var_show_resonance', None) is not None and self.var_show_resonance.get():
                    forms = getattr(mol, 'resonance_charge_forms', None)
                    bond_forms = getattr(mol, 'resonance_forms', None)
                    if forms and bond_forms:
                        ridx = int(getattr(self, 'resonance_index', 0)) % len(bond_forms)
                        fc = int(forms[ridx].get(idx, fc))
            except Exception:
                pass

            if fc:
                label = f"{label}{charge_to_superscript(fc)}"
        if self.var_show_stereo.get() and idx in stereocenters:
            label += '*'
        self.canvas.create_text(sx, sy, text=label, font=("Segoe UI", 10, "bold"), tags=("mol","label", f"atom_{idx}"))
        # extra chemistry depth labels (toggleable)
        if show_hybrid:
            hyb = cache.get('hybridization') if isinstance(cache, dict) else None
            if hyb is None:
                hyb = compute_hybridization(mol)
            h = hyb.get(idx, '')
            if h:
                self.canvas.create_text(sx, sy + r + 10, text=h, font=("Segoe UI", 8), tags=("mol","label_hyb", f"atom_{idx}"))
        if show_partial:
            pc = cache.get('partial_charges') if isinstance(cache, dict) else None
            if pc is None:
                pc = compute_partial_charges(mol)
            v = pc.get(idx, 0.0)
            if abs(v) >= 0.005:
                sgn = '+' if v > 0 else ''
                self.canvas.create_text(sx, sy - r - 10, text=f"{sgn}{v:.2f}", font=("Segoe UI", 8), tags=("mol","label_partial", f"atom_{idx}"))
# --- end drawing helper ---


# --------------------------
# Stereochemistry (CIP R/S) - experimental (2D diagram + heuristic wedge/dash)
# --------------------------

_ATOMIC_NUMBERS = {
    "H": 1,  "He": 2,
    "Li": 3, "Be": 4, "B": 5,  "C": 6,  "N": 7,  "O": 8,  "F": 9,  "Ne": 10,
    "Na": 11,"Mg": 12,"Al": 13,"Si": 14,"P": 15, "S": 16,"Cl": 17,"Ar": 18,
    "K": 19, "Ca": 20,
    "Br": 35, "I": 53,
    "Se": 34, "Te": 52,
}

def _atomic_number(sym: str) -> int:
    sym = (sym or "").strip()
    return int(_ATOMIC_NUMBERS.get(sym, 0))

def _build_bond_order_map(mol: Molecule) -> dict[tuple[int,int], int]:
    bo = {}
    for i, j, o in mol.bonds:
        bo[(i, j)] = int(o)
        bo[(j, i)] = int(o)
    return bo

def _cip_signature(mol: Molecule, center: int, start: int, *, max_depth: int = 4, max_width: int = 12) -> tuple:
    """Return a comparable signature for CIP ranking of a substituent branch.

    This is a pragmatic approximation:
    - primary key: Z(start)
    - then, for depth=1..max_depth, a sorted multiset of Z values in the sphere,
      expanded by bond order (double/triple bonds counted as duplicated atoms).
    """
    adj = _build_adjacency_from_bonds(mol)
    bo = _build_bond_order_map(mol)

    def expand_atom(atom_idx: int, from_idx: int) -> list[int]:
        vals = []
        for nb in adj.get(atom_idx, []):
            if nb == from_idx:
                continue
            z = _atomic_number(getattr(mol.atoms[nb], "symbol", ""))
            mult = max(1, int(bo.get((atom_idx, nb), 1)))
            vals.extend([z] * mult)
        return vals

    sig = [(_atomic_number(getattr(mol.atoms[start], "symbol", "")),)]

    # frontier contains tuples (atom, from_atom)
    frontier = [(start, center)]
    seen = set([(center, start)])
    for _depth in range(1, max_depth + 1):
        layer = []
        next_frontier = []
        for a, frm in frontier:
            vals = expand_atom(a, frm)
            # add immediate sphere contribution (CIP tie-breaker)
            layer.extend(vals)
            for nb in adj.get(a, []):
                if nb == frm:
                    continue
                key = (a, nb)
                if key in seen:
                    continue
                seen.add(key)
                next_frontier.append((nb, a))
        layer.sort(reverse=True)
        if len(layer) > max_width:
            layer = layer[:max_width]
        sig.append(tuple(layer))
        frontier = next_frontier

    return tuple(sig)

def _cip_rank_substituents(mol: Molecule, center: int, neighbors: list[int]) -> list[int]:
    # Higher signature lexicographically => higher priority
    sigs = {nb: _cip_signature(mol, center, nb) for nb in neighbors}
    # Sort by signature descending, then by atom index to be stable
    ordered = sorted(neighbors, key=lambda nb: (sigs[nb], -nb), reverse=True)
    return ordered

def _signed_area(p0, p1, p2) -> float:
    return (p1[0] - p0[0])*(p2[1] - p0[1]) - (p1[1] - p0[1])*(p2[0] - p0[0])

def _choose_wedge_dash_for_center(mol: Molecule, center: int, ordered: list[int]) -> dict[tuple[int,int], str]:
    """Assign one wedge and one dash bond for drawing around a tetra center.

    Heuristic:
    - If the lowest priority substituent is H, dash it (behind).
    - Wedge the highest priority substituent (forward).
    - Otherwise, pick a pair that are most separated in 2D angle.
    """
    adj = _build_adjacency_from_bonds(mol)
    neigh = list(adj.get(center, []))
    if len(neigh) < 3:
        return {}
    # ordered is [1,2,3,4] (priority high->low). We want low priority = ordered[-1]
    wedge = ordered[0]
    dash = ordered[-1]
    if getattr(mol.atoms[dash], "symbol", "") != "H":
        # try to dash an H if present
        for nb in neigh:
            if getattr(mol.atoms[nb], "symbol", "") == "H":
                dash = nb
                break
    if wedge == dash:
        return {}
    return {(center, wedge): "wedge", (center, dash): "dash"}

def _assign_rs(mol: Molecule, center: int, ordered: list[int], stereo_bonds: dict[tuple[int,int], str]) -> str:
    """Assign R/S from 2D projection + wedge/dash heuristic.

    This is only reliable when we have a defined 'away' bond (dash) for the lowest priority group.
    """
    if len(ordered) != 4:
        return "?"
    p1, p2, p3, p4 = ordered[0], ordered[1], ordered[2], ordered[3]

    # Determine if priority-4 is explicitly dashed (away). If not, we mark unknown.
    if stereo_bonds.get((center, p4)) != "dash":
        return "?"

    cpos = mol.atoms[center].pos
    p1pos = mol.atoms[p1].pos
    p2pos = mol.atoms[p2].pos
    p3pos = mol.atoms[p3].pos

    area = _signed_area(cpos, p1pos, p2pos) + _signed_area(cpos, p2pos, p3pos) + _signed_area(cpos, p3pos, p1pos)
    # A simpler approach: orientation of 1->2->3 around center
    orient = _signed_area(cpos, p1pos, p2pos) + _signed_area(cpos, p2pos, p3pos) + _signed_area(cpos, p3pos, p1pos)
    # Instead of using the triangle sum, use the cross sign of (v1 x v2) and (v2 x v3) consistency:
    v1 = (p1pos[0]-cpos[0], p1pos[1]-cpos[1])
    v2 = (p2pos[0]-cpos[0], p2pos[1]-cpos[1])
    v3 = (p3pos[0]-cpos[0], p3pos[1]-cpos[1])
    # Determine clockwise vs counterclockwise by signed area of polygon in angle order
    s = _signed_area((0,0), v1, v2) + _signed_area((0,0), v2, v3) + _signed_area((0,0), v3, v1)

    # With lowest priority away: clockwise (negative) => R, counterclockwise (positive) => S (in screen coords where y increases down)
    # But screen coords y-down invert. Our molecule coords are also y-down? We treat y-down like Tk canvas: invert sign.
    # So swap:
    if s < 0:
        return "S"
    elif s > 0:
        return "R"
    return "?"

def compute_stereochemistry(mol: Molecule) -> tuple[dict[tuple[int,int], str], dict[int, str]]:
    """Return (stereo_bonds, chiral_centers).

    stereo_bonds maps oriented (center, neighbor) -> 'wedge' or 'dash'.
    chiral_centers maps center -> 'R'/'S'/'?'.
    """
    adj = _build_adjacency_from_bonds(mol)
    stereo_bonds: dict[tuple[int,int], str] = {}
    chiral: dict[int, str] = {}
    for c, neigh in adj.items():
        if len(neigh) != 4:
            continue
        # Skip obvious non-tetra elements
        sym = getattr(mol.atoms[c], "symbol", "")
        if sym not in ("C", "Si", "N", "P", "S"):
            continue

        ordered = _cip_rank_substituents(mol, c, list(neigh))
        # If duplicates in top-level atomic numbers, CIP might still resolve later; allow
        sb = _choose_wedge_dash_for_center(mol, c, ordered)
        if sb:
            stereo_bonds.update(sb)
            chiral[c] = _assign_rs(mol, c, ordered, stereo_bonds)
        else:
            chiral[c] = "?"
    return stereo_bonds, chiral


def _rect_intersect(a, b):
    ax1, ay1, ax2, ay2 = a
    bx1, by1, bx2, by2 = b
    return (ax1 < bx2 and ax2 > bx1 and ay1 < by2 and ay2 > by1)

def _overlap_area(a, b):
    ax1, ay1, ax2, ay2 = a
    bx1, by1, bx2, by2 = b
    ix1 = max(ax1, bx1); iy1 = max(ay1, by1)
    ix2 = min(ax2, bx2); iy2 = min(ay2, by2)
    if ix2 <= ix1 or iy2 <= iy1:
        return 0.0
    return float((ix2 - ix1) * (iy2 - iy1))

def _segment_bbox(x1, y1, x2, y2, pad):
    mnx = min(x1, x2) - pad
    mxx = max(x1, x2) + pad
    mny = min(y1, y2) - pad
    mxy = max(y1, y2) + pad
    return (mnx, mny, mxx, mxy)

def _estimate_text_bbox(x, y, text, font_px, pad=2.0):
    # Conservative, font-agnostic estimate; avoids requiring Tk font measuring.
    s = str(text)
    w = max(6.0, 0.60 * float(font_px) * max(1, len(s)))
    h = max(8.0, 1.05 * float(font_px))
    return (x - w/2 - pad, y - h/2 - pad, x + w/2 + pad, y + h/2 + pad)

def _place_labels_greedy(label_items, coords, neighbor_map, bond_boxes, base_r, font_px):
    """Greedy label placement to reduce overlaps with labels and bonds."""
    def score(item):
        idx, txt = item
        deg = len(neighbor_map.get(idx, []))
        return (-deg, -len(str(txt)), idx)

    items = sorted(label_items, key=score)
    placed = []  # list of (bbox, idx)
    out = {}

    # Candidate directions (including center). Keep centered unless it collides.
    dirs = [
        (0, 0),
        (0, -1), (1, -1), (1, 0), (1, 1),
        (0, 1), (-1, 1), (-1, 0), (-1, -1),
    ]
    dnorm = []
    for dx, dy in dirs:
        if dx == 0 and dy == 0:
            dnorm.append((0.0, 0.0))
        else:
            d = math.hypot(dx, dy) or 1.0
            dnorm.append((dx / d, dy / d))
    radii = [0.0, base_r, base_r * 1.35, base_r * 1.8]

    for idx, txt in items:
        sx, sy = coords[idx]

        # Direction toward neighbors; we prefer placing away from that.
        nx, ny = 0.0, 0.0
        neigh = neighbor_map.get(idx, [])
        if neigh:
            cx = sum(coords[j][0] for j in neigh) / len(neigh)
            cy = sum(coords[j][1] for j in neigh) / len(neigh)
            nx, ny = (cx - sx), (cy - sy)
            nd = math.hypot(nx, ny) or 1.0
            nx, ny = nx / nd, ny / nd

        best = None
        best_pen = 1e30

        for r in radii:
            for (dx, dy) in dnorm:
                lx = sx + dx * r
                ly = sy + dy * r
                bb = _estimate_text_bbox(lx, ly, txt, font_px, pad=3.0)
                pen = 0.0

                for (obb, _) in placed:
                    if _rect_intersect(bb, obb):
                        pen += 2500.0 + 25.0 * _overlap_area(bb, obb)

                for bbb in bond_boxes:
                    if _rect_intersect(bb, bbb):
                        pen += 900.0

                pen += 0.02 * (r * r)

                if neigh:
                    dot = dx * nx + dy * ny
                    if dot > 0:
                        pen += 250.0 * (dot ** 2)

                # Prefer cardinal directions slightly.
                if abs(dx) + abs(dy) > 1.5:
                    pen += 8.0

                if pen < best_pen:
                    best_pen = pen
                    best = (lx, ly, bb)

        if best is None:
            lx, ly = sx, sy
            bb = _estimate_text_bbox(lx, ly, txt, font_px, pad=3.0)
        else:
            lx, ly, bb = best

        out[idx] = (lx, ly, bb)
        placed.append((bb, idx))

    return out

class MoleculeApp:
    def __init__(self, root):
        self.root = root
        root.title("Molecule Builder (Phase 40)")
        # Responsive layout: allow the canvas to expand with the window
        root.grid_rowconfigure(0, weight=1)
        root.grid_columnconfigure(0, weight=1)
        # (layout) additional columns handled inside the main frame
        # (layout) additional columns handled inside the main frame
        frm = ttk.Frame(root, padding=10)
        frm.grid(sticky="nsew")
        # Make the main frame responsive
        frm.grid_rowconfigure(4, weight=1)
        frm.grid_columnconfigure(0, weight=1)
        frm.grid_columnconfigure(1, weight=1)

        ttk.Label(frm, text="Molecular formula or name:").grid(column=0, row=0, sticky="w")
        self.entry = ttk.Entry(frm, width=30)
        self.entry.grid(column=1, row=0)
        self.entry.insert(0, "propanal")

        # ---- Ion presets (Phase 37) ----
        # Kept compact to avoid pushing core buttons off-screen on smaller windows.
        self._ion_presets = [
            ("(presets)", ""),
            ("Nitrate (NO3−)", "NO3-"),
            ("Sulfate (SO4²−)", "SO4-2"),
            ("Carbonate (CO3²−)", "CO3-2"),
            ("Phosphate (PO4³−)", "PO4-3"),
            ("Ammonium (NH4+)", "NH4+"),
            ("Hydroxide (OH−)", "OH-"),
            ("Hydronium (H3O+)", "H3O+"),
        ]
        self._ion_preset_map = {k: v for (k, v) in self._ion_presets if k != "(presets)"}

        # Ion library (Phase 37): quick-reference list with short notes for study.
        self._ion_library = [
            ("Nitrate", "NO3-", "Common polyatomic ion (−1). Resonance: 3 equivalent N–O forms. Trigonal planar around N."),
            ("Sulfate", "SO4-2", "Common polyatomic ion (−2). Resonance: 4 equivalent forms (often drawn with 2 S=O). Tetrahedral around S."),
            ("Carbonate", "CO3-2", "Polyatomic ion (−2). Resonance: 3 equivalent forms. Trigonal planar around C."),
            ("Phosphate", "PO4-3", "Polyatomic ion (−3). Often drawn with one P=O and three P–O⁻; tetrahedral around P."),
            ("Ammonium", "NH4+", "Polyatomic cation (+1). Tetrahedral around N; no lone pairs on N."),
            ("Hydroxide", "OH-", "Anion (−1). Oxygen has 3 lone pairs; strong base in many contexts."),
            ("Hydronium", "H3O+", "Cation (+1). Oxygen has 1 lone pair; trigonal pyramidal around O."),
        ]
        self.preset_var = tk.StringVar(value="(presets)")

        # Top row layout (fits on typical laptop widths):
        #   Label | Entry (stretch) | Preset | Compute
        frm.grid_columnconfigure(1, weight=1)  # entry stretches
        ttk.Label(frm, text="Preset:").grid(column=2, row=0, sticky="e", padx=(12, 2))
        self.preset_cb = ttk.Combobox(
            frm,
            textvariable=self.preset_var,
            state="readonly",
            width=18,
            values=[k for (k, _v) in self._ion_presets],
        )
        self.preset_cb.grid(column=3, row=0, sticky="w")
        self.preset_cb.bind("<<ComboboxSelected>>", lambda _e: self._apply_preset())

        ttk.Button(frm, text="Compute", command=self.compute).grid(column=4, row=0, padx=(10, 6))
        ttk.Button(frm, text="Ion library", command=self._open_ion_library).grid(column=5, row=0, padx=(0, 0))

        # Second row: exports (keeps the UI from overflowing horizontally)
        btnrow = ttk.Frame(frm)
        btnrow.grid(column=0, row=1, columnspan=6, sticky="w", pady=(6, 0))
        ttk.Button(btnrow, text="Export PS", command=self._export_postscript).grid(column=0, row=0, padx=(0, 6))
        ttk.Button(btnrow, text="Export JSON", command=self._export_json).grid(column=1, row=0, padx=(0, 6))
        ttk.Button(btnrow, text="Export SVG", command=self._export_svg).grid(column=2, row=0, padx=(0, 6))
        ttk.Button(btnrow, text="Export PNG", command=self._export_png).grid(column=3, row=0, padx=(0, 6))
        ttk.Button(btnrow, text="Batch Export", command=self._batch_export).grid(column=4, row=0, padx=(0, 6))
        ttk.Button(btnrow, text="Import JSON", command=self._import_json).grid(column=5, row=0, padx=(0, 6))

# ---------- View / readability controls (Phase 10) ----------
        self.var_show_labels = tk.BooleanVar(value=True)
        self.var_show_h = tk.BooleanVar(value=True)
        self.var_skeleton = tk.BooleanVar(value=False)   # heavy atoms only
        self.var_show_backbone = tk.BooleanVar(value=True)
        self.var_show_vsepr = tk.BooleanVar(value=True)
        self.var_avoid_label_overlap = tk.BooleanVar(value=True)
        self.var_show_info = tk.BooleanVar(value=True)
        self.var_show_charges = tk.BooleanVar(value=False)
        self.var_show_hybrid = tk.BooleanVar(value=False)
        self.var_show_partial = tk.BooleanVar(value=False)
        self.var_show_resonance = tk.BooleanVar(value=False)
        self.var_show_aromatic = tk.BooleanVar(value=True)  # aromatic ring circles
        self.var_show_groups = tk.BooleanVar(value=False)
        self.var_highlight_groups = tk.BooleanVar(value=False)
        self.var_show_stereo = tk.BooleanVar(value=False)
        self.var_show_stereo_labels = tk.BooleanVar(value=False)
        self.var_deep_untangle = tk.BooleanVar(value=False)


        # Phase 32: Learning mode overlays
        self.var_learning_mode = tk.BooleanVar(value=False)
        self.var_show_domains = tk.BooleanVar(value=False)
        # ---------- Build mode (Phase 37) ----------
        self.var_build_mode = tk.BooleanVar(value=False)
        self.build_stage = tk.IntVar(value=0)  # 0..5
        self.scale = 1.0

        # Phase 34: resonance form cycling (used when 'Resonance' view option is enabled)
        self.resonance_index = 0

        # Phase 11: atom selection / inspection
        self.selected_atom = None
        self.selected_atom_summary = tk.StringVar(value="Selected atom: (none)")
        self.selected_atom_details = tk.StringVar(value="Tip: click an atom to inspect VSEPR / lone pairs / bonds.")

        # Phase 29: bond selection / inspection + edit controls
        self.selected_bond = None  # bond index into mol.bonds
        self.selected_bond_summary = tk.StringVar(value="Selected bond: (none)")
        self.selected_bond_details = tk.StringVar(value="Tip: click near a bond line to inspect or edit bond order.")

        self.scale = 1.0

        self.scale_var = tk.DoubleVar(value=float(self.scale))
        # A compact control row so the UI remains usable for large molecules.
        opt = ttk.LabelFrame(frm, text="View options", padding=(6, 4))
        opt.grid(column=0, row=1, columnspan=3, sticky="ew", pady=(6, 0))
        # Make the Zoom slider stretch, without pushing earlier checkboxes apart
        for _c in range(9):
            opt.columnconfigure(_c, weight=0)
        opt.columnconfigure(7, weight=1)

        ttk.Checkbutton(opt, text="Labels", variable=self.var_show_labels, command=self._redraw_if_possible).grid(column=0, row=0, sticky="w")
        ttk.Checkbutton(opt, text="Show H", variable=self.var_show_h, command=self._redraw_if_possible).grid(column=1, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Skeleton", variable=self.var_skeleton, command=self._redraw_if_possible).grid(column=2, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Backbone", variable=self.var_show_backbone, command=self._redraw_if_possible).grid(column=3, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="VSEPR text", variable=self.var_show_vsepr, command=self._redraw_if_possible).grid(column=4, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Charges", variable=self.var_show_charges, command=self._redraw_if_possible).grid(column=5, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Resonance", variable=self.var_show_resonance, command=self._redraw_if_possible).grid(column=6, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Aromatic", variable=self.var_show_aromatic, command=self._redraw_if_possible).grid(column=7, row=0, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Info panel", variable=self.var_show_info, command=self._toggle_info_panel).grid(column=8, row=0, sticky="w", padx=(10, 0))

        ttk.Checkbutton(opt, text="Functional groups", variable=self.var_show_groups, command=self._redraw_if_possible).grid(column=0, row=1, sticky="w")
        ttk.Checkbutton(opt, text="Highlight groups", variable=self.var_highlight_groups, command=self._redraw_if_possible).grid(column=1, row=1, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Stereo wedges", variable=self.var_show_stereo, command=self._redraw_if_possible).grid(column=2, row=1, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="R/S labels", variable=self.var_show_stereo_labels, command=self._redraw_if_possible).grid(column=3, row=1, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Deep untangle", variable=self.var_deep_untangle).grid(column=4, row=1, sticky="w", padx=(10, 0))
        ttk.Checkbutton(opt, text="Avoid label overlap", variable=self.var_avoid_label_overlap, command=self._redraw_if_possible).grid(column=5, row=1, sticky="w", padx=(10, 0))

        ttk.Label(opt, text="Zoom").grid(column=6, row=1, sticky="e", padx=(10, 6))
        ttk.Scale(opt, from_=0.35, to=2.75, orient="horizontal", variable=self.scale_var, command=self._on_scale_slider).grid(column=7, row=1, columnspan=2, sticky="ew")
        opt.columnconfigure(8, weight=1)


        # Phase 11: Atom inspector (compact)
        insp = ttk.LabelFrame(frm, text="Atom inspector", padding=(6, 4))
        insp.grid(column=0, row=2, columnspan=3, sticky="ew", pady=(6, 0))
        insp.columnconfigure(0, weight=1)
        ttk.Label(insp, textvariable=self.selected_atom_summary).grid(column=0, row=0, sticky="w")
        ttk.Label(insp, textvariable=self.selected_atom_details, wraplength=740, justify="left").grid(column=0, row=1, sticky="w", pady=(2, 0))
        ttk.Button(insp, text="Clear", command=self._clear_selection).grid(column=1, row=0, rowspan=2, sticky="e", padx=(10, 0))
        ttk.Checkbutton(insp, text="Learning mode", variable=self.var_learning_mode, command=self._redraw_if_possible).grid(column=2, row=0, sticky="e", padx=(10, 0))
        ttk.Checkbutton(insp, text="Domains", variable=self.var_show_domains, command=self._redraw_if_possible).grid(column=2, row=1, sticky="e", padx=(10, 0))

        # Phase 29: Bond inspector + edit controls (compact)
        ttk.Separator(insp, orient="horizontal").grid(column=0, row=2, columnspan=2, sticky="ew", pady=(6, 4))
        ttk.Label(insp, textvariable=self.selected_bond_summary).grid(column=0, row=3, sticky="w")
        ttk.Label(insp, textvariable=self.selected_bond_details, wraplength=740, justify="left").grid(column=0, row=4, sticky="w", pady=(2, 0))
        bond_btns = ttk.Frame(insp)
        bond_btns.grid(column=1, row=3, rowspan=2, sticky="ne", padx=(10, 0))
        ttk.Button(bond_btns, text="Cycle bond", command=self._cycle_selected_bond_order).grid(column=0, row=0, sticky="ew", pady=(0, 4))
        ttk.Button(bond_btns, text="Recompute", command=self._recompute_current_molecule).grid(column=0, row=1, sticky="ew")
        self._btn_cycle_res = ttk.Button(bond_btns, text="Cycle resonance (R)", command=self._cycle_resonance)
        self._btn_cycle_res.grid(column=0, row=2, sticky="ew", pady=(6,0))
        self._btn_cycle_res.configure(state='disabled')
        # ---------- Analysis & Construction (Phase 40) ----------
        # Professional layout: analysis is first-class; construction stages are tucked in a separate tab.
        panel_nb = ttk.Notebook(frm)
        panel_nb.grid(column=0, row=3, columnspan=3, sticky="ew", pady=(6, 0))

        # --- Analysis tab ---
        analysis_tab = ttk.Frame(panel_nb, padding=(6, 4))
        panel_nb.add(analysis_tab, text="Analysis")
        analysis_tab.grid_columnconfigure(0, weight=1)

        self.analysis_text = tk.Text(analysis_tab, height=10, wrap="word")
        self.analysis_text.grid(row=0, column=0, sticky="ew")
        # keep it read-only for professional use; we temporarily enable when updating
        self.analysis_text.configure(state="disabled")

        # --- Construction tab (tucked) ---
        construction_tab = ttk.Frame(panel_nb, padding=(6, 4))
        panel_nb.add(construction_tab, text="Construction")
        construction_tab.grid_columnconfigure(2, weight=1)

        ttk.Checkbutton(construction_tab, text="Enable stages", variable=self.var_build_mode,
                        command=self._on_build_mode_toggle).grid(column=0, row=0, sticky="w")
        ttk.Label(construction_tab, text="Stage").grid(column=1, row=0, sticky="w", padx=(10, 4))
        stage_names = ["Skeleton", "Bonds", "Hydrogens", "Lone pairs", "Charges", "Resonance"]
        self._stage_combo = ttk.Combobox(construction_tab, values=stage_names, state="readonly", width=16)
        self._stage_combo.current(0)
        self._stage_combo.grid(column=2, row=0, sticky="ew")
        self._stage_combo.bind("<<ComboboxSelected>>",
                               lambda e: self._set_build_stage(self._stage_combo.current()))

        ttk.Button(construction_tab, text="◀ Back",
                   command=lambda: self._set_build_stage(max(0, self.build_stage.get()-1))).grid(column=3, row=0, padx=(10, 4))
        ttk.Button(construction_tab, text="Next ▶",
                   command=lambda: self._set_build_stage(min(5, self.build_stage.get()+1))).grid(column=4, row=0)

        # Keyboard stage navigation (only when enabled)
        self.root.bind('<Left>', lambda e: (self._set_build_stage(max(0, self.build_stage.get()-1))
                                            if self.var_build_mode.get() else None))
        self.root.bind('<Right>', lambda e: (self._set_build_stage(min(5, self.build_stage.get()+1))
                                             if self.var_build_mode.get() else None))

        self.canvas = tk.Canvas(frm, width=800, height=600, bg="white")
        self.canvas.grid(row=4, column=0, columnspan=3, sticky='nsew', pady=(8,0))

        # viewport transform
        self.skeletal = False
        # Toggle skeletal (line-angle) mode
        self.root.bind('<s>', lambda e: self._toggle_skeletal())
        self.root.bind('<S>', lambda e: self._toggle_skeletal())
        # Phase 34: cycle resonance form
        self.root.bind('<r>', lambda e: self._cycle_resonance())
        self.root.bind('<R>', lambda e: self._cycle_resonance())
        self.offset = [0.0, 0.0]
        self._last_mol = None
        self._view_dirty = False  # True after user pans/zooms
        self._drag_data = {"x": 0, "y": 0, "dragging": False}
        self._pan_after_id = None  # throttle redraw during panning (avoid flicker)

        self.canvas.bind("<ButtonPress-1>", self._on_pan_start)
        self.canvas.bind("<B1-Motion>", self._on_pan_move)
        self.canvas.bind("<ButtonRelease-1>", self._on_pan_end)
        self.canvas.bind("<MouseWheel>", self._on_zoom)
        self.canvas.bind('<Configure>', self._on_canvas_configure)

        self.info = tk.Text(root, height=10, width=80)
        self.info.grid(row=2, column=0, columnspan=3, pady=(8, 0))



    def _on_zoom(self, event):
        """Mouse-wheel zoom; keeps the world point under cursor stable."""
        delta = getattr(event, 'delta', 0)
        if not delta:
            return
        # zoom step
        factor = 1.0 + (0.1 if delta > 0 else -0.1)
        # clamp scale to a sane range
        new_scale = max(0.1, min(10.0, self.scale * factor))
        factor = new_scale / self.scale if self.scale else 1.0
        mx, my = event.x, event.y
        wx = (mx - self.offset[0]) / self.scale if self.scale else 0.0
        wy = (my - self.offset[1]) / self.scale if self.scale else 0.0
        self.scale = new_scale
        self.offset = [mx - wx * self.scale, my - wy * self.scale]
        # keep the slider (if present) in sync
        if hasattr(self, 'scale_var'):
            try:
                self.scale_var.set(float(self.scale))
            except Exception:
                pass
        self._redraw_if_possible()

    def _redraw_if_possible(self):
        """Redraw if we have a molecule already computed."""
        if getattr(self, "_last_mol", None) is not None:
            self._draw_molecule(self._last_mol)


    def _prepare_render_cache(self, mol):
        """Precompute and cache heavy-atom/skeleton data so toggles redraw instantly."""
        cache = {}
        heavy_atoms = [i for i, a in enumerate(mol.atoms) if getattr(a, "symbol", "") != "H"]
        heavy_set = set(heavy_atoms)
        heavy_bonds = [(i, j, o) for (i, j, o) in mol.bonds if i in heavy_set and j in heavy_set]
        cache["heavy_atoms"] = heavy_atoms
        cache["heavy_bonds"] = heavy_bonds

        try:
            adj = _build_adjacency_from_bonds(mol)
            cache["adj_all"] = adj
            cache["adj_heavy"] = {i: [j for j in adj.get(i, []) if j in heavy_set] for i in heavy_atoms}
            cache["backbone_path"] = _longest_path_in_graph(heavy_atoms, adj)
        except Exception:
            cache["adj_all"] = None
            cache["adj_heavy"] = None
            cache["backbone_path"] = []

        # Formal charges + resonance hints are cheap but we cache them so toggles redraw instantly
        try:
            fc = compute_formal_charges(mol)
        except Exception:
            fc = {}
        setattr(mol, "formal_charges", fc)
        cache["formal_charges"] = fc
        cache["net_charge"] = sum(int(v) for v in fc.values())

        try:
            rg = detect_resonance_groups(mol)
        except Exception:
            rg = []
        setattr(mol, "resonance_groups", rg)
        cache["resonance_groups"] = rg

        # Ring/aromatic helpers (used by drawing overlays)
        try:
            adjh = cache.get('adj_heavy')
            if adjh:
                cycles = _find_small_cycles_undirected(adjh, max_cycle_len=8)
                cache['cycles'] = cycles
                cache['aromatic_cycles'] = [c for c in cycles if _is_aromatic_cycle(mol, c)]
            else:
                cache['cycles'] = []
                cache['aromatic_cycles'] = []
        except Exception:
            cache['cycles'] = []
            cache['aromatic_cycles'] = []

        setattr(mol, "_render_cache", cache)
        # Functional groups (visual hints)
        cache["functional_groups"] = detect_functional_groups(mol)
        cache["functional_group_map"] = functional_group_map(cache["functional_groups"])
        # Stereochemistry (experimental) cached for instant toggles
        try:
            sb, ch = compute_stereochemistry(mol)
        except Exception:
            sb, ch = {}, {}
        cache["stereo_bonds"] = sb
        cache["chiral_centers"] = ch
        return cache


    def _toggle_info_panel(self):
        """Show/hide the info panel without breaking layout."""
        if self.var_show_info.get():
            try:
                self.info.grid()
            except Exception:
                pass
        else:
            try:
                self.info.grid_remove()
            except Exception:
                pass
        self._redraw_if_possible()

    def _on_scale_slider(self, _evt=None):
        try:
            self.scale = float(self.scale_var.get())
        except Exception:
            return
        self._redraw_if_possible()

    def _on_canvas_configure(self, event):
        # Re-fit only if the user hasn't manually panned/zoomed.
        if (self._last_mol is not None) and (not self._view_dirty):
            self._auto_fit_view(self._last_mol, keep_scale=False)
            self._draw_molecule(self._last_mol)

    def _auto_fit_view(self, mol, margin: float = 40.0, keep_scale: bool = False):
        """Center (and optionally fit) the molecule into the current canvas viewport."""
        try:
            self.root.update_idletasks()
        except Exception:
            pass

        cw = max(1, int(self.canvas.winfo_width()))
        ch = max(1, int(self.canvas.winfo_height()))

        xs = [a.pos[0] for a in mol.atoms]
        ys = [a.pos[1] for a in mol.atoms]
        if not xs or not ys:
            return

        minx, maxx = min(xs), max(xs)
        miny, maxy = min(ys), max(ys)
        spanx = max(1e-6, maxx - minx)
        spany = max(1e-6, maxy - miny)

        if not keep_scale:
            usable_w = max(1.0, cw - 2 * margin)
            usable_h = max(1.0, ch - 2 * margin)
            s = min(usable_w / spanx, usable_h / spany)
            self.scale = max(0.02, min(6.0, s))

        cx = 0.5 * (minx + maxx)
        cy = 0.5 * (miny + maxy)
        self.offset[0] = (cw * 0.5) - cx * self.scale
        self.offset[1] = (ch * 0.5) - cy * self.scale

    def _to_screen(self, x: float, y: float) -> Tuple[float, float]:
        return (x * self.scale + self.offset[0], y * self.scale + self.offset[1])


    def _draw_molecule(self, mol):
        # Wrapper: draw the base molecule, then overlays (selection/highlights).
        _draw_molecule_global(self, mol)
        try:
            self._draw_selection_overlay(mol)
        except Exception:
            pass
        return None

    # -------------------- Ion presets (Phase 37) --------------------
    def _apply_preset(self):
        """Insert a preset formula into the entry and compute."""
        try:
            name = self.preset_var.get().strip()
        except Exception:
            return
        if not name or name == "(presets)":
            return
        formula = getattr(self, "_ion_preset_map", {}).get(name)
        if not formula:
            return
        try:
            self.entry.delete(0, "end")
            self.entry.insert(0, formula)
            self.compute()
        except Exception:
            pass

    # -------------------- Ion library (Phase 37) --------------------
    def _open_ion_library(self):
        """Open a small reference window with common polyatomic ions."""
        try:
            if getattr(self, "_ion_lib_win", None) is not None and self._ion_lib_win.winfo_exists():
                self._ion_lib_win.lift()
                return
        except Exception:
            pass

        win = tk.Toplevel(self.root)
        self._ion_lib_win = win
        win.title("Ion library")
        win.geometry("520x360")

        outer = ttk.Frame(win, padding=10)
        outer.pack(fill="both", expand=True)

        # Left: list; Right: details
        outer.columnconfigure(1, weight=1)
        outer.rowconfigure(0, weight=1)

        lb = tk.Listbox(outer, height=12, exportselection=False)
        lb.grid(row=0, column=0, sticky="nsw", padx=(0, 10))
        detail = tk.Text(outer, height=12, wrap="word")
        detail.grid(row=0, column=1, sticky="nsew")
        detail.configure(state="disabled")

        ions = list(getattr(self, "_ion_library", []) or [])
        for name, _formula, _note in ions:
            lb.insert("end", name)

        def set_detail(text: str):
            detail.configure(state="normal")
            detail.delete("1.0", "end")
            detail.insert("1.0", text)
            detail.configure(state="disabled")

        def on_select(_evt=None):
            try:
                idx = int(lb.curselection()[0])
            except Exception:
                return
            name, formula, note = ions[idx]
            set_detail(f"{name}\n\nFormula: {formula}\n\n{note}\n")

        def do_insert(compute: bool):
            try:
                idx = int(lb.curselection()[0])
            except Exception:
                return
            _name, formula, _note = ions[idx]
            self.entry.delete(0, "end")
            self.entry.insert(0, formula)
            # reset preset combobox so user can distinguish manual vs preset
            try:
                self.preset_var.set("(presets)")
            except Exception:
                pass
            if compute:
                self.compute()

        lb.bind("<<ListboxSelect>>", on_select)
        lb.bind("<Double-Button-1>", lambda _e: do_insert(True))

        # Buttons row
        btns = ttk.Frame(outer)
        btns.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(10, 0))
        ttk.Button(btns, text="Insert", command=lambda: do_insert(False)).pack(side="left")
        ttk.Button(btns, text="Insert + Compute", command=lambda: do_insert(True)).pack(side="left", padx=(8, 0))
        ttk.Button(btns, text="Close", command=win.destroy).pack(side="right")

        # Default selection
        if ions:
            lb.selection_set(0)
            on_select()
    def compute(self):
        user_text = self.entry.get().strip()
        self.info.delete("1.0", tk.END)

        try:
            mol = build_molecule(user_text)
            mol._deep_untangle = bool(self.var_deep_untangle.get())
            self._last_mol = mol
            # Phase 34: compute resonance forms for learning/visualization
            try:
                mol.resonance_forms = compute_resonance_forms(mol)
            except Exception:
                mol.resonance_forms = []
            try:
                mol.resonance_charge_forms = compute_resonance_charge_forms(mol, mol.resonance_forms)
            except Exception:
                mol.resonance_charge_forms = []
            # reset resonance index on new compute
            try:
                self.resonance_index = 0
            except Exception:
                pass
            try:
                if hasattr(self, '_btn_cycle_res'):
                    self._btn_cycle_res.configure(state=('normal' if mol.resonance_forms else 'disabled'))
            except Exception:
                pass

            self._view_dirty = False
            self._auto_fit_view(mol, keep_scale=False)
            try:
                self._prepare_render_cache(mol)
            except Exception:
                pass
            # Phase 31 hotfix: draw immediately after compute so the user sees the molecule right away
            self._redraw_if_possible()
            # Update inspectors safely (they may be absent depending on build)
            try:
                self._update_atom_inspector()
            except Exception:
                pass
            try:
                self._update_bond_inspector()
            except Exception:
                pass

        except Exception as e:
            self.info.insert(tk.END, f"Error: {e}\n")
            return

        # properties
        mass = molecular_mass(mol.formula)
        dip = compute_dipole_approx(mol)
        hb = can_hydrogen_bond(mol)

        # draw
        self.selected_atom = None
        self.selected_bond = None
        self._update_atom_inspector()
        self._update_bond_inspector()
        self._draw_molecule(mol)
        # Layout diagnostics (2D heuristic)
        try:
            crossings = count_edge_crossings(mol)
        except Exception:
            crossings = 0
        if crossings > 0:
            self.info.insert(tk.END, f"Layout edge crossings detected: {crossings} (2D diagram heuristic; large molecules may tangle).\n")

        self.info.insert(tk.END, f"Input: {user_text}\n")
        if mol.name_hint:
            self.info.insert(tk.END, f"Name template: {mol.name_hint}\n")
        self.info.insert(tk.END, f"Formula: {mol.formula}\n")
        self.info.insert(tk.END, f"Normalized: {formula_to_string(mol.formula)}\n")
        # Element counts (sorted)
        try:
            items = sorted(mol.formula.items(), key=lambda kv: kv[0])
            self.info.insert(tk.END, "Counts: " + ", ".join(f"{k}={v}" for k,v in items) + "\n")
        except Exception:
            pass
        if getattr(mol, "warnings", None):
            self.info.insert(tk.END, "Warnings:\n")
            for w in mol.warnings:
                self.info.insert(tk.END, f"  - {w}\n")
        self.info.insert(tk.END, f"Molecular mass: {mass:.3f} u\n")
        self.info.insert(tk.END, f"Approx dipole magnitude (arb units): {dip:.3f}\n")
        self.info.insert(tk.END, f"Polar: {'Yes' if dip > 0.05 else 'No'}\n")
        self.info.insert(tk.END, f"Can hydrogen-bond: {'Yes' if hb else 'No'}\n")
        self.info.insert(tk.END, "Lone pairs by atom:\n")
        for atom in mol.atoms:
            self.info.insert(tk.END, f"  {atom.index}:{atom.symbol} lone_pairs={atom.lone_pairs}\n")

        vsepr_lines = vsepr_summary(mol) if getattr(self, 'var_show_vsepr', None) is None or self.var_show_vsepr.get() else []
        fgroups = mol._render_cache.get("functional_groups", []) if self.var_show_groups.get() else []
        if vsepr_lines:
            self.info.insert(tk.END, "\nVSEPR (approx):\n")
            for ln in vsepr_lines:
                self.info.insert(tk.END, f"  - {ln}\n")

        # Formal charge summary (net + non-zero atoms)
        try:
            fc_map = mol._render_cache.get("formal_charges", {}) if hasattr(mol, "_render_cache") else {}
            net_fc = mol._render_cache.get("net_charge", None) if hasattr(mol, "_render_cache") else None
            if isinstance(fc_map, dict) and fc_map:
                if net_fc is None:
                    net_fc = sum(int(v) for v in fc_map.values())
                nz = [(i, int(c)) for i, c in fc_map.items() if int(c)]
                if net_fc or nz:
                    self.info.insert(tk.END, "\nFormal charge (Lewis):\n")
                    self.info.insert(tk.END, f"  Net: {net_fc:+d}\n")
                    if nz:
                        # Keep it compact for large molecules
                        show_n = 20
                        parts = []
                        for i, c in nz[:show_n]:
                            sym = getattr(mol.atoms[i], "symbol", "?")
                            parts.append(f"{sym}{i}:{c:+d}")
                        if len(nz) > show_n:
                            parts.append(f"... ({len(nz) - show_n} more)")
                        self.info.insert(tk.END, "  Non-zero: " + ", ".join(parts) + "\n")
        except Exception:
            pass

        if fgroups:
            self.info.insert(tk.END, "\nFunctional groups (heuristic):\n")
            # group by name
            by_name = {}
            for g in fgroups:
                by_name.setdefault(g.name, 0)
                by_name[g.name] += 1
            for name in sorted(by_name.keys()):
                count = by_name[name]
                suffix = f" x{count}" if count > 1 else ""
                self.info.insert(tk.END, f"  - {name}{suffix}\n")
        elif self.var_show_groups.get():
            self.info.insert(tk.END, "\nFunctional groups (heuristic):\n  - (none detected)\n")

        # Phase 40: update professional analysis panel
        try:
            self._update_analysis_panel(mol)
        except Exception:
            pass


    # ---- professional analysis (Phase 40) ----
    def _update_analysis_panel(self, mol: "Molecule"):
        """Populate the Analysis tab with concise, professional summaries."""
        if not hasattr(self, "analysis_text") or self.analysis_text is None:
            return

        # Atomic weights (g/mol) for common elements; safe fallback for unknown symbols.
        aw = {
            "H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998,
            "P": 30.974, "S": 32.06, "Cl": 35.45, "Br": 79.904, "I": 126.904,
            "Na": 22.990, "K": 39.098, "Ca": 40.078, "Mg": 24.305, "Al": 26.982,
            "Fe": 55.845, "Cu": 63.546, "Zn": 65.38, "Ag": 107.868, "Au": 196.967,
        }

        # Formula counts
        counts = {}
        for a in getattr(mol, "atoms", []) or []:
            counts[a.symbol] = counts.get(a.symbol, 0) + 1

        mol_formula = self._format_formula(counts)
        emp_formula = self._empirical_formula(counts)

        # Molar mass
        mm = 0.0
        unknown = []
        for sym, n in counts.items():
            if sym in aw:
                mm += aw[sym] * n
            else:
                unknown.append(sym)
        mm_str = f"{mm:.3f} g/mol" if mm > 0 else "(unknown)"
        if unknown:
            mm_str += f"  (missing masses for: {', '.join(sorted(unknown))})"

        # Net formal charge
        fc_map = getattr(mol, "formal_charges", {}) or {}
        net_q = sum(int(v) for v in fc_map.values()) if fc_map else 0

        # Functional groups (heuristic)
        groups = []
        try:
            gs = detect_functional_groups(mol)
            # normalize into names
            for g in gs:
                name = g.get("name") if isinstance(g, dict) else getattr(g, "name", None)
                if name:
                    groups.append(name)
        except Exception:
            groups = []
        group_summary = "(none detected)" if not groups else ", ".join(sorted(set(groups)))

        # H-bond donors/acceptors (simple heuristic)
        donors, acceptors = self._hbond_donors_acceptors(mol)

        # Resonance summary
        rforms = getattr(mol, "resonance_forms", None)
        if rforms is None:
            rforms = getattr(mol, "resonance_forms", [])
        rcount = 0
        try:
            rcount = len(rforms) if rforms else 0
        except Exception:
            rcount = 0

        # Geometry summary (compact): list a few non-H atoms with AXE mapping if available
        geom_lines = []
        try:
            for i, a in enumerate(mol.atoms):
                if a.symbol == "H":
                    continue
                # only list likely "centers" (>=2 neighbors) to keep concise
                bonded = len(getattr(a, "bonds", []) or [])
                if bonded < 2:
                    continue
                if hasattr(self, "_atom_vsepr_details"):
                    s = self._atom_vsepr_details(i)
                    if s:
                        geom_lines.append(f"  - {a.symbol}{i}: {s}")
                if len(geom_lines) >= 6:
                    break
        except Exception:
            geom_lines = []

        # Compose report
        lines = []
        lines.append("Formula")
        lines.append(f"  Molecular:   {mol_formula}")
        lines.append(f"  Empirical:   {emp_formula}")
        lines.append("Mass")
        lines.append(f"  Molar mass:  {mm_str}")
        lines.append("Charge")
        lines.append(f"  Net charge:  {net_q:+d}")
        lines.append("Functional groups (heuristic)")
        lines.append(f"  {group_summary}")
        lines.append("Hydrogen bonding (heuristic)")
        lines.append(f"  Donors:      {', '.join(donors) if donors else '(none)'}")
        lines.append(f"  Acceptors:   {', '.join(acceptors) if acceptors else '(none)'}")
        lines.append("Resonance")
        lines.append(f"  Forms:       {rcount if rcount else 0}")
        if geom_lines:
            lines.append("Geometry (selected centers)")
            lines.extend(geom_lines)

        # Atom table (brief): index, element, BOS, LP, formal charge
        lines.append("Atoms")
        lines.append("  idx  el  BOS  LP  q")
        try:
            for i, a in enumerate(mol.atoms):
                bos = 0
                try:
                    bos = sum(o for (_nb, o) in (getattr(a, "bonds", []) or []))
                except Exception:
                    bos = 0
                lp = int(getattr(a, "lone_pairs", 0) or 0)
                q = int(fc_map.get(i, 0) or 0)
                lines.append(f"  {i:>3}  {a.symbol:<2}  {bos:>3}  {lp:>2}  {q:+d}")
        except Exception:
            pass

        text = "\n".join(lines) + "\n"

        self.analysis_text.configure(state="normal")
        self.analysis_text.delete("1.0", tk.END)
        self.analysis_text.insert("1.0", text)
        self.analysis_text.configure(state="disabled")

    def _format_formula(self, counts: dict) -> str:
        # Hill system: C then H then alphabetical
        items = []
        if "C" in counts:
            items.append(("C", counts["C"]))
        if "H" in counts:
            items.append(("H", counts["H"]))
        for k in sorted(counts.keys()):
            if k in ("C", "H"):
                continue
            items.append((k, counts[k]))
        out = []
        for sym, n in items:
            out.append(sym)
            if n != 1:
                out.append(str(n))
        return "".join(out) if out else "(none)"

    def _empirical_formula(self, counts: dict) -> str:
        if not counts:
            return "(none)"
        vals = [int(v) for v in counts.values() if int(v) > 0]
        if not vals:
            return "(none)"
        g = vals[0]
        for v in vals[1:]:
            g = math.gcd(g, v)
        g = max(g, 1)
        red = {k: int(v)//g for k, v in counts.items()}
        return self._format_formula(red)

    def _hbond_donors_acceptors(self, mol: "Molecule"):
        donors = []
        acceptors = []
        try:
            adj = build_adjacency(mol)
        except Exception:
            adj = None

        for i, a in enumerate(getattr(mol, "atoms", []) or []):
            sym = a.symbol
            if sym not in ("O", "N", "S"):
                continue

            # acceptor heuristic: has at least 1 lone pair and is not positively charged
            lp = int(getattr(a, "lone_pairs", 0) or 0)
            q = int(getattr(mol, "formal_charges", {}).get(i, 0) or 0)
            if lp >= 1 and q <= 0:
                acceptors.append(f"{sym}{i}")

            # donor heuristic: attached H
            try:
                nbs = adj.get(i, []) if adj else [nb for (nb, _o) in (getattr(a, "bonds", []) or [])]
            except Exception:
                nbs = []
            has_h = False
            for nb in nbs:
                try:
                    if mol.atoms[nb].symbol == "H":
                        has_h = True
                        break
                except Exception:
                    pass
            if has_h:
                donors.append(f"{sym}{i}")

        return donors, acceptors

    # ---- pan/zoom handlers ----
    
    def _toggle_skeletal(self):
        """Toggle skeletal (line-angle) drawing mode.

        This is a *view* toggle only: it should redraw without recomputing the molecule.
        """
        try:
            if getattr(self, "var_skeleton", None) is not None:
                self.var_skeleton.set(not bool(self.var_skeleton.get()))
            else:
                self.skeletal = not bool(getattr(self, "skeletal", False))
        except Exception:
            self.skeletal = not bool(getattr(self, "skeletal", False))
        self._redraw_if_possible()


    # ---------- Export helpers (Phase 18) ----------
    def _export_postscript(self):
        """Export the current canvas drawing to a PostScript (.ps) file."""
        if filedialog is None:
            return
        if getattr(self, "canvas", None) is None:
            return
        if getattr(self, "_last_mol", None) is None:
            if messagebox:
                messagebox.showinfo("Export", "Nothing to export yet. Click Compute first.")
            return
        path = filedialog.asksaveasfilename(
            title="Export drawing",
            defaultextension=".ps",
            filetypes=[("PostScript", "*.ps")],
        )
        if not path:
            return
        try:
            # Tk canvas has native PostScript export
            self.canvas.postscript(file=path, colormode="color")
        except Exception as e:
            if messagebox:
                messagebox.showerror("Export error", f"Failed to export PostScript:\n{e}")

    def _export_svg(self):
        """Export the current canvas to an SVG file (simple shapes: line/oval/polygon/text).

        This intentionally exports what is currently *drawn* (including pan/zoom, toggles, and any bond
        untangling), rather than re-running chemistry logic.
        """
        if getattr(self, "canvas", None) is None:
            return
        from tkinter import filedialog, messagebox
        import xml.sax.saxutils as saxutils

        path = filedialog.asksaveasfilename(
            defaultextension=".svg",
            filetypes=[("SVG files", "*.svg"), ("All files", "*.*")]
        )
        if not path:
            return

        try:
            cw = int(self.canvas.winfo_width())
            ch = int(self.canvas.winfo_height())
        except Exception:
            cw, ch = 800, 600

        def _color_to_svg(c):
            if not c:
                return None
            c = str(c).strip()
            if c in ("", "None"):
                return None
            return c

        def _font_size(fontstr):
            # Tk fonts can be tuples or strings; we'll conservatively extract a number.
            try:
                s = str(fontstr)
                m = re.search(r"(\d+)", s)
                if m:
                    return int(m.group(1))
            except Exception:
                pass
            return 12

        lines = []
        lines.append('<?xml version="1.0" encoding="UTF-8"?>')
        lines.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{cw}" height="{ch}" viewBox="0 0 {cw} {ch}">')
        lines.append('<rect x="0" y="0" width="100%" height="100%" fill="white"/>')

        for item in self.canvas.find_all():
            t = self.canvas.type(item)
            coords = self.canvas.coords(item)

            if t == "line":
                stroke = _color_to_svg(self.canvas.itemcget(item, "fill"))
                sw = self.canvas.itemcget(item, "width") or "1"
                try:
                    sw = float(sw)
                except Exception:
                    sw = 1.0
                if len(coords) == 4:
                    x1, y1, x2, y2 = coords
                    lines.append(f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" '
                                 f'stroke="{stroke or "black"}" stroke-width="{sw:.3f}" stroke-linecap="round" fill="none"/>')
                elif len(coords) >= 4:
                    pts = " ".join([f"{coords[i]:.3f},{coords[i+1]:.3f}" for i in range(0, len(coords)-1, 2)])
                    lines.append(f'<polyline points="{pts}" stroke="{stroke or "black"}" stroke-width="{sw:.3f}" '
                                 f'stroke-linecap="round" fill="none"/>')

            elif t == "oval":
                outline = _color_to_svg(self.canvas.itemcget(item, "outline"))
                fill = _color_to_svg(self.canvas.itemcget(item, "fill"))
                sw = self.canvas.itemcget(item, "width") or "1"
                try:
                    sw = float(sw)
                except Exception:
                    sw = 1.0
                if len(coords) == 4:
                    x1, y1, x2, y2 = coords
                    cx = (x1 + x2) / 2.0
                    cy = (y1 + y2) / 2.0
                    rx = abs(x2 - x1) / 2.0
                    ry = abs(y2 - y1) / 2.0
                    lines.append(f'<ellipse cx="{cx:.3f}" cy="{cy:.3f}" rx="{rx:.3f}" ry="{ry:.3f}" '
                                 f'fill="{fill or "none"}" stroke="{outline or "black"}" stroke-width="{sw:.3f}"/>')

            elif t == "polygon":
                outline = _color_to_svg(self.canvas.itemcget(item, "outline"))
                fill = _color_to_svg(self.canvas.itemcget(item, "fill"))
                sw = self.canvas.itemcget(item, "width") or "1"
                try:
                    sw = float(sw)
                except Exception:
                    sw = 1.0
                if len(coords) >= 6:
                    pts = " ".join([f"{coords[i]:.3f},{coords[i+1]:.3f}" for i in range(0, len(coords)-1, 2)])
                    lines.append(f'<polygon points="{pts}" fill="{fill or "none"}" stroke="{outline or "black"}" stroke-width="{sw:.3f}"/>')

            elif t == "text":
                fill = _color_to_svg(self.canvas.itemcget(item, "fill")) or "black"
                text = self.canvas.itemcget(item, "text") or ""
                font = self.canvas.itemcget(item, "font")
                size = _font_size(font)
                if len(coords) >= 2:
                    x, y = coords[0], coords[1]
                    esc = saxutils.escape(text)
                    # Use middle anchoring to roughly match the canvas.
                    lines.append(f'<text x="{x:.3f}" y="{y:.3f}" fill="{fill}" font-size="{size}" '
                                 f'text-anchor="middle" dominant-baseline="middle">{esc}</text>')

            # Other canvas types (bitmap/image) are ignored intentionally.

        lines.append("</svg>")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines))

        try:
            messagebox.showinfo("Export SVG", f"Saved SVG to:\n{path}")
        except Exception:
            pass


    def _export_png(self):
        """Export the current canvas view as a PNG screenshot.

        Notes:
        - This exports what is currently drawn (including pan/zoom/toggles).
        - Requires Pillow (PIL). Uses ImageGrab (screen capture), so the window must be visible.
        """
        if getattr(self, "canvas", None) is None:
            return
        try:
            from tkinter import filedialog, messagebox
        except Exception:
            return

        path = filedialog.asksaveasfilename(
            defaultextension=".png",
            filetypes=[("PNG files", "*.png"), ("All files", "*.*")]
        )
        if not path:
            return

        try:
            self._save_png_to_path(path)
            try:
                messagebox.showinfo("Export PNG", f"Saved PNG to:\n{path}")
            except Exception:
                pass
        except Exception as e:
            try:
                messagebox.showerror("Export error", f"Failed to export PNG:\n{e}")
            except Exception:
                pass

    def _save_png_to_path(self, path: str):
        """Save a PNG bitmap of the current canvas by screen-capturing the canvas region."""
        # Prefer ImageGrab (no Ghostscript dependency), but it requires the window to be visible.
        try:
            from PIL import ImageGrab  # type: ignore
        except Exception as e:
            raise RuntimeError("PNG export requires Pillow. Install with: pip install pillow") from e

        self.root.update_idletasks()
        self.root.update()

        cx = self.canvas.winfo_rootx()
        cy = self.canvas.winfo_rooty()
        cw = self.canvas.winfo_width()
        ch = self.canvas.winfo_height()
        if cw <= 2 or ch <= 2:
            raise RuntimeError("Canvas has zero size; try resizing the window and retry.")

        bbox = (cx, cy, cx + cw, cy + ch)
        img = ImageGrab.grab(bbox=bbox)
        img.save(path, format="PNG")

    def _save_svg_to_path(self, path: str):
        """Save the current canvas view as SVG to the given path."""
        import xml.sax.saxutils as saxutils

        try:
            cw = int(self.canvas.winfo_width())
            ch = int(self.canvas.winfo_height())
        except Exception:
            cw, ch = 800, 600

        def _color_to_svg(c):
            if not c:
                return None
            c = str(c).strip()
            if c in ("", "None"):
                return None
            return c

        def _font_size(fontstr):
            try:
                s = str(fontstr)
                m = re.search(r"(\d+)", s)
                if m:
                    return int(m.group(1))
            except Exception:
                pass
            return 12

        out = []
        out.append('<?xml version="1.0" encoding="UTF-8"?>')
        out.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{cw}" height="{ch}" viewBox="0 0 {cw} {ch}">')
        out.append('<rect x="0" y="0" width="100%" height="100%" fill="white"/>')

        for item in self.canvas.find_all():
            t = self.canvas.type(item)
            coords = self.canvas.coords(item)

            if t == "line":
                stroke = _color_to_svg(self.canvas.itemcget(item, "fill"))
                sw = self.canvas.itemcget(item, "width") or "1"
                try:
                    sw = float(sw)
                except Exception:
                    sw = 1.0
                if len(coords) == 4:
                    x1, y1, x2, y2 = coords
                    out.append(
                        f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" '
                        f'stroke="{stroke or "black"}" stroke-width="{sw:.3f}" stroke-linecap="round" fill="none"/>'
                    )
                elif len(coords) >= 4:
                    pts = " ".join([f"{coords[i]:.3f},{coords[i+1]:.3f}" for i in range(0, len(coords)-1, 2)])
                    out.append(
                        f'<polyline points="{pts}" stroke="{stroke or "black"}" stroke-width="{sw:.3f}" '
                        f'stroke-linecap="round" fill="none"/>'
                    )

            elif t == "oval":
                outline = _color_to_svg(self.canvas.itemcget(item, "outline"))
                fill = _color_to_svg(self.canvas.itemcget(item, "fill"))
                sw = self.canvas.itemcget(item, "width") or "1"
                try:
                    sw = float(sw)
                except Exception:
                    sw = 1.0
                if len(coords) == 4:
                    x1, y1, x2, y2 = coords
                    cx = (x1 + x2) / 2.0
                    cy = (y1 + y2) / 2.0
                    rx = abs(x2 - x1) / 2.0
                    ry = abs(y2 - y1) / 2.0
                    out.append(
                        f'<ellipse cx="{cx:.3f}" cy="{cy:.3f}" rx="{rx:.3f}" ry="{ry:.3f}" '
                        f'fill="{fill or "none"}" stroke="{outline or "black"}" stroke-width="{sw:.3f}"/>'
                    )

            elif t == "polygon":
                outline = _color_to_svg(self.canvas.itemcget(item, "outline"))
                fill = _color_to_svg(self.canvas.itemcget(item, "fill"))
                sw = self.canvas.itemcget(item, "width") or "1"
                try:
                    sw = float(sw)
                except Exception:
                    sw = 1.0
                if len(coords) >= 6:
                    pts = " ".join([f"{coords[i]:.3f},{coords[i+1]:.3f}" for i in range(0, len(coords)-1, 2)])
                    out.append(
                        f'<polygon points="{pts}" fill="{fill or "none"}" stroke="{outline or "black"}" stroke-width="{sw:.3f}"/>'
                    )

            elif t == "text":
                fill = _color_to_svg(self.canvas.itemcget(item, "fill")) or "black"
                text = self.canvas.itemcget(item, "text") or ""
                font = self.canvas.itemcget(item, "font")
                size = _font_size(font)
                if len(coords) >= 2:
                    x, y = coords[0], coords[1]
                    esc = saxutils.escape(text)
                    out.append(
                        f'<text x="{x:.3f}" y="{y:.3f}" fill="{fill}" font-size="{size}" '
                        f'text-anchor="middle" dominant-baseline="middle">{esc}</text>'
                    )

        out.append("</svg>")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(out))

    def _save_json_to_path(self, path: str, mol):
        """Save molecule graph data as JSON to the given path."""
        def atom_symbol(a):
            return getattr(a, "symbol", getattr(a, "elem", getattr(a, "element", "?")))

        atoms = []
        for i, a in enumerate(getattr(mol, "atoms", []) or []):
            pos = getattr(a, "pos", None)
            ax, ay = (float(pos[0]), float(pos[1])) if (pos and len(pos) >= 2) else (None, None)
            atoms.append(
                {
                    "index": i,
                    "symbol": atom_symbol(a),
                    "charge": getattr(a, "charge", 0),
                    "pos": [ax, ay],
                    "lone_pairs": getattr(a, "lone_pairs", None),
                }
            )

        data = {
            "name": getattr(mol, "name", None),
            "formula_input": getattr(mol, "formula_input", None),
            "atoms": atoms,
            "bonds": [list(b) for b in (getattr(mol, "bonds", []) or [])],
            "formal_charges": getattr(mol, "formal_charges", None),
            "vsepr": getattr(mol, "vsepr", None),
            "functional_groups": getattr(mol, "functional_groups", None),
            "stereochemistry": getattr(mol, "stereochemistry", None),
        }

        with open(path, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2)

    def _batch_export(self):
        """Batch export a list of molecules to a folder (SVG + JSON + optional PNG).

        The input is a text file with one molecule per line. Each line can be a name (if your name map
        recognizes it) or a formula string (e.g., C6H12O6).
        """
        try:
            from tkinter import filedialog, messagebox
        except Exception:
            return

        in_path = filedialog.askopenfilename(
            title="Select a text file with one molecule per line",
            filetypes=[("Text files", "*.txt"), ("All files", "*.*")]
        )
        if not in_path:
            return

        out_dir = filedialog.askdirectory(title="Select output folder for batch export")
        if not out_dir:
            return

        try:
            with open(in_path, "r", encoding="utf-8") as f:
                raw_lines = f.read().splitlines()
        except Exception as e:
            messagebox.showerror("Batch export", f"Could not read input file:\n{e}")
            return

        items = []
        for ln in raw_lines:
            s = (ln or "").strip()
            if not s or s.startswith("#"):
                continue
            items.append(s)

        if not items:
            messagebox.showinfo("Batch export", "No molecules found in the input file.")
            return

        # Try PNG export availability; if not available, we'll skip PNGs in batch.
        png_ok = True
        try:
            from PIL import ImageGrab  # noqa: F401
        except Exception:
            png_ok = False

        failures = []
        for s in items:
            try:
                mol = build_molecule(s)
                self._last_mol = mol
                # Prepare caches and draw
                try:
                    self._prepare_render_cache(mol)
                except Exception:
                    pass
                try:
                    self._auto_fit_view(mol, keep_scale=False)
                except Exception:
                    pass
                self._draw_molecule(mol)

                safe = re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")
                if not safe:
                    safe = "molecule"

                svg_path = os.path.join(out_dir, safe + ".svg")
                json_path = os.path.join(out_dir, safe + ".json")
                png_path = os.path.join(out_dir, safe + ".png")

                self._save_svg_to_path(svg_path)
                self._save_json_to_path(json_path, mol)
                if png_ok:
                    try:
                        self._save_png_to_path(png_path)
                    except Exception:
                        # If screen capture fails mid-batch (window minimized/covered), keep going.
                        png_ok = False
            except Exception as e:
                failures.append(f"{s}: {e}")

        if failures:
            messagebox.showwarning(
                "Batch export complete",
                f"Completed with some failures ({len(failures)}).\n\n" + "\n".join(failures[:25]) +
                ("\n... (more omitted)" if len(failures) > 25 else "")
            )
        else:
            messagebox.showinfo("Batch export complete", f"Exported {len(items)} molecules to:\n{out_dir}")

    def _export_json(self):
        """Export the current molecule graph (atoms/bonds/charges/metadata) as JSON."""
        if filedialog is None:
            return
        mol = getattr(self, "_last_mol", None)
        if mol is None:
            if messagebox:
                messagebox.showinfo("Export", "Nothing to export yet. Click Compute first.")
            return
        path = filedialog.asksaveasfilename(
            title="Export molecule JSON",
            defaultextension=".json",
            filetypes=[("JSON", "*.json")],
        )
        if not path:
            return

        def atom_symbol(a):
            return getattr(a, "symbol", getattr(a, "elem", getattr(a, "element", "?")))

        atoms = []
        for i, a in enumerate(getattr(mol, "atoms", []) or []):
            pos = getattr(a, "pos", None)
            ax, ay = (float(pos[0]), float(pos[1])) if (pos and len(pos) >= 2) else (None, None)
            atoms.append(
                {
                    "index": i,
                    "symbol": atom_symbol(a),
                    "charge": getattr(a, "charge", 0),
                    "pos": [ax, ay],
                    "lone_pairs": getattr(a, "lone_pairs", None),
                }
            )

        data = {
            "name": getattr(mol, "name", None),
            "formula_input": getattr(mol, "formula_input", None),
            "atoms": atoms,
            "bonds": [list(b) for b in (getattr(mol, "bonds", []) or [])],
            "formal_charges": getattr(mol, "formal_charges", None),
            "vsepr": getattr(mol, "vsepr", None),
            "functional_groups": getattr(mol, "functional_groups", None),
            "stereochemistry": getattr(mol, "stereochemistry", None),
        }

        try:
            with open(path, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)
        except Exception as e:
            if messagebox:
                messagebox.showerror("Export error", f"Failed to export JSON:\n{e}")

    def _import_json(self):
        """Load a previously exported JSON drawing (atoms + bonds + metadata)."""
        try:
            from tkinter import filedialog
        except Exception:
            messagebox.showerror("Import JSON", "File dialog is unavailable in this environment.")
            return

        path = filedialog.askopenfilename(
            title="Import Molecule JSON",
            filetypes=[("Molecule JSON", "*.json"), ("All files", "*.*")]
        )
        if not path:
            return

        try:
            with open(path, "r", encoding="utf-8") as f:
                data = json.load(f)
        except Exception as e:
            messagebox.showerror("Import JSON", f"Could not read JSON file:\n{e}")
            return

        try:
            mol = self._mol_from_json(data)
        except Exception as e:
            messagebox.showerror("Import JSON", f"Invalid molecule JSON:\n{e}")
            return

        # Update UI input field to reflect what was loaded (helps user keep context)
        label = data.get("label") or data.get("name") or "Imported"
        self.entry.delete(0, "end")
        self.entry.insert(0, str(label))

        # Display
        self._last_mol = mol
        self.selected_atom = None
        self.hover_atom = None
        self._render_cache = None

        try:
            self._auto_fit_view(mol, keep_scale=False)
        except Exception:
            pass
        self._prepare_render_cache(mol)
        self._draw_molecule(mol)

        self.info.delete("1.0", "end")
        self.info.insert("end", f"Imported JSON: {os.path.basename(path)}\n\n")
        self.info.insert("end", self._molecule_report(mol))

    def _mol_from_json(self, data: dict) -> Molecule:
        """Reconstruct a Molecule from the JSON emitted by _save_json_to_path."""
        atoms_data = data.get("atoms")
        bonds_data = data.get("bonds")
        if not isinstance(atoms_data, list) or not isinstance(bonds_data, list):
            raise ValueError("Missing required keys: 'atoms' (list) and 'bonds' (list).")

        atoms: List[Atom] = []
        for i, a in enumerate(atoms_data):
            if not isinstance(a, dict):
                raise ValueError(f"Atom {i} is not an object.")
            sym = a.get("symbol") or a.get("element")
            if sym is None:
                raise ValueError(f"Atom {i} missing 'symbol'.")
            x = float(a.get("x", 0.0))
            y = float(a.get("y", 0.0))
            atom = Atom(str(sym), i, [])
            atom.pos = [x, y]
            atom.charge = int(a.get("charge", 0))
            atom.lone_pairs = int(a.get("lone_pairs", 0))
            atom.radical = int(a.get("radical", 0))
            atoms.append(atom)

        bonds: List[Tuple[int, int, int]] = []
        for k, b in enumerate(bonds_data):
            if (not isinstance(b, (list, tuple))) or len(b) < 3:
                raise ValueError(f"Bond {k} must be [i, j, order].")
            i = int(b[0]); j = int(b[1]); order = int(b[2])
            if i < 0 or j < 0 or i >= len(atoms) or j >= len(atoms):
                raise ValueError(f"Bond {k} has invalid atom indices.")
            if order not in (1, 2, 3):
                raise ValueError(f"Bond {k} has invalid order: {order}")
            bonds.append((i, j, order))

        # rebuild adjacency/bond lists on atoms
        for a in atoms:
            a.bonds = []
        for (i, j, order) in bonds:
            atoms[i].bonds.append((j, order))
            atoms[j].bonds.append((i, order))

        # compute formula from atoms
        counts: Dict[str, int] = defaultdict(int)
        for a in atoms:
            counts[a.element] += 1

        mol = Molecule(atoms, bonds, dict(counts), name_hint=data.get("name_hint") or None)

        # cached analysis fields
        mol.warnings = list(data.get("warnings", [])) if isinstance(data.get("warnings"), list) else []

        # ensure formal charge / lone pair maps exist for downstream analysis
        mol.formal_charges = {i: atoms[i].charge for i in range(len(atoms))}
        mol.lone_pairs = {i: atoms[i].lone_pairs for i in range(len(atoms))}
        mol.radicals = {i: atoms[i].radical for i in range(len(atoms))}

        return mol


    def _on_pan_start(self, event):
        # Also treat mouse press as a selection attempt (Phase 37 fix: inspection regression).
        # This preserves click-to-inspect while keeping click-drag panning behavior.
        try:
            aidx = getattr(self, "_hit_test_atom", None)
            bidx = getattr(self, "_hit_test_bond", None)
            hit_atom = aidx(event.x, event.y) if callable(aidx) else None
            if hit_atom is not None:
                self.selected_atom = hit_atom
                self.selected_bond = None
                try: self._update_atom_inspector()
                except Exception: pass
                try: self._update_bond_inspector()
                except Exception: pass
                self._redraw_if_possible()
            else:
                hit_bond = bidx(event.x, event.y) if callable(bidx) else None
                if hit_bond is not None:
                    self.selected_bond = hit_bond
                    self.selected_atom = None
                    try: self._update_atom_inspector()
                    except Exception: pass
                    try: self._update_bond_inspector()
                    except Exception: pass
                    self._redraw_if_possible()
        except Exception:
            pass

        self._drag_data["x"] = event.x
        self._drag_data["y"] = event.y
        self._drag_data["startx"] = event.x
        self._drag_data["starty"] = event.y
        self._drag_data["moved"] = False
        self._drag_data["dragging"] = True

    def _on_pan_move(self, event):
        if not self._drag_data["dragging"]:
            return
        dx = event.x - self._drag_data["x"]
        dy = event.y - self._drag_data["y"]
        if (abs(event.x - self._drag_data.get("startx", event.x)) + abs(event.y - self._drag_data.get("starty", event.y))) > 4:
            self._drag_data["moved"] = True
        self._drag_data["x"] = event.x
        self._drag_data["y"] = event.y
        self.offset[0] += dx
        self.offset[1] += dy
        self._view_dirty = True

        # Throttle redraw to avoid flicker and excessive canvas clears during high-rate motion events.
        if self._last_mol is None:
            return
        if self._pan_after_id is None:
            try:
                self._pan_after_id = self.root.after(16, self._pan_redraw)
            except Exception:
                # Fall back to immediate draw if scheduling fails.
                self._draw_molecule(self._last_mol)

    def _pan_redraw(self):
        self._pan_after_id = None
        if self._last_mol is not None:
            self._draw_molecule(self._last_mol)

    def _on_pan_end(self, event):
        # If it was a click (not a drag), use it to select an atom.
        was_click = not self._drag_data.get("moved", False)
        self._drag_data["dragging"] = False
        if was_click:
            self._select_atom_or_bond_at(event.x, event.y)

    

    # ---------------------------
    # Phase 11: Atom selection UI
    # ---------------------------
    
def _clear_selection(self):
    self.selected_atom = None
    self.selected_bond = None
    self.selected_atom_summary.set("Selected atom: (none)")
    self.selected_atom_details.set("Tip: click an atom to inspect VSEPR / lone pairs / bonds.")
    self.selected_bond_summary.set("Selected bond: (none)")
    self.selected_bond_details.set("Tip: click near a bond line to inspect or edit bond order.")
    if self._last_mol is not None:
        self._draw_molecule(self._last_mol)

def _select_atom_at(self, x, y):
        if self._last_mol is None:
            return
        atom_screen = getattr(self, "_atom_screen", None)
        if not atom_screen:
            return

        best = None
        for idx, (sx, sy, r, _item) in atom_screen.items():
            d2 = (sx - x) * (sx - x) + (sy - y) * (sy - y)
            # prefer points inside (or near) the atom marker
            inside = d2 <= (r * 1.35) * (r * 1.35)
            key = (0 if inside else 1, d2)
            if best is None or key < best[0]:
                best = (key, idx)

        if best is None:
            return

        idx = best[1]
        self.selected_atom = idx
        self._update_atom_inspector()
        if self._last_mol is not None:
            self._draw_molecule(self._last_mol)


def _select_atom_or_bond_at(self, x, y):
    """Click selection helper: prefer atoms; fall back to bonds."""
    if self._last_mol is None:
        return

    hit_atom = self._hit_test_atom(x, y)
    if hit_atom is not None:
        self.selected_atom = hit_atom
        self.selected_bond = None
        self._update_atom_inspector()
        self._update_bond_inspector()
        if self._last_mol is not None:
            self._draw_molecule(self._last_mol)
        return

    hit_bond = self._hit_test_bond(x, y)
    if hit_bond is not None:
        self.selected_bond = hit_bond
        self.selected_atom = None
        self._update_atom_inspector()
        self._update_bond_inspector()
        if self._last_mol is not None:
            self._draw_molecule(self._last_mol)
        return

def _hit_test_atom(self, x, y):
    mol = self._last_mol
    if mol is None:
        return None
    atom_screen = getattr(self, "_atom_screen", None)
    if not atom_screen:
        return None

    best = None
    for idx, (sx, sy, r, _item) in atom_screen.items():
        d2 = (sx - x) * (sx - x) + (sy - y) * (sy - y)
        inside = d2 <= (r * 1.35) * (r * 1.35)
        key = (0 if inside else 1, d2)
        if best is None or key < best[0]:
            best = (key, idx)

    if best is None:
        return None

    key, idx = best
    if key[0] == 0:
        return idx
    if key[1] <= (20.0 * 20.0):
        return idx
    return None

def _hit_test_bond(self, x, y):
    mol = self._last_mol
    if mol is None:
        return None
    bond_screen = getattr(self, "_bond_screen", None)
    if not bond_screen:
        return None

    best = None
    for bidx, (sx1, sy1, sx2, sy2) in bond_screen.items():
        d = self._point_segment_distance(x, y, sx1, sy1, sx2, sy2)
        if best is None or d < best[0]:
            best = (d, bidx)

    if best is None:
        return None
    d, bidx = best
    if d <= 9.0:
        return bidx
    return None

@staticmethod
def _point_segment_distance(px, py, x1, y1, x2, y2):
    vx = x2 - x1
    vy = y2 - y1
    wx = px - x1
    wy = py - y1
    vv = vx * vx + vy * vy
    if vv <= 1e-9:
        return math.hypot(px - x1, py - y1)
    t = (wx * vx + wy * vy) / vv
    if t < 0.0:
        cx, cy = x1, y1
    elif t > 1.0:
        cx, cy = x2, y2
    else:
        cx, cy = x1 + t * vx, y1 + t * vy
    return math.hypot(px - cx, py - cy)

def _update_bond_inspector(self):
    mol = self._last_mol
    if mol is None or self.selected_bond is None:
        self.selected_bond_summary.set("Selected bond: (none)")
        self.selected_bond_details.set("Tip: click near a bond line to inspect or edit bond order.")
        return
    try:
        i, j, order = mol.bonds[self.selected_bond]
    except Exception:
        self.selected_bond_summary.set("Selected bond: (none)")
        self.selected_bond_details.set("Tip: click near a bond line to inspect or edit bond order.")
        return

    a = mol.atoms[i].symbol if 0 <= i < len(mol.atoms) else "?"
    b = mol.atoms[j].symbol if 0 <= j < len(mol.atoms) else "?"
    self.selected_bond_summary.set(f"Selected bond: {a}{i} — {b}{j} (order {order})")
    self.selected_bond_details.set(self._bond_details(mol, self.selected_bond))

def _bond_details(self, mol, bidx):
    i, j, order = mol.bonds[bidx]

    def bond_sum(k):
        return sum(int(o) for (_nb, o) in mol.atoms[k].bonds)

    si = bond_sum(i)
    sj = bond_sum(j)
    ti = PERIODIC_TABLE.get(mol.atoms[i].symbol, {}).get("bond_valence", None)
    tj = PERIODIC_TABLE.get(mol.atoms[j].symbol, {}).get("bond_valence", None)
    li = int(getattr(mol.atoms[i], "lone_pairs", 0) or 0)
    lj = int(getattr(mol.atoms[j], "lone_pairs", 0) or 0)
    a = mol.atoms[i].symbol
    b = mol.atoms[j].symbol

    parts = [
        f"Bond order={order}.",
        f"Endpoint A: {a}{i} bond-order-sum={si}" + (f" (target~{ti})" if ti is not None else "") + f", lone pairs={li}.",
        f"Endpoint B: {b}{j} bond-order-sum={sj}" + (f" (target~{tj})" if tj is not None else "") + f", lone pairs={lj}.",
        "Use 'Cycle bond' to step 1→2→3→1, then 'Recompute' if you want a full re-layout and valence/lone-pair refresh."
    ]
    return " ".join(parts)

def _rebuild_atom_bondlists(self, mol):
    for a in mol.atoms:
        a.bonds = []
    for (i, j, order) in mol.bonds:
        mol.atoms[i].bonds.append((j, order))
        mol.atoms[j].bonds.append((i, order))

def _cycle_selected_bond_order(self):
    mol = self._last_mol
    if mol is None or self.selected_bond is None:
        return
    try:
        i, j, order = mol.bonds[self.selected_bond]
    except Exception:
        return

    new_order = 1 if int(order) >= 3 else int(order) + 1
    mol.bonds[self.selected_bond] = (i, j, new_order)
    self._rebuild_atom_bondlists(mol)

    # Lightweight repair: preserve positions; refresh valence/lone pairs + cached analysis.
    try:
        repair_neutral_valence(mol)
    except Exception:
        pass
    try:
        assign_lone_pairs(mol)
    except Exception:
        pass
    try:
        self._prepare_render_cache(mol)
    except Exception:
        pass

    self._update_bond_inspector()
    self._update_atom_inspector()
    self._draw_molecule(mol)

def _recompute_current_molecule(self):
    """Full recompute pass for the currently loaded molecule."""
    mol = self._last_mol
    if mol is None:
        return
    try:
        repair_neutral_valence(mol)
    except Exception:
        pass
    try:
        assign_lone_pairs(mol)
    except Exception:
        pass
    try:
        place_atoms_phase7(mol)
    except Exception:
        pass
    try:
        self._auto_fit_view(mol, keep_scale=True)
    except Exception:
        pass
    try:
        self._prepare_render_cache(mol)
    except Exception:
        pass
    self._update_atom_inspector()
    self._update_bond_inspector()
    self._draw_molecule(mol)

    def _update_atom_inspector(self):
        mol = self._last_mol
        if mol is None or self.selected_atom is None:
            self.selected_atom_summary.set("Selected atom: (none)")
            self.selected_atom_details.set("Tip: click an atom to inspect VSEPR / lone pairs / bonds.")
            return

        try:
            atom = mol.atoms[self.selected_atom]
        except Exception:
            self.selected_atom_summary.set("Selected atom: (none)")
            self.selected_atom_details.set("Tip: click an atom to inspect VSEPR / lone pairs / bonds.")
            return

        details = self._atom_vsepr_details(mol, self.selected_atom)
        self.selected_atom_summary.set(f"Selected atom: {atom.symbol}{self.selected_atom}")
        self.selected_atom_details.set(details)

    def _atom_vsepr_details(self, mol, idx):
        # Build adjacency (local, lightweight)
        adj = {i: [] for i in range(len(mol.atoms))}
        for (i, j, order) in mol.bonds:
            adj[i].append((j, order))
            adj[j].append((i, order))

        atom = mol.atoms[idx]
        bonded = len(adj.get(idx, []))
        lp = int(getattr(atom, "lone_pairs", 0) or 0)
        domains = bonded + lp

        # AXE notation
        ax = f"AX{bonded}E{lp}"

        # Electron geometry / molecular shape (VSEPR)
        eg = vsepr_electron_geometry(domains)
        shape = vsepr_molecular_shape(domains, lp)

        # Neighbor summary
        neigh = ", ".join(f"{mol.atoms[j].symbol}{j}(order {o})" for (j, o) in adj.get(idx, [])) or "none"

        bo_sum = sum(int(o) for (_j, o) in adj.get(idx, []))
        target = PERIODIC_TABLE.get(atom.symbol, {}).get("bond_valence", None)
        fc = None
        try:
            fc = getattr(mol, 'formal_charges', {}).get(idx, None)
        except Exception:
            fc = None
        if fc is None:
            fc = estimate_formal_charge(atom)
        # Phase 35: in resonance mode, display charges for the active resonance form (pedagogical, display-only)
        try:
            if getattr(self, 'var_show_resonance', None) is not None and self.var_show_resonance.get():
                forms = getattr(mol, 'resonance_charge_forms', None)
                bond_forms = getattr(mol, 'resonance_forms', None)
                if forms and bond_forms:
                    ridx = int(getattr(self, 'resonance_index', 0)) % len(bond_forms)
                    if isinstance(forms[ridx], dict) and idx in forms[ridx]:
                        fc = int(forms[ridx][idx])
        except Exception:
            pass
        fc_txt = f"{fc:+d}" if fc is not None else "?"
        tgt_txt = f"{target}" if target is not None else "?"
        base = (f"{ax} | domains={domains} | electron geom={eg} | shape={shape} | "
                f"bond-order-sum={bo_sum} (target~{tgt_txt}) | lone pairs={lp} | "
                f"formal charge={fc_txt} | neighbors: {neigh}")
        # Phase 32: learning-mode explanation
        try:
            if getattr(self, "var_learning_mode", None) is not None and self.var_learning_mode.get() and atom.symbol != "H":
                why = []
                why.append(f"Electron domains = bonded neighbors ({bonded}) + lone pairs ({lp}) = {domains}.")
                if fc is not None and fc != 0:
                    why.append(f"Formal charge on this atom is {fc:+d} (electron bookkeeping vs. neutral patterns).")
                if lp > 0:
                    why.append("Lone pairs repel more strongly than bonding pairs, so they compress bond angles.")
                why.append("Electron geometry counts all domains; molecular shape ignores lone pairs.")
                guide = {
                    "C": "Carbon is usually neutral with 4 total bond order and 0 lone pairs.",
                    "N": "Nitrogen is usually neutral with 3 bonds and 1 lone pair (or 4 bonds when positive).",
                    "O": "Oxygen is usually neutral with 2 bonds and 2 lone pairs.",
                    "F": "Halogens usually have 1 bond and 3 lone pairs when neutral (F/Cl/Br/I).",
                    "Cl": "Halogens usually have 1 bond and 3 lone pairs when neutral (F/Cl/Br/I).",
                    "Br": "Halogens usually have 1 bond and 3 lone pairs when neutral (F/Cl/Br/I).",
                    "I": "Halogens usually have 1 bond and 3 lone pairs when neutral (F/Cl/Br/I).",
                    "S": "Sulfur is often neutral with 2 bonds and 2 lone pairs, but it can expand its octet in common ions.",
                    "P": "Phosphorus is often neutral with 3 bonds and 1 lone pair, but it can expand its octet in common ions.",
                }
                if atom.symbol in guide:
                    why.append(guide[atom.symbol])
                if target is not None and bo_sum != target:
                    why.append(f"Note: bond-order-sum {bo_sum} differs from the typical neutral target {target}; this may indicate charge or resonance.")
                base += "\n\nWhy this shape:\n- " + "\n- ".join(why)
        except Exception:
            pass
        return base

    def _draw_selection_overlay(self, mol):
        # Phase 29: selection overlay (bond or atom)
        bidx = getattr(self, "selected_bond", None)
        if bidx is not None:
            bond_screen = getattr(self, "_bond_screen", None)
            if bond_screen and bidx in bond_screen:
                sx1, sy1, sx2, sy2 = bond_screen[bidx]
                self.canvas.create_line(sx1, sy1, sx2, sy2, fill="orange", width=max(3, int(3 * self.scale)))

        idx = getattr(self, "selected_atom", None)
        if idx is None:
            return
        atom_screen = getattr(self, "_atom_screen", None)
        if not atom_screen or idx not in atom_screen:
            return

        sx, sy, r, _item = atom_screen[idx]

        # highlight selected atom
        self.canvas.create_oval(sx - r * 1.55, sy - r * 1.55, sx + r * 1.55, sy + r * 1.55,
                                outline="orange", width=max(2, int(2 * self.scale)))

        # highlight directly bonded neighbors
        try:
            neigh = set()
            for (i, j, order) in mol.bonds:
                if i == idx:
                    neigh.add(j)
                elif j == idx:
                    neigh.add(i)
        except Exception:
            neigh = set()

        for j in neigh:
            if j in atom_screen:
                nsx, nsy, nr, _ = atom_screen[j]
                self.canvas.create_oval(nsx - nr * 1.35, nsy - nr * 1.35, nsx + nr * 1.35, nsy + nr * 1.35,
                                        outline="gold", width=max(1, int(1 * self.scale)))

def _on_zoom(self, event):
        # zoom towards mouse pointer
        factor = 1.0 + (0.1 if event.delta > 0 else -0.1)
        mx, my = event.x, event.y
        wx, wy = (mx - self.offset[0]) / self.scale, (my - self.offset[1]) / self.scale
        self.scale *= factor
        self.offset[0] = mx - wx * self.scale
        self.offset[1] = my - wy * self.scale
        self._view_dirty = True
        if self._last_mol is not None:
            self._draw_molecule(self._last_mol)


def demo_cli(text: str) -> Dict:
    mol = build_molecule(text)
    return {
        "name_hint": mol.name_hint,
        "counts": mol.formula,
        "mass": molecular_mass(mol.formula),
        "dipole": compute_dipole_approx(mol),
        "hydrogen_bonding": can_hydrogen_bond(mol),
        "lone_pairs": {a.index: (a.symbol, a.lone_pairs) for a in mol.atoms},
        "bonds": mol.bonds,
        "warnings": list(getattr(mol, "warnings", [])),
    }


# --------------------- Phase 30 fix: bind selection/inspector helpers as MoleculeApp methods ---------------------
# Several selection/inspector helpers are defined at module scope (they take `self` as the first argument).
# Bind them onto MoleculeApp so button commands and event handlers work correctly.
try:
    _METHODS_TO_BIND = [
        "_clear_selection",
        "_select_atom_at",
        "_select_atom_or_bond_at",
        "_hit_test_atom",
        "_hit_test_bond",
        "_update_atom_inspector",
        "_atom_vsepr_details",
        "_update_bond_inspector",
        "_bond_details",
        "_rebuild_atom_bondlists",
        "_cycle_selected_bond_order",
        "_recompute_current_molecule",
        "_on_zoom",
        "_cycle_resonance",
    ]
    for _mname in _METHODS_TO_BIND:
        _fn = globals().get(_mname)
        if callable(_fn):
            try:
                setattr(MoleculeApp, _mname, _fn)
            except Exception:
                pass
except Exception:
    # If something unexpected happens here, do not prevent the app from running.
    pass




# --------------------- Drawing (Phase 10) ---------------------------------
def _build_adjacency_from_bonds(mol: Molecule) -> Dict[int, List[int]]:
    adj: Dict[int, List[int]] = {i: [] for i in range(len(mol.atoms))}
    for i, j, _order in mol.bonds:
        adj[i].append(j)
        adj[j].append(i)
    return adj

def _longest_path_in_graph(nodes: List[int], adj: Dict[int, List[int]]) -> List[int]:
    """
    Heuristic longest path: run BFS from an arbitrary node to farthest A,
    then BFS from A to farthest B and return the parent-traced path A->B.
    Works well for trees / near-trees (which covers many template-built molecules).
    """
    if not nodes:
        return []
    node_set = set(nodes)

    def bfs(src: int):
        from collections import deque
        q = deque([src])
        parent = {src: None}
        dist = {src: 0}
        while q:
            u = q.popleft()
            for v in adj.get(u, []):
                if v not in node_set:
                    continue
                if v not in parent:
                    parent[v] = u
                    dist[v] = dist[u] + 1
                    q.append(v)
        # farthest
        far = max(dist, key=lambda k: dist[k])
        return far, parent, dist

    a0 = nodes[0]
    a, _p, _d = bfs(a0)
    b, parent, _d2 = bfs(a)

    # trace path a->b
    path = []
    cur = b
    while cur is not None:
        path.append(cur)
        cur = parent.get(cur)
    path.reverse()
    return path


def _draw_molecule_global(app: "MoleculeApp", mol: Molecule):
    """Robust canvas renderer.

    This intentionally stays conservative: always draw *something* if positions exist.
    Uses the app's current pan/zoom transform (app.scale/app.offset via app._to_screen).
    """
    c = app.canvas
    c.delete("all")

    # If canvas hasn't been realized yet, force geometry update so winfo_width/height are sane.
    try:
        c.update_idletasks()
    except Exception:
        pass

    # Collect screen-space coordinates
    coords_screen = {}
    have_any = False
    for idx, atom in enumerate(mol.atoms):
        p = getattr(atom, "pos", None)
        if not p:
            continue
        try:
            sx, sy = app._to_screen(p[0], p[1])
            coords_screen[idx] = (sx, sy)
            have_any = True
        except Exception:
            continue

    if not have_any:
        # fallback message
        w = max(int(c.winfo_width()), 1)
        h = max(int(c.winfo_height()), 1)
        c.create_text(w // 2, h // 2, text="No layout points to draw.", anchor="c")
        return

    # View toggles (fail-safe defaults)
    show_labels = bool(getattr(app, "var_show_labels", None).get()) if getattr(app, "var_show_labels", None) else True
    show_h = bool(getattr(app, "var_show_h", None).get()) if getattr(app, "var_show_h", None) else True
    skeleton = bool(getattr(app, "var_skeleton", None).get()) if getattr(app, "var_skeleton", None) else False

    # Determine which atoms to draw
    if (skeleton or (not show_h)):
        keep = [i for i,a in enumerate(mol.atoms) if getattr(a, "symbol", "") != "H"]
    else:
        keep = list(range(len(mol.atoms)))
    keep_set = set(keep)

    # Bonds
    for i, j, order in getattr(mol, "bonds", []) or []:
        if i not in keep_set or j not in keep_set:
            continue
        if i not in coords_screen or j not in coords_screen:
            continue
        x1, y1 = coords_screen[i]
        x2, y2 = coords_screen[j]
        w = max(1, int(2 * max(0.5, float(getattr(app, "scale", 1.0)))))
        if order <= 1:
            c.create_line(x1, y1, x2, y2, width=w)
        else:
            # draw double/triple bonds as parallel lines
            dx, dy = x2 - x1, y2 - y1
            L = (dx*dx + dy*dy) ** 0.5 or 1.0
            ox, oy = (-dy / L) * 4, (dx / L) * 4
            c.create_line(x1 + ox, y1 + oy, x2 + ox, y2 + oy, width=w)
            c.create_line(x1 - ox, y1 - oy, x2 - ox, y2 - oy, width=w)
            if order >= 3:
                c.create_line(x1, y1, x2, y2, width=w)

    # Atoms
    r = 14 * max(min(float(getattr(app, "scale", 1.0)), 3.0), 0.6)
    for idx in keep:
        atom = mol.atoms[idx]
        if idx not in coords_screen:
            continue
        sym = getattr(atom, "symbol", "?")
        # skeletal mode: hide carbon labels; still draw vertices
        x, y = coords_screen[idx]
        c.create_oval(x - r, y - r, x + r, y + r, outline="black", fill="#b7e0f2")
        if show_labels:
            if skeleton and sym == "C":
                continue
            c.create_text(x, y, text=sym, font=("Segoe UI", int(10 * max(min(float(getattr(app, "scale", 1.0)), 3.0), 0.8))))
        # Phase 32: electron-domain markers (Learning Mode)
        try:
            if getattr(app, "var_learning_mode", None) is not None and app.var_learning_mode.get() and \
               getattr(app, "var_show_domains", None) is not None and app.var_show_domains.get() and sym != "H":
                bonded = len(getattr(atom, "bonds", []) or [])
                lp = int(getattr(atom, "lone_pairs", 0) or 0)
                domains = bonded + lp
                if domains > 0:
                    rr = r * 1.55
                    for k in range(domains):
                        ang = (2.0 * math.pi * k) / domains
                        dx = math.cos(ang) * rr
                        dy = math.sin(ang) * rr
                        c.create_oval(x + dx - 3, y + dy - 3, x + dx + 3, y + dy + 3,
                                     outline="black", fill="white")
        except Exception:
            pass


# ---------------------------
# Functional group heuristics
# ---------------------------


# --------------------------- Phase 34: Resonance helpers ---------------------------

def compute_resonance_forms(mol):
    """Return resonance bond-order maps for common oxo-anions (rendering/learning only).
    Each form is a dict mapping (i,j) with i<j -> bond order.
    Supported (heuristic, connectivity-based):
      - nitrate:   N with 3 O neighbors (one N=O rotates among O)
      - carbonate: C with 3 O neighbors (one C=O rotates among O)
      - sulfate:   S with 4 O neighbors (two S=O rotate among O pairs)
    """
    try:
        atoms = mol.atoms
        bonds = mol.bonds
    except Exception:
        return []

    adj = {i: [] for i in range(len(atoms))}
    for i, j, _o in bonds:
        adj[i].append(j)
        adj[j].append(i)

    def forms_one_double(center_sym, oxy_count):
        for c, a in enumerate(atoms):
            if a.symbol != center_sym:
                continue
            os = [n for n in adj[c] if atoms[n].symbol == "O"]
            if len(os) != oxy_count:
                continue
            forms = []
            for od in os:
                fmap = {}
                for oidx in os:
                    key = (c, oidx) if c < oidx else (oidx, c)
                    fmap[key] = 2 if oidx == od else 1
                forms.append(fmap)
            return forms
        return []

    def forms_two_doubles_sulfate():
        # For sulfate, represent the common pedagogical form: two S=O and two S–O⁻.
        # We generate a small cycle of 4 forms by rotating which two oxygens are double-bonded.
        for c, a in enumerate(atoms):
            if a.symbol != "S":
                continue
            os = [n for n in adj[c] if atoms[n].symbol == "O"]
            if len(os) != 4:
                continue
            forms = []
            # Deterministic order
            os_sorted = sorted(os)
            for k in range(4):
                doubles = {os_sorted[k], os_sorted[(k + 1) % 4]}
                fmap = {}
                for oidx in os_sorted:
                    key = (c, oidx) if c < oidx else (oidx, c)
                    fmap[key] = 2 if oidx in doubles else 1
                forms.append(fmap)
            return forms
        return []

    # Prefer nitrate/carbonate first (more common in HS/intro)
    for sym, n in (("N", 3), ("C", 3)):
        forms = forms_one_double(sym, n)
        if forms:
            return forms

    forms = forms_two_doubles_sulfate()
    if forms:
        return forms

    return []


def compute_resonance_charge_forms(mol, resonance_forms):
    """Compute per-resonance-form formal charge overrides for common oxo-anions.
    Returns a list of dicts: atom_index -> charge (int).
    These are *display* charges used in Learning/Resonance mode and are intentionally
    pedagogical (Lewis-style), not quantum-accurate delocalization.
    """
    if not resonance_forms:
        return []

    atoms = getattr(mol, "atoms", None)
    if not atoms:
        return []

    # Build adjacency to find centers and oxygen neighbors
    adj = {i: [] for i in range(len(atoms))}
    for i, j, _o in getattr(mol, "bonds", []) or []:
        adj[i].append(j)
        adj[j].append(i)

    charge_forms = []
    for fmap in resonance_forms:
        # Identify which center bonds are double in this form
        # We only support the patterns produced by compute_resonance_forms.
        # Determine potential center as the shared endpoint across fmap keys.
        centers = {}
        for (i, j), bo in fmap.items():
            centers[i] = centers.get(i, 0) + 1
            centers[j] = centers.get(j, 0) + 1
        if not centers:
            charge_forms.append({})
            continue
        center = max(centers, key=lambda k: centers[k])
        csym = atoms[center].symbol

        os = [n for n in adj.get(center, []) if atoms[n].symbol == "O"]
        if csym == "N" and len(os) == 3:
            # Nitrate: N +1; single O -1; double O 0
            overrides = {center: +1}
            for oidx in os:
                key = (center, oidx) if center < oidx else (oidx, center)
                bo = fmap.get(key, 1)
                overrides[oidx] = 0 if bo == 2 else -1
            charge_forms.append(overrides)
            continue

        if csym == "C" and len(os) == 3:
            # Carbonate: C 0; single O -1; double O 0
            overrides = {center: 0}
            for oidx in os:
                key = (center, oidx) if center < oidx else (oidx, center)
                bo = fmap.get(key, 1)
                overrides[oidx] = 0 if bo == 2 else -1
            charge_forms.append(overrides)
            continue

        if csym == "S" and len(os) == 4:
            # Sulfate (pedagogical): S 0; single O -1; double O 0
            overrides = {center: 0}
            for oidx in os:
                key = (center, oidx) if center < oidx else (oidx, center)
                bo = fmap.get(key, 1)
                overrides[oidx] = 0 if bo == 2 else -1
            charge_forms.append(overrides)
            continue

        charge_forms.append({})

    return charge_forms
def _cycle_resonance(self):
    """Cycle through resonance forms (if available) and redraw."""
    mol = getattr(self, "_last_mol", None)
    forms = getattr(mol, "resonance_forms", None) if mol is not None else None
    if not forms:
        return
    self.resonance_index = (int(getattr(self, "resonance_index", 0)) + 1) % len(forms)
    self._redraw_if_possible()
    try:
        self._update_atom_inspector()
    except Exception:
        pass
    try:
        self._update_bond_inspector()
    except Exception:
        pass

def detect_functional_groups(mol):
    """
    Lightweight functional-group detection based on the inferred bond graph.
    Returns a list of dicts: {"name": str, "atoms": set[int]}.

    Notes:
      - This is intentionally heuristic (visual hints), not a full SMARTS engine.
      - Results can be wrong for aromatic/ionic/resonance-heavy structures.
    """
    adj = build_adjacency(mol)
    sym = [a.symbol for a in mol.atoms]

    def bond_order(i, j):
        # expects Molecule.bond_order_between(i,j) exists elsewhere in this file
        if i > j:
            i, j = j, i
        return mol.bond_order_between(i, j)

    groups = []
    seen = set()

    def add(name, atoms):
        key = (name, tuple(sorted(atoms)))
        if key in seen:
            return
        seen.add(key)
        groups.append({"name": name, "atoms": set(atoms)})

    # Carbonyls and derivatives: C=O
    for c in range(len(sym)):
        if sym[c] != "C":
            continue
        o_doubles = [n for n in adj[c] if sym[n] == "O" and bond_order(c, n) == 2]
        if not o_doubles:
            continue
        od = o_doubles[0]
        single_nei = [n for n in adj[c] if n != od and bond_order(c, n) == 1]

        # Amide: C(=O)-N
        for n in single_nei:
            if sym[n] == "N":
                add("amide", {c, od, n})
                break

        # Carboxylic acid / ester: C(=O)-O-
        for os in [n for n in single_nei if sym[n] == "O"]:
            has_h = any(sym[k] == "H" and bond_order(os, k) == 1 for k in adj[os])
            if has_h:
                add("carboxylic acid", {c, od, os})
            else:
                has_c = any(sym[k] == "C" and k != c and bond_order(os, k) == 1 for k in adj[os])
                if has_c:
                    add("ester", {c, od, os})
                else:
                    add("carbonyl (C=O + O)", {c, od, os})

        add("carbonyl", {c, od})

    # Alcohol: O-H and O-C (not carbonyl oxygen)
    for o in range(len(sym)):
        if sym[o] != "O":
            continue
        if any(sym[k] == "C" and bond_order(o, k) == 2 for k in adj[o]):
            continue
        has_h = any(sym[k] == "H" and bond_order(o, k) == 1 for k in adj[o])
        has_c = any(sym[k] == "C" and bond_order(o, k) == 1 for k in adj[o])
        if has_h and has_c:
            add("alcohol", {o})

    # Amine: N single-bonded only, attached to at least one carbon
    for n in range(len(sym)):
        if sym[n] != "N":
            continue
        if any(bond_order(n, k) != 1 for k in adj[n]):
            continue
        if any(sym[k] == "C" for k in adj[n]):
            add("amine", {n})

    # Thiol: S-H
    for s in range(len(sym)):
        if sym[s] != "S":
            continue
        has_h = any(sym[k] == "H" and bond_order(s, k) == 1 for k in adj[s])
        if has_h:
            add("thiol", {s})

    # Phosphate-like: P with >=3 O neighbors
    for p in range(len(sym)):
        if sym[p] != "P":
            continue
        o_neighbors = [k for k in adj[p] if sym[k] == "O"]
        if len(o_neighbors) >= 3:
            add("phosphate", {p, *o_neighbors})

    return groups


def functional_group_map(groups):
    amap = {}
    for g in groups:
        for a in g["atoms"]:
            amap.setdefault(a, []).append(g["name"])
    return amap



# -------------------- Phase 30 hotfix: ensure inspector helpers are global-callable --------------------
# Some earlier refactors accidentally nested these helpers inside other functions, preventing method binding.
# We define robust global versions here; the binding block near the bottom will attach them to MoleculeApp.

def _update_atom_inspector(self):
    mol = getattr(self, "_last_mol", None)
    sel = getattr(self, "selected_atom", None)
    try:
        summary_var = getattr(self, "selected_atom_summary", None)
        details_var = getattr(self, "selected_atom_details", None)
    except Exception:
        summary_var = details_var = None

    if mol is None or sel is None or sel < 0:
        if summary_var: summary_var.set("Selected atom: (none)")
        if details_var: details_var.set("Tip: click an atom to inspect bonds / lone pairs / VSEPR.")
        return

    try:
        atom = mol.atoms[sel]
    except Exception:
        if summary_var: summary_var.set("Selected atom: (none)")
        if details_var: details_var.set("Tip: click an atom to inspect bonds / lone pairs / VSEPR.")
        return

    # Build summary
    bos = sum(o for (_nb, o) in getattr(atom, "bonds", []) or [])
    lp = int(getattr(atom, "lone_pairs", 0) or 0)
    ch = int(getattr(atom, "charge", 0) or 0)

    if summary_var:
        summary_var.set(f"Selected atom: {atom.symbol}{sel}   BOS={bos}   LP={lp}   q={ch:+d}")

    # Detail block (safe; relies only on common fields)
    lines = []
    lines.append(f"Element: {atom.symbol}")
    lines.append(f"Index: {sel}")
    lines.append(f"Bond order sum: {bos}")
    lines.append(f"Lone pairs: {lp}")

    # Neighbor listing
    nbs = []
    for nb, order in getattr(atom, "bonds", []) or []:
        try:
            sym = mol.atoms[nb].symbol
        except Exception:
            sym = "?"
        nbs.append(f"{sym}{nb} (order {order})")
    lines.append("Neighbors: " + (", ".join(nbs) if nbs else "(none)"))

    # Optional VSEPR if helper exists
    try:
        if hasattr(self, "_atom_vsepr_details"):
            vsepr = self._atom_vsepr_details(sel)
            if vsepr:
                lines.append("")
                lines.append(vsepr)
    except Exception:
        pass

    if details_var:
        details_var.set("\n".join(lines))

def _atom_vsepr_details(self, atom_index: int) -> str:
    mol = getattr(self, "_last_mol", None)
    if mol is None:
        return ""
    try:
        atom = mol.atoms[atom_index]
    except Exception:
        return ""

    # Electron domains = bonded neighbors (each neighbor counts as one domain) + lone pairs
    bonded = len(getattr(atom, "bonds", []) or [])
    lp = int(getattr(atom, "lone_pairs", 0) or 0)
    domains = bonded + lp
    if atom.symbol == "H":
        return "VSEPR: H (no VSEPR shape)"

    # Minimal mapping for intro chem (2D-friendly)
    geom = {
        2: ("linear", "linear"),
        3: ("trigonal planar", "trigonal planar" if lp == 0 else "bent"),
        4: ("tetrahedral", {0:"tetrahedral",1:"trigonal pyramidal",2:"bent"}.get(lp,"(distorted)")),
        5: ("trigonal bipyramidal", "(see domains)"),
        6: ("octahedral", "(see domains)"),
    }
    eg, mg = geom.get(domains, ("(unknown)", "(unknown)"))
    axen = f"AX{bonded}E{lp}"
    return f"VSEPR: {axen}  |  Electron geometry: {eg}  |  Molecular shape: {mg}"

def _update_bond_inspector(self):
    mol = getattr(self, "_last_mol", None)
    sel = getattr(self, "selected_bond", None)
    try:
        summary_var = getattr(self, "selected_bond_summary", None)
        details_var = getattr(self, "selected_bond_details", None)
    except Exception:
        summary_var = details_var = None

    if mol is None or sel is None:
        if summary_var: summary_var.set("Selected bond: (none)")
        if details_var: details_var.set("Tip: click near a bond line to inspect/edit bond order.")
        return

    try:
        i, j = sel
    except Exception:
        if summary_var: summary_var.set("Selected bond: (none)")
        if details_var: details_var.set("Tip: click near a bond line to inspect/edit bond order.")
        return

    # Find bond order
    order = None
    for a, b, o in getattr(mol, "bonds", []) or []:
        if (a == i and b == j) or (a == j and b == i):
            order = o
            break
    if order is None:
        if summary_var: summary_var.set("Selected bond: (none)")
        if details_var: details_var.set("Tip: click near a bond line to inspect/edit bond order.")
        return

    si = mol.atoms[i].symbol if i < len(mol.atoms) else "?"
    sj = mol.atoms[j].symbol if j < len(mol.atoms) else "?"
    if summary_var:
        summary_var.set(f"Selected bond: {si}{i} - {sj}{j}   order={order}")

    bos_i = sum(o for (_nb,o) in mol.atoms[i].bonds) if i < len(mol.atoms) else 0
    bos_j = sum(o for (_nb,o) in mol.atoms[j].bonds) if j < len(mol.atoms) else 0
    lp_i = int(getattr(mol.atoms[i], "lone_pairs", 0) or 0) if i < len(mol.atoms) else 0
    lp_j = int(getattr(mol.atoms[j], "lone_pairs", 0) or 0) if j < len(mol.atoms) else 0

    if details_var:
        details_var.set(
            f"Bond endpoints:\n"
            f"  {si}{i} (BOS={bos_i}, LP={lp_i})\n"
            f"  {sj}{j} (BOS={bos_j}, LP={lp_j})\n"
            f"Bond order: {order}\n\n"
            f"Actions:\n"
            f"  - Use 'Cycle bond' to change order 1→2→3→1\n"
            f"  - Use 'Recompute' to re-run valence repair and re-layout"
        )

# -------------------- Phase 31 hotfix: bind inspector helpers before starting GUI --------------------
try:
    _METHODS_TO_BIND = [
        "_clear_selection",
        "_select_atom_at",
        "_select_atom_or_bond_at",
        "_hit_test_atom",
        "_hit_test_bond",
        "_update_atom_inspector",
        "_atom_vsepr_details",
        "_update_bond_inspector",
        "_bond_details",
        "_rebuild_atom_bondlists",
        "_cycle_selected_bond_order",
        "_recompute_current_molecule",
        "_on_zoom",
    ]
    for _mname in _METHODS_TO_BIND:
        _fn = globals().get(_mname)
        if callable(_fn):
            setattr(MoleculeApp, _mname, _fn)
except Exception:
    pass



# -------------------- Phase 34 hotfix: late-bind resonance helpers --------------------
# The initial method-binding pass occurs earlier in the file; ensure resonance helpers
# defined later are attached to MoleculeApp before the GUI is instantiated.
try:
    for _name in ("_cycle_resonance",):
        if _name in globals() and not hasattr(MoleculeApp, _name):
            setattr(MoleculeApp, _name, globals()[_name])
except Exception:
    pass


# -------------------- Phase 37: Build mode helpers (global + bound) --------------------
def _app_set_build_stage(self, stage: int):
    """Update build stage (0..5) and, when build mode is enabled, drive view toggles accordingly."""
    try:
        stage = int(stage)
    except Exception:
        stage = 0
    stage = max(0, min(5, stage))

    try:
        self.build_stage.set(stage)
    except Exception:
        try:
            self.build_stage = tk.IntVar(value=stage)
        except Exception:
            self.build_stage = stage

    # Keep combobox in sync
    try:
        if hasattr(self, "_stage_combo") and self._stage_combo is not None:
            if int(self._stage_combo.current()) != stage:
                self._stage_combo.current(stage)
    except Exception:
        pass

    # If build mode is enabled, map stages -> view toggles (redraw-only; no recompute)
    try:
        on = bool(self.var_build_mode.get())
    except Exception:
        on = False

    if on:
        def _set(varname, value):
            v = getattr(self, varname, None)
            if v is not None:
                try:
                    v.set(bool(value))
                except Exception:
                    pass

        _set("var_show_labels", True)

        if stage == 0:  # Skeleton
            _set("var_skeleton", True)
            _set("var_show_h", False)
            _set("var_learning_mode", False)
            _set("var_show_domains", False)
            _set("var_show_charges", False)
            _set("var_show_resonance", False)
        elif stage == 1:  # Bonds
            _set("var_skeleton", False)
            _set("var_show_h", False)
            _set("var_learning_mode", False)
            _set("var_show_domains", False)
            _set("var_show_charges", False)
            _set("var_show_resonance", False)
        elif stage == 2:  # Hydrogens
            _set("var_skeleton", False)
            _set("var_show_h", True)
            _set("var_learning_mode", False)
            _set("var_show_domains", False)
            _set("var_show_charges", False)
            _set("var_show_resonance", False)
        elif stage == 3:  # Lone pairs / domains
            _set("var_show_h", True)
            _set("var_learning_mode", True)
            _set("var_show_domains", True)
            _set("var_show_charges", False)
            _set("var_show_resonance", False)
        elif stage == 4:  # Charges
            _set("var_show_h", True)
            _set("var_learning_mode", True)
            _set("var_show_domains", True)
            _set("var_show_charges", True)
            _set("var_show_resonance", False)
        else:  # 5 Resonance
            _set("var_show_h", True)
            _set("var_learning_mode", True)
            _set("var_show_domains", True)
            _set("var_show_charges", True)
            _set("var_show_resonance", True)

    try:
        self._redraw_if_possible()
    except Exception:
        pass


def _app_on_build_mode_toggle(self):
    """Enable/disable build mode; restores prior view toggles when disabled."""
    try:
        on = bool(self.var_build_mode.get())
    except Exception:
        on = False

    if on:
        # snapshot current view settings once
        if getattr(self, "_build_prev_view", None) is None:
            prev = {}
            for name in [
                "var_skeleton","var_show_h","var_show_charges","var_show_resonance",
                "var_learning_mode","var_show_domains","var_show_labels"
            ]:
                v = getattr(self, name, None)
                if v is not None:
                    try:
                        prev[name] = bool(v.get())
                    except Exception:
                        pass
            self._build_prev_view = prev
        # apply current stage (default 0)
        try:
            st = int(self.build_stage.get())
        except Exception:
            st = 0
        _app_set_build_stage(self, st)
    else:
        prev = getattr(self, "_build_prev_view", None) or {}
        for name, val in prev.items():
            v = getattr(self, name, None)
            if v is not None:
                try:
                    v.set(bool(val))
                except Exception:
                    pass
        self._build_prev_view = None
        try:
            self._redraw_if_possible()
        except Exception:
            pass


# Bind onto MoleculeApp safely
try:
    if "MoleculeApp" in globals():
        if not hasattr(MoleculeApp, "_set_build_stage"):
            MoleculeApp._set_build_stage = _app_set_build_stage
        if not hasattr(MoleculeApp, "_on_build_mode_toggle"):
            MoleculeApp._on_build_mode_toggle = _app_on_build_mode_toggle
except Exception:
    pass
if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "test":
        for t in ["water", "ammonia", "methane", "formaldehyde", "propanal", "acetone", "C3H6O"]:
            print(t, demo_cli(t))
        raise SystemExit(0)

    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        tests = [
            "H2O","OH2","NH3","CH4","CO2","CH2O","CH3OH","C2H6O",
            "propanal","acetone","C3H6O","C3H6O3","SO2","SO3"
        ]

        def count_carbonyl(out):
            cnt = 0
            for (i, j, o) in out["bonds"]:
                if o != 2:
                    continue
                si = out["lone_pairs"][i][0]
                sj = out["lone_pairs"][j][0]
                if (si == "C" and sj == "O") or (si == "O" and sj == "C"):
                    cnt += 1
            return cnt

        def count_oh(out):
            cnt = 0
            for (i, j, o) in out["bonds"]:
                if o != 1:
                    continue
                si = out["lone_pairs"][i][0]
                sj = out["lone_pairs"][j][0]
                if (si == "O" and sj == "H") or (si == "H" and sj == "O"):
                    cnt += 1
            return cnt

        def oxygen_has_three_lps(out):
            for _, (sym, lp) in out["lone_pairs"].items():
                if sym == "O" and lp >= 3:
                    return True
            return False

        failures = []
        for tname in tests:
            out = demo_cli(tname)
            warns = out.get("warnings", [])
            print(f"== {tname} ==")
            print("bonds:", out["bonds"])
            print("lone_pairs:", out["lone_pairs"])
            if warns:
                print("warnings:")
                for w in warns:
                    print(" -", w)

            if tname == "CH2O":
                if count_carbonyl(out) != 1 or count_oh(out) != 0:
                    failures.append("CH2O should be H2C=O (one C=O, zero O-H).")
            if tname == "CH3OH":
                if count_carbonyl(out) != 0 or count_oh(out) != 1:
                    failures.append("CH3OH should be methanol (zero C=O, one O-H).")
            if tname == "C3H6O":
                if count_carbonyl(out) != 1:
                    failures.append("C3H6O should include exactly one C=O in neutral heuristic mode.")
                if oxygen_has_three_lps(out):
                    failures.append("C3H6O should not contain O with 3 lone pairs (implied charge) in neutral mode.")
            if tname == "C3H6O3":
                if count_carbonyl(out) != 1 or count_oh(out) != 2:
                    failures.append("C3H6O3 should prefer 1 C=O and 2 O-H in neutral heuristic mode.")
                if oxygen_has_three_lps(out):
                    failures.append("C3H6O3 should not contain O with 3 lone pairs (implied charge) in neutral mode.")

        if failures:
            print()
            print("SELFTEST FAILURES:")
            for f in failures:
                print(" -", f)
            raise SystemExit(1)

        raise SystemExit(0)

    if tk is None:
        print('tkinter is not available in this Python environment; run with "selftest" or "test" for CLI output.')
        raise SystemExit(1)

    root = tk.Tk()
    app = MoleculeApp(root)
    root.mainloop()
