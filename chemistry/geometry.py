"""A geometry is optional. Never substitute missing coordinates or combine fragments."""
import math
import re

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

from .errors import ChemistryError
from .identity import canonical_molecule

METHOD = "ETKDGv3"
DEFAULT_SEED = 12648430
MEASUREMENT_NOTE = "Generated coordinates describe one possible model."
DISCONNECTED = "The spacing between separate fragments is undefined. Only the 2D diagram is available."


def limit(mol: Chem.Mol) -> tuple[str, str] | None:
    if len(Chem.GetMolFrags(mol)) != 1:
        return "DISCONNECTED_FRAGMENTS", DISCONNECTED
    if mol.GetNumHeavyAtoms() > 48 or Chem.AddHs(mol).GetNumAtoms() > 110:
        return "MODEL_TOO_LARGE", "3D supports up to 48 heavy atoms and 110 total atoms."
    if Chem.AddHs(mol).GetNumAtoms() < 2:
        return "NO_GEOMETRY", "A single atom has no bond length or angle to measure."
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return "UNSUPPORTED_RADICAL", "Radical structures are available in 2D only."
    if any(a.GetAtomicNum() not in {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53} for a in mol.GetAtoms()):
        return "UNSUPPORTED_ELEMENT", "This elemental combination is available in 2D only."
    return None


def expanded(smiles: str) -> Chem.Mol:
    mol = canonical_molecule(smiles)
    unavailable = limit(mol)
    if unavailable:
        raise ChemistryError(*unavailable)
    return Chem.AddHs(mol)


def bonds(mol: Chem.Mol) -> list[dict]:
    return [{"begin": b.GetBeginAtomIdx(), "end": b.GetEndAtomIdx(), "order": b.GetBondTypeAsDouble()}
            for b in mol.GetBonds()]


def _seed(value: int) -> bool:
    return type(value) is int and 0 <= value <= 2**31 - 1


def _coordinates_ok(mol: Chem.Mol, xyz: list[tuple]) -> bool:
    """Broad sanity screens only. These are not an experimental validation."""
    for i, point in enumerate(xyz):
        if any(type(v) not in (int, float) or not -1_000 <= v <= 1_000 for v in point):
            return False
        if any(math.dist(point, other) < 0.25 for other in xyz[:i]):
            return False
    table = Chem.GetPeriodicTable()
    radii = [table.GetRcovalent(atom.GetAtomicNum()) for atom in mol.GetAtoms()]
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        ratio = math.dist(xyz[i], xyz[j]) / (radii[i] + radii[j])
        if not 0.45 < ratio < 1.8:
            return False
    return True


def _optimize(mol: Chem.Mol, seed: int):
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = 0.3
    params.numThreads = 1
    params.maxIterations = 60
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=5, params=params))
    if not cids:
        raise ChemistryError("EMBEDDING_FAILED", "A model could not be generated. Use the 2D view.")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        field = "MMFF94"
        scores = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500, numThreads=1)
    elif AllChem.UFFHasAllMoleculeParams(mol):
        field = "UFF"
        scores = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=500, numThreads=1)
    else:
        raise ChemistryError("NO_FORCE_FIELD", "No supported force field covers this structure.")
    # Rank only converged models of the same graph, method and force field.
    eligible = sorted((energy, cid) for cid, (status, energy) in zip(cids, scores, strict=True)
                      if status == 0 and math.isfinite(energy))
    if not eligible:
        raise ChemistryError("NO_CONFORMER_CONVERGED", "No model converged. Try another seed or use 2D.")
    for _, cid in eligible:
        frame = mol.GetConformer(cid)
        xyz = [tuple(frame.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        if _coordinates_ok(mol, xyz):
            return field, xyz
    raise ChemistryError("INVALID_GEOMETRY", "Coordinates failed a spacing check. Use the 2D view.")


def generate(smiles: str, seed: int = DEFAULT_SEED) -> dict:
    if not _seed(seed):
        raise ChemistryError("INVALID_PAYLOAD", "Use a whole-number seed from 0 to 2147483647.")
    mol = expanded(smiles)
    try:
        # MMFF applies its own aromaticity model and can mutate bond orders in
        # place. Only take coordinates from the copy, keeping the graph used
        # for atom IDs, drawing and reopening untouched.
        field, xyz = _optimize(Chem.Mol(mol), seed)
    except (RuntimeError, ValueError, OverflowError) as exc:
        raise ChemistryError("GENERATION_FAILED", "The model did not converge. The 2D diagram is intact.") from exc
    return {
        "atoms": [{"index": i, "element": mol.GetAtomWithIdx(i).GetSymbol(),
                   "x": x, "y": y, "z": z} for i, (x, y, z) in enumerate(xyz)],
        "bonds": bonds(mol), "method": METHOD, "forceField": field,
        "seed": seed, "version": rdBase.rdkitVersion, "warnings": [MEASUREMENT_NOTE],
    }


def verify(smiles: str, model: dict):
    """Check a saved model against its current graph, without regenerating coordinates."""
    mol = expanded(smiles)
    invalid = ChemistryError("INVALID_MODEL", "Saved coordinates or metadata do not match the selected structure.")
    if not isinstance(model, dict) or model.get("method") != METHOD or not _seed(model.get("seed")):
        raise invalid
    if model.get("forceField") not in ("MMFF94", "UFF") or not isinstance(model.get("version"), str):
        raise invalid
    if not re.fullmatch(r"[0-9]{4}\.[0-9]{1,2}\.[0-9]{1,2}", model["version"]):
        raise invalid
    if model.get("warnings") != [MEASUREMENT_NOTE]:
        raise invalid
    atoms, links = model.get("atoms"), model.get("bonds")
    if not isinstance(atoms, list) or len(atoms) != mol.GetNumAtoms() or links != bonds(mol):
        raise invalid
    if any(type(b["begin"]) is not int or type(b["end"]) is not int
           or type(b["order"]) not in (float, int) for b in links):
        raise invalid
    xyz = []
    for i, atom in enumerate(atoms):
        if (not isinstance(atom, dict) or type(atom.get("index")) is not int or atom["index"] != i
                or atom.get("element") != mol.GetAtomWithIdx(i).GetSymbol()):
            raise invalid
        xyz.append(tuple(atom.get(k) for k in ("x", "y", "z")))
    if not _coordinates_ok(mol, xyz):
        raise invalid
