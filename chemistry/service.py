"""Pure request dispatcher. The service holds no active selection or file handles."""
from rdkit import rdBase

from . import geometry
from .drawing import describe, layout
from .errors import ChemistryError
from .identity import BY_GRAPH, canonical_molecule, identify, selection


def resolve(text: str, mode: str) -> dict:
    kind, composition, entries = selection(text, mode)
    result = {**composition.data(), "kind": kind, "candidates": []}
    if kind == "selected":
        result["selected"] = describe(entries[0])
    elif kind == "composition":
        result["candidates"] = [describe(entry) for entry in entries]
    return result


def restore(payload: dict) -> dict:
    smiles = payload.get("smiles")
    entry = identify(smiles)
    if smiles != entry.smiles or payload.get("name") != entry.name:
        raise ChemistryError("INVALID_MODEL", "The saved name and graph do not match.")
    if payload.get("geometry") is not None:
        geometry.verify(smiles, payload["geometry"])
    # Ignore any SVG, mass, labels or functional groups in project files.
    return describe(entry)


def dispatch(command: str, payload: dict | None = None):
    if payload is None:
        payload = {}
    if not isinstance(payload, dict):
        raise ChemistryError("INVALID_PAYLOAD", "The request must contain a JSON object.")
    if command == "health":
        return {"status": "ok", "version": rdBase.rdkitVersion, "rdkit_available": True}
    if command == "library":
        return [entry.record() for entry in BY_GRAPH.values()]
    if command == "resolve":
        return resolve(payload.get("input"), payload.get("input_kind", "auto"))
    if command == "geometry":
        return geometry.generate(payload.get("smiles"), payload.get("seed", geometry.DEFAULT_SEED))
    if command == "restore":
        return restore(payload)
    if command in ("analyze", "generate_2d", "generate_3d"):
        return _compatibility(command, payload)
    if command == "export":
        raise ChemistryError("INVALID_EXPORT_FORMAT", "Use Export PNG from the workbench.")
    raise ChemistryError("UNKNOWN_COMMAND", "Unknown engine command.")


def _compatibility(command: str, payload: dict) -> dict:
    """Translate three v1 calls so the original Phase 1 tests run unchanged."""
    mode = payload.get("input_kind", "auto")
    result = resolve(payload.get("input"), mode)
    entry = result.get("selected")
    if command == "generate_3d":
        if not entry:
            raise ChemistryError("SELECTION_REQUIRED", "Choose a structure to generate 3D.")
        model = geometry.generate(entry["smiles"], payload.get("seed", geometry.DEFAULT_SEED))
        return {**model, "conformer": {"method": model["method"], "seed": model["seed"],
                                        "optimization_status": 0, "force_field": model["forceField"]}}
    data = {
        "input_kind": mode,
        "analysis": {"formula": result["formula"], "net_charge": result["charge"],
                     "molar_mass": result["mass"],
                     "functional_groups": [{"name": g} for g in entry["groups"]] if entry else []},
        "canonical_smiles": entry["smiles"] if entry else None,
        "candidates": [{"canonical_smiles": item["smiles"]} for item in result["candidates"]],
        "interpretations": ["formula", "smiles"] if result["kind"] == "ambiguous" else [],
    }
    if command == "generate_2d" and entry:
        diagram, _ = layout(canonical_molecule(entry["smiles"]))
        coords = diagram.GetConformer()
        data.update(svg=entry["svg"], bonds=geometry.bonds(diagram), atoms=[
            {"index": i, "element": atom.GetSymbol(), "formal_charge": atom.GetFormalCharge(),
             "x": coords.GetAtomPosition(i).x, "y": coords.GetAtomPosition(i).y}
            for i, atom in enumerate(diagram.GetAtoms())
        ])
    return data
