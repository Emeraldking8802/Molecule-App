"""Generate diagrams locally from trusted atom data. Project files never supply SVG."""
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from .errors import ChemistryError
from .formula import Composition
from .geometry import limit
from .identity import Entry, canonical_molecule

CARBONYL = Chem.MolFromSmarts("[CX3]=[OX1]")
PATTERNS = {
    "ketone": "[#6][CX3](=[OX1])[#6]",
    "aldehyde": "[$([CX3H1](=[OX1])[#6]),$([CX3H2]=[OX1])]",
    "carboxylic acid": "[CX3](=[OX1])[OX2H1]",
    "ester": "[CX3](=[OX1])[OX2][#6]",
    "amide": "[NX3][CX3](=[OX1])",
    "alcohol": "[OX2H][CX4]",
    "phenol": "[OX2H]c",
    "ether": "[OD2;!$(OC=O)]([#6])[#6]",
    "amine": "[NX3;!$(NC=O);!$(NS=O);!$(N=O)]-[#6]",
    "nitrile": "[CX2]#N",
    "alkene": "[CX3]=[CX3]",
    "alkyne": "[CX2]#[CX2]",
    "aromatic ring": "a1aaaaa1",
}
GROUPS = {name: Chem.MolFromSmarts(smarts) for name, smarts in PATTERNS.items()}
PALETTE = {
    1: (0.29, 0.36, 0.44), 6: (0.11, 0.18, 0.26), 7: (0.11, 0.32, 0.77),
    8: (0.82, 0.17, 0.18), 9: (0.0, 0.47, 0.30), 11: (0.23, 0.31, 0.75),
    15: (0.78, 0.37, 0.06), 16: (0.63, 0.46, 0.01), 17: (0.01, 0.41, 0.28),
    35: (0.53, 0.13, 0.10), 53: (0.44, 0.20, 0.65),
}


def layout(mol: Chem.Mol):
    # Show individual H atoms on compact structures. Use skeletal diagrams for
    # larger molecules so hydrogen labels do not bury the heavy-atom scaffold.
    explicit = mol.GetNumHeavyAtoms() <= 4 and len(Chem.GetMolFrags(mol)) == 1
    diagram = Chem.AddHs(mol) if explicit else Chem.Mol(mol)
    rdDepictor.Compute2DCoords(diagram, canonOrient=True)
    return diagram, explicit


def draw(diagram: Chem.Mol, explicit: bool, matches=()) -> str:
    drawer = rdMolDraw2D.MolDraw2DSVG(780, 480)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.includeMetadata = False
    options.centreMoleculesBeforeDrawing = True
    options.padding = 0.095
    options.minFontSize = 11
    options.maxFontSize = 48 if diagram.GetNumAtoms() < 6 else 36
    options.fixedBondLength = 150
    options.bondLineWidth = 4.2 if diagram.GetNumAtoms() <= 12 else 2.8
    options.singleColourBonds = True
    options.additionalAtomLabelPadding = 0.08
    options.useBWAtomPalette()
    options.updateAtomPalette(PALETTE)
    options.setSymbolColour(PALETTE[6])
    if explicit:
        for atom in diagram.GetAtoms():
            if atom.GetAtomicNum() == 6 and not atom.GetFormalCharge():
                options.atomLabels[atom.GetIdx()] = "C"
    highlight = [i for pair in matches for i in pair]
    bonds = [diagram.GetBondBetweenAtoms(i, j).GetIdx() for i, j in matches]
    options.setHighlightColour((0.54, 0.82, 1.0))
    options.highlightBondWidthMultiplier = 14
    options.highlightRadius = 0.38
    drawer.DrawMolecule(diagram, highlightAtoms=highlight, highlightBonds=bonds)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    return svg[svg.index("<svg"):].strip()


def describe(entry: Entry) -> dict:
    mol = canonical_molecule(entry.smiles)
    if Composition.from_molecule(mol) != entry.composition:
        raise ChemistryError("IDENTITY_MISMATCH", "The structure disagrees with its composition.")
    unavailable = limit(mol)
    groups = [name for name, query in GROUPS.items() if mol.HasSubstructMatch(query)]
    carbonyl = mol.GetSubstructMatches(CARBONYL)
    warnings = []
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    if any(tag == "?" for _, tag in centers):
        warnings.append("Some stereocenters are unspecified. The 3D model represents one arrangement.")
    if entry.name == "Estradiol":
        warnings.append("Estradiol is one specific estrogen in this library.")
    if entry.name == "Hydrogen chloride":
        warnings.append("This diagram represents molecular HCl, without solvent.")
    if entry.name == "Glucose":
        warnings.append("This entry uses a cyclic glucose scaffold with unspecified stereochemistry.")
    try:
        diagram, explicit = layout(mol)
        svg = draw(diagram, explicit)
        highlighted = draw(diagram, explicit, carbonyl) if carbonyl else svg
    except (RuntimeError, ValueError, OverflowError) as exc:
        raise ChemistryError("DEPICTION_FAILED", "Could not lay out this structure in 2D.") from exc
    return {**entry.composition.data(), "name": entry.name, "smiles": entry.smiles,
            "groups": groups, "carbonyl": sorted({x for pair in carbonyl for x in pair}),
            "svg": svg, "highlightSvg": highlighted, "can3d": unavailable is None,
            **({"reason": unavailable[1]} if unavailable else {}), "warnings": warnings}
