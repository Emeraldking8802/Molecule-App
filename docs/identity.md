# Molecular identity checks

All 92 original inputs resolved to their recorded molecular graphs. All 91 formula rows matched the intended element counts and charge. These counts include repeated formulas attached to different named entries.

- 86 rows returned one local candidate requiring selection.
- 4 rows returned two candidates requiring selection.
- 1 row asked for an input mode before structure selection.
- The charged SMILES example uses a display string, so its original SMILES value is tested directly.

## Scope

Each row checks the saved library graph after RDKit canonicalization, the 2D rendering, the atom counts and the net charge. A second lookup uses the displayed formula. This verifies consistency with the original catalog. It cannot establish that an unspecified stereoisomer is biologically active, that a compound is stable, or that the local candidates exhaust all possible structures.

The original estrogen alias refers to estradiol, one member of a class. Hydrochloric acid displays molecular hydrogen chloride without solvent. Glucose is represented by a cyclic scaffold with unspecified stereochemistry. These distinctions appear in the engine warnings. Parentheses allow grouped formulas. For polyvalent ions, use Fe³⁺ or Fe^3+ to distinguish charge from atom count. Explicit SMILES is limited to unmapped atoms with no isotope labels. 3D is restricted to connected, supported structures.

The reviewed mappings retain the original names and aliases. Oxygen, nitrogen, hydrogen, ethane and dimethyl ether extend the catalog to 100 distinct graphs. The latter enables a second comparison with ethanol.

## Results

| Original input | Display name | Original label | Checked counts | Net charge | Matches in the local library |
| --- | --- | --- | --- | ---: | --- |
| water | Water | H₂O | H×2 O×1 | +0 | Water |
| methane | Methane | CH₄ | C×1 H×4 | +0 | Methane |
| carbon dioxide | Carbon dioxide | CO₂ | C×1 O×2 | +0 | Carbon dioxide |
| ethanol | Ethanol | C₂H₆O | C×2 H×6 O×1 | +0 | Ethanol, Dimethyl ether |
| acetone | Acetone | C₃H₆O | C×3 H×6 O×1 | +0 | Acetone, Propanal |
| benzene | Benzene | C₆H₆ | C×6 H×6 | +0 | Benzene |
| ammonium | Ammonium | NH₄⁺ | H×4 N×1 | +1 | Ammonium |
| nitrate | Nitrate | NO₃⁻ | N×1 O×3 | -1 | Nitrate |
| aspirin | Aspirin | C₉H₈O₄ | C×9 H×8 O×4 | +0 | Aspirin |
| glucose | Glucose | C₆H₁₂O₆ | C×6 H×12 O×6 | +0 | Glucose |
| smiles:C[NH2+]C | Custom structure | C[NH₂⁺]C | C×2 H×8 N×1 | +1 | Explicit SMILES example |
| caffeine | Caffeine | C₈H₁₀N₄O₂ | C×8 H×10 N×4 O×2 | +0 | Caffeine |
| ibuprofen | Ibuprofen | C₁₃H₁₈O₂ | C×13 H×18 O×2 | +0 | Ibuprofen |
| paracetamol | Paracetamol | C₈H₉NO₂ | C×8 H×9 N×1 O×2 | +0 | Paracetamol |
| urea | Urea | CH₄N₂O | C×1 H×4 N×2 O×1 | +0 | Urea |
| glycine | Glycine | C₂H₅NO₂ | C×2 H×5 N×1 O×2 | +0 | Glycine |
| alanine | Alanine | C₃H₇NO₂ | C×3 H×7 N×1 O×2 | +0 | Alanine |
| lactic acid | Lactic acid | C₃H₆O₃ | C×3 H×6 O×3 | +0 | Lactic acid |
| citric acid | Citric acid | C₆H₈O₇ | C×6 H×8 O×7 | +0 | Citric acid |
| salicylic acid | Salicylic acid | C₇H₆O₃ | C×7 H×6 O×3 | +0 | Salicylic acid |
| benzoic acid | Benzoic acid | C₇H₆O₂ | C×7 H×6 O×2 | +0 | Benzoic acid |
| estrogen | Estradiol | C₁₈H₂₄O₂ | C×18 H×24 O×2 | +0 | Estradiol |
| testosterone | Testosterone | C₁₉H₂₈O₂ | C×19 H×28 O×2 | +0 | Testosterone |
| progesterone | Progesterone | C₂₁H₃₀O₂ | C×21 H×30 O×2 | +0 | Progesterone |
| cholesterol | Cholesterol | C₂₇H₄₆O | C×27 H×46 O×1 | +0 | Cholesterol |
| cortisone | Cortisone | C₂₁H₂₈O₅ | C×21 H×28 O×5 | +0 | Cortisone |
| dopamine | Dopamine | C₈H₁₁NO₂ | C×8 H×11 N×1 O×2 | +0 | Dopamine |
| serotonin | Serotonin | C₁₀H₁₂N₂O | C×10 H×12 N×2 O×1 | +0 | Serotonin |
| epinephrine | Epinephrine | C₉H₁₃NO₃ | C×9 H×13 N×1 O×3 | +0 | Epinephrine |
| norepinephrine | Norepinephrine | C₈H₁₁NO₃ | C×8 H×11 N×1 O×3 | +0 | Norepinephrine |
| histamine | Histamine | C₅H₉N₃ | C×5 H×9 N×3 | +0 | Histamine |
| melatonin | Melatonin | C₁₃H₁₆N₂O₂ | C×13 H×16 N×2 O×2 | +0 | Melatonin |
| vitamin c | Vitamin C | C₆H₈O₆ | C×6 H×8 O×6 | +0 | Vitamin C |
| adenine | Adenine | C₅H₅N₅ | C×5 H×5 N×5 | +0 | Adenine |
| guanine | Guanine | C₅H₅N₅O | C×5 H×5 N×5 O×1 | +0 | Guanine |
| cytosine | Cytosine | C₄H₅N₃O | C×4 H×5 N×3 O×1 | +0 | Cytosine |
| thymine | Thymine | C₅H₆N₂O₂ | C×5 H×6 N×2 O×2 | +0 | Thymine |
| uracil | Uracil | C₄H₄N₂O₂ | C×4 H×4 N×2 O×2 | +0 | Uracil |
| isopropyl alcohol | Isopropyl alcohol | C₃H₈O | C×3 H×8 O×1 | +0 | Isopropyl alcohol |
| glycerol | Glycerol | C₃H₈O₃ | C×3 H×8 O×3 | +0 | Glycerol |
| ethylene glycol | Ethylene glycol | C₂H₆O₂ | C×2 H×6 O×2 | +0 | Ethylene glycol |
| diethyl ether | Diethyl ether | C₄H₁₀O | C×4 H×10 O×1 | +0 | Diethyl ether |
| dimethyl sulfoxide | Dimethyl sulfoxide | C₂H₆OS | C×2 H×6 O×1 S×1 | +0 | Dimethyl sulfoxide |
| acetonitrile | Acetonitrile | C₂H₃N | C×2 H×3 N×1 | +0 | Acetonitrile |
| chloroform | Chloroform | CHCl₃ | C×1 Cl×3 H×1 | +0 | Chloroform |
| carbon tetrachloride | Carbon tetrachloride | CCl₄ | C×1 Cl×4 | +0 | Carbon tetrachloride |
| dichloromethane | Dichloromethane | CH₂Cl₂ | C×1 Cl×2 H×2 | +0 | Dichloromethane |
| ethyl acetate | Ethyl acetate | C₄H₈O₂ | C×4 H×8 O×2 | +0 | Ethyl acetate |
| acetic acid | Acetic acid | C₂H₄O₂ | C×2 H×4 O×2 | +0 | Acetic acid |
| formic acid | Formic acid | CH₂O₂ | C×1 H×2 O×2 | +0 | Formic acid |
| sulfuric acid | Sulfuric acid | H₂SO₄ | H×2 O×4 S×1 | +0 | Sulfuric acid |
| nitric acid | Nitric acid | HNO₃ | H×1 N×1 O×3 | +0 | Nitric acid |
| hydrochloric acid | Hydrogen chloride | HCl | Cl×1 H×1 | +0 | Hydrogen chloride |
| sodium hydroxide | Sodium hydroxide | NaOH | H×1 Na×1 O×1 | +0 | Sodium hydroxide |
| hydroxide | Hydroxide | OH⁻ | H×1 O×1 | -1 | Hydroxide |
| hydronium | Hydronium | H₃O⁺ | H×3 O×1 | +1 | Hydronium |
| ethylene | Ethylene | C₂H₄ | C×2 H×4 | +0 | Ethylene |
| propene | Propene | C₃H₆ | C×3 H×6 | +0 | Propene |
| acetylene | Acetylene | C₂H₂ | C×2 H×2 | +0 | Acetylene |
| toluene | Toluene | C₇H₈ | C×7 H×8 | +0 | Toluene |
| phenol | Phenol | C₆H₆O | C×6 H×6 O×1 | +0 | Phenol |
| pyridine | Pyridine | C₅H₅N | C×5 H×5 N×1 | +0 | Pyridine |
| naphthalene | Naphthalene | C₁₀H₈ | C×10 H×8 | +0 | Naphthalene |
| cyclohexane | Cyclohexane | C₆H₁₂ | C×6 H×12 | +0 | Cyclohexane |
| vinyl chloride | Vinyl chloride | C₂H₃Cl | C×2 Cl×1 H×3 | +0 | Vinyl chloride |
| benzaldehyde | Benzaldehyde | C₇H₆O | C×7 H×6 O×1 | +0 | Benzaldehyde |
| acetamide | Acetamide | C₂H₅NO | C×2 H×5 N×1 O×1 | +0 | Acetamide |
| methylamine | Methylamine | CH₅N | C×1 H×5 N×1 | +0 | Methylamine |
| ethylamine | Ethylamine | C₂H₇N | C×2 H×7 N×1 | +0 | Ethylamine, Dimethylamine |
| dimethylamine | Dimethylamine | C₂H₇N | C×2 H×7 N×1 | +0 | Ethylamine, Dimethylamine |
| trimethylamine | Trimethylamine | C₃H₉N | C×3 H×9 N×1 | +0 | Trimethylamine |
| ethylenediamine | Ethylenediamine | C₂H₈N₂ | C×2 H×8 N×2 | +0 | Ethylenediamine |
| hydrazine | Hydrazine | H₄N₂ | H×4 N×2 | +0 | Hydrazine |
| phosgene | Phosgene | CCl₂O | C×1 Cl×2 O×1 | +0 | Phosgene |
| hydrogen peroxide | Hydrogen peroxide | H₂O₂ | H×2 O×2 | +0 | Hydrogen peroxide |
| ozone | Ozone | O₃ | O×3 | +0 | Ozone |
| sulfur dioxide | Sulfur dioxide | SO₂ | O×2 S×1 | +0 | Sulfur dioxide |
| sulfur trioxide | Sulfur trioxide | SO₃ | O×3 S×1 | +0 | Sulfur trioxide |
| nitrous oxide | Nitrous oxide | N₂O | N×2 O×1 | +0 | Nitrous oxide |
| carbon monoxide | Carbon monoxide | CO | C×1 O×1 | +0 | Choose Formula or SMILES. Formula offers Carbon monoxide |
| hydrogen sulfide | Hydrogen sulfide | H₂S | H×2 S×1 | +0 | Hydrogen sulfide |
| hydrogen cyanide | Hydrogen cyanide | HCN | C×1 H×1 N×1 | +0 | Hydrogen cyanide |
| sodium chloride | Sodium chloride | NaCl | Cl×1 Na×1 | +0 | Sodium chloride |
| potassium chloride | Potassium chloride | KCl | Cl×1 K×1 | +0 | Potassium chloride |
| calcium carbonate | Calcium carbonate | CaCO₃ | C×1 Ca×1 O×3 | +0 | Calcium carbonate |
| calcium chloride | Calcium chloride | CaCl₂ | Ca×1 Cl×2 | +0 | Calcium chloride |
| magnesium sulfate | Magnesium sulfate | MgSO₄ | Mg×1 O×4 S×1 | +0 | Magnesium sulfate |
| copper sulfate | Copper sulfate | CuSO₄ | Cu×1 O×4 S×1 | +0 | Copper sulfate |
| iron(iii) oxide | Iron(III) oxide | Fe₂O₃ | Fe×2 O×3 | +0 | Iron(III) oxide |
| sodium bicarbonate | Sodium bicarbonate | NaHCO₃ | C×1 H×1 Na×1 O×3 | +0 | Sodium bicarbonate |
| carbonate | Carbonate | CO₃²⁻ | C×1 O×3 | -2 | Carbonate |
| acetate | Acetate | CH₃COO⁻ | C×2 H×3 O×2 | -1 | Acetate |

Regenerate from the source root with `python -m tests.test_presets`. The regression suite compares this document with the current results.
