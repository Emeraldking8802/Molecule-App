# Molecule Workbench 2.0

**An offline Windows app for comparing molecular structures and measuring generated 3D models.**

[42-second walkthrough](docs/walkthrough.mp4) · [Example figure](docs/figure.png) · [Architecture](docs/architecture.md) · [Test results](docs/verification.md) · [Build on Windows](#develop-on-windows)

Acetone and propanal both have the formula C₃H₆O. The oxygen in acetone is double-bonded to the middle carbon. In propanal it is double-bonded to an end carbon. Molecule Workbench lets you follow that difference from a formula to two drawings, turn the models in 3D and measure an angle yourself.

![Acetone and propanal in the working app with the carbonyl groups highlighted and an O–C–C angle measured on acetone](docs/overview.png)

## Try it in two minutes

This repository contains the source code. To run it on Windows x64, follow [Develop on Windows](#develop-on-windows) below. For a quick preview, [watch the walkthrough](docs/walkthrough.mp4).

1. Select **Explore C₃H₆O** on the home screen. Choose **Compare both**.
2. Select **Highlight C=O**. Find the carbon double-bonded to oxygen in each pane and count its carbon neighbors.
3. Switch to **3D** and rotate either model. On acetone, choose **Measure → Angle** and select **O4 → C2 → C1**. The second atom is the vertex. The example reads **121.6°**. It describes this generated model.
4. Choose **Done**, save a `.mwb` project and reopen it. **Export PNG** produces a [labeled figure](docs/figure.png) with the model method and its limitations.

You can also use **Open** inside the app to load the [completed example](examples/Acetone-and-propanal.mwb) from the `examples` folder. Use **Save as** to keep the original example.

## What else to try

| Input | What to look for |
| --- | --- |
| `C2H6O` | Compare ethanol with dimethyl ether. Which atom is bonded to the oxygen on each side? |
| `CO` | Choose Formula for carbon monoxide or SMILES for methanol. The mode changes what the text means. |
| `CO₃²⁻` | Subscripts count atoms. The superscript gives the net charge. |
| `NaCl` | Inspect separate ions in 2D. Their distance is undefined in this representation. |
| `CCO` in SMILES mode | Start with explicit connections, then use **Compare** to add another structure. |

The local library has **100 structures**. A formula can match zero, one or several entries. Choose a candidate before inspecting bonds. The list covers only the local catalog, so a single match cannot establish uniqueness. The app blocks export while a lookup is unresolved.

## Controls

| Action | Control |
| --- | --- |
| Search, submit, cancel | Ctrl+L, Enter, Esc |
| New, open, save, save as | Ctrl+N, Ctrl+O, Ctrl+S, Ctrl+Shift+S |
| Export PNG | Ctrl+E |
| Rotate, zoom, reset a focused model | Arrow keys, + or −, Home. Hold Shift for smaller rotations. Mouse drag and wheel also work. |
| Pick atoms | Click the model or use Tab and Enter on labeled atom buttons. Clear resets the picks. |
| Start over with a model | Open **Model details → Regenerate**. This replaces the coordinates and clears that model’s measurement and camera. |

## How it works

The [architecture](docs/architecture.md) separates chemical identity and geometry from interaction and file handling. Python and RDKit produce drawings and coordinates. React and TypeScript manage the workspace. A local canvas renderer draws the 3D views and exported figures. Electron runs the chemistry workers and handles Windows dialogs.

The [original Python app](https://github.com/Emeraldking8802/Molecule-App/tree/0f846307ff7dd12f30361c7045b60fe2d5efb368) calculated molecular properties and drew structures. Version 2 carries forward its presets and uses regression tests to catch problems such as a delayed search result replacing a newer selection. The rebuild was developed with AI assistance.

The [catalog audit](docs/identity.md) covers 92 original inputs and 91 displayed formula labels. The [verification report](docs/verification.md) breaks down the 352 passing tests and the checks that still need a first-time user or a separate Windows installation.

## Develop on Windows

The reference build used 64-bit Python 3.11.9 and Node 24.18.0 with npm 11.16.0. Dependency installation and the first package build can require internet access. From a PowerShell window in the source directory, use the following commands. Replace `python3.11` with `py -3.11` if needed.

```powershell
python3.11 -m venv .venv
$env:Path = (Resolve-Path .venv\Scripts).Path + ';' + $env:Path
$env:CHEMISTRY_PYTHON = (Resolve-Path .venv\Scripts\python.exe).Path
python -m pip install -r requirements-dev.txt
npm.cmd ci
npm.cmd start
```

Close the development window before packaging. These commands regenerate the helper, notices and unpacked Windows folder, then run the full tests against that helper.

```powershell
npm.cmd run freeze
python -B -X utf8 desktop/notices.py
npm.cmd run pack
$env:MW_TEST_SIDECAR = (Resolve-Path 'release\win-unpacked\resources\chemistry-sidecar\chemistry-sidecar.exe').Path
npm.cmd test
node desktop/tests/check-engine.cjs "$env:MW_TEST_SIDECAR"
npm.cmd run smoke
```

The executable is under `release\win-unpacked`. Keep the files and folders beside it together. The packaged app includes its own chemistry engine and runs offline. The smoke run writes to a new `checks-*` folder. See [desktop notes](desktop/README.md) for the process and file boundaries.

## Scope

- An educational tool for small molecules. A generated conformation can differ from a measured structure. Stereochemistry can be unspecified. The curated comparisons and group matches cover a limited set of examples.
- Inputs are limited to 512 characters. SMILES supports up to 128 parsed atoms and 256 atoms with hydrogens. Isotope labels, atom maps and placeholders are unsupported.
- 3D requires one eligible connected structure, at most 48 heavy atoms and 110 total atoms, supported elements and a converged model. 2D remains available when a model cannot be generated.
- Version 2 reads its own `.mwb` files. Old application sessions and legacy calculator or builder tools remain in the earlier project.
- The Windows build is unsigned. No project license has been selected. [Third-party notices](THIRD-PARTY-NOTICES.txt) apply to their respective components.
