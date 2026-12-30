# Architecture

The main design constraint is that the user must be able to trace a drawing or measurement back to a particular input and selection. Three things can change independently. A learner can edit text, pick a different graph or rotate a camera. Each affects a different part of the state.

```mermaid
flowchart TD
  User[Search or open a project] --> Draft[Editable query and mode]
  Draft --> Workspace[React workspace]
  Workspace <--> Bridge[Sandboxed preload]
  Bridge <--> Main[Electron main process]
  Main <--> Files[Native file dialogs and atomic writes]
  Main <--> Resolver[Python resolver and RDKit 2D drawings]
  Main <--> Model[Python model worker and RDKit geometry]
  Workspace --> Selection[One or two committed panes]
  Selection --> Canvas[Canvas renderer]
  Selection --> Metric[Measurements in model coordinates]
  Selection --> SVG[RDKit structure diagrams]
  Canvas --> Figure[Labeled PNG]
  Metric --> Figure
  SVG --> Figure
  Figure --> Bridge
```

## Follow a query

1. [App.tsx](../frontend/src/App.tsx) submits the exact input and mode. [useWorkspace.ts](../frontend/src/useWorkspace.ts) keeps an editable draft separate from the committed panes. Editing blocks export. A new request changes a counter. Late replies compare their captured value against the current counter before changing state. Canceling a replacement restores the existing pair.
2. The [preload](../desktop/preload.ts) exposes a small set of operations. [Electron](../desktop/main.ts) checks the sender, validates commands, and communicates with the helper through versioned UTF-8 JSON Lines on standard input and output. Each message has a request ID. The resolver and geometry worker have separate lifetimes, so a canceled model operation can leave lookup running.
3. The [resolver](../chemistry/identity.py) checks known names or aliases, [formula grammar](../chemistry/formula.py) and explicit SMILES according to the selected mode. When plausible readings disagree, the response asks the user to choose. A formula lookup finds catalog entries with the same element counts and net charge. The user chooses the connectivity.
4. Each committed [pane](../frontend/src/project.ts) gets an ID. A comparison can preserve A while replacing B. Both panes must be valid for export. An additional check after asynchronous PNG rendering blocks an outdated image from reaching a file dialog.

## Follow a measurement

[Geometry generation](../chemistry/geometry.py) adds explicit hydrogens and uses seeded ETKDGv3 embedding with up to five conformers. It uses MMFF94 when parameters are available, otherwise UFF when available. The worker filters for convergence, finite energy and acceptable coordinates. It keeps the molecular graph separate from the optimizer's copy because optimization may change aromatic bond assignments.

The [renderer](../frontend/src/viewer-raster.ts) uses a depth buffer and projects atoms through a [camera](../frontend/src/viewer-projection.ts). A click selects the visible atom surface. The sidebar provides a keyboard path to the same atom IDs. The live view and [PNG export](../frontend/src/figure.ts) share the renderer, which works offline without WebGL. Software rendering trades some performance on larger structures for a consistent path to an exported image.

[Distance](../frontend/src/measurement.ts) is the Euclidean length between two model coordinates. To measure A–B–C, form two vectors from B toward A and C. Calculate the angle between the vectors, then convert to degrees. Round only for display. Moving the camera changes projection and leaves the coordinates intact. Regenerating a model clears its camera and picks.

## Follow a save

A `.mwb` file contains versioned JSON, the original query and mode, canonical SMILES, names, charges, warnings, view state, models and ordered atom IDs. The program recalculates the number shown on screen from stored coordinates. Reopening does not regenerate geometry. The renderer validates the format, replays the original resolution and checks saved identities with Python. The engine checks the graph, element order, atom IDs and plausible geometry. Diagrams are redrawn from the checked graph.

[WorkspaceFiles](../desktop/documents.ts) owns paths and the last observed file metadata. Open proposes a new file. Only successful validation commits it. Save writes and flushes a sibling temporary file before replacement. The readable project is limited to 8 MiB and a PNG to 32 MiB. The app does not autosave on launch. A file can be edited externally, so a successful validation establishes consistency within these checks, without certifying scientific accuracy or authorship.

## Where to start reading

Trace the return value of `canExport` in [project.ts](../frontend/src/project.ts) through the buttons in [App.tsx](../frontend/src/App.tsx). Then read U2, U4 and U8 in [workspace.test.tsx](../frontend/src/workspace.test.tsx). They show three different ways a valid drawing could become an invalid export. The chemistry code is independent of this rule.
