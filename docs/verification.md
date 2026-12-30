# Molecule Workbench 2.0.0 verification

**Local Windows x64 build · 352 automated tests passed · no skips in the release run.**

| Layer | Passed | Evidence |
| --- | ---: | --- |
| Chemistry and process protocol | 288 | [Python tests](../tests), including the original 53 Python regression cases, preset labels, invalid syntax and frozen-process round trips |
| React workspace, viewer and project formats | 45 | [Interaction tests](../frontend/src/workspace.test.tsx), [camera and measurements](../frontend/src/measurement.test.ts) and [project checks](../frontend/src/project.test.ts) |
| Desktop processes and local files | 19 | [Node tests](../desktop/tests) covering cancellation, split Unicode, timeouts, restart, out-of-order requests, invalid projects and safe replacement |

These counts exclude type checks, integration runs, manual checks and the walkthrough. The original baseline was 24 of 64 passing. The new UI tests cover the older behavior requirements through a different interface, so the totals cannot be compared as the same test suite.

## What the checks established

- **Chemical identity.** All 92 original inputs resolved to their expected graphs after canonicalization. Of the 91 formula labels, 86 produced a single candidate, four produced two and one required a choice of input mode. These are rows, including repeats. [See every outcome](identity.md). This checks consistency with the original catalog. An independent scientific review remains outside the scope of the tests.
- **Model validity.** One fresh packaged worker generated all 91 eligible catalog models. A second worker verified all stored graphs and coordinates. The nine disconnected entries were rejected for 3D. Each worker used an empty PATH and temporary profile directories. Checking the entire library caught a change to aromatic bond types during optimization. Optimization now runs on a copy.
- **Measurement.** Known fixtures give 1.000 Å and 90.0° after rotation and JSON round trips. The example gives 121.6° for O4 → C2 → C1. A project saved, reopened and saved again retained the same JSON values. The viewer checks include frontmost atom selection, zoom bounds, camera restoration and rejection of degenerate picks.
- **Stale results.** Edited text, changed modes, failed requests, canceled geometry, late replies and invalid comparison panes cannot produce a stale export in the covered scenarios. Some tests use controlled bridge responses to reproduce timing failures.
- **Build.** Both TypeScript projects type-checked. A separate source copy with an empty dependency folder installed from the npm lockfile and local cache. The nine compiled desktop and renderer files matched the release build byte for byte. The chemistry tests also passed from that copy using the same Python installation and bundled helper. This check does not establish reproducible executable timestamps or a clean OS installation.
- **Packaged workflow.** The [smoke runner](../scripts/smoke.cjs) launched the packaged app twice per configuration with separate Electron profiles, Windows System32 on PATH and Python environment overrides removed. The app's web session blocks network loads. Water, recovery from a stopped helper, an invalid draft, Unicode lookup, CO ambiguity, separate ions, the full C₃H₆O comparison, PNG export, a keyboard library filter and reopening on another launch passed. The fixture supplies temporary filenames instead of showing the native dialogs.
- **Layout.** The tested CSS viewports were 1505 × 790, 1120 × 672 and 896 × 538. The last uses 125% page zoom. The runner checked horizontal overflow and verified that both Inspect buttons and Compare both fit in the results panel. At narrow widths, scroll down for the inspector. Testing used one physical display.
- **Keyboard.** A separate [Electron keyboard run](../scripts/keyboard.cjs) used actual Tab, Shift+Tab, Enter, arrows and shortcut events with programmatic input text and temporary dialog destinations. It completed comparison, highlighting, angle selection, rotation, save, new, open and export without pointer clicks.
- **Windows dialogs.** A separate interactive run of the normal packaged executable used the native picker to load the included project, Save As to create a test copy and Export PNG to write a figure. The PNG matched the automated export byte for byte. Canceling both the close prompt and a second Save As retained the edited project. Ctrl+S then updated only the test copy. The original example stayed unchanged.

## Repeat the checks

Follow the [build instructions](../README.md). Set `MW_TEST_SIDECAR` before running the tests. Without that variable the packaged-helper checks skip. To repeat the keyboard check and laptop run after building, use a PowerShell window with the development environment active.

```powershell
node node_modules/electron/cli.js scripts/keyboard.cjs
$env:MW_TEST_WIDTH = '1120'
$env:MW_TEST_HEIGHT = '720'
$env:MW_TEST_SCALE = '1.25'
npm.cmd run smoke
```

Each run creates an isolated folder. Display dimensions may be capped by the current Windows work area. Use the actual sizes in `checks.json` when reporting a result.

## Remaining field checks

| Check | Instructions | Status |
| --- | --- | --- |
| Independent Windows environment | On a different Windows x64 installation without developer tools or a connection, extract the complete folder. Open water, save to a writable directory, close, reopen and export. | Pending. Isolating application profiles on the build computer covered part of this test. |
| First-time learner | Before giving any hints or showing the video, ask “How can two molecules have the same formula and still be different? Start with C₃H₆O.” Record the first point of hesitation. Afterward, ask which value came from the generated model. | Pending a human observation. The automated visual review identified visibility and labeling issues that were addressed in this build. |
| Windows binary distribution | Review native dependency terms and notices, project licensing and code signing. | This repository publishes source and examples. The Windows executable remains an unsigned local build. |
