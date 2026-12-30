# Desktop shell

Run these commands from the root of the application copy with its locked dependencies installed.

```powershell
npm run test:desktop
node desktop/tests/check-engine.cjs
```

The first command compiles the shell and runs 19 Node tests. The subprocess fixtures use the local Node executable. They cover split UTF-8 characters, a delayed reply arriving out of order, a rejected request, malformed protocol messages, a stopped helper, a timeout, cancellation and restart. File tests use temporary, isolated fixtures to check failed writes, path ownership, cancellation, invalid projects and exports.

The second command uses the actual frozen helper from `build/chemistry-sidecar/chemistry-sidecar.exe`. Pass another helper path as the final argument to check an extracted release. The commands exercise the same validator and child process client as the Electron app. The check generates water in one worker, validates the saved coordinates in a second worker, stops the resolver and verifies recovery. No Electron window or native save dialog is involved.

## Boundaries

- The app loads the built local renderer with sandboxing and context isolation. Its preload exposes only the operations in `contracts.ts`. The main process validates the sending frame and the requested chemistry command. Native dialogs own path selection.
- The resolver handles health, lookup, library and restore calls. The second worker starts on demand for model generation. Canceling generation leaves the resolver available. Request IDs and timers are scoped to one child, so a late exit cannot affect the replacement process.
- An open dialog only proposes a path. The renderer checks the project and its chemical identities before committing that path. Failed validation leaves the previous target untouched. Saves flush a temporary sibling before renaming it into place. Ordinary Save also checks the file's last observed identity, size and modification time to catch changes on disk.
- Project files are limited to 8 MiB. The PNG export limit is 32 MiB. Recent filenames and molecular inputs are never written to a desktop log.
- Development starts `python3.11` by default. Set `CHEMISTRY_PYTHON` to an interpreter path for a virtual environment. A packaged build always launches the bundled helper directly.

## Full application checks

Use the repository's smoke script to exercise the built UI. Smoke mode requires both `--workbench-smoke` and an absolute `MW_TEST_DIR`. Give each run its own output folder. It creates a fresh Electron profile, uses `Example.mwb` and `Figure.png` in place of native dialogs, and allows discarding the isolated test project. The checked-in smoke sequence owns the screenshots. A failed run returns an error code and writes `error.txt` in the test folder. Native picker and human usability checks remain separate.

## Notices

Run `python3.11 -B -X utf8 desktop/notices.py` after installing the locked dependency versions and freezing the helper. This regenerates `THIRD-PARTY-NOTICES.txt` from local package files. Keep Electron's `LICENSES.chromium.html` alongside the executable. Review the resulting notices, native dependencies and release terms before distribution.
