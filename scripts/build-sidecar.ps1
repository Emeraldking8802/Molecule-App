# Bundle only the RDKit runtime needed for diagrams and ETKDG / MMFF.
# Console mode provides pipes. Electron starts the process with windowsHide.
param([string]$Python = 'python')
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
$build = Join-Path $root 'build'
New-Item -ItemType Directory -Force -Path $build | Out-Null
$flags = @(
    '-B', '-X', 'utf8', '-m', 'PyInstaller', '--noconfirm', '--onedir', '--console', '--noupx',
    '--name', 'chemistry-sidecar', '--distpath', $build,
    '--workpath', (Join-Path $build 'pyinstaller-work'), '--specpath', $build,
    '--paths', $root, '--collect-binaries', 'rdkit'
)
# Do not collect RDKit's optional UI integrations, bundled font collections or sample data.
foreach ($module in @(
    'tkinter', 'PySide6', 'PySide2', 'PyQt5', 'PyQt6', 'shiboken6', 'shiboken2',
    'rdkit.Chem.Draw.rdMolDraw2DQt', 'matplotlib', 'PIL', 'contourpy', 'kiwisolver',
    'dateutil', 'IPython', 'pandas', 'scipy', 'pytest', 'psutil', 'charset_normalizer',
    'typing_extensions', 'threadpoolctl', 'yaml', 'pygame'
)) {
    $flags += @('--exclude-module', $module)
}
& $Python @flags (Join-Path $root 'chemistry\sidecar_entry.py')
if ($LASTEXITCODE -ne 0) { throw "Sidecar build failed with exit code $LASTEXITCODE." }

$exe = Join-Path $build 'chemistry-sidecar\chemistry-sidecar.exe'
$reply = '{"v":1,"id":"smoke","command":"health","payload":{}}' | & $exe
if ($LASTEXITCODE -ne 0 -or -not ($reply | ConvertFrom-Json).data.rdkit_available) {
    throw 'The packaged engine failed its startup check.'
}
Write-Output "Packaged engine ready at $exe"
