"""Collect the license text shipped with the installed components, without network access."""
from importlib.metadata import distribution
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SECTIONS: list[str] = []


def add(title: str, text: str) -> None:
    assert text.strip()
    SECTIONS.append(f"{title}\n{'-' * len(title)}\n\n{text.strip()}")


def from_wheel(label: str, distribution_name: str, *license_files: str) -> None:
    wheel = distribution(distribution_name)
    for suffix in license_files:
        file, = [f for f in (wheel.files or []) if str(f).endswith(suffix)]
        full_title = f"{label} {wheel.version} ({file.name})"
        add(full_title, file.locate().read_text(encoding="utf-8"))


def main() -> None:
    heading = """Molecule Workbench 2.0
Third-party notices
===================

The following notices accompany the desktop application and bundled chemistry
engine. The Electron distribution also provides LICENSES.chromium.html beside
the executable. Names and license text below come from local package files.
They apply to their respective components.

The Windows helper also carries native runtime dependencies. The RDKit wheel's
shared libraries include Boost, Brotli, bzip2, Cairo, Fontconfig, FreeType,
Expat, libpng, Pixman and zlib. The Python and Windows runtimes include OpenSSL,
libffi, SQLite and Microsoft runtime libraries. Each retains its own terms.

"""
    for name in ["react", "react-dom", "scheduler", "lucide-react", "electron"]:
        base = ROOT / "node_modules" / name
        version = json.loads((base / "package.json").read_text(encoding="utf-8"))["version"]
        add(f"{name} {version}", (base / "LICENSE").read_text(encoding="utf-8"))

    from_wheel("RDKit", "rdkit", "rdkit/license.txt")
    from_wheel("RDKit Python package", "rdkit", ".dist-info/LICENSE.md")
    from_wheel("NumPy and bundled libraries", "numpy", ".dist-info/LICENSE.txt")
    from_wheel("NumPy masked arrays", "numpy", "numpy/ma/LICENSE")
    from_wheel("NumPy random", "numpy", "numpy/random/LICENSE.md", "numpy/random/LICENSE.txt")
    add("Python " + sys.version.split()[0],
        (Path(sys.base_prefix) / "LICENSE.txt").read_text(encoding="utf-8"))
    from_wheel("PyInstaller including the bootloader", "pyinstaller", ".dist-info/COPYING.txt")

    # Some build environments include extra Python packages through their hooks.
    bundle = ROOT / "build" / "chemistry-sidecar" / "_internal"
    for folder, name, *notices in [
        ("PIL", "pillow", ".dist-info/licenses/LICENSE"),
        ("setuptools", "setuptools", ".dist-info/LICENSE"),
        ("packaging", "packaging", ".dist-info/licenses/LICENSE",
         ".dist-info/licenses/LICENSE.APACHE", ".dist-info/licenses/LICENSE.BSD"),
    ]:
        if (bundle / folder).exists():
            from_wheel(name, name, *notices)

    output = heading + "\n\n\n".join(SECTIONS) + "\n"
    (ROOT / "THIRD-PARTY-NOTICES.txt").write_text(output, encoding="utf-8", newline="\n")
    print(f"Wrote {len(SECTIONS)} notices using local distribution metadata.")


if __name__ == "__main__":
    main()
