"""The user manual shipped with the package (built from docs/MANUAL.md by tools/build_manual.py)."""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PDF = HERE / "MANUAL.pdf"
MD = HERE / "MANUAL.md"


def open_manual(fmt="pdf"):
    """Open the manual with the system viewer and return its path."""
    path = PDF if fmt == "pdf" and PDF.exists() else MD
    if sys.platform == "darwin":
        subprocess.Popen(["open", str(path)])
    elif os.name == "nt":
        os.startfile(str(path))  # noqa: S606 (Windows only)
    else:
        subprocess.Popen(["xdg-open", str(path)])
    return path
