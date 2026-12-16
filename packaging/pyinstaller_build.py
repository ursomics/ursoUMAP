"""Shared PyInstaller step for the ursoUMAP desktop app on macOS, Windows and Linux.

    python packaging/pyinstaller_build.py            -> dist/app/ursoUMAP(.app)
Run it from the environment that has ursoumap, PySide6 and scib-metrics installed: everything is bundled.
Platform scripts call this, then sign / make the installer:  macos/build_app.sh, windows/build.ps1, linux/build_appimage.sh
scVI / scANVI (PyTorch) and R / Seurat are not bundled (size); the app still finds a separately installed R.
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; HERE = ROOT / "packaging"

COLLECT = ["ursoumap", "scanpy", "anndata", "harmonypy", "scanorama", "bbknn", "pacmap", "trimap", "leidenalg", "igraph",
           "pynndescent", "umap", "sklearn", "skimage", "skmisc", "scib_metrics", "pptx", "docx", "adjustText", "flask", "matplotlib"]
METADATA = ["anndata", "scanpy", "numpy", "scipy", "pandas", "scikit-learn", "umap-learn", "pynndescent", "numba", "llvmlite", "leidenalg",
            "igraph", "harmonypy", "scanorama", "bbknn", "pacmap", "trimap", "scib-metrics", "jax", "jaxlib", "matplotlib", "python-pptx",
            "python-docx", "flask", "h5py", "scikit-image", "scikit-misc", "adjustText", "pillow", "openpyxl", "PySide6"]
EXCLUDE = ["tkinter", "torch", "torchvision", "torchaudio", "lightning", "pytorch_lightning", "scvi", "pyro", "tensorflow", "IPython",
           "jupyter", "notebook", "pytest", "PySide6.QtWebEngineCore", "PySide6.Qt3DCore", "PySide6.QtQuick", "PySide6.QtQml",
           "PySide6.QtMultimedia", "PySide6.QtCharts", "PySide6.QtPdf"]


def _have(dist):
    from importlib import metadata
    try:
        metadata.distribution(dist); return True
    except metadata.PackageNotFoundError:
        return False


def main():
    import importlib.util
    icon = {"darwin": HERE / "macos" / "ursoUMAP.icns", "win32": HERE / "windows" / "ursoUMAP.ico"}.get(sys.platform, HERE / "linux" / "ursoUMAP.png")
    args = [sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean", "--windowed", "--log-level", "WARN",
            "--name", "ursoUMAP", "--icon", str(icon),
            "--distpath", str(ROOT / "dist" / "app"), "--workpath", str(ROOT / "build" / "app"), "--specpath", str(ROOT / "build" / "app")]
    for m in COLLECT:
        if importlib.util.find_spec(m):
            args += ["--collect-all", m]
    for d in METADATA:
        if _have(d):
            args += ["--copy-metadata", d]
    for m in EXCLUDE:
        args += ["--exclude-module", m]
    if sys.platform == "darwin":
        args += ["--osx-bundle-identifier", "com.ursosoft.ursoumap"]
    args.append(str(HERE / "entry.py"))
    print(" ".join(args)); subprocess.check_call(args, cwd=ROOT)


if __name__ == "__main__":
    main()
