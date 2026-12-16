"""Entry point of the packaged ursoUMAP desktop app (PyInstaller): the Qt app.

    ursoUMAP --selftest [folder]   runs the synthetic demo (every step, figures, report) and exits: used to check a build.
"""
import multiprocessing
import os
import sys
import tempfile
from pathlib import Path


def _cache_dirs():
    """numba (used by UMAP, pynndescent, Scrublet) caches compiled code next to its modules; inside the app bundle
    that folder is read-only, so point it to a user cache folder."""
    base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")))
    d = base / "ursoUMAP" / "numba"
    try:
        d.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("NUMBA_CACHE_DIR", str(d))
    except OSError:
        os.environ.setdefault("NUMBA_CACHE_DIR", tempfile.mkdtemp(prefix="ursoumap-numba-"))
    os.environ.setdefault("MPLCONFIGDIR", str(base / "ursoUMAP" / "matplotlib"))


if __name__ == "__main__":
    multiprocessing.freeze_support()
    _cache_dirs()
    args = [a for a in sys.argv[1:] if not a.startswith("-psn_")]
    if args[:1] == ["--selftest"]:
        import matplotlib
        matplotlib.use("Agg")
        from ursoumap.cli import main as cli
        sys.exit(cli(["demo", "-o", args[1] if len(args) > 1 else tempfile.mkdtemp(prefix="ursoumap-selftest-")]))
    from ursoumap.qt.app import main
    sys.exit(main(args))
