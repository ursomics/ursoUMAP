"""Entry point of the packaged ursoUMAP desktop app (PyInstaller): the Qt app.

    ursoUMAP --selftest [folder]   runs the synthetic demo (every step, figures, report) and exits: used to check a build.
                                   Its output also goes to <folder>/selftest.log.
"""
import multiprocessing
import os
import sys
import tempfile
from pathlib import Path


def _env():
    """Settings the packaged app needs before any analysis library is imported."""
    base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")))
    # numba (UMAP, pynndescent, Scrublet) caches compiled code next to its modules; inside the app bundle that folder is read-only
    d = base / "ursoUMAP" / "numba"
    try:
        d.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("NUMBA_CACHE_DIR", str(d))
    except OSError:
        os.environ.setdefault("NUMBA_CACHE_DIR", tempfile.mkdtemp(prefix="ursoumap-numba-"))
    os.environ.setdefault("MPLCONFIGDIR", str(base / "ursoUMAP" / "matplotlib"))
    # joblib / loky would start new copies of the app executable as worker processes (on Windows each one is the GUI):
    # run joblib work in threads instead. Numerical libraries still use every core through their own threads.
    os.environ.setdefault("JOBLIB_MULTIPROCESSING", "0")
    os.environ.setdefault("LOKY_MAX_CPU_COUNT", "1")


def _log_to(path):
    """A windowed app has no console (sys.stdout is None on Windows): send output to a file."""
    f = open(path, "a", buffering=1, encoding="utf-8")
    if sys.stdout is None or not getattr(sys.stdout, "isatty", lambda: False)():
        sys.stdout = f
    if sys.stderr is None or not getattr(sys.stderr, "isatty", lambda: False)():
        sys.stderr = f
    return f


if __name__ == "__main__":
    multiprocessing.freeze_support()
    _env()
    args = [a for a in sys.argv[1:] if not a.startswith("-psn_")]
    if args[:1] == ["--selftest"]:
        out = Path(args[1] if len(args) > 1 else tempfile.mkdtemp(prefix="ursoumap-selftest-"))
        out.mkdir(parents=True, exist_ok=True)
        _log_to(out / "selftest.log")
        import matplotlib
        matplotlib.use("Agg")
        from ursoumap.cli import main as cli
        try:
            code = cli(["demo", "-o", str(out)]) or 0
        except BaseException:   # print and leave: a windowed app would otherwise wait on an error dialog
            import traceback
            traceback.print_exc(); code = 1
        sys.stdout.flush(); sys.stderr.flush()
        os._exit(int(code) if isinstance(code, int) else 1)
    if sys.stdout is None or sys.stderr is None:
        _log_to(Path(tempfile.gettempdir()) / "ursoUMAP.log")
    from ursoumap.qt.app import main
    sys.exit(main(args))
