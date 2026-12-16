"""`um make-launcher`: build ~/Applications/ursoUMAP.app on macOS.

The app holds a tiny native program that runs this conda environment's Python inside its own process, so the Dock and
the menu bar show "ursoUMAP" with the app icon (a shell script that execs python would show "python3.12").
"""
from __future__ import annotations
import os
import shutil
import subprocess
import sys
import sysconfig
import tempfile
from pathlib import Path

from . import __version__

STATIC = Path(__file__).resolve().parent / "web" / "static"

LAUNCHER_C = r'''
#include <Python.h>
#include <stdlib.h>
#include <string.h>
/* Runs `python -m ursoumap.cli desktop` in this process. Any other arguments are passed to Python unchanged. */
int main(int argc, char **argv) {
    setenv("PYTHONHOME", PREFIX, 1);
    setenv("PYTHONEXECUTABLE", PYEXE, 1);   /* sys.executable stays the real python, for subprocesses */
    setenv("URSOUMAP_IN_APP", "1", 1);      /* `um desktop` inside the app runs here instead of opening the app again */
    int user_args = argc > 1 && strncmp(argv[1], "-psn", 4) != 0;
    if (user_args) return Py_BytesMain(argc, argv);
    char *args[] = {argv[0], "-m", "ursoumap.cli", "desktop", NULL};
    return Py_BytesMain(4, args);
}
'''

PLIST = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>ursoUMAP</string>
  <key>CFBundleDisplayName</key><string>ursoUMAP</string>
  <key>CFBundleIdentifier</key><string>com.ursosoft.ursoumap.launcher</string>
  <key>CFBundleExecutable</key><string>ursoUMAP</string>
  <key>CFBundleIconFile</key><string>ursoUMAP</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleShortVersionString</key><string>{version}</string>
  <key>CFBundleVersion</key><string>{version}</string>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
  <key>NSHighResolutionCapable</key><true/>
  <key>NSRequiresAquaSystemAppearance</key><false/>
</dict></plist>
"""


def _icns(png: Path, out: Path):
    with tempfile.TemporaryDirectory() as td:
        iconset = Path(td) / "ursoUMAP.iconset"; iconset.mkdir()
        for s in (16, 32, 128, 256, 512):
            for k, suffix in ((1, ""), (2, "@2x")):
                subprocess.run(["sips", "-z", str(s * k), str(s * k), str(png), "--out", str(iconset / f"icon_{s}x{s}{suffix}.png")],
                               check=True, capture_output=True)
        subprocess.run(["iconutil", "-c", "icns", str(iconset), "-o", str(out)], check=True)


APP_VERSION_FILE = "launcher_version"
APP_REV = "2"   # bump when the native launcher changes, so `um desktop` rebuilds an older app


def mac_app_path() -> Path:
    return Path.home() / "Applications" / "ursoUMAP.app"


def open_in_app(args=()) -> bool:
    """macOS: start the desktop app through ursoUMAP.app, so the Dock shows one icon named ursoUMAP (a plain
    `python` process shows a second icon named python3.12). Builds or updates the app first. False = run here instead."""
    if sys.platform != "darwin" or os.environ.get("URSOUMAP_IN_APP") or os.environ.get("URSOUMAP_NO_APP"):
        return False
    app = mac_app_path()
    stamp = app / "Contents" / "Resources" / APP_VERSION_FILE
    try:
        if not app.exists() or not stamp.exists() or stamp.read_text().strip() != APP_REV or not _same_python(app):
            print("Building ~/Applications/ursoUMAP.app (one time) …")
            make_mac_app()
        subprocess.run(["open", str(app), *(["--args", *args] if args else [])], check=True)
        return True
    except Exception as e:   # no compiler, sandbox, ...: fall back to running in this process
        print(f"Could not start ursoUMAP.app ({e}); starting here instead.")
        return False


def _same_python(app: Path) -> bool:
    f = app / "Contents" / "Resources" / "python_prefix"
    return f.exists() and f.read_text().strip() == sys.prefix


def make_mac_app(dest_dir: Path | None = None) -> Path:
    if sys.platform != "darwin":
        raise SystemExit("make-launcher builds a macOS app; on other systems start the app with `um desktop`.")
    cc = shutil.which("clang") or shutil.which("cc")
    if not cc:
        raise SystemExit("No C compiler found. Install the Xcode command line tools:  xcode-select --install")
    dest_dir = Path(dest_dir or Path.home() / "Applications"); dest_dir.mkdir(parents=True, exist_ok=True)
    app = dest_dir / "ursoUMAP.app"; macos, res = app / "Contents" / "MacOS", app / "Contents" / "Resources"
    macos.mkdir(parents=True, exist_ok=True); res.mkdir(parents=True, exist_ok=True)
    (app / "Contents" / "Info.plist").write_text(PLIST.format(version=__version__), encoding="utf-8")
    _icns(STATIC / "logo-1024.png", res / "ursoUMAP.icns")

    prefix = sys.prefix
    libdir = sysconfig.get_config_var("LIBDIR") or str(Path(prefix) / "lib")
    ver = f"{sys.version_info.major}.{sys.version_info.minor}"
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "launcher.c"; src.write_text(LAUNCHER_C, encoding="utf-8")
        subprocess.run([cc, "-O2", str(src), "-o", str(macos / "ursoUMAP"), f"-I{sysconfig.get_paths()['include']}",
                        f"-L{libdir}", f"-lpython{ver}", f"-Wl,-rpath,{libdir}",
                        f'-DPREFIX="{prefix}"', f'-DPYEXE="{Path(prefix) / "bin" / "python"}"'], check=True)
    (res / APP_VERSION_FILE).write_text(APP_REV); (res / "python_prefix").write_text(sys.prefix)
    subprocess.run(["touch", str(app)])   # Finder / Dock pick up the new icon
    return app
