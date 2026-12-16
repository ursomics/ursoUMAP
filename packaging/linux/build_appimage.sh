#!/usr/bin/env bash
# Build the ursoUMAP desktop app for Linux as a single AppImage: dist/ursoUMAP-<version>-<arch>.AppImage
#
#   conda activate ursoumap
#   bash packaging/linux/build_appimage.sh
#
# Needs internet once to download appimagetool. Build on the oldest Linux you want to support (glibc is not bundled).
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT="$PWD"; PY="${PYTHON:-python}"; ARCH=$(uname -m)
VER=$("$PY" -c "import re;print(re.search(r'^version\s*=\s*\"([^\"]+)\"', open('pyproject.toml').read(), re.M).group(1))")
step(){ printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
if [ -z "${SKIP_PIP:-}" ]; then
  step "Installing build tools"
  "$PY" -c "import PyInstaller" 2>/dev/null || "$PY" -m pip install -q "pyinstaller>=6"   # only what is missing: never upgrade a conda environment's own packages
  "$PY" -c "import PySide6" 2>/dev/null || "$PY" -m pip install -q "PySide6>=6.6"
  "$PY" -c "import ursoumap, scib_metrics" 2>/dev/null || "$PY" -m pip install -q -e "$ROOT[scib]"
fi
step "Building ursoUMAP (PyInstaller)"
rm -rf "$ROOT/build/app" "$ROOT/dist/app"
"$PY" "$ROOT/packaging/pyinstaller_build.py"
step "Making the AppImage"
APPDIR="$ROOT/build/ursoUMAP.AppDir"; rm -rf "$APPDIR"; mkdir -p "$APPDIR/usr/bin"
cp -a "$ROOT/dist/app/ursoUMAP/." "$APPDIR/usr/bin/"
cp "$ROOT/packaging/linux/ursoUMAP.png" "$APPDIR/ursoumap.png"
cat > "$APPDIR/ursoumap.desktop" <<DESK
[Desktop Entry]
Type=Application
Name=ursoUMAP
Comment=Single-cell QC, integration, clustering, markers, figures and reports
Exec=ursoUMAP
Icon=ursoumap
Categories=Science;Biology;
Terminal=false
DESK
cat > "$APPDIR/AppRun" <<'RUN'
#!/bin/sh
HERE="$(dirname "$(readlink -f "$0")")"
exec "$HERE/usr/bin/ursoUMAP" "$@"
RUN
chmod +x "$APPDIR/AppRun"
TOOL="$ROOT/build/appimagetool-$ARCH.AppImage"
if [ ! -x "$TOOL" ]; then
  curl -fsSL -o "$TOOL" "https://github.com/AppImage/appimagetool/releases/download/continuous/appimagetool-$ARCH.AppImage"; chmod +x "$TOOL"
fi
OUT="$ROOT/dist/ursoUMAP-$VER-$ARCH.AppImage"
ARCH=$ARCH "$TOOL" --appimage-extract-and-run "$APPDIR" "$OUT"
step "Done: $OUT"
