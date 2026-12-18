#!/usr/bin/env bash
# Build the ursoUMAP desktop app for Linux in three forms, all from the same PyInstaller build:
#   dist/ursoUMAP-<version>-linux-<arch>.AppImage   one file, runs anywhere (needs FUSE 2)
#   dist/ursoUMAP-<version>-linux-<arch>.tar.gz     a folder to unpack anywhere, no root needed (install.sh adds a menu entry)
#   dist/ursoUMAP-<version>-linux-<debarch>.deb     Debian / Ubuntu package: installs to /opt/ursoUMAP, adds the `ursoUMAP` command and a menu entry
#
#   conda activate ursoumap
#   bash packaging/linux/build_linux.sh
#
# Needs internet once to download appimagetool, and dpkg-deb for the .deb (skipped with a note if missing).
# Build on the oldest Linux you want to support (glibc is not bundled).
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
APP="$ROOT/dist/app/ursoUMAP"
ICON="$ROOT/packaging/linux/ursoUMAP.png"
COMMENT="Single-cell QC, integration, clustering, markers, figures and reports"

step "Making the AppImage"
APPDIR="$ROOT/build/ursoUMAP.AppDir"; rm -rf "$APPDIR"; mkdir -p "$APPDIR/usr/bin"
cp -a "$APP/." "$APPDIR/usr/bin/"
cp "$ICON" "$APPDIR/ursoumap.png"
cat > "$APPDIR/ursoumap.desktop" <<DESK
[Desktop Entry]
Type=Application
Name=ursoUMAP
Comment=$COMMENT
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
OUT="$ROOT/dist/ursoUMAP-$VER-linux-$ARCH.AppImage"
ARCH=$ARCH "$TOOL" --appimage-extract-and-run "$APPDIR" "$OUT"

step "Making the .tar.gz"
NAME="ursoUMAP-$VER"; TARDIR="$ROOT/build/tar/$NAME"; rm -rf "$ROOT/build/tar"; mkdir -p "$TARDIR"
cp -a "$APP/." "$TARDIR/"
cp "$ICON" "$TARDIR/ursoumap.png"
cat > "$TARDIR/install.sh" <<'INST'
#!/bin/sh
# Adds ursoUMAP to your applications menu (for you only, no root needed). Run it again after moving this folder.
# To remove: ./install.sh --uninstall
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
APPS="${XDG_DATA_HOME:-$HOME/.local/share}/applications"; ICONS="${XDG_DATA_HOME:-$HOME/.local/share}/icons/hicolor/512x512/apps"
if [ "${1:-}" = "--uninstall" ]; then
  rm -f "$APPS/ursoumap.desktop" "$ICONS/ursoumap.png"; echo "Removed the menu entry. Delete this folder to remove ursoUMAP."; exit 0
fi
mkdir -p "$APPS" "$ICONS"
cp "$HERE/ursoumap.png" "$ICONS/ursoumap.png"
cat > "$APPS/ursoumap.desktop" <<DESK
[Desktop Entry]
Type=Application
Name=ursoUMAP
Comment=Single-cell QC, integration, clustering, markers, figures and reports
Exec="$HERE/ursoUMAP"
Icon=$ICONS/ursoumap.png
Categories=Science;Biology;
Terminal=false
DESK
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APPS" 2>/dev/null || true
echo "ursoUMAP is in your applications menu. You can also start it with: $HERE/ursoUMAP"
INST
chmod +x "$TARDIR/install.sh"
cat > "$TARDIR/README.txt" <<TXT
ursoUMAP $VER for Linux ($ARCH)

Start it:            ./ursoUMAP
Add a menu entry:    ./install.sh          (remove it with ./install.sh --uninstall)

Keep this folder where it is after running install.sh, or run install.sh again after moving it.
Manual: https://github.com/ursomics/ursoUMAP/blob/main/docs/MANUAL.md
TXT
TAR="$ROOT/dist/$NAME-linux-$ARCH.tar.gz"
tar -C "$ROOT/build/tar" -czf "$TAR" "$NAME"

step "Making the .deb"
if ! command -v dpkg-deb >/dev/null 2>&1; then
  echo "dpkg-deb not found: skipping the .deb (install the dpkg package, or build on Debian / Ubuntu)"
else
  DEBARCH=$(dpkg --print-architecture)
  PKG="$ROOT/build/deb"; rm -rf "$PKG"
  mkdir -p "$PKG/DEBIAN" "$PKG/opt/ursoUMAP" "$PKG/usr/bin" "$PKG/usr/share/applications" "$PKG/usr/share/icons/hicolor/512x512/apps"
  cp -a "$APP/." "$PKG/opt/ursoUMAP/"
  cp "$ICON" "$PKG/usr/share/icons/hicolor/512x512/apps/ursoumap.png"
  # ursoUMAP, not ursoumap: a pip / conda install of the package already has an `ursoumap` command (the CLI, same as `um`)
  printf '#!/bin/sh\nexec /opt/ursoUMAP/ursoUMAP "$@"\n' > "$PKG/usr/bin/ursoUMAP"; chmod 755 "$PKG/usr/bin/ursoUMAP"
  cat > "$PKG/usr/share/applications/ursoumap.desktop" <<DESK
[Desktop Entry]
Type=Application
Name=ursoUMAP
Comment=$COMMENT
Exec=/opt/ursoUMAP/ursoUMAP
Icon=ursoumap
Categories=Science;Biology;
Terminal=false
DESK
  SIZE=$(du -sk "$PKG" | cut -f1)
  cat > "$PKG/DEBIAN/control" <<CTRL
Package: ursoumap
Version: $VER
Architecture: $DEBARCH
Maintainer: Ursus <ursus@ursomics.com>
Installed-Size: $SIZE
Depends: libc6 (>= 2.35), libegl1, libgl1, libfontconfig1, libxkbcommon0, libxkbcommon-x11-0, libdbus-1-3, libxcb-cursor0, libxcb-icccm4, libxcb-keysyms1, libxcb-shape0, libxcb-xinerama0, libxcb-randr0, libxcb-render-util0, libxcb-image0
Section: science
Priority: optional
Homepage: https://github.com/ursomics/ursoUMAP
Description: Single-cell RNA-seq desktop app (Scanpy path)
 QC, doublets, normalization, PCA / UMAP, integration, clustering, markers,
 labels, figures and reports (PowerPoint, Word, PDF) in one desktop app.
 Python, Qt and the analysis libraries are bundled. R / Seurat and
 scVI / scANVI are not included.
CTRL
  cat > "$PKG/DEBIAN/postinst" <<'POST'
#!/bin/sh
set -e
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database -q /usr/share/applications || true
command -v gtk-update-icon-cache >/dev/null 2>&1 && gtk-update-icon-cache -q -f /usr/share/icons/hicolor || true
exit 0
POST
  cp "$PKG/DEBIAN/postinst" "$PKG/DEBIAN/postrm"; chmod 755 "$PKG/DEBIAN/postinst" "$PKG/DEBIAN/postrm"
  DEB="$ROOT/dist/ursoUMAP-$VER-linux-$DEBARCH.deb"
  # xz, not zstd: older Debian dpkg cannot read zstd packages that Ubuntu's dpkg-deb makes by default
  dpkg-deb -Zxz --root-owner-group --build "$PKG" "$DEB"
fi
step "Done:"; ls -lh "$ROOT"/dist/ursoUMAP-"$VER"-*.AppImage "$ROOT"/dist/ursoUMAP-"$VER"-*.tar.gz "$ROOT"/dist/ursoUMAP-"$VER"-*.deb 2>/dev/null || true
