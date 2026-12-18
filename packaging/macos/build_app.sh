#!/usr/bin/env bash
# Build ursoUMAP.app and a signed + notarized ursoUMAP-<version>.dmg (macOS).
#
# Run from the ursoumap conda environment (it is bundled into the app):
#     conda activate ursoumap
#     bash packaging/macos/build_app.sh
#
# Options:
#   --identity "Developer ID Application: Your Name (TEAMID)"   default: first Developer ID Application identity in your keychain
#   --notary-profile NAME   keychain profile for notarytool (default: ursodata-notary)
#   --no-sign               build an unsigned app/dmg (runs only on this Mac)
#   --no-notarize           sign but skip notarization
#
# One-time setup for notarization (asks for an app-specific password from appleid.apple.com):
#     xcrun notarytool store-credentials ursodata-notary --apple-id you@example.com --team-id TEAMID
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT="$PWD"; HERE="$ROOT/packaging/macos"
IDENTITY=""; PROFILE="ursodata-notary"; SIGN=1; NOTARIZE=1
while [ $# -gt 0 ]; do
  case "$1" in
    --identity) IDENTITY="$2"; shift 2;;
    --notary-profile) PROFILE="$2"; shift 2;;
    --no-sign) SIGN=0; NOTARIZE=0; shift;;
    --no-notarize) NOTARIZE=0; shift;;
    *) echo "unknown option $1"; exit 2;;
  esac
done
[ "$(uname)" = "Darwin" ] || { echo "Build the .app on a Mac."; exit 1; }
PY="${PYTHON:-python}"
VER=$("$PY" -c "import re;print(re.search(r'^version\s*=\s*\"([^\"]+)\"', open('pyproject.toml').read(), re.M).group(1))")
ARCH=$(uname -m)
APP="$ROOT/dist/app/ursoUMAP.app"; MACNAME=$([ "$ARCH" = arm64 ] && echo arm64 || echo intel); DMG="$ROOT/dist/ursoUMAP-$VER-mac-$MACNAME.dmg"
step(){ printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }

if [ $SIGN = 1 ] && [ -z "$IDENTITY" ]; then
  IDENTITY=$(security find-identity -v -p codesigning | sed -n 's/.*"\(Developer ID Application: [^"]*\)".*/\1/p' | head -1)
  [ -n "$IDENTITY" ] || { echo "No 'Developer ID Application' certificate found in your keychain."
    echo "Create one in Xcode > Settings > Accounts > Manage Certificates (+ Developer ID Application), or run with --no-sign."; exit 1; }
fi
[ $SIGN = 1 ] && echo "Signing as: $IDENTITY"

step "Installing build tools into $("$PY" -c 'import sys;print(sys.prefix)')"
"$PY" -c "import PyInstaller" 2>/dev/null || "$PY" -m pip install -q "pyinstaller>=6"   # only what is missing: never upgrade a conda environment's own packages
"$PY" -c "import PySide6" 2>/dev/null || "$PY" -m pip install -q "PySide6>=6.6"
"$PY" -c "import ursoumap, scib_metrics" 2>/dev/null || "$PY" -m pip install -q -e "$ROOT[scib]"

step "Building ursoUMAP.app (PyInstaller)"
rm -rf "$ROOT/build/app" "$ROOT/dist/app"
"$PY" "$ROOT/packaging/pyinstaller_build.py"

PL="$APP/Contents/Info.plist"
plutil -replace CFBundleShortVersionString -string "$VER" "$PL"
plutil -replace CFBundleVersion -string "$VER" "$PL"
plutil -replace CFBundleDisplayName -string "ursoUMAP" "$PL"
plutil -replace LSMinimumSystemVersion -string "11.0" "$PL"
plutil -replace NSHighResolutionCapable -bool true "$PL"
plutil -replace NSRequiresAquaSystemAppearance -bool false "$PL"
plutil -replace NSAppleEventsUsageDescription -string "ursoUMAP uses Finder dialogs to let you choose data folders." "$PL"
plutil -replace LSApplicationCategoryType -string "public.app-category.education" "$PL"

if [ $SIGN = 1 ]; then
  step "Signing (hardened runtime)"
  ENT="$HERE/entitlements.plist"
  # Apple's timestamp server sometimes refuses a request ("The timestamp service is not available"): try again
  csign(){ for t in 1 2 3 4 5 6; do codesign --force --timestamp "$@" && return 0; echo "codesign retry $t"; sleep $((t * 5)); done; return 1; }
  # sign every Mach-O file inside first, then the bundle itself
  find "$APP/Contents" -type f \( -name '*.so' -o -name '*.dylib' -o -perm -u+x \) -print0 |
    while IFS= read -r -d '' f; do
      if file -b "$f" | grep -q 'Mach-O'; then
        csign --options runtime --entitlements "$ENT" --sign "$IDENTITY" "$f" >/dev/null
      fi
    done
  find "$APP/Contents" -depth -type d -name '*.framework' -print0 |
    while IFS= read -r -d '' f; do codesign --force --timestamp --options runtime --sign "$IDENTITY" "$f" >/dev/null 2>&1 || true; done
  csign --options runtime --entitlements "$ENT" --sign "$IDENTITY" "$APP"
  codesign --verify --deep --strict --verbose=1 "$APP"
fi

step "Making $DMG"
rm -f "$DMG"
# Installer window: bear background with an arrow from the app to Applications (packaging/macos/dmg_settings.py).
if "$PY" -m pip install -q "dmgbuild>=1.6" && "$PY" -m dmgbuild -s "$HERE/dmg_settings.py" -D app="$APP" -D here="$HERE" "ursoUMAP $VER" "$DMG"; then
  echo "Styled installer window made with dmgbuild"
else
  echo "dmgbuild failed: making a plain dmg instead"
  STAGE="$ROOT/build/dmg"; rm -rf "$STAGE" "$DMG"; mkdir -p "$STAGE"
  cp -R "$APP" "$STAGE/"; ln -s /Applications "$STAGE/Applications"
  hdiutil create -volname "ursoUMAP $VER" -srcfolder "$STAGE" -ov -format UDZO "$DMG" >/dev/null
fi
[ $SIGN = 1 ] && codesign --force --timestamp --sign "$IDENTITY" "$DMG"

if [ $NOTARIZE = 1 ]; then
  step "Notarizing (Apple usually takes 2-15 minutes)"
  if ! xcrun notarytool history --keychain-profile "$PROFILE" >/dev/null 2>&1; then
    echo "No notarytool profile '$PROFILE' yet. Run once (your Apple ID, team ID and an app-specific password):"
    echo "    xcrun notarytool store-credentials $PROFILE --apple-id you@example.com --team-id TEAMID"
    echo "then:  bash packaging/macos/build_app.sh"
    echo "The signed (not yet notarized) dmg is at $DMG"; exit 1
  fi
  xcrun notarytool submit "$DMG" --keychain-profile "$PROFILE" --wait
  xcrun stapler staple "$DMG"
  spctl -a -t open --context context:primary-signature -v "$DMG" || true
fi

step "Done"
echo "App: $APP"
echo "DMG: $DMG"
