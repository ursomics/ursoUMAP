#!/usr/bin/env bash
# Sign, package and notarize an ursoUMAP.app that was built elsewhere (for example the Intel app from the GitHub workflow,
# artifact "mac-intel-app-unsigned"), on any Mac with the Developer ID certificate. No Rosetta needed: signing does not run the app.
#
#   bash packaging/macos/sign_prebuilt.sh path/to/ursoUMAP-app-x86_64.zip x86_64
#
# Uses the same certificate, entitlements, dmg window and notarytool profile (ursodata-notary) as build_app.sh.
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT="$PWD"; HERE="$ROOT/packaging/macos"; ZIP="$1"; ARCH="${2:-x86_64}"; PROFILE="${NOTARY_PROFILE:-ursodata-notary}"
PY="${PYTHON:-python}"
VER=$("$PY" -c "import re;print(re.search(r'^version\s*=\s*\"([^\"]+)\"', open('pyproject.toml').read(), re.M).group(1))")
IDENTITY=$(security find-identity -v -p codesigning | sed -n 's/.*"\(Developer ID Application: [^"]*\)".*/\1/p' | head -1)
[ -n "$IDENTITY" ] || { echo "No Developer ID Application certificate in the keychain."; exit 1; }
WORK="$ROOT/build/prebuilt-$ARCH"; rm -rf "$WORK"; mkdir -p "$WORK"
ditto -x -k "$ZIP" "$WORK"; APP="$WORK/ursoUMAP.app"; MACNAME=$([ "$ARCH" = arm64 ] && echo arm64 || echo intel); DMG="$ROOT/dist/ursoUMAP-$VER-mac-$MACNAME.dmg"
echo "Signing $APP as $IDENTITY"
ENT="$HERE/entitlements.plist"
# Apple's timestamp server sometimes refuses a request ("The timestamp service is not available"): try again
  csign(){ for t in 1 2 3 4 5 6; do codesign --force --timestamp "$@" && return 0; echo "codesign retry $t"; sleep $((t * 5)); done; return 1; }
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
mkdir -p "$ROOT/dist"; rm -f "$DMG"
"$PY" -m pip install -q "dmgbuild>=1.6"
"$PY" -m dmgbuild -s "$HERE/dmg_settings.py" -D app="$APP" -D here="$HERE" "ursoUMAP $VER" "$DMG"
codesign --force --timestamp --sign "$IDENTITY" "$DMG"
xcrun notarytool submit "$DMG" --keychain-profile "$PROFILE" --wait
xcrun stapler staple "$DMG"
spctl -a -t open --context context:primary-signature -v "$DMG" || true
echo "DMG: $DMG"
