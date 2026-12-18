# Building and publishing ursoUMAP

This guide covers four jobs:

1. Putting the code on GitHub.
2. Building the Mac `.dmg` (signed and notarized).
3. Building the Windows installer `.exe`.
4. Building the Linux AppImage, .deb and .tar.gz, and letting GitHub build them all for you.

All builds use the same PyInstaller step (`packaging/pyinstaller_build.py`). It bundles Python, ursoUMAP, PySide6 (Qt) and the analysis libraries into one app, so users don't need Python or conda to open it. R/Seurat and scVI (PyTorch) are not bundled: users install R separately for the R options (see the manual, section 2.5), and use the conda installation for scVI. Every build can check itself with `ursoUMAP --selftest <folder>`, which runs the synthetic demo (every step, figures, PowerPoint) and exits.

| Platform | Script | Output (in `dist/`) | Must run on |
|---|---|---|---|
| macOS | `packaging/macos/build_app.sh` | `ursoUMAP-<ver>-mac-arm64.dmg` (or `-mac-intel`) | a Mac |
| Windows | `packaging/windows/build.ps1` | `ursoUMAP-<ver>-windows-setup.exe` (or a `.zip` without Inno Setup) | a Windows PC |
| Linux | `packaging/linux/build_linux.sh` | `ursoUMAP-<ver>-linux-x86_64.AppImage`, `ursoUMAP-<ver>-linux-x86_64.tar.gz`, `ursoUMAP-<ver>-linux-amd64.deb` | Linux (the oldest distro you want to support) |
| All three | `.github/workflows/build.yml` | attached to a GitHub Release | GitHub Actions |

The version number comes from `version = "…"` in `pyproject.toml`. Change it there before a release.

---

## 1. Put the code on GitHub

One time, from the project folder:

```bash
cd ~/Projects/ursoSOFT/ursoUMAP_git
git init -b main
git add .
git commit -m "ursoUMAP 0.1.0"
```

Create an empty repository on GitHub (https://github.com/new, name `ursoUMAP`, **no** README or licence, because the project already has them). Then:

```bash
git remote add origin https://github.com/<your-account>/ursoUMAP.git
git push -u origin main
```

`.gitignore` already keeps out build folders (`build/`, `dist/`), Python caches, demo output, `.rds` / `.h5ad` results and zip backups. Check what will be uploaded with `git status` before the first commit.

If you use a different GitHub account or organisation than `ursomics`, change the `git clone` line in `README.md`.

Later changes:

```bash
git add -A && git commit -m "what changed" && git push
```

### Working on another Mac

GitHub is the shared copy, so any computer can pick up where the other left off.

1. **Get the code** (once per computer):
   ```bash
   brew install gh && gh auth login        # sign in to GitHub
   mkdir -p ~/Projects/ursoSOFT && cd ~/Projects/ursoSOFT
   gh repo clone <your-account>/ursoUMAP
   cd ursoUMAP
   conda env create -f environment.yml && conda activate ursoumap
   ```
2. **Every time**: `git pull` before you start, and `git add -A && git commit -m "…" && git push` when you finish. If you edited on both computers without pulling, `git pull` merges the changes; fix any file it reports as a conflict, then commit.
3. **Signing certificate.** A Developer ID certificate only works on a Mac that has its private key. Either:
   * **Move it**: on the old Mac, Keychain Access → *login* → *My Certificates* → right-click *Developer ID Application: …* → **Export** → save as `.p12` with a password. Copy it to the new Mac and double-click it.
   * **Or make a new one** on the new Mac (section 2, step 1). If *Developer ID Application* is greyed out, your team role (for example Admin) is not allowed to create it: ask the team's Account Holder to create it or to give you access to cloud-managed Developer ID certificates.
4. **Notarization login** is stored per Mac: run the `xcrun notarytool store-credentials` command from section 2, step 3 again.

The GitHub build (section 5) needs none of this: it uses the `.p12` you stored as a secret.

---

## 2. Mac: signed and notarized `.dmg`

A signed and notarized dmg opens on any Mac without the "unidentified developer" warning. You need an Apple Developer account (paid).

### One-time setup

1. **Developer ID certificate.** Xcode → Settings → Apple Accounts → select your Apple ID → Manage Certificates → **+** → *Developer ID Application*. (Or create it at developer.apple.com → Certificates, then double-click the downloaded file.) Check it is there:
   ```bash
   security find-identity -v -p codesigning
   ```
   You should see `Developer ID Application: Your Name (TEAMID)`.
2. **App-specific password.** At https://appleid.apple.com → Sign-In and Security → App-Specific Passwords, make one called `notarytool`.
3. **Save the notarization login in your keychain** (it asks for the app-specific password):
   ```bash
   xcrun notarytool store-credentials ursodata-notary --apple-id you@example.com --team-id TEAMID
   ```
   Your Team ID is shown at https://developer.apple.com/account under Membership details.

### Build

```bash
conda activate ursoumap
cd ~/Projects/ursoSOFT/ursoUMAP
bash packaging/macos/build_app.sh
```

The script:

1. Installs PyInstaller and PySide6 into the active environment.
2. Builds `dist/app/ursoUMAP.app`.
3. Signs every library and the app with the hardened runtime (`packaging/macos/entitlements.plist`).
4. Makes `dist/ursoUMAP-<ver>-<arch>.dmg` (with an Applications shortcut), signs it, sends it to Apple for notarization (usually 2–15 minutes) and staples the ticket.

Options:

| Option | Use |
|---|---|
| `--identity "Developer ID Application: Name (TEAMID)"` | Pick a certificate when you have more than one |
| `--notary-profile NAME` | A different keychain profile than `ursodata-notary` |
| `--no-notarize` | Sign only (fast; for testing on your own Macs) |
| `--no-sign` | Unsigned build that only opens on the Mac that built it |

The dmg is built for the Mac's own chip: an Apple Silicon Mac makes an `arm64` dmg, an Intel Mac makes `x86_64`. To support both, build on each, or use the GitHub workflow (it builds both).

Check a finished dmg: `spctl -a -t open --context context:primary-signature -v dist/ursoUMAP-*.dmg` should say `accepted, source=Notarized Developer ID`.

---

## 3. Windows: installer `.exe`

On a Windows 10/11 PC:

1. Install [Miniforge](https://github.com/conda-forge/miniforge) and [Inno Setup 6](https://jrsoftware.org/isinfo.php).
2. In the *Miniforge Prompt*:
   ```bat
   cd path\to\ursoUMAP
   conda env create -f environment.yml
   conda activate ursoumap
   powershell -ExecutionPolicy Bypass -File packaging\windows\build.ps1
   ```
3. The installer is `dist\ursoUMAP-<ver>-windows-setup.exe`. It installs to Program Files, adds a Start menu entry and an uninstaller. Without Inno Setup you get `dist\ursoUMAP-<ver>-windows.zip` instead.

**Code signing (optional).** Unsigned installers work, but Windows SmartScreen shows "Windows protected your PC" (users click *More info → Run anyway*). To sign, buy a code-signing certificate (`.pfx`), install the Windows SDK (for `signtool`), then before building:

```powershell
$env:URSO_SIGN_PFX = "C:\certs\ursoumap.pfx"
$env:URSO_SIGN_PASS = "your-pfx-password"
```

Your Apple Developer account does not cover Windows signing.

---

## 4. Linux: AppImage, .deb and .tar.gz

```bash
conda activate ursoumap
bash packaging/linux/build_linux.sh
```

One PyInstaller build is packaged three ways in `dist/` (about 180 MB each):

* `ursoUMAP-<ver>-linux-x86_64.AppImage`: one file. Users run `chmod +x ursoUMAP-*.AppImage` and open it (needs FUSE 2). The script downloads `appimagetool` from GitHub the first time.
* `ursoUMAP-<ver>-linux-amd64.deb`: for Debian / Ubuntu. `sudo apt install ./ursoUMAP-<ver>-linux-amd64.deb` puts the app in `/opt/ursoUMAP`, the `ursoUMAP` command in `/usr/bin` and a menu entry, and installs the Qt system libraries it needs. Made only where `dpkg-deb` exists (Debian / Ubuntu).
* `ursoUMAP-<ver>-linux-x86_64.tar.gz`: a folder `ursoUMAP-<ver>/` to unpack anywhere, no root needed. Its `install.sh` adds a menu entry for the current user.

glibc is not bundled, so build on the oldest distribution you want to support (Ubuntu 22.04 is a good choice).

---

## 5. Let GitHub build all three (recommended)

`.github/workflows/build.yml` builds the Windows installer and the Linux AppImage, .deb and .tar.gz on GitHub's machines and runs the self-test on each (the Linux job also installs the .deb and self-tests the installed copy). The Mac jobs (Apple Silicon and Intel) run only when the repository variable `MAC_CI` is `1` and the signing secrets below are set; otherwise build the signed Mac dmg on your Mac (section 2) and add it to the draft release with `gh release upload v<version> dist/ursoUMAP-<version>-mac-arm64.dmg`. You don't need a Windows PC or a Linux machine.

**When it runs**

* **Every push of a version tag** (`v0.1.0`, `v0.2.0` …): builds everything and attaches the files to a draft GitHub Release. You review the draft and press *Publish release*.
* **By hand**: GitHub → Actions → *Build desktop apps* → *Run workflow*. The files appear as downloadable artifacts of that run.

```bash
# after setting version = "0.1.0" in pyproject.toml and committing
git tag v0.1.0
git push origin v0.1.0
```

**Mac signing on GitHub.** Without secrets, the Mac build is unsigned: users must click **Open Anyway** in System Settings → Privacy & Security the first time (see the manual, section 2.2). To sign and notarize, add these in GitHub → your repo → Settings → Secrets and variables → Actions → *New repository secret*:

| Secret | What to put in it |
|---|---|
| `MACOS_CERT_P12_BASE64` | Your Developer ID Application certificate exported from Keychain Access as `.p12` (right-click the certificate → Export), then `base64 -i cert.p12 \| pbcopy` and paste |
| `MACOS_CERT_PASSWORD` | The password you set when exporting the `.p12` |
| `APPLE_ID` | Your Apple ID email |
| `APPLE_TEAM_ID` | Your Team ID |
| `APPLE_APP_PASSWORD` | The app-specific password from step 2 above |

**Windows signing on GitHub (optional):** `WINDOWS_PFX_BASE64` (`base64` of the `.pfx`) and `WINDOWS_PFX_PASSWORD`.

The secrets are only readable by the workflow; they are never shown in logs.

---

## Troubleshooting

| Problem | Fix |
|---|---|
| `No 'Developer ID Application' certificate found` | Do the one-time setup step 1, or run with `--no-sign`. |
| `No notarytool profile 'ursodata-notary' yet` | Run the `xcrun notarytool store-credentials` command from step 3. The signed (not notarized) dmg is already in `dist/`. |
| Notarization `Invalid` | Run `xcrun notarytool log <submission-id> --keychain-profile ursodata-notary` to see which file failed; usually an unsigned library. Re-run the build. |
| App opens and closes at once | Start it from Terminal to see the error: `dist/app/ursoUMAP.app/Contents/MacOS/ursoUMAP` (Mac), `dist\app\ursoUMAP\ursoUMAP.exe` (Windows). |
| `conda env create` fails on a package | Remove that line from `environment.yml` and install it later with pip, then tell us in an issue. |
| Windows: "Inno Setup not found" | Install Inno Setup 6, or use the `.zip` the script made. |
| AppImage: `FUSE` error | Run it with `--appimage-extract-and-run`, or install `libfuse2`. |
