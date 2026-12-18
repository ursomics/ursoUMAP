# Build the ursoUMAP desktop app for Windows: dist\app\ursoUMAP\ursoUMAP.exe and an installer (Inno Setup) or a zip.
#
#   conda activate ursoumap
#   powershell -ExecutionPolicy Bypass -File packaging\windows\build.ps1
#
# Optional code signing: set $env:URSO_SIGN_PFX (path to .pfx) and $env:URSO_SIGN_PASS before running (needs signtool from the Windows SDK).
# Installer: install Inno Setup 6 (https://jrsoftware.org/isinfo.php); without it you get a .zip instead.
$ErrorActionPreference = "Stop"
$Root = Resolve-Path "$PSScriptRoot\..\.."
Set-Location $Root
$Ver = (Select-String -Path pyproject.toml -Pattern '^version\s*=\s*"([^"]+)"').Matches[0].Groups[1].Value
Write-Host "==> Installing build tools" -ForegroundColor Cyan
python -m pip install -q --upgrade "pyinstaller>=6" "PySide6>=6.6"
if ($LASTEXITCODE) { throw "pip failed" }
# harmonypy 2.x ships no Windows wheel and its C++ does not build with MSVC, and 0.1-0.2 need PyTorch:
# 0.0.10 is the pure-numpy Harmony (same algorithm; ursoUMAP handles both result layouts)
python -m pip install -q "harmonypy==0.0.10"
if ($LASTEXITCODE) { throw "pip failed" }
python -m pip install -q -e ".[scib]"
if ($LASTEXITCODE) { throw "pip failed" }
Write-Host "==> Building ursoUMAP.exe (PyInstaller)" -ForegroundColor Cyan
Remove-Item -Recurse -Force build\app, dist\app -ErrorAction SilentlyContinue
python packaging\pyinstaller_build.py
if ($LASTEXITCODE) { throw "PyInstaller failed" }
$Exe = "dist\app\ursoUMAP\ursoUMAP.exe"
if ($env:URSO_SIGN_PFX) {
  Write-Host "==> Signing" -ForegroundColor Cyan
  signtool sign /f $env:URSO_SIGN_PFX /p $env:URSO_SIGN_PASS /fd sha256 /tr http://timestamp.digicert.com /td sha256 $Exe
}
$Iscc = @("${env:ProgramFiles(x86)}\Inno Setup 6\ISCC.exe", "$env:ProgramFiles\Inno Setup 6\ISCC.exe") | Where-Object { Test-Path $_ } | Select-Object -First 1
if ($Iscc) {
  Write-Host "==> Making installer (Inno Setup)" -ForegroundColor Cyan
  & $Iscc "/DAppVersion=$Ver" "/DSrcDir=$Root\dist\app\ursoUMAP" "/O$Root\dist" packaging\windows\ursoumap.iss
  $Out = "dist\ursoUMAP-$Ver-windows-setup.exe"
  if ($env:URSO_SIGN_PFX) { signtool sign /f $env:URSO_SIGN_PFX /p $env:URSO_SIGN_PASS /fd sha256 /tr http://timestamp.digicert.com /td sha256 $Out }
} else {
  Write-Host "Inno Setup not found: making a zip instead" -ForegroundColor Yellow
  $Out = "dist\ursoUMAP-$Ver-windows.zip"
  Compress-Archive -Path dist\app\ursoUMAP\* -DestinationPath $Out -Force
}
Write-Host "==> Done: $Out" -ForegroundColor Green
