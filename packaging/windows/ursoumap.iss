; Inno Setup script for ursoUMAP (called by build.ps1 with /DAppVersion and /DSrcDir)
#ifndef AppVersion
  #define AppVersion "0.1.2"
#endif
[Setup]
AppId={{3B9D51E2-7C4A-4F0B-A86E-2D5C91F7E4A8}
AppName=ursoUMAP
AppVersion={#AppVersion}
AppPublisher=ursoSOFT
DefaultDirName={autopf}\ursoUMAP
DefaultGroupName=ursoUMAP
UninstallDisplayIcon={app}\ursoUMAP.exe
OutputBaseFilename=ursoUMAP-{#AppVersion}-windows-setup
SetupIconFile=ursoUMAP.ico
Compression=lzma2
SolidCompression=yes
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequiredOverridesAllowed=dialog
WizardStyle=modern

[Files]
Source: "{#SrcDir}\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{group}\ursoUMAP"; Filename: "{app}\ursoUMAP.exe"
Name: "{autodesktop}\ursoUMAP"; Filename: "{app}\ursoUMAP.exe"; Tasks: desktopicon

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; Flags: unchecked

[Run]
Filename: "{app}\ursoUMAP.exe"; Description: "Start ursoUMAP"; Flags: nowait postinstall skipifsilent
