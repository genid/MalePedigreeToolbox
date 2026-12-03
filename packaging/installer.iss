; Inno Setup script for the Windows installer (run by the release workflow after PyInstaller).
; iscc /DAppVersion=2.0.0 packaging/installer.iss  ->  packaging/Output/MalePedigreeToolbox-windows-setup.exe
#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif

[Setup]
AppId={{6C1E2F4B-8D3A-4B7E-9C51-2A7F0E9D4B11}
AppName=Male Pedigree Toolbox
AppVersion={#AppVersion}
AppPublisher=Erasmus MC, Department of Genetic Identification
AppPublisherURL=https://github.com/genid/MalePedigreeToolbox
DefaultDirName={autopf}\Male Pedigree Toolbox
DefaultGroupName=Male Pedigree Toolbox
PrivilegesRequiredOverridesAllowed=dialog
OutputBaseFilename=MalePedigreeToolbox-windows-setup
SetupIconFile=..\MalePedigreeToolbox\gui\assets\icon.ico
UninstallDisplayIcon={app}\MalePedigreeToolbox.exe
Compression=lzma2
SolidCompression=yes
ArchitecturesInstallIn64BitMode=x64compatible
WizardStyle=modern

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "..\dist\MalePedigreeToolbox\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "..\dist\mpt\*"; DestDir: "{app}\cli"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\Male Pedigree Toolbox"; Filename: "{app}\MalePedigreeToolbox.exe"
Name: "{group}\Uninstall Male Pedigree Toolbox"; Filename: "{uninstallexe}"
Name: "{autodesktop}\Male Pedigree Toolbox"; Filename: "{app}\MalePedigreeToolbox.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\MalePedigreeToolbox.exe"; Description: "{cm:LaunchProgram,Male Pedigree Toolbox}"; Flags: nowait postinstall skipifsilent
