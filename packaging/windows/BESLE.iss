#define MyAppName "BESLE"
#define MyAppVersion "2.1.1"
#define MyAppPublisher "BESLE contributors"
#define MyAppLauncher "run-besle.cmd"

[Setup]
AppId={{4DBF269E-6E68-44B6-9374-EBD28FCA4485}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppVerName={#MyAppName} {#MyAppVersion} (test build)
AppPublisher={#MyAppPublisher}
DefaultDirName={autopf}\BESLE\{#MyAppVersion}
DefaultGroupName=BESLE {#MyAppVersion}
DisableProgramGroupPage=yes
LicenseFile=..\..\LICENSE
OutputDir=..\..\dist
OutputBaseFilename=BESLE-{#MyAppVersion}-Windows-x64-Setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
PrivilegesRequired=admin
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
UninstallDisplayIcon={app}\BESLE.exe
VersionInfoVersion={#MyAppVersion}.0
VersionInfoProductName={#MyAppName}
VersionInfoProductVersion={#MyAppVersion}
SetupLogging=yes
ShowLanguageDialog=no
UsePreviousLanguage=no

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "stage\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\BESLE {#MyAppVersion}"; Filename: "{app}\{#MyAppLauncher}"
Name: "{autodesktop}\BESLE {#MyAppVersion}"; Filename: "{app}\{#MyAppLauncher}"; Tasks: desktopicon

[Run]
Filename: "{app}\redist\msmpisetup.exe"; Parameters: "-unattend"; StatusMsg: "Installing Microsoft MPI..."; Flags: waituntilterminated runhidden; Check: not FileExists(ExpandConstant('{autopf}\Microsoft MPI\Bin\mpiexec.exe'))
Filename: "{app}\{#MyAppLauncher}"; Description: "Launch BESLE"; Flags: postinstall nowait skipifsilent unchecked

[Code]
function PrepareToInstall(var NeedsRestart: Boolean): String;
var
  VersionText: AnsiString;
begin
  Result := '';
  if FileExists(ExpandConstant('{app}\BESLE.exe')) then
  begin
    if not LoadStringFromFile(ExpandConstant('{app}\VERSION'), VersionText) or
       (Pos('BESLE for Windows {#MyAppVersion} (test build)', String(VersionText)) <> 1) then
      Result := 'Another BESLE version is installed here. Please choose a different folder.';
  end;
end;
