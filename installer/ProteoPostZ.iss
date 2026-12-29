#ifndef StageDir
  #error StageDir must point to a freshly audited release staging directory
#endif
#ifndef ArtifactDir
  #error ArtifactDir must point outside the source repository
#endif
[Setup]
AppId={{FA63A50E-0769-454C-AB61-352E1868B497}
AppName=ProteoPostZ
AppVersion=2.3.1
AppVerName=ProteoPostZ V2.3.1
AppPublisher=Wenjia Zhang
AppPublisherURL=https://github.com/ZhangWenJia-fdu/Proteo-PostZ
VersionInfoVersion=2.3.1.0
VersionInfoProductName=ProteoPostZ
VersionInfoDescription=ProteoPostZ V2.3.1 Setup
DefaultDirName={autopf}\ProteoPostZ
DefaultGroupName=ProteoPostZ
DisableProgramGroupPage=yes
DisableDirPage=no
ArchitecturesAllowed=x64compatible and not arm64
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0.19045
PrivilegesRequired=admin
OutputDir={#ArtifactDir}
OutputBaseFilename=ProteoPostZ_v2.3.1_windows_x64_setup
Compression=lzma2/normal
SolidCompression=yes
WizardStyle=modern
UninstallDisplayIcon={app}\desktop\ProteoPostZ.exe
SetupIconFile=..\desktop\ProteoPostZ.Desktop\Assets\ProteoPostZ.ico
AppMutex=Local\ProteoPostZ.Desktop.V2.2
CloseApplications=yes
CloseApplicationsFilter=*.exe,*.dll,*.R
RestartApplications=no
SetupLogging=yes
InfoBeforeFile=..\docs\SETUP_INFORMATION.txt
[Tasks]
Name: desktopicon; Description: "Create a desktop shortcut"; GroupDescription: "Shortcuts:"; Flags: unchecked
[Files]
Source: "{#StageDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
[Icons]
Name: "{group}\ProteoPostZ"; Filename: "{app}\desktop\ProteoPostZ.exe"; WorkingDir: "{app}"
Name: "{group}\ProteoPostZ dependency diagnostic"; Filename: "{app}\desktop\ProteoPostZ.exe"; Parameters: "--diagnose-dependencies"; WorkingDir: "{app}"
Name: "{commondesktop}\ProteoPostZ"; Filename: "{app}\desktop\ProteoPostZ.exe"; WorkingDir: "{app}"; Tasks: desktopicon
[Run]
Filename: "{app}\desktop\ProteoPostZ.exe"; Description: "Launch ProteoPostZ"; Flags: nowait postinstall skipifsilent runasoriginaluser
[Code]
const
  RuntimeKey = 'Software\Microsoft\EdgeUpdate\Clients\{F3017226-FE2A-4295-8BDF-00C3A9A7E4C5}';
  MinimumRuntime = '142.0.3595.80';

function VersionSufficient(Version: String): Boolean;
var Parsed, Required: Int64;
begin
  Result := StrToVersion(Version, Parsed) and StrToVersion(MinimumRuntime, Required);
  if Result then Result := ComparePackedVersion(Parsed, Required) >= 0;
end;

function RuntimeReady: Boolean;
var
  MachineVersion, UserVersion, BinaryVersion, RuntimeExe: String;
begin
  Result := False;
  if RegQueryStringValue(HKLM32, RuntimeKey, 'pv', MachineVersion) then
    Result := VersionSufficient(MachineVersion);
  // This administrator-only, all-users product needs a machine-wide Runtime.
  // An elevated alternate administrator's HKCU does not describe the launch user.
  RegQueryStringValue(HKCU, RuntimeKey, 'pv', UserVersion);
  if Result then begin
    RuntimeExe := ExpandConstant('{pf32}\Microsoft\EdgeWebView\Application\') + MachineVersion + '\msedgewebview2.exe';
    Result := GetVersionNumbersString(RuntimeExe, BinaryVersion);
    if Result then Result := VersionSufficient(BinaryVersion);
    Log(Format('WebView2 executable: %s version=%s verified=%d', [RuntimeExe, BinaryVersion, Ord(Result)]));
  end;
  Log(Format('WebView2 registry: machine=%s user=%s ready=%d', [MachineVersion, UserVersion, Ord(Result)]));
end;

function PrepareToInstall(var NeedsRestart: Boolean): String;
begin
  Result := '';
  if CheckForMutexes('Local\ProteoPostZ.Desktop.V2.2') then begin
    Result := 'ProteoPostZ is running. Close it normally before installation or upgrade.';
    Exit;
  end;
  if not RuntimeReady then
    Result := 'Install the machine-wide Microsoft WebView2 Evergreen Runtime x64 (version ' +
      MinimumRuntime + ' or later), then rerun ProteoPostZ Setup.' + #13#10#13#10 +
      'https://developer.microsoft.com/en-us/microsoft-edge/webview2/' + #13#10#13#10 +
      'For offline deployment, download the Evergreen Standalone Installer x64 in advance.';
end;

function InitializeUninstall: Boolean;
begin
  Result := not CheckForMutexes('Local\ProteoPostZ.Desktop.V2.2');
  if not Result then MsgBox('ProteoPostZ is running. Close it normally before uninstalling.', mbError, MB_OK);
end;

// No UninstallDelete: only files registered by this installer are removed.
// Research output and per-user state are retained; shared WebView2 is never removed.
