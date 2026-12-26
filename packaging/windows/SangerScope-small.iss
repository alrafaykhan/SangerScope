; Inno Setup script for the SangerScope setup offered on the release page: a few MB that, once started, downloads the
; program (the portable package, kept in the "program-files" pre-release) and unpacks it. Windows checks a small setup
; much faster than the full one. Built by build.ps1, which passes AppVersion and RepoRoot.
; For testing, /PAYLOAD="path\to\portable.zip" installs from a local file instead of downloading.

#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
; the oldest Windows build SangerScope is installed on: 17134 is Windows 10 version 1803, the first one offered with
; tar.exe (Python itself needs Windows 8.1). The workflow raises it to test the message.
#ifndef MinBuild
  #define MinBuild "17134"
#endif
#define PayloadUrl "https://github.com/alrafaykhan/SangerScope/releases/download/program-files/SangerScope-" + AppVersion + "-Windows-portable.zip"

[Setup]
AppId={{6E0B5C0E-6B3F-4F0B-9B0A-5A2E6C1D7F31}
AppName=SangerScope
AppVersion={#AppVersion}
AppPublisher=Rafay Khan
AppCopyright=Copyright 2026. Rafay Khan and Young-gon Kim. All rights reserved.
AppPublisherURL=https://github.com/alrafaykhan/SangerScope
AppSupportURL=https://github.com/alrafaykhan/SangerScope/issues
AppContact=alrafaykhan@gmail.com
DefaultDirName={localappdata}\Programs\SangerScope
DefaultGroupName=SangerScope
DisableProgramGroupPage=yes
DisableDirPage=yes
UsePreviousAppDir=no
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
LicenseFile={#RepoRoot}\LICENSE
OutputDir={#RepoRoot}\build\windows
OutputBaseFilename=SangerScope-{#AppVersion}-Setup
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
SetupIconFile={#RepoRoot}\packaging\windows\SangerScope.ico
UninstallDisplayIcon={app}\SangerScope.ico
UninstallDisplayName=SangerScope

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"

[Icons]
Name: "{group}\SangerScope"; Filename: "{app}\python\pythonw.exe"; Parameters: "-m sangerscope app --exit-when-closed"; WorkingDir: "{app}"; IconFilename: "{app}\SangerScope.ico"; Comment: "Sanger sequencing variant analysis"
Name: "{group}\Uninstall SangerScope"; Filename: "{uninstallexe}"
Name: "{userdesktop}\SangerScope"; Filename: "{app}\python\pythonw.exe"; Parameters: "-m sangerscope app --exit-when-closed"; WorkingDir: "{app}"; IconFilename: "{app}\SangerScope.ico"; Tasks: desktopicon

[Run]
Filename: "{app}\python\pythonw.exe"; Parameters: "-m sangerscope app --exit-when-closed"; WorkingDir: "{app}"; Description: "Start SangerScope now"; Flags: postinstall nowait skipifsilent

[InstallDelete]
; the program files of an earlier version (downloaded references are kept in the user folder)
Type: filesandordirs; Name: "{app}\python"
Type: filesandordirs; Name: "{app}\reference"
Type: files; Name: "{app}\references.zip"

[UninstallDelete]
; the unpacked program files are not tracked one by one
Type: filesandordirs; Name: "{app}\python"
Type: filesandordirs; Name: "{app}"

[Code]
var
  DownloadPage: TDownloadWizardPage;

function OnDownloadProgress(const Url, FileName: String; const Progress, ProgressMax: Int64): Boolean;
begin
  Result := True;
end;

// stops before anything is downloaded on a Windows that cannot run SangerScope
function InitializeSetup: Boolean;
var
  Version: TWindowsVersion;
begin
  GetWindowsVersionEx(Version);
  Result := (Version.Major > 10) or ((Version.Major = 10) and (Version.Build >= {#MinBuild}));
  if not Result then
    SuppressibleMsgBox('SangerScope needs 64-bit Windows 10 (version 1803 or later) or Windows 11.' + #13#10#13#10 +
      'This computer has an older version of Windows, so SangerScope cannot be installed on it. ' +
      'Nothing has been changed on this computer.', mbCriticalError, MB_OK, IDOK);
end;

function LocalPayload: String;
begin
  Result := ExpandConstant('{param:payload|}');
end;

function PayloadPath: String;
begin
  if LocalPayload <> '' then
    Result := LocalPayload
  else
    Result := ExpandConstant('{tmp}\sangerscope.zip');
end;

procedure InitializeWizard;
begin
  DownloadPage := CreateDownloadPage('Downloading SangerScope',
    'SangerScope is being downloaded (about 150 MB). This takes a minute or two, depending on your connection.',
    @OnDownloadProgress);
end;

function NextButtonClick(CurPageID: Integer): Boolean;
begin
  Result := True;
  if (CurPageID = wpReady) and (LocalPayload = '') and not WizardSilent then begin
    DownloadPage.Clear;
    DownloadPage.Add('{#PayloadUrl}', 'sangerscope.zip', '');
    DownloadPage.Show;
    try
      try
        DownloadPage.Download;
      except
        if not DownloadPage.AbortedByUser then
          SuppressibleMsgBox('SangerScope could not be downloaded: ' + GetExceptionMessage + #13#10#13#10 +
            'Check the internet connection and try again.', mbCriticalError, MB_OK, IDOK);
        Result := False;
      end;
    finally
      DownloadPage.Hide;
    end;
  end;
end;

function PrepareToInstall(var NeedsRestart: Boolean): String;
begin
  Result := '';
  // a silent installation has no pages: download here, without showing progress
  if (LocalPayload = '') and WizardSilent and not FileExists(PayloadPath) then begin
    try
      DownloadTemporaryFile('{#PayloadUrl}', 'sangerscope.zip', '', @OnDownloadProgress);
    except
      Result := 'SangerScope could not be downloaded: ' + GetExceptionMessage;
    end;
  end;
  if (Result = '') and not FileExists(PayloadPath) then
    Result := 'The SangerScope package was not found: ' + PayloadPath;
end;

procedure CurStepChanged(CurStep: TSetupStep);
var
  Code: Integer;
begin
  if CurStep = ssPostInstall then begin
    WizardForm.StatusLabel.Caption := 'Unpacking SangerScope...';
    WizardForm.ProgressGauge.Style := npbstMarquee;
    // the package holds the program in its folder "files": unpack that folder's contents into the app folder
    if not Exec(ExpandConstant('{sys}\tar.exe'),
        '-xf "' + PayloadPath + '" -C "' + ExpandConstant('{app}') + '" --strip-components 1',
        '', SW_HIDE, ewWaitUntilTerminated, Code) or (Code <> 0)
        or not FileExists(ExpandConstant('{app}\python\pythonw.exe')) then
      SuppressibleMsgBox('SangerScope could not be unpacked (code ' + IntToStr(Code) + '). ' +
        'Please run the setup again.', mbCriticalError, MB_OK, IDOK);
    WizardForm.ProgressGauge.Style := npbstNormal;
  end;
end;
