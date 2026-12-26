; Inno Setup script of the STEER package for Windows: per user, no administrator rights, not signed.
;
;   ISCC /DAppVersion=1.0.0 /DBuildLabel=test-0123abc /DPackage=C:\path\to\package /O. packaging\windows\steer.iss
;
; Package is the folder PyInstaller wrote (tools\steer_gui.spec) with steer.exe and the output of
; collect_licenses.py beside the programs. docs/packaging.rst describes the build.

#ifndef AppVersion
  #error Give /DAppVersion=
#endif
#ifndef BuildLabel
  #error Give /DBuildLabel=
#endif
#ifndef Package
  #error Give /DPackage=
#endif

[Setup]
AppId={{6E0E2C52-6C0B-4B5B-9C2E-3B0F6B7D1A45}
AppName=STEER
AppVersion={#AppVersion}-{#BuildLabel}
AppVerName=STEER {#AppVersion} ({#BuildLabel})
AppPublisher=erf-model/steer
AppPublisherURL=https://github.com/erf-model/steer
AppSupportURL=https://github.com/erf-model/steer/issues
VersionInfoVersion={#AppVersion}
PrivilegesRequired=lowest
DefaultDirName={autopf}\STEER
DefaultGroupName=STEER
DisableProgramGroupPage=yes
LicenseFile={#Package}\LICENSE.txt
InfoBeforeFile=test_build.txt
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0
OutputBaseFilename=STEER-{#AppVersion}-{#BuildLabel}-windows-x64
UninstallDisplayIcon={app}\steer_gui.exe
Compression=lzma2
SolidCompression=yes
WizardStyle=modern

; An installation over an older one: the older Python libraries go first, so no stale module is left.
[InstallDelete]
Type: filesandordirs; Name: "{app}\_internal"
Type: filesandordirs; Name: "{app}\licenses"

[Files]
Source: "{#Package}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
; The example goes to the user's documents, where a run can write beside it. It is the user's from then on: an
; installation does not replace it and the removal leaves it.
Source: "example\*"; DestDir: "{userdocs}\STEER\example"; Flags: onlyifdoesntexist uninsneveruninstall

[Icons]
Name: "{group}\STEER case set-up"; Filename: "{app}\steer_gui.exe"; WorkingDir: "{userdocs}\STEER"
Name: "{group}\STEER command prompt"; Filename: "{cmd}"; Parameters: "/k ""set ""PATH={app};%PATH%"""""; WorkingDir: "{userdocs}\STEER"; Comment: "make_steer_case, make_steer_library, check_steer_inputs, fetch_terrain and steer"
Name: "{group}\Third-party software"; Filename: "{app}\THIRD_PARTY.txt"

[Run]
Filename: "{app}\steer_gui.exe"; Parameters: """{userdocs}\STEER\example\hill.yaml"""; WorkingDir: "{userdocs}\STEER"; Description: "Open the example case"; Flags: nowait postinstall skipifsilent
