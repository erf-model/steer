# Installs the package, runs the example from the command line and checks its wind, runs a project in the window (its wind
# is not compared with numbers), and removes the package.
#
#   pwsh packaging/windows/test_installer.ps1 -Installer STEER-...-windows-x64.exe -Shots OUT_DIR
#
# The programs run with only Windows' own folders on PATH, so a call to Python shows. The machine
# has the Visual C++ runtime there; the build job checks that the package holds its own.
param([Parameter(Mandatory)][string]$Installer, [Parameter(Mandatory)][string]$Shots)
$ErrorActionPreference = 'Stop'
$failed = [System.Collections.Generic.List[string]]::new()

function Check([string]$name, [bool]$ok, [string]$detail = '') {
  Write-Host ("{0} {1}  {2}" -f $(if ($ok) { 'PASS' } else { 'FAIL' }), $name, $detail)
  if (-not $ok) { $script:failed.Add($name) }
}
function Near([string]$name, [double]$value, [double]$target, [double]$tolerance) {
  Check $name ([Math]::Abs($value - $target) -le $tolerance) "$value (target $target, tolerance $tolerance)"
}
# Starts a program, waits at most $seconds and returns its exit status; -1 when it had to be stopped.
function Invoke-Timed([string]$file, [string[]]$arguments, [int]$seconds) {
  $p = Start-Process -FilePath $file -ArgumentList $arguments -PassThru
  $null = $p.Handle                      # keeps ExitCode readable
  if (-not $p.WaitForExit($seconds * 1000)) { $p.Kill($true); return -1 }
  return $p.ExitCode
}
function Test-Steady([string]$log) {
  (Test-Path $log) -and [bool](Select-String -Path $log -Pattern '^steer: steady after' -Quiet)
}
function Get-UninstallKeys([string]$hive) {
  @(Get-ChildItem "${hive}:\Software\Microsoft\Windows\CurrentVersion\Uninstall" -ErrorAction SilentlyContinue |
    Where-Object { $_.GetValue('DisplayName') -like 'STEER*' })
}

$app = Join-Path $env:LOCALAPPDATA 'Programs\STEER'
$documents = Join-Path ([Environment]::GetFolderPath('MyDocuments')) 'STEER\example'
New-Item -ItemType Directory -Force $Shots | Out-Null
$Shots = (Resolve-Path $Shots).Path
$Installer = (Resolve-Path $Installer).Path
Check 'nothing installed before the test' (-not (Test-Path $app))

$env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
foreach ($name in 'PYTHONHOME', 'PYTHONPATH', 'QT_PLUGIN_PATH') { Remove-Item "Env:$name" -ErrorAction SilentlyContinue }
foreach ($name in 'python', 'cl', 'cmake', 'steer') {
  Check "no $name on PATH" ($null -eq (Get-Command $name -ErrorAction SilentlyContinue))
}

# ---- install, for this user only
$code = Invoke-Timed $Installer @('/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART', "/LOG=`"$Shots\install.log`"") 600
Check 'installer exit status' ($code -eq 0) "$code"
$programs = 'steer', 'steer_gui', 'make_steer_case', 'make_steer_library', 'check_steer_inputs', 'fetch_terrain'
foreach ($name in $programs) { Check "$name.exe installed" (Test-Path "$app\$name.exe") }
foreach ($name in 'LICENSE.txt', 'DISCLAIMER.txt', 'THIRD_PARTY.txt', 'VERSION.txt', 'licenses\FFTW.txt', 'licenses\ERF.txt',
         'licenses\LGPL-3.0.txt', 'licenses\GPL-3.0.txt') {
  Check "$name installed" (Test-Path "$app\$name")
}
Check 'listed for this user' ((Get-UninstallKeys HKCU).Count -eq 1)
Check 'not listed for the machine' ((Get-UninstallKeys HKLM).Count -eq 0)
if ($failed.Count) { throw "failed: $($failed -join '; ')" }

# ---- the command line: write and run the example, build the wind library, read the wind
Set-Location $documents
& "$app\make_steer_case.exe" hill.yaml --run --strict
Check 'make_steer_case --run exit status' ($LASTEXITCODE -eq 0) "$LASTEXITCODE"
foreach ($d in '270', '285') {
  Check "wind from ${d}: steady" (Test-Steady "hill_run\dir_$d\log.txt")
  Copy-Item "hill_run\dir_$d\log.txt" "$Shots\log_$d.txt" -ErrorAction SilentlyContinue
}
Copy-Item 'hill_run\case_summary.txt' $Shots -ErrorAction SilentlyContinue
& "$app\check_steer_inputs.exe" 'hill_run\dir_270\inputs'
Check 'check_steer_inputs exit status' ($LASTEXITCODE -eq 0) "$LASTEXITCODE"
& "$app\fetch_terrain.exe" --help > "$Shots\fetch_terrain_help.txt"
Check 'fetch_terrain exit status' ($LASTEXITCODE -eq 0) "$LASTEXITCODE"
& "$app\make_steer_case.exe" --list-keys > "$Shots\keys.txt"          # not all of it is in the ANSI code page
Check 'make_steer_case --list-keys, redirected' ($LASTEXITCODE -eq 0) "$LASTEXITCODE"
$built = (& "$app\make_steer_library.exe" build hill_run --heights 10 50) -join "`n"
Check 'make_steer_library build exit status' ($LASTEXITCODE -eq 0) $built
# Numbers in any language setting: the library's own file, and the text of query.
$sectors = (Get-Content -Raw 'hill_run\wind_library\index.json' | ConvertFrom-Json).sectors
if (@($sectors).Count -ne 2) { throw "the library has $(@($sectors).Count) sectors, not 2" }
function Get-Speed($sector, [string]$x, [string]$y, [string]$height) {
  $text = (& "$app\make_steer_library.exe" query hill_run --direction $sector.direction --speed 1 --height $height --point $x $y) -join "`n"
  if ($text -match '; speed ([-+.0-9e]+) m/s') { return $sector.reference_speed * [double]$Matches[1] }
  throw "no speed in: $text"
}
$west, $northwest = $sectors
# From a macOS build of the same source. Stopping and rounding move them by less than 0.001 m/s. The hill is oblique and
# off the centre, so flipped or transposed terrain and a mirrored wind each change some of them by far more.
Near 'wind from 270, 10 m, centre (m/s)' $west.reference_speed 10.868 0.02
Near 'wind from 270, 10 m, centre (degrees)' $west.reference_direction 271.54 0.1
Near 'wind from 285, 10 m, centre (m/s)' $northwest.reference_speed 10.742 0.02
Near 'wind from 285, 10 m, centre (degrees)' $northwest.reference_direction 286.82 0.1
Near 'wind from 285, 10 m, behind the hill to the north (m/s)' (Get-Speed $northwest '300' '100' '10') 4.590 0.05
Near 'wind from 285, 10 m, behind the hill to the south (m/s)' (Get-Speed $northwest '300' '-100' '10') 5.829 0.05
# Near the inflow corner, away from the hill: the inflow profile, the log law of 8 m/s at 10 m over z0 = 0.03 m. At 10 m
# the mesh and the fetch take 0.7 % off.
foreach ($at in @(10, 0.02), @(50, 0.005)) {
  $law = 8.0 * [Math]::Log(($at[0] + 0.03) / 0.03) / [Math]::Log(10.03 / 0.03)
  Near "log law near the inflow, $($at[0]) m (m/s)" (Get-Speed $west '-700' '-700' "$($at[0])") $law ($at[1] * $law)
}
& "$app\make_steer_library.exe" query hill_run --direction 275 --speed 8 --height 10 --grids "$Shots\grids"
Check 'make_steer_library query --grids' ($LASTEXITCODE -eq 0 -and @(Get-ChildItem "$Shots\grids" -Filter *.asc).Count -ge 2) "$LASTEXITCODE"

# ---- the window: it starts; then it opens a project, runs it, draws the result and closes with the outcome
Add-Type -AssemblyName System.Windows.Forms, System.Drawing
$window = Start-Process "$app\steer_gui.exe" -WorkingDirectory $documents -PassThru
$null = $window.Handle
for ($i = 0; $i -lt 60 -and $window.MainWindowTitle -eq '' -and -not $window.HasExited; $i++) { Start-Sleep 1; $window.Refresh() }
Check 'window title' ($window.MainWindowTitle -eq 'STEER') $window.MainWindowTitle
Start-Sleep 3
try {                                    # a record to look at, not a check
  $area = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds
  $image = [System.Drawing.Bitmap]::new($area.Width, $area.Height)
  [System.Drawing.Graphics]::FromImage($image).CopyFromScreen($area.Location, [System.Drawing.Point]::Empty, $area.Size)
  $image.Save("$Shots\window.png")
} catch { Write-Warning "no picture of the window: $_" }
if (-not $window.HasExited) { $window.Kill($true); $window.WaitForExit() }
# A project as the window writes it, over its own ground: the example's hill on ground at 1500 m, in UTM zone 13. No network.
$project = "$documents\projects\hill"
New-Item -ItemType Directory -Force $project | Out-Null
$rows = foreach ($j in 80..0) {
  $row = foreach ($i in 0..80) {
    $dx = -1950 + 50 * $i; $dy = -2050 + 50 * $j                       # from the top, at (-50, 50) m
    $a = ($dx * [Math]::Sqrt(3) + $dy) / 2; $b = (-$dx + $dy * [Math]::Sqrt(3)) / 2
    "$([Math]::Round(1500 + 100 * [Math]::Exp(-[Math]::Pow($a / 220, 2) / 2 - [Math]::Pow($b / 130, 2) / 2), 1))"
  }
  $row -join ' '
}
@('ncols 81', 'nrows 81', 'xllcenter 498000', 'yllcenter 4425757', 'cellsize 50', 'NODATA_value -9999') + $rows |
  Set-Content -Encoding ascii "$project\ground.asc"
$settings = @{ lat = 40.0; lon = -105.0; width_km = 2; length_km = 2; terrain_file = "$project\ground.asc"; ground = 'grass'
               detail = 'coarse'; direction = 270.0 }
@{ steer_project = 1; type = 'steady'; status = 'new'; settings = $settings } | ConvertTo-Json |
  Set-Content -Encoding utf8NoBOM "$project\steer_project.json"
$code = Invoke-Timed "$app\steer_gui.exe" @('--run-and-close', "`"$project`"") 900
Check 'window: the run gives a result and the window draws it' ($code -eq 0) "$code"
Check 'window: steady' (Test-Steady "$project\run\log.txt")
foreach ($name in 'window_map.png', 'window_plots.png', 'steer_project.json', 'run\log.txt') {
  Copy-Item "$project\$name" "$Shots\project_$(Split-Path -Leaf $name)" -ErrorAction SilentlyContinue
}

# ---- remove: the programs go, the user's files stay
Set-Location $env:TEMP
$code = Invoke-Timed "$app\unins000.exe" @('/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART') 300
Check 'uninstaller exit status' ($code -eq 0) "$code"
for ($i = 0; $i -lt 60 -and (Test-Path $app); $i++) { Start-Sleep 1 }     # its second half runs from a copy
Check 'program folder removed' (-not (Test-Path $app))
Check 'not listed any more' ((Get-UninstallKeys HKCU).Count -eq 0)
Check "the user's case file stays" (Test-Path "$documents\hill.yaml")

if ($failed.Count) { throw "failed: $($failed -join '; ')" }
Write-Host 'test_installer: all checks passed'
