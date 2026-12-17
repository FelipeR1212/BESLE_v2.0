[CmdletBinding()]
param(
    [string]$App = (Join-Path $env:ProgramFiles "BESLE\2.1.1"),
    [string]$OutputRoot = (Join-Path ([Environment]::GetFolderPath("MyDocuments")) "BESLE\2.1.1\checks"),
    [string]$ExpectedCommit,
    [string]$Fixtures = (Join-Path $PSScriptRoot "config")
)

# Windows PowerShell 5.1. Use new projects, without changing installed files.
$ErrorActionPreference = "Stop"
$os = Get-CimInstance Win32_OperatingSystem
$cpu = @(Get-CimInstance Win32_Processor)[0]
$machine = switch ([int]$cpu.Architecture) {
    9 { "x64" }
    12 { "ARM64" }
    default { "Other" }
}
$desktop = ($os.ProductType -eq 1 -and [int]$os.BuildNumber -ge 22000)
$root = Join-Path $OutputRoot ([guid]::NewGuid().ToString("N"))
[void](New-Item -ItemType Directory -Path $root)
Write-Host "Validation folder: $root"
$report = [ordered]@{
    status = "failed"
    os = $os.Caption
    build = $os.BuildNumber
    architecture = $machine
    windows11_client = $desktop
    windows11_native_x64 = ($desktop -and $machine -eq "x64")
    checked_files = 0
    cases = [ordered]@{}
}

function Read-Triple([string]$Line) {
    $v = $Line.Trim() -split '\s+'
    if ($v.Length -ne 3) { throw "Missing VTK vector components." }
    foreach ($number in $v) {
        $d = [double]::Parse($number, [Globalization.CultureInfo]::InvariantCulture)
        if ([double]::IsNaN($d) -or [double]::IsInfinity($d)) { throw "Invalid VTK data." }
        $d
    }
}

function Test-Response([string]$File, [string]$Name) {
    $lines = [IO.File]::ReadAllLines($File)
    $p = -1
    $u = -1
    $n = 0
    for ($i=0; $i -lt $lines.Length; $i++) {
        if ($lines[$i] -match '^POINTS\s+(\d+)\s+double') { $p = $i+1; $n = [int]$Matches[1] }
        if ($lines[$i] -match '^Disp\s+3\s+(\d+)\s+double') {
            if ([int]$Matches[1] -ne $n) { throw "Point counts differ." }
            $u = $i+1
            break
        }
    }
    if ($p -lt 1 -or $u -lt 1 -or $n -lt 1) { throw "Missing VTK fields." }
    $sum = 0.0
    $fixed = 0
    $loaded = 0
    $norm2 = 0.0
    for ($i=0; $i -lt $n; $i++) {
        $v = @(Read-Triple $lines[$u+$i])
        foreach ($component in $v) { $norm2 += $component*$component }
        if ($Name -eq 'Quick') { continue }
        $point = @(Read-Triple $lines[$p+$i])
        $x = $point[0] - $v[0]
        if ([math]::Abs($x-0.01) -lt 1e-10) { $sum += $v[0]; $loaded++ }
        if ([math]::Abs($x) -lt 1e-10 -and $Name -like 'P2*') {
            $fixed++
            if ($v[0] -ne 0 -or $v[1] -ne 0 -or $v[2] -ne 0) { throw "Clamped vertex moved." }
        }
    }
    if ($norm2 -le 0 -or [double]::IsInfinity($norm2)) { throw "No finite displacement." }
    $data = [ordered]@{ points = $n; displacement_l2_m = [math]::Sqrt($norm2)
        sha256 = (Get-FileHash -LiteralPath $File -Algorithm SHA256).Hash }
    if ($Name -ne 'Quick') {
        if ($loaded -ne 144) { throw "Wrong loaded face." }
        $data.mean_um = 1e6*$sum/$loaded
        if ($Name -eq 'P1A' -and [math]::Abs($data.mean_um/5.0 - 1) -gt 0.02) { throw "P1-A outside 2%." }
        if ($Name -like 'P2*') {
            if ($fixed -ne 144 -or [math]::Abs($data.mean_um/4.854815 - 1) -gt 0.005) { throw "P2 regression." }
            $data.clamped = $fixed
            $data.guide_mean_pass = ([math]::Abs($data.mean_um/4.926 - 1) -le 0.005)
        }
    }
    return $data
}

try {
    if (!$ExpectedCommit) { $ExpectedCommit = (Get-Content (Join-Path $PSScriptRoot "BUILD_COMMIT.txt") -Raw).Trim() }
    $version = Get-Content -LiteralPath (Join-Path $App "VERSION")
    if ($ExpectedCommit -notmatch '^[0-9a-f]{40}$' -or $version[-1] -ne "Git commit $ExpectedCommit") {
        throw "The installed build differs from this validation package."
    }
    $report.commit = $ExpectedCommit
    foreach ($entry in (Get-Content -LiteralPath (Join-Path $App "BUNDLED-FILES.sha256") -Encoding UTF8)) {
        if ($entry -notmatch '^([0-9a-f]{64}) [ *](?:\./)?(.+)$') { throw "Malformed manifest." }
        $expected = $Matches[1]
        $relative = $Matches[2]
        if ([IO.Path]::IsPathRooted($relative) -or $relative -match '(^|[\\/])\.\.([\\/]|$)') { throw "Invalid path." }
        $actual = (Get-FileHash -LiteralPath (Join-Path $App $relative) -Algorithm SHA256).Hash
        if ($actual -ne $expected) { throw "Unexpected file: $relative" }
        $report.checked_files++
    }
    if ($report.checked_files -eq 0) { throw "Empty manifest." }
    $ps = Join-Path $env:SystemRoot "System32\WindowsPowerShell\v1.0\powershell.exe"
    $launcher = Join-Path $App "run-besle.ps1"
    foreach ($case in @("Quick", "P1A", "P2A", "P2B")) {
        $mode = if ($case -eq "Quick") { "Quick" } else { "Create" }
        $parent = Join-Path $root $case
        & $ps -NoProfile -ExecutionPolicy Bypass -File $launcher -Mode $mode -OutputRoot $parent -NoPause
        if ($LASTEXITCODE -ne 0) { throw "$case launcher failed with exit code $LASTEXITCODE." }
        $projects = @(Get-ChildItem -LiteralPath $parent -Directory)
        if ($projects.Count -ne 1) { throw "Expected one new project." }
        $dir = $projects[0].FullName
        if ($mode -eq "Create") {
            $mesh = Join-Path $dir "Mesh\Custom"
            [void](New-Item -ItemType Directory -Path $mesh -Force)
            Copy-Item (Join-Path $Fixtures "Model.dat") $mesh
            Copy-Item (Join-Path $Fixtures "Iso_nu03.dat") (Join-Path $dir "Material\Data\Isotropic")
            Copy-Item (Join-Path $Fixtures "$case.nml") (Join-Path $dir "BESLE.nml") -Force
            Push-Location $dir
            try {
                & "$env:SystemRoot\System32\cmd.exe" /d /c "run-this-simulation.cmd < nul"
                if ($LASTEXITCODE -ne 0) { throw "$case project failed with exit code $LASTEXITCODE." }
            } finally { Pop-Location }
        }
        $log = Get-Content -LiteralPath (Join-Path $dir "BESLE.log") -Raw
        if ($log -notmatch "TOTAL PROCESSING TIME" -or $log -notmatch "Active MPI processes: 2\b" -or
            $log -match "MUMPS ERROR" -or ($case -eq "P2B" -and $log -notmatch 'NOTE: Transient=0')) {
            throw "$case log check failed."
        }
        $files = @(Get-ChildItem -LiteralPath (Join-Path $dir "Results") -Filter "*.vtk")
        if ($files.Count -ne 1) { throw "$case expected a single VTK file." }
        $report.cases[$case] = Test-Response $files[0].FullName $case
    }
    if ([math]::Abs($report.cases.P2A.mean_um - $report.cases.P2B.mean_um) -gt 1e-8) {
        throw "P2-A and P2-B disagree."
    }
    $report.status = "regression_passed"
    Write-Host "Installed checks passed. P2 guide mean passed: $($report.cases.P2A.guide_mean_pass)"
} catch {
    $report.error = $_.Exception.Message
    throw
} finally {
    $report | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $root "validation.json") -Encoding UTF8
    Write-Host "Results: $root"
}
