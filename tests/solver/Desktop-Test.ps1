[CmdletBinding()]
param([switch]$HostedTest)
# This test never replaces an installed BESLE. Keep all generated projects.
$ErrorActionPreference = 'Stop'
$here = $PSScriptRoot
$os = Get-CimInstance Win32_OperatingSystem
$cpu = @(Get-CimInstance Win32_Processor)[0]
$native = ($os.ProductType -eq 1 -and [int]$os.BuildNumber -ge 22000 -and
    [int]$cpu.Architecture -eq 9 -and [Environment]::Is64BitProcess)
if ($HostedTest) {
    if ($env:GITHUB_ACTIONS -ne 'true' -or $env:HOST_KIND -ne 'github-hosted' -or
        $env:GITHUB_REPOSITORY -ne 'FelipeR1212/BESLE_v2.0' -or $os.ProductType -ne 3 -or
        [int]$cpu.Architecture -ne 9 -or ![Environment]::Is64BitProcess) { throw 'Invalid CI target.' }
} elseif (!$native) {
    Write-Host 'Se requiere Windows 11 de escritorio x64 y PowerShell de 64 bits. No se instalo nada.'
    exit 42
}
$tag = [guid]::NewGuid().ToString('N').Substring(0,8)
$dest = if ($HostedTest) { Join-Path $env:RUNNER_TEMP "Test BESLE $tag" } else {
    Join-Path ([Environment]::GetFolderPath('MyDocuments')) "Prueba BESLE $tag"
}
$work = Join-Path $dest 'Proyectos'
$proof = Join-Path $dest 'Evidencias'
$zipOut = Join-Path $dest 'Resultado_BESLE.zip'
[void](New-Item -ItemType Directory -Path $dest)
[void](New-Item -ItemType Directory -Path $proof)
$state = [ordered]@{ status='incomplete'; started_utc=[DateTime]::UtcNow.ToString('o')
    os=$os.Caption; build=$os.BuildNumber; cpu=$cpu.Name; windows11_native_x64=$native
    architecture=[int]$cpu.Architecture; product_type=[int]$os.ProductType; ps64=[Environment]::Is64BitProcess
    hosted_test=[bool]$HostedTest; checks=@(); desktop_verified=$false }
$program = Join-Path $env:ProgramFiles 'BESLE\2.1.1'
$reg = 'HKLM:\SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\{4DBF269E-6E68-44B6-9374-EBD28FCA4485}_is1'
$links = @(
    (Join-Path ([Environment]::GetFolderPath('CommonDesktopDirectory')) 'BESLE 2.1.1.lnk'),
    (Join-Path ([Environment]::GetFolderPath('CommonPrograms')) 'BESLE 2.1.1\BESLE 2.1.1.lnk')
)
$psExe = Join-Path $env:SystemRoot 'System32\WindowsPowerShell\v1.0\powershell.exe'
$cmdExe = Join-Path $env:SystemRoot 'System32\cmd.exe'
$solver = Join-Path $program 'BESLE.exe'
$mpi = Join-Path $env:SystemRoot 'System32\msmpi.dll'
$mpiexec = Join-Path $env:ProgramFiles 'Microsoft MPI\Bin\mpiexec.exe'
$uninst = Join-Path $program 'unins000.exe'
$launcher = Join-Path $program 'run-besle.ps1'
$utf8NoBom = New-Object System.Text.UTF8Encoding($false)
function Save-Status {
    $state | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath (Join-Path $proof 'estado.json') -Encoding UTF8
}
function Stage([string]$title) {
    $state.step = $title
    Save-Status
    Write-Host "BESLE  $title" -ForegroundColor Cyan
}
function Checked([string]$name) {
    $state.checks += $name
    Save-Status
}
function Digest([string]$path) { (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash }
function Must([bool]$ok,[string]$issue) { if (!$ok) { throw $issue } }
function Inventory([string]$base,[string]$file) {
    $rows = @(Get-ChildItem -LiteralPath $base -Recurse -Force -File | Sort-Object FullName | ForEach-Object {
        [pscustomobject]@{relative=$_.FullName.Substring($base.Length+1); bytes=$_.Length; sha256=(Digest $_.FullName)}
    })
    Must ($rows.Count -gt 0) 'Inventario vacio.'
    $rows | Export-Csv -LiteralPath $file -NoTypeInformation -Encoding UTF8
    $rows.Count
}
function Create-Project([string]$name) {
    $base = Join-Path $work $name
    & $psExe -NoProfile -ExecutionPolicy Bypass -File $launcher -Mode Create -OutputRoot $base -NoPause | Out-Host
    Must ($LASTEXITCODE -eq 0) 'No se pudo crear el proyecto.'
    $projects = @(Get-ChildItem -LiteralPath $base -Directory)
    Must ($projects.Count -eq 1) 'Se esperaba un solo proyecto.'
    $projects[0].FullName
}
function Check-P0([string]$label,[string]$mode) {
    $helper = if ($mode -eq 'Reproducible') { 'run-reproducible.cmd' } else { 'run-this-simulation.cmd' }
    $logPath = Join-Path $project 'BESLE.log'
    $result = Join-Path $project 'Results'
    $logOut = Join-Path $dest "$label-console.log"
    $logErr = Join-Path $dest "$label-error.log"
    Must (@(Get-Process -Name BESLE -ErrorAction SilentlyContinue).Count -eq 0) 'Cierre las otras simulaciones.'
    $p = Start-Process -FilePath $cmdExe -ArgumentList "/d /c $helper < nul" -WorkingDirectory $project -PassThru -NoNewWindow -RedirectStandardOutput $logOut -RedirectStandardError $logErr
    [void]$p.Handle
    $ranks = @{}
    $watch = [Diagnostics.Stopwatch]::StartNew()
    $last = -1
    while (!$p.HasExited) {
        if ($ranks.Count -lt 2) {
            foreach ($proc in @(Get-Process -Name BESLE -ErrorAction SilentlyContinue)) {
                if ($proc.Path -ne $solver) { continue }
                $names = @{}
                foreach ($module in $proc.Modules) {
                    if ($module.ModuleName -in @('msmpi.dll','libopenblas.dll')) {
                        $names[$module.ModuleName] = $module.FileName
                    }
                }
                if ($names.Count -eq 2 -and !$ranks.ContainsKey($proc.Id)) {
                    Must ($names['msmpi.dll'] -eq $mpi -and $names['libopenblas.dll'] -eq (Join-Path $program 'libopenblas.dll')) 'Ruta de DLL inesperada.'
                    $ranks[$proc.Id] = [ordered]@{msmpi=(Digest $mpi); openblas=(Digest $names['libopenblas.dll']); binary=(Digest $solver)}
                }
            }
        }
        $elapsed = [int]($watch.Elapsed.TotalSeconds/15)
        if ($elapsed -gt $last) {
            $last = $elapsed
            $n = @(Get-ChildItem -LiteralPath $result -File -Filter 'Results_*.vtk' -ErrorAction SilentlyContinue).Count
            Write-Host "$label  $n / 200"
        }
        Start-Sleep -Milliseconds 600
        $p.Refresh()
    }
    $p.WaitForExit()
    Must ($p.ExitCode -eq 0 -and $ranks.Count -eq 2) "Fallo en $label o faltan los registros de las DLL de dos procesos."
    $profilePath = Join-Path $result 'numerical-profile.json'
    $profile = Get-Content -LiteralPath $profilePath -Raw | ConvertFrom-Json
    $log = Get-Content -LiteralPath $logPath -Raw
    $used = Join-Path $project 'BESLE-used.nml'
    Must ((Digest $used) -eq (Digest (Join-Path $project 'BESLE.nml'))) 'Configuracion aplicada distinta.'
    Must ($profile.profile -eq $mode -and $profile.mpi_processes -eq 2 -and !$profile.frontal_lu -and
        $profile.executable_sha256 -eq $pin.binary -and $profile.openblas_sha256 -eq $regression.openblas_sha256 -and
        @($profile.observed_kernels).Count -eq 1 -and $log -match 'TOTAL PROCESSING TIME' -and
        $log -notmatch 'MUMPS ERROR|BESLE ABORTED') "Perfil o registro incorrecto en $label."
    Must ($profile.stress_recovery -eq 'balanced' -and $profile.drm_mass_solves -eq 10 -and
        $profile.drm_ordered_solves -eq 10 -and $profile.observed_kernels[0] -and
        $profile.openblas_sha256 -eq $pin.openblas) "Metodos numericos inesperados en $label."
    if ($mode -eq 'Reproducible') {
        Must ($profile.observed_kernels[0] -eq 'Sandybridge') 'Perfil reproducible incompleto.'
    }
    $steps = [regex]::Matches($log, 'STEP :\s*(\d+)')
    Must ($steps.Count -eq 200 -and $log -match 'Active MPI processes:\s+2\b' -and
        $log -match 'Steps scheduled:\s+200\b' -and $log -notmatch 'Message truncated') "Registro incompleto en $label."
    for ($k=1; $k -le 200; $k++) {
        Must ([int]$steps[$k-1].Groups[1].Value -eq $k) "Paso incorrecto en $label."
    }
    $params = Get-Content -LiteralPath (Join-Path $result 'run_parameters.txt') -Raw
    $load = [regex]::Match($params, '(?i)\bBOX_FACE_2\s*=\s*([^,]+)')
    Must ($load.Success -and $params -match '\bTIME_STEPS\s*=\s*200\b') "Parametros incompletos en $label."
    $value = [double]::Parse(($load.Groups[1].Value -replace '[Dd]', 'E'), [Globalization.CultureInfo]::InvariantCulture)
    $expected = if ($label -eq 'original') { 1e8 } else { 5e7 }
    Must ($value -eq $expected) "Carga incorrecta en $label."
    Copy-Item -LiteralPath (Join-Path $result 'run_parameters.txt') -Destination (Join-Path $proof "$label-parameters.txt")
    Copy-Item -LiteralPath $used -Destination (Join-Path $proof "$label-used.nml")
    if ($HostedTest) {
        # Only the disposable CI run archives full fields for offline analysis.
        $series = Join-Path $env:GITHUB_WORKSPACE "desktop-series\$label"
        [void](New-Item -ItemType Directory -Path $series -Force)
        Copy-Item -LiteralPath $result -Destination $series -Recurse
        Copy-Item -LiteralPath $logPath,$used -Destination $series
    }
    $files = @(Get-ChildItem -LiteralPath $result -File -Filter '*.vtk')
    Must ($files.Count -eq 200) "Se esperaban 200 VTK en $label."
    $manifest = @(foreach ($k in 1..200) {
        $vtk = Join-Path $result "Results_$k.vtk"
        Must ((Get-Item -LiteralPath $vtk).Length -gt 0) "VTK vacio en $k."
        [pscustomobject]@{step=$k;sha256=(Digest $vtk)}
    })
    $manifest | Export-Csv -LiteralPath (Join-Path $proof "$label-vtk.csv") -NoTypeInformation -Encoding UTF8
    Copy-Item -LiteralPath $profilePath -Destination (Join-Path $proof "$label-profile.json")
    $state[$label] = [ordered]@{load_pa=$value; dlls=@($ranks.Values); profile=$profile; steps=$manifest.Count; first=$manifest[0].sha256
        last=$manifest[199].sha256; nml=(Digest $used); log=(Digest $logPath); seconds=[math]::Round($watch.Elapsed.TotalSeconds,2)}
    Checked $label
}
try {
    Stage '1/8  Equipo e integridad del instalador'
    Write-Host "Carpeta de esta prueba  $dest"
    foreach ($item in @($program,$reg)+$links) {
        Must (!(Test-Path -LiteralPath $item)) 'Ya existe BESLE 2.1.1, su registro o un acceso. Utilice un equipo de prueba limpio.'
    }
    Add-Type -TypeDefinition @'
public static class TrialCpu {
    [System.Runtime.InteropServices.DllImport("kernel32.dll")]
    public static extern bool IsProcessorFeaturePresent(uint feature);
}
'@
    Must ([TrialCpu]::IsProcessorFeaturePresent(39)) 'El perfil de prueba requiere AVX.'
    $pin = Get-Content (Join-Path $here 'desktop-package.json') -Raw | ConvertFrom-Json
    $setup = Join-Path $here 'BESLE-2.1.1-Windows-x64-Setup.exe'
    Must ($pin.commit -eq 'f4357227fb406e251fdd1fa44f313f062b96928c') 'Identidad incorrecta en commit.'
    Must ($pin.installer -eq 'CCAAC8F6DB370ADF8DF9EF914D32F0166922878D708C22504ACB02D4E41D562C') 'Identidad incorrecta en installer.'
    Must ($pin.binary -eq 'B9F2C66A115379C9E4E17EA732E41EF7420633BFAC7B4677CBA16CD1BB5BFB54') 'Identidad incorrecta en binary.'
    Must ($pin.launcher -eq '38923F75A69FE84B3A4B443AE91E1EDB365C48F4EEFA84B34ADCDE0EEB7BFA38') 'Identidad incorrecta en launcher.'
    Must ($pin.openblas -eq '4B5CBEE2ABA54A599A031023DCC0D99EBD24988954FE094CF59ED76C004781F6') 'Identidad incorrecta en openblas.'
    Must ($pin.run -eq '52074328003') 'Identidad incorrecta en run.'
    Must ($pin.artifact -eq '17961284940') 'Identidad incorrecta en artifact.'
    Must ((Digest $setup) -eq $pin.installer) 'El instalador no coincide con la revision probada.'
    $state.package = $pin
    $state.mpi_before = Test-Path -LiteralPath $mpiexec
    Checked 'pinned_package'
    foreach ($v in @('OPENBLAS_CORETYPE','BESLE_STRESS_RECOVERY','BESLE_DRM_MASS','BESLE_STATIC_SOLVER','BESLE_LOCAL_SHARED_CPU','BESLE_MAX_STEPS','BESLE_CONFIG_FILE','BESLE_LAB_OPTION','BESLE_TRACE_ASSEMBLY','BESLE_FRONT_AUDIT')) {
        Remove-Item -LiteralPath "Env:\$v" -ErrorAction SilentlyContinue
    }
    Stage '2/8  Instalacion y accesos'
    $extra = if ($HostedTest) { ' /VERYSILENT /SUPPRESSMSGBOXES' } else { '' }
    if (!$HostedTest) {
        Write-Host 'Instalador de prueba sin firma. Mantenga la carpeta propuesta y el acceso del escritorio.'
        Write-Host 'Deje Launch BESLE sin marcar. Microsoft MPI se instala si hace falta y se conserva.'
    }
    $setupArgs = '/NORESTART /TASKS=desktopicon /LOG="' + (Join-Path $dest 'instalacion.log') + '"' + $extra
    $p = Start-Process -FilePath $setup -ArgumentList $setupArgs -Wait -PassThru
    Must ($p.ExitCode -eq 0) "El instalador devolvio $($p.ExitCode). Consulte instalacion.log antes de continuar."
    Must ((Digest $solver) -eq $pin.binary -and (Digest $launcher) -eq $pin.launcher -and
        (Get-ItemProperty -LiteralPath $reg).DisplayVersion -eq '2.1.1') 'Los archivos instalados o el registro difieren.'
    $removeHash = Digest $uninst
    $mpiHash = Digest $mpiexec
    $shell = New-Object -ComObject WScript.Shell
    foreach ($item in $links) {
        Must ((Test-Path -LiteralPath $item) -and $shell.CreateShortcut($item).TargetPath -eq (Join-Path $program 'run-besle.cmd')) 'Acceso directo incorrecto o ausente.'
    }
    Checked 'installed_and_shortcuts'
    if (!$HostedTest) {
        Write-Host 'Abra BESLE desde Inicio y desde el escritorio, de uno en uno. Cierre cada ventana al ver el menu.'
        $answer = Read-Host 'Si ambos mostraron el menu, escriba SI. Si alguno fallo, escriba NO'
        Must ($answer -eq 'SI') 'No se confirmaron los dos accesos.'
        $state.shortcut_confirmation = 'user_confirmed'
        Checked 'interactive_shortcuts'
    }
    Stage '3/8  Archivos, MPI, Quick, P1-A, P2-A y P2-B'
    $target = @()
    if (!$HostedTest) { $target += '-RequireWindows11X64' }
    $root = Join-Path $work 'Control'
    & $psExe -NoProfile -ExecutionPolicy Bypass -File (Join-Path $here 'Validate-BESLE.ps1') -App $program -ExpectedCommit $pin.commit -OutputRoot $root -Fixtures (Join-Path $here "config") @target
    $ret = $LASTEXITCODE
    Must (Test-Path -LiteralPath $root) "El verificador no inicio. Codigo de salida $ret."
    $jsons = @(Get-ChildItem -LiteralPath $root -Recurse -File -Filter 'validation.json')
    Must ($jsons.Count -eq 1) 'No se genero validation.json.'
    Copy-Item -LiteralPath $jsons[0].FullName -Destination $proof
    $regression = Get-Content -LiteralPath $jsons[0].FullName -Raw | ConvertFrom-Json
    Must ($ret -eq 0 -and $regression.status -eq 'regression_passed' -and $regression.checked_files -gt 0 -and
        $regression.windows11_native_x64 -eq $native -and $regression.binary_sha256 -eq $pin.binary) 'Fallo en las pruebas iniciales.'
    Must ($regression.openblas_sha256 -eq $pin.openblas) 'OpenBLAS no corresponde al paquete.'
    $state.guide_p2_pass = ($regression.cases.P2A.guide_mean_pass -eq $true -and
        $regression.cases.P2B.guide_mean_pass -eq $true)
    $state.p0_archive_checked = $false
    Checked 'quick_and_reference_cases'
    Stage '4/8  Proyecto con espacios y carga original'
    $project = Create-Project 'Caso con espacios'
    $config = Join-Path $project 'BESLE.nml'
    $txt = [IO.File]::ReadAllText($config)
    $mod = $txt.Replace('1.0000000000000000d8','5.0000000000000000d7')
    Must ($txt -ne $mod -and $txt.Contains('mpi_processes = 2') -and $txt.Contains('time_steps = 200')) 'Plantilla inesperada.'
    Check-P0 'original' 'Reproducible'
    Stage '5/8  Media carga en los dos perfiles e historial'
    [IO.File]::WriteAllText($config,$mod,$utf8NoBom)
    Check-P0 'mitad' 'Reproducible'
    Must ($state.original.first -ne $state.mitad.first) 'El primer VTK no cambio al editar la carga.'
    Check-P0 'normal' 'Standard'
    Must ($state.mitad.nml -eq $state.normal.nml -and $state.original.nml -ne $state.normal.nml) 'Configuracion incorrecta entre perfiles.'
    $archives = @(Get-ChildItem -LiteralPath (Join-Path $project 'history') -Directory)
    Must ($archives.Count -eq 2) 'Falta un historial.'
    foreach ($key in @('original','mitad')) {
        $items = @($archives | Where-Object { (Digest (Join-Path $_.FullName 'BESLE-used.nml')) -eq $state[$key].nml })
        Must ($items.Count -eq 1) 'Historial de configuracion incorrecto.'
        $folder = $items[0].FullName
        Must ((Digest (Join-Path $folder 'BESLE.log')) -eq $state[$key].log) 'Cambio el registro archivado.'
        foreach ($row in (Import-Csv -LiteralPath (Join-Path $proof "$key-vtk.csv"))) {
            Must ((Digest (Join-Path $folder "Results\Results_$($row.step).vtk")) -eq $row.sha256) 'Cambio un VTK archivado.'
        }
    }
    Checked 'history_400_vtk'
    Stage '6/8  Material, General y Polycrystal'
    $project = Create-Project 'Generadores'
    function Invoke-GeneratedHelper {
      param([string]$Directory, [string]$FileName)
      Push-Location $Directory
      try {
        & $cmdExe /d /c "$FileName < nul"
        $exitCode = $LASTEXITCODE
      }
      finally {
        Pop-Location
      }
      if ($exitCode -ne 0) {
        throw "$FileName failed with exit code $exitCode"
      }
    }

    $auxiliaryExecutables = @(
      "BESLE-Material.exe",
      "BESLE-General.exe",
      "BESLE-Polycrystal-Structure.exe",
      "BESLE-Polycrystal-Mesh.exe"
    )
    $hashesBefore = @{}
    foreach ($name in $auxiliaryExecutables) {
      $hashesBefore[$name] = (Get-FileHash -LiteralPath (Join-Path $program $name) -Algorithm SHA256).Hash
    }

    $material = Join-Path $project "Material"
    Invoke-GeneratedHelper -Directory $material -FileName "run-material.cmd"
    $materialOutput = Join-Path $material "Data\Isotropic\Material_9.dat"
    $materialDefaultHash = (Get-FileHash -LiteralPath $materialOutput -Algorithm SHA256).Hash
    $materialConfig = Join-Path $material "Material.nml"
    $text = [IO.File]::ReadAllText($materialConfig)
    $modified = $text.Replace("2.0000000000000000d5", "1.0000000000000000d5")
    if ($modified -eq $text) { throw "Material.nml did not contain the expected E value." }
    [IO.File]::WriteAllText($materialConfig, $modified, $utf8NoBom)
    Invoke-GeneratedHelper -Directory $material -FileName "run-material.cmd"
    if ((Get-FileHash -LiteralPath $materialOutput -Algorithm SHA256).Hash -eq $materialDefaultHash) {
      throw "Editing Material.nml did not change Material_9.dat."
    }
    if (@(Get-ChildItem -LiteralPath (Join-Path $material "history") -Filter "Material_9.dat" -File -Recurse).Count -eq 0) {
      throw "The previous material output was not archived."
    }

    $general = Join-Path $project "Mesh\General"
    Invoke-GeneratedHelper -Directory $general -FileName "run-general.cmd"
    $generalOutput = Join-Path $general "BCs\BCs_DAT\BCs_2.dat"
    $generalDefaultHash = (Get-FileHash -LiteralPath $generalOutput -Algorithm SHA256).Hash
    $generalConfig = Join-Path $general "General.nml"
    $text = [IO.File]::ReadAllText($generalConfig)
    $modified = $text.Replace("1.0d2", "5.0d1")
    if ($modified -eq $text) { throw "General.nml did not contain the expected traction value." }
    [IO.File]::WriteAllText($generalConfig, $modified, $utf8NoBom)
    Invoke-GeneratedHelper -Directory $general -FileName "run-general.cmd"
    if ((Get-FileHash -LiteralPath $generalOutput -Algorithm SHA256).Hash -eq $generalDefaultHash) {
      throw "Editing General.nml did not change BCs_2.dat."
    }
    if (@(Get-ChildItem -LiteralPath (Join-Path $general "history") -Filter "BCs_2.dat" -File -Recurse).Count -eq 0) {
      throw "The previous general-mesh output was not archived."
    }

    $polycrystal = Join-Path $project "Mesh\Polycrystal"
    $polyConfig = Join-Path $polycrystal "Polycrystal.nml"
    $text = [IO.File]::ReadAllText($polyConfig)
    $text = $text.Replace("ngrains_x = 3", "ngrains_x = 2")
    $text = $text.Replace("ngrains_y = 4", "ngrains_y = 1")
    $text = $text.Replace("ngrains_z = 8", "ngrains_z = 1")
    [IO.File]::WriteAllText($polyConfig, $text, $utf8NoBom)
    Invoke-GeneratedHelper -Directory $polycrystal -FileName "run-polycrystal.cmd"
    $polyOutput = Join-Path $polycrystal "Export\Mesh.dat"
    $polyDefaultHash = (Get-FileHash -LiteralPath $polyOutput -Algorithm SHA256).Hash
    $text = [IO.File]::ReadAllText($polyConfig)
    $modified = $text.Replace("x_max = 15.0", "x_max = 12.0")
    if ($modified -eq $text) { throw "Polycrystal.nml did not contain the expected x_max value." }
    [IO.File]::WriteAllText($polyConfig, $modified, $utf8NoBom)
    Invoke-GeneratedHelper -Directory $polycrystal -FileName "run-polycrystal.cmd"
    if ((Get-FileHash -LiteralPath $polyOutput -Algorithm SHA256).Hash -eq $polyDefaultHash) {
      throw "Editing Polycrystal.nml did not change Mesh.dat."
    }
    if (@(Get-ChildItem -LiteralPath (Join-Path $polycrystal "history") -Filter "Mesh.dat" -File -Recurse).Count -eq 0) {
      throw "The previous polycrystal output was not archived."
    }

    foreach ($name in $auxiliaryExecutables) {
      $currentHash = (Get-FileHash -LiteralPath (Join-Path $program $name) -Algorithm SHA256).Hash
      if ($currentHash -ne $hashesBefore[$name]) {
        throw "$name changed while editing runtime configuration."
      }
    }

    foreach ($tool in @("Material", "General", "Polycrystal")) {
      $toolDirectory = switch ($tool) {
        "Material" { $material }
        "General" { $general }
        "Polycrystal" { $polycrystal }
      }
      foreach ($suffix in @("$tool-used.nml", "$tool.log")) {
        if (-not (Test-Path -LiteralPath (Join-Path $toolDirectory $suffix) -PathType Leaf)) {
          throw "$tool did not preserve $suffix."
        }
      }
    }
    Checked 'reconfigured_generators'
    Stage '7/8  Inventario y retiro de esta copia de prueba'
    $before = Join-Path $proof 'antes.csv'
    $after = Join-Path $proof 'despues.csv'
    $state.files_before = Inventory $work $before
    Must ((Digest $uninst) -eq $removeHash -and (Digest $solver) -eq $pin.binary -and
        (Digest $launcher) -eq $pin.launcher) 'La instalacion cambio. Se cancela el retiro.'
    if (!$HostedTest) {
        Write-Host 'Se abrira el asistente para desinstalar solo la copia de prueba BESLE 2.1.1. Conserve los proyectos.'
    }
    $removeArgs = '/NORESTART /LOG="' + (Join-Path $dest 'retiro.log') + '"' + $extra
    $p = Start-Process -FilePath $uninst -ArgumentList $removeArgs -Wait -PassThru
    Must ($p.ExitCode -eq 0) 'Se cancelo o fallo la desinstalacion.'
    for ($i=0; $i -lt 30 -and (Test-Path -LiteralPath $program); $i++) { Start-Sleep -Seconds 1 }
    foreach ($item in @($program,$reg)+$links) { Must (!(Test-Path -LiteralPath $item)) 'Quedo un elemento de la instalacion.' }
    Must ((Digest $mpiexec) -eq $mpiHash -and (Digest $mpi) -eq $regression.mpi_sha256) 'MS-MPI cambio.'
    Checked 'removed_only_test_install'
    Stage '8/8  Conservacion de los proyectos'
    $state.files_after = Inventory $work $after
    Must ($state.files_before -eq $state.files_after -and (Digest $before) -eq (Digest $after)) 'Los inventarios son diferentes.'
    Checked 'projects_preserved'
    $state.desktop_verified = [bool]$native
    $state.status = if ($HostedTest) { 'server_test_passed' } else { 'windows11_desktop_test_passed' }
    Write-Host 'Prueba de instalacion y proyectos completada. Las referencias historicas P0 y P2 se evaluan por separado.'
} catch {
    $state.status='failed'
    $state.line = $_.InvocationInfo.ScriptLineNumber
    $state.error = $_.Exception.Message
    Write-Host $state.error -ForegroundColor Red
    throw
} finally {
    $state.finished_utc=[DateTime]::UtcNow.ToString('o')
    Save-Status
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    [IO.Compression.ZipFile]::CreateFromDirectory($proof,$zipOut)
    Write-Host "Resultado local  $zipOut"
    if ($HostedTest) {
        Copy-Item -LiteralPath $proof -Destination (Join-Path $env:GITHUB_WORKSPACE 'desktop-evidence') -Recurse
    } else { Start-Process explorer.exe -ArgumentList ('"' + $dest + '"') }
}
