[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)][string]$SequenceDir,
    [Parameter(Mandatory = $true)][string]$OutputDir,
    [string]$Executable = (Join-Path $PSScriptRoot '../build/replay.exe')
)

$ErrorActionPreference = 'Stop'
$sequence = (Resolve-Path -LiteralPath $SequenceDir).ProviderPath
foreach ($name in @('tf_static.launch', 'mti3dk/imu.txt', 'x36d/gnss.txt')) {
    if (-not (Test-Path -LiteralPath (Join-Path $sequence $name) -PathType Leaf)) {
        throw "Missing SNAIL input: $name"
    }
}
foreach ($name in @('xt32', 'ars548/points')) {
    $clouds = Join-Path $sequence $name
    if (-not (Test-Path -LiteralPath $clouds -PathType Container) -or
        -not (Get-ChildItem -LiteralPath $clouds -Filter '*.pcd' -File | Select-Object -First 1)) {
        throw "Missing SNAIL point clouds: $name"
    }
}
if (-not (Test-Path -LiteralPath $Executable -PathType Leaf)) {
    throw "Build replay first or set -Executable: $Executable"
}
$exe = (Resolve-Path -LiteralPath $Executable).ProviderPath
$model = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../models/gru_11.txt')).ProviderPath
$expected = 'd34e7d56ecfab07494b35d0f1be3cbacfded93dc55e73a53882940f6f9be09a4'
if ((Get-FileHash -LiteralPath $model -Algorithm SHA256).Hash -ne $expected) {
    throw 'The GRU weights do not match the reference model.'
}
$config = Join-Path $PSScriptRoot '../config/proposed.json'
$settings = Get-Content -LiteralPath $config -Raw | ConvertFrom-Json

$out = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDir)
if (Test-Path -LiteralPath $out) { throw "Choose a new output directory: $out" }
New-Item -ItemType Directory -Path $out | Out-Null

$previous = @{}
try {
    foreach ($item in (Get-ChildItem Env: | Where-Object Name -Match '^(SNAIL_|B_|C_)')) {
        $previous[$item.Name] = $item.Value
        Remove-Item -LiteralPath "Env:$($item.Name)"
    }
    foreach ($setting in $settings.PSObject.Properties) {
        if (-not $previous.ContainsKey($setting.Name)) { $previous[$setting.Name] = $null }
        [Environment]::SetEnvironmentVariable($setting.Name, [string]$setting.Value)
    }
    if (-not $previous.ContainsKey('C_MODEL')) { $previous['C_MODEL'] = $null }
    [Environment]::SetEnvironmentVariable('C_MODEL', $model)
    & $exe $sequence $out uniform 512 normal
    if ($LASTEXITCODE -ne 0) { throw "Replay exited with code $LASTEXITCODE." }
} finally {
    foreach ($name in $previous.Keys) {
        if ($null -eq $previous[$name]) {
            Remove-Item -LiteralPath "Env:$name" -ErrorAction SilentlyContinue
        } else {
            [Environment]::SetEnvironmentVariable($name, $previous[$name])
        }
    }
}

