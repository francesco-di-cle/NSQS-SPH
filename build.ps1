# build.ps1 — build the Newtonian engine, sph_newtonian (SPEC.md Sec. 13)
# Flags: -O3 -march=native -fopenmp -static -std=c++17, NO -ffast-math.
param(
    [switch]$Portable,
    [string]$OutDir = ""
)

$ErrorActionPreference = "Stop"

$gxx = $null
$cmd = Get-Command g++ -ErrorAction SilentlyContinue
if ($cmd) { $gxx = $cmd.Source }
if (-not $gxx) { Write-Error "g++ not found on PATH. Install a C++17 compiler with OpenMP (see BUILDING.md) and add its bin directory to PATH."; exit 1 }

Write-Host "Using compiler: $gxx"
$flags = @("-O3","-march=native","-fopenmp","-static","-std=c++17")
if ($Portable) {
    $flags = @("-O2","-fopenmp","-std=c++17","-Wall","-Wextra")
}
if (-not $OutDir) { $OutDir = $PSScriptRoot }
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
$output = Join-Path $OutDir "sph_newtonian.exe"
$source = Join-Path $PSScriptRoot "src/main.cpp"
& $gxx @flags -o $output $source
if ($LASTEXITCODE -ne 0) { Write-Error "build failed"; exit 1 }
Write-Host "Built $output"
