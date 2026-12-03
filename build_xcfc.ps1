# build_xcfc.ps1 -- the PRODUCTION XCFC build.  One executable, nothing else.
#
# Layout: src/*.cpp|hpp are the production sources; src/tests/ holds the
# focused test harnesses, rebuilt by build_xcfc_tests.ps1 when needed.
# This script writes only xcfc_evolve_eqrescale.exe.
# Flags per SPEC.md Sec. 13; never -ffast-math (it would delete the NaN/Inf
# guards the recovery and the conservation instruments depend on).
param(
    [switch]$Portable,
    [string]$OutDir = ""
)

$ErrorActionPreference = "Stop"
$gxx = (Get-Command g++ -ErrorAction Stop).Source
Write-Host "Using compiler: $gxx"

$flags = @("-O3","-march=native","-fopenmp","-static","-std=c++17",
           "-Wall","-Wextra")
if ($Portable) {
    $flags = @("-O2","-fopenmp","-std=c++17","-Wall","-Wextra")
}
if (-not $OutDir) { $OutDir = $PSScriptRoot }
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
$s = Join-Path $PSScriptRoot "src"
$output = Join-Path $OutDir "xcfc_evolve_eqrescale.exe"
$sources = @(
    (Join-Path $s "xcfc_main.cpp"),
    (Join-Path $s "xcfc_evolve.cpp"),
    (Join-Path $s "xcfc_binary_id.cpp"),
    (Join-Path $s "xcfc_binary_relax.cpp"),
    (Join-Path $s "xcfc_combustion.cpp"),
    (Join-Path $s "xcfc_vector.cpp"),
    (Join-Path $s "xcfc_id.cpp"),
    (Join-Path $s "xcfc_surface.cpp"),
    (Join-Path $s "xcfc_prim.cpp"),
    (Join-Path $s "xcfc_tov.cpp"),
    (Join-Path $s "xcfc.cpp"),
    (Join-Path $s "xcfc_rr_bt_bridge.cpp"),
    (Join-Path $s "xcfc_rr_bt.cpp")
)
& $gxx @flags -o $output @sources
if ($LASTEXITCODE -ne 0) { Write-Error "production build failed"; exit 1 }
Write-Host "Built $output"
Write-Host "Production selftest not run: this script only builds (the selftest builds physical initial data and calls evolve())."
