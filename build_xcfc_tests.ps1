# build_xcfc_tests.ps1 -- rebuild ALL focused XCFC test harnesses.
#
# Test sources live in src/tests/ and include production headers via -I src.
# The production executable itself is built by build_xcfc.ps1.
param(
    [switch]$Portable,
    [string]$OutDir = "",
    [switch]$GroupAOnly,
    [switch]$RunGroupA
)

$ErrorActionPreference = "Stop"
$gxx = (Get-Command g++ -ErrorAction Stop).Source
Write-Host "Using compiler: $gxx"

$flags = @("-O3","-march=native","-fopenmp","-static","-std=c++17",
           "-Wall","-Wextra","-I","$PSScriptRoot\src")
if ($Portable) {
    $flags = @("-O2","-fopenmp","-std=c++17","-Wall","-Wextra",
               "-I",(Join-Path $PSScriptRoot "src"))
}
if (-not $OutDir) { $OutDir = $PSScriptRoot }
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
$s = Join-Path $PSScriptRoot "src"
$t = Join-Path $s "tests"

# target name -> source list (first entry is the harness TU)
$targets = [ordered]@{
  "xcfc_test"                  = @("tests/xcfc_test.cpp","xcfc.cpp")
  "xcfc_tov_test"              = @("tests/xcfc_tov_test.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_prim_test"             = @("tests/xcfc_prim_test.cpp","xcfc_prim.cpp")
  "xcfc_strange_eos_test"      = @("tests/xcfc_strange_eos_test.cpp","xcfc_prim.cpp")
  "xcfc_strange_tov_test"      = @("tests/xcfc_strange_tov_test.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_prim_negp_sweep"       = @("tests/xcfc_prim_negp_sweep.cpp","xcfc_prim.cpp")
  "xcfc_exact_j_test"          = @("tests/xcfc_exact_j_test.cpp","xcfc_prim.cpp")
  "xcfc_id_test"               = @("tests/xcfc_id_test.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_id_status_test"        = @("tests/xcfc_id_status_test.cpp")
  "xcfc_gradh_status_test"     = @("tests/xcfc_gradh_status_test.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_isotropy_test"         = @("tests/xcfc_isotropy_test.cpp","xcfc.cpp")
  "xcfc_mixed_eos_test"        = @("tests/xcfc_mixed_eos_test.cpp","xcfc_evolve.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_mixed_evolve_test"     = @("tests/xcfc_mixed_evolve_test.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_cohesive_evolve_test"  = @("tests/xcfc_cohesive_evolve_test.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_tensile_test"          = @("tests/xcfc_tensile_test.cpp","xcfc_evolve.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_tensile_material_test" = @("tests/xcfc_tensile_material_test.cpp","xcfc_evolve.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_material_av_test"      = @("tests/xcfc_material_av_test.cpp","xcfc_evolve.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_av_switch_test"        = @("tests/xcfc_av_switch_test.cpp","xcfc_evolve.cpp","xcfc_combustion.cpp","xcfc_surface.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_combustion_test"       = @("tests/xcfc_combustion_test.cpp","xcfc_combustion.cpp","xcfc_prim.cpp")
  "xcfc_combustion_evolve_test"= @("tests/xcfc_combustion_evolve_test.cpp","xcfc_evolve.cpp","xcfc_combustion.cpp","xcfc_vector.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_prim.cpp","xcfc_tov.cpp","xcfc.cpp","xcfc_rr_bt_bridge.cpp","xcfc_rr_bt.cpp")
  "xcfc_surface_test"          = @("tests/xcfc_surface_test.cpp","xcfc_surface.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_surface_id_test"       = @("tests/xcfc_surface_id_test.cpp","xcfc_surface.cpp","xcfc_id.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_binary_relax_test"     = @("tests/xcfc_binary_relax_test.cpp","xcfc_binary_relax.cpp")
  "xcfc_binary_id_test"        = @("tests/xcfc_binary_id_test.cpp","xcfc_binary_id.cpp","xcfc_binary_relax.cpp","xcfc_id.cpp","xcfc_surface.cpp","xcfc_tov.cpp","xcfc_prim.cpp","xcfc.cpp")
  "xcfc_vector_test"           = @("tests/xcfc_vector_test.cpp","xcfc_vector.cpp","xcfc.cpp")
}
# xcfc_rr_bt_test and xcfc_rr_bt_bridge_test keep their stricter flag set below.

# Group A is the explicit list of non-physical, non-evolve checks.  The default
# remains build-all for local compatibility.  -RunGroupA implies -GroupAOnly;
# there is intentionally no unguarded run-all mode.
$groupA = @(
    "xcfc_av_switch_test",
    "xcfc_binary_relax_test",
    "xcfc_cohesive_evolve_test",
    "xcfc_combustion_test",
    "xcfc_exact_j_test",
    "xcfc_gradh_status_test",
    "xcfc_id_status_test",
    "xcfc_isotropy_test",
    "xcfc_material_av_test",
    "xcfc_mixed_eos_test",
    "xcfc_prim_test",
    "xcfc_rr_bt_bridge_test",
    "xcfc_rr_bt_test",
    "xcfc_strange_eos_test",
    "xcfc_tensile_test",
    "xcfc_tov_test"
)
if ($RunGroupA) { $GroupAOnly = $true }
$selected = if ($GroupAOnly) { $groupA } else { @($targets.Keys) }

foreach ($name in $targets.Keys) {
    if ($name -notin $selected) { continue }
    $output = Join-Path $OutDir "$name.exe"
    $sourcePaths = @($targets[$name] | ForEach-Object { Join-Path $s $_ })
    & $gxx @flags -o $output @sourcePaths
    if ($LASTEXITCODE -ne 0) { Write-Error "$name build failed"; exit 1 }
    Write-Host "Built $output"
}

if ((-not $GroupAOnly) -or ("xcfc_rr_bt_test" -in $selected)) {
    $output = Join-Path $OutDir "xcfc_rr_bt_test.exe"
    & $gxx @flags -Werror -pedantic -o $output `
        (Join-Path $t "xcfc_rr_bt_test.cpp") (Join-Path $s "xcfc_rr_bt.cpp")
    if ($LASTEXITCODE -ne 0) {
        Write-Error "xcfc_rr_bt_test build failed"; exit 1
    }
    Write-Host "Built $output"
}

if ((-not $GroupAOnly) -or ("xcfc_rr_bt_bridge_test" -in $selected)) {
    $output = Join-Path $OutDir "xcfc_rr_bt_bridge_test.exe"
    & $gxx @flags -Werror -pedantic -o $output `
        (Join-Path $t "xcfc_rr_bt_bridge_test.cpp") `
        (Join-Path $s "xcfc_rr_bt_bridge.cpp") `
        (Join-Path $s "xcfc_rr_bt.cpp") (Join-Path $s "xcfc_tov.cpp") `
        (Join-Path $s "xcfc_prim.cpp") (Join-Path $s "xcfc.cpp")
    if ($LASTEXITCODE -ne 0) {
        Write-Error "xcfc_rr_bt_bridge_test build failed"; exit 1
    }
    Write-Host "Built $output"
}
Write-Host ($(if ($GroupAOnly) { "All Group A test harnesses built." }
                 else { "All test harnesses built." }))

if ($RunGroupA) {
    $runner = Join-Path $PSScriptRoot "tools/run_unit_checks.py"
    & python $runner --bin-dir $OutDir --threads 2
    if ($LASTEXITCODE -ne 0) { Write-Error "Group A checks failed"; exit 1 }
}
