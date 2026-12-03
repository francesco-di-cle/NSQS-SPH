# run_qsqs_binary.ps1 -- thin merger launcher over the project-wide config.
#
# The production physics defaults of a merger are compiled into the
# executable.  configs/merger.cfg carries the output cadence and is the place
# for overrides that apply to every run (edit THAT file to change them, for
# all runs at once); this script only supplies the per-run choices: which
# stars, which orbit, which grid, how long, and where the output goes.  A/B
# control arms select a different config file:
#
#   configs/merger.cfg               compiled defaults (equilibrium import +
#                                    Balsara/time-dependent AV) + output cadence
#   configs/merger_legacy_av.cfg     control arm: equilibrium import, constant
#                                    AV coefficients
#   configs/merger_legacy_import.cfg control arm: frozen-geometry import
#                                    (--no-bin-eq-rescale) and constant AV
#                                    coefficients
#
# BUILD THE STARS FIRST.  Star files are not part of this repository, so the
# default -StarA / -StarB paths name files that do not exist after cloning.
# Build the two stars with the executable's `star` route (see
# docs/EXAMPLES_XCFC.md) and pass their paths with -StarA and -StarB.
#
# The exe records the config path, its FNV-1a-64 hash, and the expanded
# tokens in the run receipt; this script additionally records the exe
# SHA-256, because argv alone does not identify a binary.
#
# Example:
#   powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_qsqs_binary.ps1 `
#     -StarA stars\A.xstar -StarB stars\B.xstar -Tag MYRUN -Tmax 180
param(
    [string]$Exe     = ".\xcfc_evolve_eqrescale.exe",
    [string]$Config  = "configs\merger.cfg",
    [string]$StarA   = "stars\QS_ABPR_Mg1p2_N1200_n48.xstar",
    [string]$StarB   = "stars\QS_ABPR_Mg1p4_N1418_n48.xstar",
    # Orbit, for the default star pair: sep 18.5 = 1.29x contact; vfac 0.6 is
    # a DELIBERATE sub-circular eccentric capture -- with --gw-reaction off
    # (the default; radiation reaction is not certified) a circular orbit
    # would never merge.  The measured circular fraction at this separation
    # is ~0.78 (trajectory fit of a development run whose output is not part
    # of this repository); quote the eccentricity, do not call these runs
    # quasi-circular inspirals.
    [double]$Sep     = 18.5,
    [double]$Vfac    = 0.6,
    [int]   $GridN   = 64,
    [double]$Lbox    = 40.0,
    [double]$Tmax    = 180.0,
    [int]   $MaxSteps = 40000,
    [int]   $Threads = 6,
    [Parameter(Mandatory=$true)][string]$Tag,
    [string]$OutDir  = ""
)

if ($OutDir -eq "") { $OutDir = "runs\$Tag" }

if (-not (Test-Path $Exe)) {
    Write-Error "run_qsqs_binary: executable not found: $Exe"
    exit 2
}
if (-not (Test-Path $Config)) {
    Write-Error "run_qsqs_binary: config not found: $Config"
    exit 2
}
$ExeHash = (Get-FileHash -Algorithm SHA256 $Exe).Hash
if (-not (Test-Path $OutDir)) {
    New-Item -ItemType Directory -Force $OutDir | Out-Null
}

# Invariant-culture formatting: a comma-decimal locale would otherwise turn
# 18.5 into "18,5", which the executable's strict parser refuses.
$inv = [System.Globalization.CultureInfo]::InvariantCulture
$FlagArgs = @("--binary-from-stars", $StarA, $StarB,
              "--config", $Config,
              "--n", $GridN.ToString($inv), "--Lbox", $Lbox.ToString($inv),
              "--sep", $Sep.ToString($inv), "--bin-vfac", $Vfac.ToString($inv),
              "--tmax", $Tmax.ToString($inv),
              "--max-steps", $MaxSteps.ToString($inv),
              "--snap-dir", $OutDir, "--field-dump", "$OutDir\fields.bin",
              "--tag", $Tag, "--outdir", $OutDir, "--threads", "$Threads")

Write-Host "run_qsqs_binary: exe SHA-256 $ExeHash"
Write-Host "run_qsqs_binary: config $Config"
Write-Host "run_qsqs_binary: $Exe $($FlagArgs -join ' ')"
"exe=$Exe`nexe_sha256=$ExeHash`nconfig=$Config`nargv=$($FlagArgs -join ' ')" |
    Out-File -Encoding utf8 (Join-Path $OutDir "launcher_provenance.txt")
& $Exe @FlagArgs
$rc = $LASTEXITCODE
if ($null -eq $rc) { $rc = 1 }
exit $rc
