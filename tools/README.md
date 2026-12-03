# tools/ — what to run, and when

Nothing in this folder runs automatically DURING a simulation; the C++
drivers write receipts and CSVs and stop there (no Python dependency at run
time, by design). The post-run entry points are two commands, both for XCFC
runs:

```powershell
python tools\run_report.py runs\<TAG>     # the unified report
python tools\explain_run.py runs\<TAG>    # the focused plain-language narrative
```

`run_report.py` reads the receipts and hands each physics question to the
tool below that owns it. `explain_run.py` reads the receipts, states what
physics was on, what happened, and how the books closed — every sentence
backed by a named receipt key — and, on a burning run, it computes and stores
the delivered-front-speed verdict (`burnfront_verdict.json`) by itself.
Everything else here is for going deeper on one question.

## Per-run tools (the ones a user needs)

| tool | question it answers |
|---|---|
| `run_report.py` | the unified report: one command that points the tools below at one run; XCFC runs |
| `explain_run.py` | "what happened in this run?" — the plain-language narrative; XCFC runs |
| `xcfc_burnfront.py` | delivered vs prescribed burning-front speed (auto-invoked by explain_run; run directly for `--min-dt`/`--receipt` control) |
| `gr_ejecta.py` | XCFC unbound (ejecta) rest mass, eps criterion, radius-gated |
| `xcfc_gw_flux.py` | quadrupole GW flux of an XCFC binary run; writes `gw.flux.csv` and `gw.flux.json` next to `gw.csv` |
| `xcfc_gw_plot.py` | distance-scaled GW profile and irregular-time log-power spectrogram from the flux CSV and JSON |
| `qs_ejecta.py` | per-species ejecta + quark sub-surface budget |
| `qs_subsurface.py` | how much strange matter sits below its own surface density |
| `qs_pairing.py` | SPH tensile-instability (particle pairing) diagnostic |
| `remnant_profile.py` | azimuthally averaged remnant density profile, R_peak |
| `remnant_fate.py` | is the remnant ringing about equilibrium or drifting? |
| `remnant_omega_profile.py` | Ω(r) rotation profile of a merger remnant, the J-redistribution rate and an order-of-magnitude effective viscosity, from snapshots |
| `tidal_love.py` | tidal Love number (k2, Lambda): one entry point that compares the analytic and the measured route |
| `tidal_love_tov.py` | analytic k2 and Lambda from the EOS and central density (TOV plus the l=2 tidal equation) |
| `tidal_love_measure.py` | k2 and Lambda of each star of a binary, measured from pre-contact inspiral snapshots |
| `analyze_ignition.py` | Newtonian `--burn-diag` per-ignition CSV analysis |
| `radial_modes.py` | relativistic l=0 eigenmode solver (verification reference) |
| `structure.py` | KL2002 stellar-structure verification (SPEC §§1–3, 9) |
| `run_qsqs_binary.ps1` | thin merger launcher over `configs/merger.cfg` |

Movies live in `analysis/` (`make_movie_views2.py`; see
`docs/MANUAL_MOVIES.md`).

`run_unit_checks.py` is not a post-run tool: it runs the automatic,
non-physical Group A checks (see `BUILDING.md`).

`xcfc_gw_flux.py` writes `gw.flux.csv` and `gw.flux.json` next to the run's
`gw.csv`. `xcfc_gw_plot.py` looks for `gw_flux.csv` and `gw_flux.json` in the
run directory by default, so pass the two files explicitly:

```powershell
python tools\xcfc_gw_flux.py runs\MYRUN\gw.csv
python tools\xcfc_gw_plot.py --run runs\MYRUN `
  --flux-csv runs\MYRUN\gw.flux.csv --report runs\MYRUN\gw.flux.json `
  --marker 105.086:contact --marker 180:post-merger-window
```

The figures go to `gw_profile.png` and `gw_spectrogram.png` in the run
directory, with a `gw_plot.json` sidecar. Each `--marker TIME[:LABEL]` draws a
vertical line at that code time; the two values above are examples, use the
times of your own run.

The profile uses the centered-valid flux interval for its cumulative curves.
The spectrogram uses the accepted irregular times directly, with trailing Hann
windows and no interpolation; its JSON sidecar records the Rayleigh resolution
and Hann bandwidth.  It is exploratory when the run contains only a few
independent windows.  Run `python tools\xcfc_gw_plot.py --selftest` to check the
irregular-time chirp and polarization-invariance contracts.
