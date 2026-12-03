# Movies: the manual

One renderer serves every run of both engines:
`analysis/make_movie_views2.py`. It reads Newtonian (`sph_newtonian.exe`) and
relativistic (XCFC) run directories alike, decides everything from
`run_info.json` and the snapshots — never from guesses — and writes one MP4.
The machinery any movie must agree on (material colour convention, the
run-info parsers, the black-hole-formation stamp) lives in
`analysis/movie_common.py`, imported, never copied.

The older renderers `make_movie.py` (single-panel; replaced by
`--single`) and `make_movie_views.py` (the superseded 2×2 original) are
retired. The only capability that left with them is the
temperature movie: thermal history lives in `analysis/temperature.py`,
`diag.csv` and the receipts.

## Quick start

```powershell
# any run, either engine — 2x2 panels + mass strip:
python analysis\make_movie_views2.py --run runs\MYRUN

# one panel instead of four (same scales, strip, stamp — just larger):
python analysis\make_movie_views2.py --run runs\MYRUN --single polar

# a burning NS-QS run: hue = material, watch amber (nuclear) turn blue (quark)
python analysis\make_movie_views2.py --run runs\BURN --by-material --baryons
```

Output defaults to `<run>/movie_views_<mode>.mp4`
(`<run>/movie_<view>_<zoom>_<mode>.mp4` with `--single`).

`runs\MYRUN` and the other run directories named in this manual are
placeholders: substitute a run of your own.

## What the frame shows

```
+-----------------------------+-----------------------------+
| POLAR      (x-y, face-on)   | EQUATORIAL (x-z, edge-on)   |   close zoom
+-----------------------------+-----------------------------+
| POLAR, wide field           | EQUATORIAL, wide field      |   ejecta zoom
+-----------------------------+-----------------------------+
| FATE      M_BH | accreted | fluid | bound | UNBOUND       |
| MADE OF   from star 0 | from star 1 | nuclear | quark     |
| BARYONS   N_B | M_B_mn | E/A | E_chem | f_B|f_M | nb_gap  |
+-----------------------------------------------------------+
```

- Columns are viewing directions, rows are zoom levels. The two close panels
  share one fixed colour scale for the whole movie and the two wide panels
  share another, so brightness always means the same density.
- The strip rows appear only when the run carries the data: FATE needs a
  boundness criterion (see below), MADE OF needs the per-particle `star` /
  `spec` tags (v4 snapshots), BARYONS is on by default for `binary` runs and
  opt-in (`--baryons`) elsewhere.
- Every partition is mass-closure-checked every frame; the worst residual is
  printed at the end and any frame above 1e-10 Msun warns. On a run with
  escaper removal armed (`--remove-escapers`, XCFC binary route; the driver
  marks it in `run_info.json`), the evolver takes particles OUT of the box, so
  the closure includes the rest mass removed up to each frame's time (read
  from the run's `escaper_events.csv`) and the FATE row shows it as its own
  `REMOVED (n esc | n out)` cell — disjoint from UNBOUND, which is unbound
  mass still in the box. An armed run that never wrote its event file (killed
  before its receipt) warns once and its budget honestly fails to close.

`--single VIEW[:ZOOM]` renders exactly one of those panels — `polar`,
`equatorial` or `transverse`; `:close` (default) or `:wide` — with the same
grid, colour scale, opacity reference, strip, title and stamp. A single-panel
frame is the corresponding 2×2 panel, larger, not a re-normalised picture.

## The three field modes (`--mode`)

| mode | what a pixel is | use it for |
|---|---|---|
| `proj` (default) | mass-weighted mean density along the line of sight, g/cm³ | where the mass is; the diffuse tail and ejecta appear |
| `slice` | rho on a plane through the DENSEST particle, g/cm³, with the bold rho0 contour | paper-style figures, directly comparable to `plot_frames.py`; misses diffuse ejecta by construction |
| `column` | surface density Sigma = integral rho dl, g/cm² | "what you would see"; exact M4-spline line-of-sight integral |

An intermediate hue in `proj`/`column` can be a genuine mixture OR two pure
clumps stacked along the ray; use `--mode slice` when that distinction
matters.

## Colour by material (`--by-material`)

Hue = material, brightness = the field, on the same fixed scales. The
convention is fixed BY MATERIAL KIND, not by tag: quark/strange matter is
always BLUE, nuclear (pp/poly) always ORANGE/AMBER, resolved from the star
sidecars / XCFC receipts by `movie_common.material_cmaps`, so swapping the
star order cannot invert what a colour means. Needs v4 snapshots carrying
the `spec` tag; falls back to the ordinary render (with a note) when every
particle has one tag. On a burning run the mutable `spec` tag flips as the
front converts matter — this is the picture of the conversion front.

## Boundness: which criterion the FATE row uses

- **Newtonian runs**: `E = 0.5 v^2 + Phi_BH + Phi_self > 0`, ejecta.py's
  partition verbatim (movie and tool report the same object). The O(N²)
  self-potential sum is skipped for particles PROVEN bound by an O(N) bound;
  `--check-prefilter` audits that optimisation frame by frame.
- **XCFC runs** (marked in run_info.json): the Newtonian formula is REFUSED,
  not adapted — it would print a confident wrong number. The row uses the
  Killing energy per unit rest mass from the `snap_NNNN.eps` sidecars
  (`eps > 1.001`), the evolver's own criterion, labelled on the cell.
  `--ejecta-rmin KM` (default 25) gates it in radius because eps is a
  boundness statement only on the stationary exterior; the gate is printed
  on the UNBOUND cell. No sidecars → the cells say NOT MEASURED (a fallback
  would be a different quantity with the same units).
- `--remnant-radius KM` splits the bound mass at that radius from the
  densest bound particle. Opt-in on purpose: any such radius is a choice,
  and the chosen value is printed in the label.

## The black-hole-formation stamp

When the relativistic driver wrote a collapse marker into run_info.json
(the minimum lapse fell below the detector threshold), every frame at or
after that time gets a red banner reading "BLACK HOLE FORMED ... SIMULATION
NOT TRUSTWORTHY BEYOND THIS POINT" and a red cage. The banner marks the
lapse detector firing: the code has no apparent-horizon finder and no
excision, so it does not establish that a horizon formed, and those frames
are numerics, not physics. Frames before the marked time are
byte-identical to an unmarked render. A malformed marker warns once and
stamps nothing (inventing a time would mislabel valid frames). The wording
and drawing live in `movie_common` — one implementation for every renderer.

## Flag reference

| flag | default | meaning |
|---|---|---|
| `--run DIR` | required | the run directory |
| `--out PATH` | `<run>/movie_views_<mode>.mp4` | output file |
| `--mode proj\|slice\|column` | proj | field definition (table above) |
| `--single VIEW[:ZOOM]` | off | one panel instead of 2×2 |
| `--edge equatorial\|transverse` | equatorial | which edge-on view fills column 2 |
| `--by-material` | off | hue = `spec` tag (v4), material-kind colour convention |
| `--baryons` / `--no-baryons` | on for binary runs | the BARYONS strip row (SPEC §25 ledger) |
| `--no-masses` | off | skip the whole strip (and its O(N²) work) |
| `--span KM` | auto | half-width of the close panels |
| `--wide-span KM` | auto (99.5% of final mass) | half-width of the wide panels |
| `--range-dex` / `--wide-range-dex` | 4 / 7 | dex below each pair's peak; self-bound stars want ~0.3 |
| `--cmap NAME` | magma | colour ramp of the ordinary (not `--by-material`) render: `magma`, `rainbow` (black-purple-blue-cyan-green-yellow-red), or any matplotlib colormap name |
| `--rho0 CODE` | from run | slice-mode contour level (binary runs need it explicitly in `plot_frames`, here it is resolved when possible) |
| `--alpha-dex` | 6 | proj-mode fade of low column-mass pixels |
| `--every N` / `--fps N` / `--hold N` | 1 / 15 / 15 | frame subsampling / rate / final-frame repeat |
| `--grid N` | 320 | pixels per panel side |
| `--jobs N` | auto (≤5) | frames render in parallel; 1 = sequential |
| `--ejecta-rmin KM` | 25 | XCFC: radial gate on the eps-unbound cell (0 = ungated) |
| `--remnant-radius KM` | off | split bound into remnant/disc at R (a choice, printed) |
| `--check-prefilter` | off | audit the Newtonian O(N) bound against the full O(N²) sum |
| `--dpi N` | 110 | figure dpi |

## Worked examples

```powershell
# 1. Newtonian BH-star merge, defaults:
python analysis\make_movie_views2.py --run runs\MYRUN

# 2. Newtonian NS-QS binary with the burning front visible and the baryon ledger:
python analysis\make_movie_views2.py --run runs\NSQS_vis --by-material --span 40 --every 2 --fps 20

# 3. XCFC merger (collapse stamp + lapse cell appear automatically):
python analysis\make_movie_views2.py --run runs\NSQS_T250 `
  --mode proj --grid 240 --every 1 --span 30 --wide-span 58 --no-baryons --jobs 3

# 4. XCFC burning run, material front + baryons row:
python analysis\make_movie_views2.py --run runs\BURN --by-material --baryons --jobs 3

# 5. ONE large face-on panel (talk slide), same scales as the 2x2:
python analysis\make_movie_views2.py --run runs\BURN --single polar --by-material

# 6. ONE wide-field edge-on panel to follow the ejecta:
python analysis\make_movie_views2.py --run runs\B30 --single equatorial:wide

# 7. Paper-style density slices with the rho0 contour:
python analysis\make_movie_views2.py --run runs\B30 --mode slice --span 60

# 8. Self-bound (quark) stars span ~0.1 dex; open up the scale:
python analysis\make_movie_views2.py --run runs\QSQS --single polar --range-dex 0.3

# 9. Remnant/disc split, radius stated on the label:
python analysis\make_movie_views2.py --run runs\NSQS_vis --remnant-radius 25 --span 40

# 10. Audit the bound-mass prefilter once on a new run class:
python analysis\make_movie_views2.py --run runs\MYRUN --check-prefilter --every 40
```

## Troubleshooting

| symptom | meaning / fix |
|---|---|
| `no snapshots in <run>` | the run was launched without snapshot output (XCFC: `--snap-every N --snap-dir <outdir>`); receipts/diag are unaffected |
| `--by-material needs a v4 snapshot` | merge-mode snapshots carry no `spec` tag; drop the flag |
| falls back: "every particle carries material tag 0" | single-material run, or a mixed pair that never converted — nothing to colour |
| `NO fate cells / NOT MEASURED` | XCFC run without `.eps` sidecars: re-run with snapshots enabled or use `tools/gr_ejecta.py`'s receipt |
| `rho clamp-limited: NN% at h_max` on wide panels | diffuse-outflow density is set by the smoothing-length ceiling there; masses stay valid |
| red banner + cage on late frames | the collapse detector fired; those frames are numerics, not physics — the stamp is the feature |
| mass-closure warning on a frame | report it; the partitions are checked against the total every frame precisely so this cannot pass silently. One known benign case: an escaper-removal run whose `escaper_events.csv` is missing (the run died before its receipt) — the startup warning names it |
| `REMOVED (n esc \| n out)` cell on the FATE row | the evolver removed those particles (certified escapers / face outflow); their mass is in the closure and in the receipt's `hold_escaper_*` ledgers, not in any other cell |
| ffmpeg `Invalid argument` at the very start | the `--out` path is unwritable (e.g. a system directory); point it into the run directory |

## Related tools

- `analysis/plot_frames.py` — static Fig-1-style contour panels.
- `analysis/to_vtk.py` — ParaView export for interactive 3D.
- `tools/explain_run.py` — the plain-language run report (movies show, the
  report states).
- `tools/gr_ejecta.py` — the offline eps-partition receipt the XCFC fate row
  agrees with.
