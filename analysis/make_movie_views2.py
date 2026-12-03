"""
make_movie_views2.py — THE movie renderer (Newtonian and XCFC runs alike):
one MP4 with two viewing directions, two zoom levels and a running mass
budget, or — with --single VIEW[:ZOOM] — exactly one of those panels, larger,
on the same fixed scales with the same strip, closure checks and collapse
stamp. The superseded renderers (make_movie.py's single-panel movie and the
original make_movie_views.py) were retired 2026-08-12; the machinery every
renderer must share lives in movie_common.py.

    +-----------------------------+-----------------------------+
    | POLAR      (x-y, face-on)   | EQUATORIAL (x-z, edge-on)   |
    +-----------------------------+-----------------------------+
    | POLAR, wide field           | EQUATORIAL, wide field      |
    +-----------------------------+-----------------------------+
    | FATE      M_BH | accreted | fluid | bound | UNBOUND ejecta |
    | MADE OF   from star 0 | from star 1 | nuclear | quark      |
    +-----------------------------------------------------------+

Columns are viewing directions, rows are zoom levels, so reading down a column
follows the same view out to the ejecta. The two close panels share one colour
scale and the two wide panels share another (each fixed for the whole movie, so
brightness always means the same thing); the wide panels carry a dotted
rectangle marking the close window.

WHAT IS PLOTTED (--mode) — all three are per unit volume except `column`:

  proj   (default) mass-weighted mean density along the line of sight,
         <rho> = sum_j m_j rho_j W / sum_j m_j W, in g/cm^3. Every particle
         along the line of sight contributes, so the diffuse tail and the
         ejecta appear — which is what the wide panels exist for.

  slice  rho on a plane, g/cm^3: the convention of the paper's Fig. 1 and of
         plot_frames.py, with the bold rho0 contour, so panels are directly
         comparable to those figures. Reuses the validated midplane_density()
         with the axes permuted. The plane is cut through the DENSEST PARTICLE,
         not the origin — an off-centre star misses the y = 0 plane entirely and
         would render the edge-on panel black. Caveat that `proj` exists to
         avoid: a plane also misses most of the diffuse ejecta, so the wide
         panels are close to empty in this mode.

  column surface density Sigma = integral of rho dl, g/cm^2 — "what you would
         see". Exact line-of-sight integral of the M4 spline, tabulated at
         import and checked against its own normalisation.

COLOURING BY MATERIAL (--by-material, v4 snapshots)
  HUE = material, BRIGHTNESS = the field, exactly as every renderer of this repo
  has always done — the ramps, the blend and the tag->ramp assignment are
  IMPORTED from movie_common.py, not reimplemented, so the two movies cannot drift apart. The convention
  is fixed by MATERIAL KIND read from the star sidecars (quark/qm -> BLUE,
  pp/poly -> ORANGE/AMBER), so swapping --star0 and --star1 relabels the tags
  without changing what a colour means. Both ramps run black -> saturated -> pale
  on the SAME fixed scale the ordinary render uses, so brightness still means one
  fixed density in every frame and in both panel pairs; only the hue is new.

  What the material fraction f means depends on what the panel integrates, and
  each mode uses the mass-weighted fraction of exactly its own integrand:

    slice    f = rho_1 / (rho_0 + rho_1) in the plane — the local density
             fraction, identical to the retired single-panel movie's mid-plane definition.
    column   f = Sigma_1 / (Sigma_0 + Sigma_1) — exactly the mass fraction of
             the column, since Sigma is a mass per unit area.
    proj     f = sum_{j in 1} m_j W / sum_j m_j W, i.e. the kernel-weighted MASS
             fraction along the ray. That is the Shepard denominator <rho> is
             already divided by, so hue and brightness are weighted the same way:
             a ray is called "half quark" when half the mass it passes through is
             quark matter, whatever the densities of the two halves.

  A line of sight is not a point, so in `proj` and `column` an intermediate hue
  can mean either a genuine mixture or two pure clumps stacked along the ray. Use
  `--mode slice` when that distinction matters; `proj` is for where the mass is.

MASS BUDGET (bottom strip, --no-masses to skip)
  Bound/unbound use the same criterion as analysis/ejecta.py, so the numbers on
  the movie and the numbers that tool reports are the same object. Computing it
  is O(N^2) per frame (5.4 s at N = 2e4), but Phi_self <= 0 always, so
  0.5 v^2 + Phi_BH <= 0 for every particle PROVES everything is bound: that
  O(N) test is tried first and skips the expensive sum through the whole intact
  inspiral, which is where the particle count is highest.

  ROW 1 — FATE. The disjoint partition of the surviving fluid is ejecta.py's,
  taken verbatim (that module's docstring is the definition):

      ejecta      E_i > 0                       (unbound, at any radius)
      bound       E_i <= 0 and s_i >  r_acc     (disc / tail / remnant)
      inside r_acc  E_i <= 0 and s_i <= r_acc   (about to be absorbed; ~0)

  The "inside r_acc" column is drawn only when it is non-empty. Before this the
  strip lumped those two bound sets into one number, which did not equal
  ejecta.py's M_disc_bound; it now does. r_acc = racc_mult * 2 M_BH is evaluated
  per frame (ejecta.py freezes it at the final snapshot, so the two agree exactly
  on the frame ejecta.py actually reports).

  REMNANT vs DISC. ejecta.py defines no such split, and there is no threshold-free
  one: a merger remnant and its disc are continuous in density, in radius and in
  angular momentum, so any dividing surface is a choice. Rather than invent one
  and print it as if it were measured, the combined number is labelled
  `bound (remnant+disc)` and the split is OPT-IN: `--remnant-radius KM` adds
  `remnant (<R)` and `disc (>R)`, measured from the DENSEST BOUND PARTICLE (the
  same centre --mode slice cuts its plane through, so the on-screen radius and
  the number refer to one point). The chosen R is printed in the label so no one
  can quote the number without it.

  ROW 2 — WHAT IT IS MADE OF. Two independent v4 per-particle tags:

      from star 0 / star 1   the `star` tag, FIXED AT BIRTH: this measures
                             MIXING, i.e. how much of the remnant came from each
                             progenitor.
      <material names>       the `spec` tag, MUTABLE (ROADMAP #7b: a particle
                             flips when the burning front reaches it): this
                             measures CONVERSION, and moves visibly during a
                             burning run. Labelled with the material names read
                             from the star sidecars, never with tag numbers.

  Percentages are of the surviving fluid. Runs without the tags (BH runs, v2/v3
  snapshots, single-material binaries) simply omit row 2.

  ROW 3 — BARYONS (SPEC Sec. 25, ROADMAP #7b). Rows 1 and 2 are partitions of
  sum(m_i), which `burn_step` never modifies: every number in them is a slice of
  a constant array, so the TOTAL cannot move as matter converts. Baryon number
  is what the conversion actually conserves, and energy per baryon is what
  falls. Row 3 carries both ledgers so the divergence is legible in the frame:

      N_B          the conserved count, flat to the last digit
      M_B_mn       N_B m_n -- a RELABELLING of the count, not a second mass.
                   M_B_mn - M_sph is binding energy, not error (a 1.4-M_sph
                   strange star has M_B_mn ~ 1.62)
      E/A          baryon-averaged cold energy per baryon: THIS falls
      E_chem       the zero-pressure chemical reservoir: THIS falls
      f_B vs f_M   the converted fractions, which DIFFER (0.459 vs 0.500 at
                   full conversion for the shipped NS-QS pair)
      nb_gap       EOS-derived n_B(rho)V against the invariant. The ledger does
                   NOT show that the code conserves baryon number: sum N_B,i is
                   constant because it is a CONSTANT ARRAY

  Row 3 is drawn for binary runs by default and is opt-in (--baryons) for merge
  runs, whose strip is the published one. --no-baryons removes it.

  EJECTA BY MATERIAL (this file only; ROADMAP #13). On a mixed-material run the
  FATE row carries one extra cell splitting the UNBOUND mass on the mutable
  `spec` tag, and the BARYONS row carries the same split as baryon counts. The
  masks are ejecta.py's ejecta_by_material / ejecta_N_B_by_material verbatim
  (same energy, same tag), so the movie and that tool report the same object on
  the frames both see. Both currencies are shown because they answer different
  questions: the M_sph split is currency-mixed across species (rest mass for
  nuclear matter, an energy-equivalent parcel weight for quark matter), so the
  N_B split is the one to quote — it is what survives to make r-process
  material.

  RELATIVISTIC (XCFC) RUNS — WHICH CRITERION THE FATE ROW USES. The Newtonian
  E = 0.5 v^2 + Phi_self > 0 above is REFUSED on a run run_info.json marks
  relativistic, not adapted to it: there v is the coordinate velocity
  w^i = alpha v^i - beta^i, the locally measured 3-speed carries a psi^4, there
  is no lapse anywhere in E, Phi_self is a flat-space pairwise sum over
  CONFORMALLY FLAT coordinates, and m is REST mass. It does not fail on such a
  run — it prints a confident wrong number, which is the one failure mode a
  movie cannot survive. In its place the fate row uses the evolver's own
  variable, the Killing energy per unit rest mass carried in the per-frame
  snap_NNNN.eps sidecars:

      UNBOUND       eps > 1 + 1e-3   (reader.EPS_UNBOUND; the 1e-3 is
                    ESC_MARGIN in src/xcfc_evolve.cpp, documented there as
                    HYSTERESIS, not a tuning knob)

  and the cell is LABELLED `UNBOUND (eps>1.001)` so the number on screen cannot
  be mistaken for the Newtonian one. This is the same criterion, on the same
  data, as tools/gr_ejecta.py's offline receipt. It costs O(N): the metric already contains the gravity,
  so there is no self-potential to sum and no prefilter to run.

  A relativistic run WITHOUT sidecars gets ONE stderr warning at startup and NO
  bound/unbound cells at all — the row says NOT MEASURED rather than falling
  back, because the fallback is not a worse estimate of the same quantity.
  Newtonian runs are untouched, criterion and labels alike.

  eps IS A BOUNDNESS STATEMENT ONLY ON THE (nearly) STATIONARY EXTERIOR; inside
  the remnant it is not one. The strip reports the raw threshold, exactly as
  gr_ejecta.py --rmin 0 does; that tool has the radius gate if you need it.

POST-COLLAPSE STAMP (relativistic runs whose detector fired)
  When run_info.json carries the collapse marker the relativistic driver writes
  ({"collapse": {"detected": true, "t": ..., "criterion": ...}}), every frame at
  or after that time gets a red banner across the top of the FIGURE and a red
  cage around the whole frame. Past horizon formation this code has no
  apparent-horizon finder and no excision, so those frames are numerics, not
  physics, and an unstamped movie of them looks exactly like a result.

  The marker is parsed by movie_common.collapse_marker and drawn by
  movie_common.stamp_collapse_figure — IMPORTED, never reimplemented, so the
  contract with the driver has one implementation and the two movies cannot end
  up describing the same fact in two different sentences. A malformed marker
  (present, no finite `t`) warns once and stamps NOTHING: inventing a time would
  mislabel valid frames as invalid and invalid ones as valid. Frames before the
  marked time are byte-identical to an unmarked render.

  CLOSURE. Every partition is checked against the total each frame:
  sum(fate) - M_fluid, sum(star) - M_fluid, sum(material) - M_fluid,
  sum(ejecta by material) - M_ejecta, and (M_fluid + M_accreted) - M_fluid(0).
  The largest residual is printed for the first and last frames and any frame
  that exceeds 1e-10 Msun.

  ESCAPER REMOVAL (XCFC binary route, `--remove-escapers`, admitted
  2026-08-19). On such a run the evolver takes certified-unbound particles and
  face outflow OUT of the box, so N shrinks across frames and sum(m_i) alone
  cannot close against M_fluid(0). The system closure is then
  (M_fluid + M_removed + M_accreted) - M_fluid(0), where M_removed is the
  cumulative rest mass of the particles removed up to this frame's time, read
  from the run's own escaper_events.csv (movie_common.escaper_removal_ledger,
  keyed on run_info.json's `escaper_removal` block, never on a stray file),
  and the FATE row gains a `REMOVED (n esc | n out)` cell so the mass that left
  is on screen rather than buried in a residual. REMOVED is NOT the UNBOUND
  cell and is never summed into it: UNBOUND is unbound mass STILL IN THE BOX
  this frame, REMOVED is what already left (the two populations are disjoint
  by construction). With --baryons the BARYONS row gains `N_B removed`, the
  same ids joined on the baryon ledger. An armed run whose event file is
  missing (killed before its receipt) warns once and draws no REMOVED cell;
  its budget then legitimately fails to close and says so.

SPEED
  Two changes. NEITHER alters a single number in the output: the mass budget is
  the same partition of the same particles, and the frames are the same figures.

  1. THE O(N^2) SUM IS NO LONGER UNCONDITIONAL. mass_budget's cheap test was
     `0.5 v^2 + Phi_BH <= 0 everywhere`, which on a run WITHOUT a black hole
     reads `0.5 v^2 <= 0` and is therefore false as soon as anything moves: the
     promise above to skip the sum "through the whole intact inspiral" held only
     for BH runs, and a binary paid the full O(N^2) on EVERY frame -- measured
     at 26.5 s of a 28.5 s frame at N = 2e4, i.e. 93% of the movie. The test is
     now a genuine bound on Phi_self, valid with or without a BH. For any
     reference point c, with d_i = |r_i - c| and R = max_j d_j,

         r_ij <= d_i + d_j <= d_i + R   =>   Phi_self,i <= -(M - m_i)/(d_i + R)

     (c is taken at the centre of mass, which keeps R small and the bound tight;
     any c would be correct.) A particle whose 0.5 v^2 + Phi_BH + that bound is
     <= 0 is PROVEN bound and never enters the sum. Everyone else still gets the
     exact direct sum over all N, so the returned classification is identical to
     the original's, not an approximation of it: cost falls from O(N^2) to
     O(N_cand N) with no change to the answer. Measured on a mixed-star merger: 0% of
     particles are candidates at t = 0, 15% on average over the run, 33% in the
     final frame. --check-prefilter re-runs the full sum and verifies the
     classification frame by frame.

     The old test is the special case bound = 0, so it is strictly weaker and
     nothing that used to be skipped is now computed.

  2. FRAMES RENDER IN PARALLEL (--jobs). Every frame is independent -- its own
     snapshot, its own budget, its own figure -- so the loop is a process pool
     whose results are consumed IN ORDER, the mp4 writer being sequential. This
     also parallelises the SPH kernel and matplotlib (1.95 s/frame together),
     which is the floor that neither a faster potential nor a GPU can break, and
     is why frame parallelism beats accelerating the sum alone. Only primitives
     cross the process boundary; the colormaps and the baryon ledger are rebuilt
     per worker by the same calls main() makes, so they cannot drift from it.
     Both the worker count and the submit window are bounded, because a worker
     holds ~330 MB of direct-sum temporaries plus its own figure.

CLI:
    python analysis/make_movie_views2.py --run runs/MYRUN
    python analysis/make_movie_views2.py --run runs/MYRUN --every 2 --fps 24
    python analysis/make_movie_views2.py --run runs/B30 --mode slice --span 60
    python analysis/make_movie_views2.py --run runs/NSQS_vis --by-material --span 40 --every 2
    python analysis/make_movie_views2.py --run runs/NSQS_vis --remnant-radius 25 --span 40
    python analysis/make_movie_views2.py --run runs/MYRUN --mode slice --by-material --jobs 5
    python analysis/make_movie_views2.py --run runs/MYRUN --check-prefilter --every 40
"""

from __future__ import annotations

import argparse
import collections
import contextlib
import csv
import dataclasses
import io
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize, LinearSegmentedColormap  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402
# The per-material machinery is IMPORTED, never copied: the ramps, the tag->ramp
# assignment by EOS kind, the sub-snapshot cut, the blend, the run_info parsers
# and the collapse stamp all live in movie_common.py (the shared contract that
# outlived the retired make_movie.py renderer), so every consumer means the
# same thing by them.
import movie_common as mm  # noqa: E402
import baryons  # noqa: E402  (the baryon ledger, SPEC Sec. 25)
from plot_frames import midplane_density  # noqa: E402
from verify_run import self_potential  # noqa: E402  (same criterion as ejecta.py)

KM = reader.L0_KM
SIGMA_U_CGS = reader.MSUN_G / reader.L0_CM ** 2      # code surface density -> g/cm^2
H_MAX_CODE = 3.0     # the smoothing-length ceiling of src/main.cpp (h clamp)
                     # -- NEWTONIAN ENGINE ONLY.  Use resolve_h_ceiling() for
                     # anything that must also be right on an XCFC run.


def resolve_h_ceiling(rundir):
    """The h ceiling actually in force for this run, in code units.

    The Newtonian engine (src/main.cpp) hardcodes 3.0. The XCFC engine instead
    uses hmax_over_Rbar * Rbar, which is STAR-DEPENDENT and recorded in the
    science receipt as binary_hmax_absolute (star_A/B_hmax_absolute for the
    per-star split). For the SFHo 1.10 Msun pair that is 3.2436 code = 4.79 km,
    not 3.0 code = 4.43 km, so scoring an XCFC run against the Newtonian
    constant OVER-COUNTS pinned particles: everything with h in
    [2.997, 3.2436) is reported as pinned when it is a perfectly good SPH
    estimate. Falls back to H_MAX_CODE when no receipt key is found, which is
    the correct answer for a Newtonian run and an honest default otherwise.
    """
    import glob as _glob
    import json as _json
    for path in sorted(_glob.glob(os.path.join(rundir, "*.json"))):
        if os.path.basename(path) in ("run_info.json", "thermodynamics.json"):
            continue
        try:
            with open(path, "r", encoding="utf-8") as f:
                rec = _json.load(f)
        except (OSError, ValueError):
            continue
        for key in ("binary_hmax_absolute", "star_A_hmax_absolute",
                    "star_B_hmax_absolute"):
            v = rec.get(key)
            if isinstance(v, (int, float)) and math.isfinite(v) and v > 0.0:
                return float(v)
    return H_MAX_CODE


def unclamp_render_h(snap, ceiling, nngb=50.0):
    """RENDER-ONLY smoothing length with the h clamp undone, and the count.

    snap.h is never modified. For particles pinned at the ceiling the SPH
    solve wanted a LARGER h and was refused, so their drawn footprint is too
    small and their surface brightness correspondingly too high; under Sigma
    every pinned particle also comes out the same size, which is the
    "field of identical marbles". Here each pinned particle gets the h its
    neighbour count actually implies -- the M4 support is 2h, so h = d_k / 2
    with d_k the distance to its nngb-th neighbour -- and is never shrunk
    below the ceiling, since the clamp only ever acted downward.

    Sigma is mass-conserving for any h, so this redistributes light without
    creating or destroying mass. It is a visualisation choice and the caller
    must label it. It does NOT make the run's rho or T valid for that matter:
    at the ceiling those stopped being SPH estimates (see frac_at_h_ceiling).
    """
    h = np.asarray(snap.h, dtype=float).copy()
    if snap.N == 0:
        return h, 0
    pinned = h >= 0.999 * ceiling
    n = int(np.count_nonzero(pinned))
    if n == 0:
        return h, 0
    from scipy.spatial import cKDTree
    pts = np.column_stack((snap.x, snap.y, snap.z))
    k = int(min(max(int(nngb), 1) + 1, pts.shape[0]))
    d, _ = cKDTree(pts).query(pts[pinned], k=k)
    d_k = d[:, -1] if d.ndim == 2 else d
    # NEVER SHRINK. The floor is the particle's OWN h, not `ceiling`: the mask
    # admits h >= 0.999*ceiling, so it also catches particles slightly ABOVE
    # the value passed in -- which is exactly what happens when the caller
    # resolves the wrong ceiling (e.g. the Newtonian 3.0 on an XCFC run whose
    # real cap is 3.2436). Flooring at `ceiling` there would clamp them DOWN,
    # making them ~17% smaller in area and correspondingly brighter, i.e. the
    # precise artefact this function exists to remove.
    h[pinned] = np.maximum(np.maximum(0.5 * d_k, ceiling), h[pinned])
    return h, n
NTAG = 2             # material tags per SPEC Sec. 23/24
CLOSURE_TOL = 1e-10  # Msun; float64 round-off over ~2e4 particles is ~1e-13

# --------------------------------------------------------------- colour ramps
# `rainbow`: black -> purple -> blue -> cyan -> green -> yellow -> red, the ramp
# the older SPH merger literature renders density with. Offered because it is
# what those published figures look like, NOT because it reads better: it is not
# perceptually uniform, so it manufactures apparent edges at the colour
# transitions that are not in the data. `magma` stays the default for that
# reason. Defined here rather than taken from matplotlib because matplotlib's
# own "rainbow" is a different (jet-like) ramp that does not start at black, and
# a non-black floor turns empty sky into a solid background.
#
# Registered by OBJECT, not by name: _panel resolves it through CMAPS at draw
# time, so nothing but a plain string ever has to survive the trip to a worker
# process.
CMAP_RAINBOW = LinearSegmentedColormap.from_list("rainbow_density", [
    (0.00, "#000000"), (0.14, "#2a0a4a"), (0.28, "#3b1e9e"),
    (0.42, "#1f6fd0"), (0.56, "#25c2c2"), (0.70, "#3fd23f"),
    (0.84, "#e8e300"), (0.93, "#f08a00"), (1.00, "#e01414"),
])
CMAPS = {"rainbow": CMAP_RAINBOW}


def resolve_cmap(name):
    """The local ramp for `name`, else the name itself for matplotlib to take."""
    return CMAPS.get(name, name)


def frac_at_h_ceiling(snap, ceiling=None):
    """Fraction of particles pinned at the h clamp.

    `ceiling` defaults to the NEWTONIAN constant for backward compatibility;
    pass resolve_h_ceiling(rundir) to score an XCFC run correctly.

    Matters because rho ~ m/h^3 there: once a particle hits the ceiling its
    density stops being an SPH estimate and becomes a constant set by the clamp.
    Positions and velocities are unaffected, so the mass budget stays valid, but
    any rho- or T-derived quantity for the diffuse outflow does not.
    """
    if snap.N == 0:
        return 0.0
    cap = H_MAX_CODE if ceiling is None else float(ceiling)
    return float(np.count_nonzero(snap.h >= 0.999 * cap)) / snap.N


# ---------------------------------------------------------------------------
# Line-of-sight integral of the M4 cubic spline
#
#   Sigma_j(R) = m_j / (pi h_j^2) * F(R/h_j),
#   F(q) = int_-inf^inf f(sqrt(q^2 + s^2)) ds,   f = the dimensionless spline.
#
# Tabulated once on q in [0, 2] and interpolated. The table is self-checking:
# 2 * int_0^2 F(q) q dq must equal 1 for the projection to conserve mass.
# ---------------------------------------------------------------------------
def _build_projected_kernel(nq=2001, ns=4001):
    q = np.linspace(0.0, 2.0, nq)
    smax = np.sqrt(np.maximum(4.0 - q * q, 0.0))          # support: q^2+s^2 < 4
    s = np.linspace(0.0, 1.0, ns)[None, :] * smax[:, None]
    u = np.sqrt(q[:, None] ** 2 + s ** 2)
    f = np.where(u <= 1.0, 1.0 - 1.5 * u * u + 0.75 * u ** 3,
                 np.where(u < 2.0, 0.25 * (2.0 - u) ** 3, 0.0))
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    F = 2.0 * trap(f, s, axis=1)
    return q, F, float(2.0 * trap(F * q, q))


_QTAB, _FTAB, _KNORM = _build_projected_kernel()
if abs(_KNORM - 1.0) > 2e-4:                              # never seen; guard anyway
    raise RuntimeError(f"projected M4 kernel is not normalised: {_KNORM:.6f}")


def column_density(pu, pv, m, h, ug, vg):
    """Sigma(u, v) = sum_j w_j F(|r-r_j|/h_j) / (pi h_j^2), code units.

    Same bounded-subgrid accumulation as plot_frames.midplane_density, with the
    projected kernel instead of the 3D one and no off-plane offset (everything
    along the line of sight contributes). Pass m*q as the weight to build the
    numerator of a Shepard-normalised interpolation of a per-particle q.
    """
    out = np.zeros((vg.size, ug.size))
    if m.size == 0:
        return out
    r = 2.0 * h
    i0 = np.searchsorted(ug, pu - r, "left"); i1 = np.searchsorted(ug, pu + r, "right")
    j0 = np.searchsorted(vg, pv - r, "left"); j1 = np.searchsorted(vg, pv + r, "right")
    pref = m / (math.pi * h * h)
    for k in range(m.size):
        a, b, c, d = i0[k], i1[k], j0[k], j1[k]
        if a >= b or c >= d:
            continue
        du2 = (ug[a:b] - pu[k]) ** 2
        dv2 = (vg[c:d] - pv[k]) ** 2
        q = np.sqrt(du2[None, :] + dv2[:, None]) / h[k]
        out[c:d, a:b] += pref[k] * np.interp(q, _QTAB, _FTAB, right=0.0)
    return out


# ---------------------------------------------------------------------------
# Views: name -> (horizontal axis, vertical axis, line of sight)
# ---------------------------------------------------------------------------
VIEWS = {"polar": ("x", "y", "z"),
         "equatorial": ("x", "z", "y"),
         "transverse": ("y", "z", "x")}


def _c(snap, ax):
    return {"x": snap.x, "y": snap.y, "z": snap.z}[ax]


def _bh(snap, ax):
    return {"x": snap.bh_pos[0], "y": snap.bh_pos[1], "z": snap.bh_pos[2]}[ax]


def _hue_name(cmap):
    """"blue" or "amber" for a movie_common ramp, read off the ramp itself.

    Naming the hue in the startup line is only useful if it cannot go stale, so
    it is measured rather than looked up by variable name: which material is blue
    is movie_common.material_cmaps's decision (by EOS kind), and this must report that decision,
    not a second copy of it.
    """
    r, _, b, _ = cmap(0.7)
    return "blue" if b > r else "amber"


def _material_split(snap, ntag=NTAG):
    """The snapshot cut into one sub-snapshot per material tag.

    mm.select_particles does the cutting; doing it here rather than inlining a
    mask keeps every per-particle array consistent with N, which the permuted
    slice path relies on.
    """
    if snap.spec is None:
        raise SystemExit(f"{snap.path}: no per-particle material tag `spec` "
                         f"(snapshot v{snap.version}); --by-material needs v4")
    return [mm.select_particles(snap, snap.spec == k) for k in range(ntag)]


def view_map(snap, view, ug, vg, mode, by_material=False):
    """Field for one view on the (ug, vg) grid, code units.

    Returns (map, offset, sigma, frac):
      offset  line-of-sight coordinate of the slice plane in `slice` mode, else None
      sigma   column MASS density, returned in `proj` mode only (see below), else None
      frac    per-pixel fraction of material tag 1 when by_material, else None.
              Mass-weighted in whatever the mode integrates — see the module
              docstring. Summing the per-material maps reproduces the
              single-material map exactly (the SPH sum is linear in the
              particles), so --by-material cannot change the brightness field,
              the colour scale, or the rho0 contour.
    """
    ua, va, wa = VIEWS[view]
    shape = (vg.size, ug.size)
    if snap.N == 0:
        return (np.zeros(shape), None,
                np.zeros(shape) if mode == "proj" else None,
                np.zeros(shape) if by_material else None)
    pu, pv = _c(snap, ua), _c(snap, va)

    if mode in ("column", "proj"):
        # Both are line-of-sight integrals, so the material weight is the
        # projected mass column of each species: sum_j m_j F(R/h_j)/(pi h_j^2).
        if by_material:
            dens = [column_density(_c(t, ua), _c(t, va), t.m, t.h, ug, vg)
                    if t.N else np.zeros(shape) for t in _material_split(snap)]
            den, frac = dens[0] + dens[1], mm.material_fraction(dens)
        else:
            den, frac = column_density(pu, pv, snap.m, snap.h, ug, vg), None
        if mode == "column":
            return den, None, None, frac
        # Shepard-normalised mass-weighted mean density along the line of sight:
        # <rho> = sum m rho W / sum m W, a genuine g/cm^3.
        #
        # The kernel normalisation CANCELS in that ratio, which is the same trap
        # the retired temperature movie hit: an isolated particle then paints
        # its own rho at full strength across its whole 2h disc, with a hard
        # edge at the support boundary, and in the diffuse tail (large h) those
        # discs dominate the frame. The value is right, its footprint is not.
        # Fix identically: hand back sigma = sum m W so the renderer can fade
        # the map where there is little mass along the line of sight.
        num = column_density(pu, pv, snap.m * snap.rho, snap.h, ug, vg)
        return (np.divide(num, den, out=np.zeros_like(num), where=den > 0),
                None, den, frac)

    w0 = float(_c(snap, wa)[int(np.argmax(snap.rho))])
    perm = dataclasses.replace(snap, x=pu, y=pv, z=_c(snap, wa) - w0)
    if by_material:
        # One kernel pass per material on the SAME permuted plane, so both maps
        # are cut at the same w0 and their sum is the ordinary slice.
        dens = mm.material_maps(perm, ug, vg, ntag=NTAG)
        return dens[0] + dens[1], w0, None, mm.material_fraction(dens)
    return midplane_density(perm, ug, vg), w0, None, None


# ---------------------------------------------------------------------------
# Mass budget (identical criterion AND identical partition to analysis/ejecta.py)
# ---------------------------------------------------------------------------
def phi_self_upper(x, y, z, m):
    """O(N) UPPER bound (i.e. least negative) on Phi_self,i = -sum_j m_j/r_ij.

    Every pair distance obeys r_ij <= |r_i - c| + |r_j - c| <= d_i + R for any
    reference point c, with d_i = |r_i - c| and R = max_j d_j. Shrinking every
    r_ij to that common value can only INCREASE each 1/r_ij, so

        sum_j m_j / r_ij >= (M - m_i) / (d_i + R)
        =>  Phi_self,i   <= -(M - m_i) / (d_i + R).

    c is the centre of mass because that keeps R small and hence the bound
    tight; the inequality holds for any c, so the choice is not load-bearing.
    Returns 0 when there is nothing to sum (N < 2), which is the exact value.
    """
    M = float(m.sum())
    if m.size < 2 or M <= 0.0:
        return np.zeros(m.size)
    cx, cy, cz = (float((m * a).sum()) / M for a in (x, y, z))
    d = np.sqrt((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2)
    den = d + float(d.max())
    return np.divide(-(M - m), den, out=np.zeros_like(d), where=den > 0.0)


def self_potential_rows(x, y, z, m, rows, chunk=512):
    """Phi_self for the selected rows only, exact: -sum_{j != i} m_j / r_ij.

    verify_run.self_potential with the ROW axis restricted to a subset. The
    inner sum still runs over all N particles, so the value returned for a
    selected row equals self_potential(...)[i] to the bit -- it is only the
    number of rows that shrinks, never the accuracy of the ones computed.
    """
    idx = np.flatnonzero(rows)
    phi = np.zeros(idx.size)
    for a in range(0, idx.size, chunk):
        k = idx[a:a + chunk]
        r2 = (x[k, None] - x[None, :]) ** 2
        r2 += (y[k, None] - y[None, :]) ** 2
        r2 += (z[k, None] - z[None, :]) ** 2
        r = np.sqrt(r2)
        r[np.arange(k.size), k] = np.inf                  # exclude self
        phi[a:a + chunk] = -(m[None, :] / r).sum(axis=1)
    return phi


def mass_budget(snap, pot_name, has_bh, r_acc=0.0, remnant_km=None,
                spec_tags=(), star_tags=(), led=None, check=False,
                relativistic=False, eps=None, eps_rmin=0.0):
    """Disjoint mass budget of one snapshot. All masses in Msun.

    NEWTONIAN RUNS (`relativistic` false — every pre-XCFC run, and the default).
    The energy and the partition are ejecta.py's, verbatim:
        ejecta        E = 0.5 v^2 + Phi_BH + Phi_self > 0
        bound         E <= 0 and s > r_acc          ("M_disc_bound" there)
        infall        E <= 0 and s <= r_acc         ("M_infall" there)
    `remnant_km`, when given, subdivides the BOUND set only, at that radius from
    the densest bound particle; the four pieces still sum to the surviving fluid.

    RELATIVISTIC (XCFC) RUNS. That energy is REFUSED, not adapted: on this data
    it is a different quantity that happens to have the same units (v is the
    coordinate velocity w^i = alpha v^i - beta^i, the 3-speed norm carries a
    psi^4, there is no lapse in it, Phi_self is a flat-space sum over CONFORMAL
    coordinates, and m is rest mass — see movie_common.run_is_relativistic and
    tools/gr_ejecta.py). The partition comes instead from the Killing energy per
    unit rest mass carried in the snapshot's `.eps` sidecar:

        ejecta        eps > reader.EPS_UNBOUND (= 1 + 1e-3, the evolver's own
                      ESC_MARGIN hysteresis, not a threshold invented here)

    and everything downstream — bound, infall, remnant/disc, the ejecta splits —
    follows from that one mask exactly as it follows from E > 0 Newtonianly, so
    the strip stays the same partition of the same total. Costs O(N): the metric
    already contains the gravity, so there is no self-potential to sum and no
    prefilter to run (`n_cand` stays None, which is what "no direct sum" means).

    NO SIDECAR ON A RELATIVISTIC RUN. `crit` is None and ejecta/bound/infall are
    None rather than 0.0 — an unbound mass is either measured or not stated, and
    a None crashes a formatter loudly instead of printing a confident 0.00000.
    `_mass_strip` omits those cells; the material and origin rows, which need no
    energy at all, are unaffected.

    `crit` ("newtonian" | "eps" | None) travels with the numbers so the drawn
    label always names the criterion that produced them; nothing downstream is
    allowed to infer it from the run.

    On a mixed-material run the unbound set is also split on the mutable `spec`
    tag — ejecta.py's ejecta_by_material, identical masks — in M_sph
    (`ejecta_by_spec`) and, when the ledger is loaded, in baryons
    (`N_B_ejecta_by_spec`).

    Returns a dict; `resid` is the worst closure violation over every partition.
    """
    # Decided ONCE, before anything is computed, because every "bound" number
    # below descends from it and the label the viewer reads is chosen from it.
    crit = ("newtonian" if not relativistic
            else ("eps" if eps is not None else None))
    b = {"m_fluid": 0.0, "ejecta": 0.0, "bound": 0.0, "infall": 0.0,
         "remnant": None, "disc": None, "r_rem": remnant_km,
         "by_star": None, "by_spec": None, "resid": 0.0, "baryons": None,
         "ejecta_by_spec": None, "N_B_ejecta_by_spec": None,
         "n_cand": None, "check": None, "crit": crit}
    if snap.N == 0:
        return b
    b["m_fluid"] = float(snap.m.sum())
    if led is not None:
        b["baryons"] = baryons.report(snap, led)
    ub = bound = None
    if crit is None:
        # Relativistic frame with no sidecar: no unbound set exists here, so
        # none of the boundness cells may carry a number.
        b["ejecta"] = b["bound"] = b["infall"] = None
    elif crit == "eps":
        # RADIAL GATE, and it is not optional bookkeeping.  eps is the Killing
        # energy per unit rest mass: it is a boundness statement on the
        # (nearly) stationary EXTERIOR and means nothing inside the remnant,
        # where the metric is neither stationary nor weak.  Measured on the
        # first relativistic merger (docs/L4_GATES_LOG.md): ungated, 23 of
        # 16070 particles cross the threshold for 4.4e-3 Msun -- and EVERY one
        # of them sits at r < 12, i.e. deep inside the merged object.  Gated
        # anywhere sensible the answer is exactly ZERO.  Printing the ungated
        # number puts an artefact on screen that reads as an ejecta mass, which
        # is the one thing this caption exists to prevent.  The gate radius is
        # always shown beside the number (see the FATE label), so the reader
        # knows which statement is being made.
        ub = eps > reader.EPS_UNBOUND
        if eps_rmin > 0.0:
            rb = np.sqrt(snap.x ** 2 + snap.y ** 2 + snap.z ** 2)
            ub &= rb > eps_rmin
        # Travels WITH the number: the caption reads this back to name the gate
        # on the UNBOUND cell.  Losing it would leave a gated value labelled
        # "UNGATED", which is worse than either honest alternative -- it makes
        # the caption disagree with the tool that produced it.
        b["eps_rmin"] = eps_rmin
    else:
        v2 = snap.vx ** 2 + snap.vy ** 2 + snap.vz ** 2
        phi_bh = (reader.pseudo_potential(pot_name)(snap.s_bh(), snap.M_BH)
                  if has_bh else np.zeros(snap.N))
        # E_i <= 0.5 v^2 + Phi_BH + phi_self_upper is an O(N) bound, so every
        # particle whose bound is <= 0 is PROVEN bound and needs no sum; the rest
        # get the exact direct sum over all N. `ub` is therefore identical to what
        # the unconditional O(N^2) produced, not an approximation -- see the SPEED
        # section of the module docstring. The original test was this one with the
        # Phi_self term dropped to 0, which is strictly weaker and, on a run with no
        # black hole, reduces to `0.5 v^2 <= 0` and can never fire.
        upper = 0.5 * v2 + phi_bh + phi_self_upper(snap.x, snap.y, snap.z, snap.m)
        cand = upper > 0.0
        b["n_cand"] = int(cand.sum())
        ub = np.zeros(snap.N, dtype=bool)
        if b["n_cand"]:
            ub[cand] = (0.5 * v2[cand] + phi_bh[cand]
                        + self_potential_rows(snap.x, snap.y, snap.z, snap.m,
                                              cand)) > 0.0
        if check:
            # Opt-in audit: the full sum, classified the old way, must agree
            # particle for particle. Reported rather than asserted so a discrepancy
            # is visible in context instead of killing a 177-frame render.
            e_ex = 0.5 * v2 + phi_bh + self_potential(snap.x, snap.y, snap.z, snap.m)
            b["check"] = int(np.count_nonzero((e_ex > 0.0) != ub))
    if ub is not None:
        far = snap.s_bh() > r_acc if r_acc > 0.0 else np.ones(snap.N, dtype=bool)
        bound = ~ub & far
        b["ejecta"] = float(snap.m[ub].sum())
        b["bound"] = float(snap.m[bound].sum())
        b["infall"] = float(snap.m[~ub & ~far].sum())

    # The remnant/disc split subdivides the BOUND set, so where there is no
    # bound set there is nothing to subdivide: it stays None with the rest of
    # the boundness cells rather than reporting 0.0 for both halves.
    if bound is not None and remnant_km is not None:
        if np.any(bound):
            # Centre = the densest BOUND particle, the same point --mode slice cuts
            # its plane through, so the number and the picture refer to one place.
            idx = np.flatnonzero(bound)[int(np.argmax(snap.rho[bound]))]
            r = np.sqrt((snap.x - snap.x[idx]) ** 2 + (snap.y - snap.y[idx]) ** 2
                        + (snap.z - snap.z[idx]) ** 2) * KM
            inner = bound & (r <= remnant_km)
            b["remnant"] = float(snap.m[inner].sum())
            b["disc"] = float(snap.m[bound & ~inner].sum())
        else:
            b["remnant"] = b["disc"] = 0.0

    if snap.star is not None and len(star_tags) > 1:
        b["by_star"] = {int(k): float(snap.m[snap.star == k].sum())
                        for k in star_tags}
    if snap.spec is not None and len(spec_tags) > 1:
        b["by_spec"] = {int(k): float(snap.m[snap.spec == k].sum())
                        for k in spec_tags}
        # The unbound set split on the same tag — ejecta.py's ejecta_by_material,
        # identical masks, so movie and tool agree on the frames both see. Needs
        # an unbound set to split, so it goes with the rest of them.
        if ub is not None:
            b["ejecta_by_spec"] = {int(k): float(snap.m[ub & (snap.spec == k)].sum())
                                   for k in spec_tags}
            if led is not None:
                # the currency that is additive across species: baryons (ROADMAP #13)
                mBw = np.nan_to_num(led.mB_for(snap), nan=0.0)
                k_nb = baryons.MEV_PER_CODE_MASS / led.mN
                b["N_B_ejecta_by_spec"] = {
                    int(k): float(mBw[ub & (snap.spec == k)].sum()) * k_nb
                    for k in spec_tags}

    # --- closure: every partition must add up to the surviving fluid ---------
    # The fate partition is checked only when it EXISTS: with no criterion there
    # are no fate cells to close, and the tag partitions below are unaffected
    # (they need no energy).
    res = [0.0]
    if b["ejecta"] is not None:
        parts = b["ejecta"] + b["infall"] + (
            b["bound"] if b["remnant"] is None else b["remnant"] + b["disc"])
        res = [abs(parts - b["m_fluid"])]
    for key in ("by_star", "by_spec"):
        if b[key]:
            res.append(abs(sum(b[key].values()) - b["m_fluid"]))
    if b["ejecta_by_spec"]:
        res.append(abs(sum(b["ejecta_by_spec"].values()) - b["ejecta"]))
    b["resid"] = max(res)
    return b


# ---------------------------------------------------------------------------
# Frame-level parallelism. One frame reads its own snapshot, computes its own
# budget and draws its own figure, so nothing is shared and the only ordering
# constraint is the mp4 writer, which is sequential and lives in the parent.
# ---------------------------------------------------------------------------
_W = {}          # per-worker state, populated once per process by _worker_init


def _worker_init(cfg, reuse=None):
    """Per-process setup. Only primitives cross the process boundary.

    The colormaps and the baryon ledger are REBUILT here by exactly the calls
    main() makes, rather than pickled across, so a worker's `mat` and `led`
    cannot be a stale or subtly different object from the parent's. `reuse` is
    the jobs=1 path: main() is the worker, so the objects it already built are
    handed over instead of being constructed a second time.

    baryons.load() warns on stderr and the parent has already printed those
    warnings once; a worker repeating them N times would bury them, so the
    rebuild is silenced. Nothing is lost -- it is the same ledger, so it emits
    the same warnings the parent already showed.
    """
    _W.clear()
    _W.update(cfg)
    a = cfg["args"]
    _W["gc"] = np.linspace(-a.span, a.span, a.grid) / KM
    _W["gw"] = np.linspace(-a.wide_span, a.wide_span, a.grid) / KM
    if reuse is not None:
        _W["mat"], _W["led"] = reuse["mat"], reuse["led"]
        return
    _W["mat"] = ({"cmaps": mm.material_cmaps(cfg["rundir"]),
                  "names": cfg["mat_names"]} if cfg["want_mat"] else None)
    _W["led"] = None
    if cfg["want_bar"]:
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                _W["led"] = baryons.load(cfg["rundir"],
                                         reader.read_run_info(cfg["rundir"]))
        except SystemExit:
            _W["led"] = None


def _frame_job(item):
    """One frame end to end: returns (index, RGB array, budget, log line).

    Runs in a worker, so it PRINTS NOTHING: output from N processes interleaves
    and the closure warnings have to appear in frame order. Messages and the
    budget travel back and the parent decides what to show.
    """
    i, p = item
    a = _W["args"]
    s = reader.read_snapshot(p)
    budget = None
    if not a.no_masses:
        # The eps sidecar, per frame, and ONLY on a run run_info.json marks
        # relativistic (movie_common.run_is_relativistic) — never inferred from a
        # file being present, so a Newtonian run cannot change criterion by
        # acquiring one. Absent -> mass_budget draws no boundness cells at all;
        # PRESENT BUT MISMATCHED -> read_eps_sidecar raises and kills the
        # render, which is correct: zipping one frame's energies against
        # another frame's masses is undetectable downstream.
        eps = (reader.read_eps_sidecar(p, s.N, s.t)
               if _W["relativistic"] else None)
        budget = mass_budget(s, _W["pot"], _W["has_bh"],
                             r_acc=_W["racc_mult"] * 2.0 * s.M_BH,
                             remnant_km=a.remnant_radius,
                             spec_tags=_W["spec_tags"], star_tags=_W["star_tags"],
                             led=_W["led"], check=a.check_prefilter,
                             relativistic=_W["relativistic"], eps=eps,
                             eps_rmin=_W["eps_rmin"])
        budget["m_bh0"], budget["m_fluid0"] = _W["m_bh0"], _W["m_fluid0"]
        budget["names"] = _W["mat_names"]
        # Escaper removal (XCFC binary route): the rest mass the evolver has
        # taken out of the box up to THIS frame's time, from the run's own
        # event record; None on every run without the marker, so nothing
        # downstream changes there.
        budget["removed"] = None
        esc = _W.get("esc")
        if esc is not None:
            rem = mm.removed_until(esc, float(s.t))
            budget["removed"] = rem["m"]
            budget["removed_esc"], budget["removed_out"] = rem["m_esc"], rem["m_out"]
            budget["n_removed"] = rem["n"]
            budget["n_removed_esc"], budget["n_removed_out"] = rem["n_esc"], rem["n_out"]
            if _W["led"] is not None and rem["n"]:
                # the removed ids joined on the baryon ledger: the additive
                # currency for what left, beside the surviving N_B
                class _Ids:
                    pass
                o = _Ids()
                o.id = esc["id"][:rem["n"]]
                o.N = int(rem["n"])
                mBw = np.nan_to_num(_W["led"].mB_for(o), nan=0.0)
                budget["N_B_removed"] = (float(mBw.sum()) * baryons.MEV_PER_CODE_MASS
                                         / _W["led"].mN)
        # Lapse status for the FATE row: value at this frame's time, trend
        # over the last 2 code time units, and the collapse trigger. All
        # from the parent-resolved series; absent (None) on Newtonian runs,
        # whose alpha_* diag columns are AV coefficients, not the lapse.
        lp = _W.get("lapse")
        if lp is not None and len(lp["t"]):
            idx = int(np.searchsorted(lp["t"], float(s.t), side="right")) - 1
            if idx >= 0:
                a_now = float(lp["a"][idx])
                jdx = int(np.searchsorted(lp["t"], float(s.t) - 2.0,
                                          side="right")) - 1
                a_ref = float(lp["a"][jdx]) if jdx >= 0 else a_now
                budget["lapse_now"] = a_now
                budget["lapse_trend"] = a_now - a_ref
                budget["lapse_trigger"] = lp["trigger"]
        # system closure: fluid left + what the BH swallowed + what the evolver
        # removed from the box = fluid at t=0
        removed = budget["removed"] or 0.0
        budget["resid"] = max(
            budget["resid"],
            abs(budget["m_fluid"] + removed + (float(s.M_BH) - _W["m_bh0"])
                - _W["m_fluid0"])
            if _W["has_bh"] else abs(budget["m_fluid"] + removed - _W["m_fluid0"]))
    force_stamp = bool(_W.get("stamp_final")) and i == _W["nframes"] - 1
    frame = _render(s, a, _W["views"], _W["gc"], _W["gw"], _W["vmin"], _W["vmax"],
                    _W["wvmin"], _W["wvmax"], _W["sym"], _W["unit"], _W["logu"],
                    _W["rho0"], _W["has_bh"], _W["racc_mult"], _W["title"],
                    budget, _W["sig_close"], _W["sig_wide"], _W["mat"],
                    _W["cmark"], _W.get("single"), force_stamp)
    msg = f"[views] {i + 1}/{_W['nframes']}  t={s.t_ms:.4f} ms  N={s.N}"
    if budget is not None:
        msg += f"  closure {budget['resid']:.2e} Msun"
        if budget.get("removed") is not None:
            msg += f"  removed {budget['removed']:.5f} Msun ({budget['n_removed']})"
        if budget["n_cand"] is not None:
            msg += f"  direct sum on {budget['n_cand']}/{s.N}"
        # Which criterion this FRAME used, in the log as well as on the picture:
        # a relativistic run whose sidecars are patchy would otherwise look, in
        # the console, exactly like one where every frame was measured.
        if budget["crit"] == "eps":
            msg += f"  unbound(eps) {budget['ejecta']:.5f} Msun"
        elif budget["crit"] is None:
            msg += "  NO eps sidecar: no bound/unbound reported"
    return i, frame, budget, msg


def _ordered(ex, snaps, window):
    """Submit at most `window` frames at a time; yield the results IN ORDER.

    The writer is sequential, so out-of-order completion has to be re-serialised
    regardless. Bounding the window bounds memory as well: every result waiting
    its turn is a ~4 MB RGB frame, and every job in flight holds its own
    direct-sum temporaries.
    """
    it = iter(list(enumerate(snaps)))
    q = collections.deque()
    for _ in range(window):
        t = next(it, None)
        if t is None:
            break
        q.append(ex.submit(_frame_job, t))
    while q:
        yield q.popleft().result()
        t = next(it, None)
        if t is not None:
            q.append(ex.submit(_frame_job, t))


# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=None, help="default <run>/movie_views_<mode>.mp4")
    ap.add_argument("--mode", choices=("proj", "slice", "column"), default="proj")
    ap.add_argument("--edge", choices=("equatorial", "transverse"),
                    default="equatorial", help="which edge-on view fills column 2")
    ap.add_argument("--single", default=None, metavar="VIEW[:ZOOM]",
                    help="render ONE panel instead of the 2x2 grid: VIEW is "
                         "polar, equatorial or transverse; ZOOM is close "
                         "(default) or wide. Everything else is unchanged — "
                         "same fixed colour scales, same mass strip, same "
                         "collapse stamp, same closure checks — so a single-"
                         "panel frame is the corresponding 2x2 panel, larger. "
                         "Replaces the retired make_movie.py single-panel "
                         "renderer (whose temperature field was retired with "
                         "it; thermal history lives in diag.csv/receipts)")
    ap.add_argument("--grid", type=int, default=320, help="pixels per panel side")
    ap.add_argument("--fps", type=int, default=15)
    ap.add_argument("--every", type=int, default=1, help="use every Nth snapshot")
    ap.add_argument("--hold", type=int, default=15, help="repeat the final frame")
    ap.add_argument("--span", type=float, default=None,
                    help="half-width of the close panels, km (default: auto from "
                         "the initial separation)")
    ap.add_argument("--wide-span", type=float, default=None,
                    help="half-width of the wide panels, km (default: auto, sized "
                         "to contain 99.5%% of the mass in the last snapshot)")
    ap.add_argument("--range-dex", type=float, default=4.0,
                    help="dex below the peak shown in the close panels")
    ap.add_argument("--wide-range-dex", type=float, default=7.0,
                    help="dex below its own peak shown in the wide panels; larger "
                         "than the close default because the ejecta is faint")
    ap.add_argument("--cmap", default="magma",
                    help="colour ramp for the ordinary (non --by-material) "
                         "render: `magma` (default), `rainbow`, or any "
                         "matplotlib colormap name. `rainbow` is the "
                         "black-purple-blue-cyan-green-yellow-red ramp the "
                         "older SPH merger papers render density with; it is "
                         "offered for visual comparison with those figures, "
                         "not because it reads better -- it is not "
                         "perceptually uniform and invents edges at the colour "
                         "transitions. Whatever you pick, prefer a ramp that "
                         "bottoms out at BLACK: one that starts at a saturated "
                         "colour paints empty sky as a solid background. "
                         "Ignored by --by-material, whose hue is the material")
    ap.add_argument("--rho0", type=float, default=None,
                    help="reference density (code) for the --mode slice contour")
    ap.add_argument("--alpha-dex", type=float, default=6.0,
                    help="--mode proj only: dex of line-of-sight mass over which "
                         "the map fades out, damping the flat-topped kernel discs "
                         "an isolated particle would otherwise paint")
    ap.add_argument("--by-material", action="store_true",
                    help="colour by the v4 per-particle material tag `spec`: hue = "
                         "material (quark/qm blue, nuclear pp/poly orange-amber, "
                         "assigned by EOS kind so --star0/--star1 order cannot flip "
                         "it), brightness = the field, on the same fixed scales. "
                         "Makes the strange-matter conversion front visible "
                         "(ROADMAP #7b). Needs a v4 snapshot with two materials")
    ap.add_argument("--no-masses", action="store_true",
                    help="skip the mass-budget strip (and its O(N^2) work)")
    ap.add_argument("--baryons", dest="baryons", action="store_true",
                    default=None,
                    help="add the BARYON row to the mass strip (SPEC Sec. 25): "
                         "N_B, M_B_mn, the baryon-averaged E/A, E_chem, f_B vs "
                         "f_M and nb_gap. ON by default for binary runs; opt-in "
                         "for merge runs, whose strip is the published one")
    ap.add_argument("--no-baryons", dest="baryons", action="store_false",
                    help="drop the baryon row and report only sum(m_i), which is "
                         "currency-mixed across species")
    ap.add_argument("--ejecta-rmin", type=float, default=25.0, metavar="KM",
                    help="RELATIVISTIC runs: count a particle unbound only "
                         "beyond this radius (0 = no gate). eps is a boundness "
                         "statement on the stationary exterior only; ungated, "
                         "the first GR merger reported 4.4e-3 Msun of which "
                         "EVERY particle sat inside the remnant. The gate is "
                         "printed on the UNBOUND cell so the claim is explicit")
    ap.add_argument("--remnant-radius", type=float, default=None, metavar="KM",
                    help="split the bound mass into `remnant (<R)` and `disc (>R)` "
                         "at R km from the densest bound particle. OFF by default: "
                         "remnant and disc are continuous in density and radius, so "
                         "every such R is a choice, not a measurement — the value "
                         "you pass is printed in the label with the number")
    ap.add_argument("--dpi", type=int, default=110)
    ap.add_argument("--jobs", type=int, default=0, metavar="N",
                    help="render N frames in parallel (0 = auto, 1 = the "
                         "sequential original). Frames are independent, so this "
                         "parallelises the SPH kernel and matplotlib as well as "
                         "the mass budget -- the ~2 s/frame floor that a faster "
                         "potential alone cannot break. Auto stays well under "
                         "the core count because each worker holds ~330 MB of "
                         "direct-sum temporaries plus its own figure")
    ap.add_argument("--check-prefilter", action="store_true",
                    help="every frame, also run the full O(N^2) sum and verify "
                         "that the O(N) bound classified every particle the same "
                         "way. Costs the entire speedup; run it once on a new "
                         "run, or with --every, not for a production render")
    args = ap.parse_args(argv)

    import imageio.v2 as imageio

    rundir = args.run
    info = reader.read_run_info(rundir)
    name = reader.run_name(rundir, info)
    pot = str(reader.get_param(info, "pot", "potential", default="pw"))
    snaps = reader.find_snapshots(rundir)
    if not snaps:
        raise SystemExit(f"no snapshots in {rundir}")
    snaps = snaps[::max(1, args.every)]
    rho0 = args.rho0 if args.rho0 is not None else reader.run_rho0(rundir, info)

    # --- what run_info.json, and ONLY run_info.json, decides -----------------
    # Both markers are read through movie_common's parsers rather than re-read
    # here, so the CONTRACT with the relativistic driver has exactly one
    # implementation in this repo: a malformed collapse block warns once there
    # and stamps nothing (it refuses to guess when the run stopped being
    # trustworthy), and the relativistic route is an explicit key, never
    # inferred from a file lying about on disk.
    relativistic = mm.run_is_relativistic(info)
    cmark = mm.collapse_marker(info)
    # THE TRIP USUALLY LANDS BETWEEN THE LAST SNAPSHOT AND THE STOP: the
    # detector halts the run at the very step it fires, and snapshots are
    # written every N steps, so "stamp frames at or after t" can match ZERO
    # frames -- a collapse movie that looks like a healthy merger, the exact
    # failure the stamp exists to prevent. When the marker sits just past
    # the final frame (within a few frame intervals), the final frame is
    # stamped too; the banner carries the absolute trip time, so it stays
    # accurate. A marker far beyond the last snapshot (stale snapshots)
    # still refuses, with one warning.
    stamp_final = False
    if cmark is not None and snaps:
        t_frames = [reader.read_snapshot(p).t for p in (snaps[-1],)]
        t_last = t_frames[-1]
        if t_last < cmark["t"]:
            gap = cmark["t"] - t_last
            spacing = (t_last - reader.read_snapshot(snaps[-2]).t) \
                if len(snaps) > 1 else gap
            if gap <= 5.0 * max(spacing, 1e-12):
                stamp_final = True
                print(f"[views] collapse marker t={cmark['t']:.6g} falls "
                      f"{gap:.3g} beyond the final frame (t={t_last:.6g}); "
                      f"the FINAL frame is stamped so the movie cannot end "
                      f"looking healthy.")
            else:
                print(f"WARNING: collapse marker t={cmark['t']:.6g} is far "
                      f"beyond the last snapshot (t={t_last:.6g}); frames "
                      f"are NOT stamped -- are the snapshots stale?",
                      file=sys.stderr)
    if cmark is not None:
        tms = cmark["t_ms"]
        print("[views] run_info.json carries a BLACK-HOLE-FORMATION marker at "
              "t = %.6g%s: every frame at or after it is STAMPED. Past horizon "
              "formation this code has no apparent-horizon finder and no "
              "excision, so those frames are numerics, not physics."
              % (cmark["t"],
                 (" (%.3f ms)" % tms) if isinstance(tms, (int, float)) else ""))
    # The eps sidecars decide whether a boundness number exists AT ALL on a
    # relativistic run, so their presence is established once, up front, from
    # the frames actually being rendered -- not discovered silently frame by
    # frame with the cells quietly appearing and disappearing.
    n_eps = 0
    if relativistic and not args.no_masses:
        n_eps = sum(1 for p in snaps
                    if os.path.exists(reader.eps_sidecar_path(p)))
        print(f"[views] run_info.json marks this run RELATIVISTIC (XCFC): the "
              f"fate partition comes from the Killing energy in the "
              f"snap_NNNN.eps sidecars (eps > {reader.EPS_UNBOUND:.4g}), NOT "
              f"from E = 0.5 v^2 + Phi_self, which is invalid here "
              f"({n_eps}/{len(snaps)} rendered frames carry a sidecar)")
        if n_eps:
            # THE INTERIOR CAVEAT, said once, in the same words tools/gr_ejecta.py
            # puts in its receipt. eps is a boundness statement on the (nearly)
            # stationary EXTERIOR; inside the remnant it is not one, and on the
            # first relativistic merger EVERY particle over the threshold sat
            # inside r = 12 (docs/L4_GATES_LOG.md), i.e. the raw number was an
            # artefact of applying an asymptotic criterion in the strong field.
            # The strip reports the RAW threshold -- gr_ejecta.py --rmin 0's
            # number, so the two agree frame for frame -- and no radius gate is
            # invented here, because every such radius is a choice.
            print("[views] caveat: eps is a boundness statement only on the "
                  "(nearly) stationary EXTERIOR; the strip's number is UNGATED "
                  "in radius, exactly as tools/gr_ejecta.py --rmin 0 reports "
                  "it. Use that tool's --rmin for the gated figure before "
                  "quoting an ejecta mass.")
        if n_eps < len(snaps):
            # ONE warning, on stderr, at startup. The Newtonian formula is not
            # a fallback: on XCFC data it is a different quantity with the same
            # units (see mass_budget), so the alternative to a measurement here
            # is silence, not an estimate.
            print("WARNING: %d of %d rendered frames of this RELATIVISTIC run "
                  "have no snap_NNNN.eps sidecar; those frames will carry NO "
                  "bound/unbound cells. The Newtonian criterion is refused, "
                  "not substituted -- re-run the evolver with --snap-every to "
                  "get the sidecars, or read tools/gr_ejecta.py's receipt."
                  % (len(snaps) - n_eps, len(snaps)), file=sys.stderr)
    if relativistic and args.check_prefilter:
        # --check-prefilter audits the O(N) bound on Phi_self against the full
        # O(N^2) Newtonian sum. Neither exists on the eps path (the metric
        # carries the gravity, the classification is O(N) and exact), so
        # running it would burn the time to compare an invalid criterion with
        # itself. Disabled loudly rather than quietly ignored.
        print("REFUSED: --check-prefilter audits the NEWTONIAN self-potential "
              "prefilter, which this relativistic run does not use -- the eps "
              "criterion is O(N) and has no prefilter to check. Continuing "
              "without it.", file=sys.stderr)
        args.check_prefilter = False

    s_first, s_last = reader.read_snapshot(snaps[0]), reader.read_snapshot(snaps[-1])
    has_bh = bool(s_first.flags & 1) if s_first.version >= 4 else s_first.M_BH > 0
    racc_mult = reader.run_racc_mult(rundir, info) if has_bh else 0.0
    m_bh0 = float(s_first.M_BH)
    m_fluid0 = float(s_first.m.sum()) if s_first.N else 1.0
    # Escaper removal: the per-removal record, resolved ONCE here (one warning
    # if the armed run never wrote it) and shipped to the workers as arrays.
    esc = mm.escaper_removal_ledger(rundir, info)
    if esc is not None:
        print(f"[views] escaper removal armed: {esc['n']} event(s), "
              f"{esc['m_total']:.5f} Msun removed over the run "
              f"({100.0 * esc['m_total'] / m_fluid0:.2f}% of M_fluid(0)); the "
              f"mass closure includes it and the FATE row shows it")

    single = None
    if args.single:
        v, _, z = args.single.partition(":")
        if v not in VIEWS or z not in ("", "close", "wide"):
            raise SystemExit(
                f"--single wants VIEW[:ZOOM] with VIEW in "
                f"{'/'.join(VIEWS)} and ZOOM close|wide, got '{args.single}'")
        single = (v, z or "close")
        views = (v,)
    else:
        views = ("polar", args.edge)

    # --- which per-particle tags this run actually carries -------------------
    # `star` is fixed at birth, so the first snapshot settles it. `spec` is
    # MUTABLE: in a burning run every particle of the consumed species is still
    # tag 0 at t = 0 and the second tag only lights up later, so the last
    # snapshot has to be consulted too -- otherwise the material row would be
    # dropped from exactly the runs it exists for.
    star_tags = (np.unique(s_first.star).tolist()
                 if s_first.star is not None and s_first.nstar > 1 else [])
    spec_tags = sorted(set(np.unique(s_first.spec).tolist())
                       | set(np.unique(s_last.spec).tolist())) \
        if s_first.spec is not None else []
    mat_names = mm.material_labels(rundir) if len(spec_tags) > 1 else None

    # --- --by-material: fail loudly at startup, not 40 frames in -------------
    mat = None
    if args.by_material:
        if s_first.version < 4 or s_first.spec is None:
            raise SystemExit(
                f"--by-material needs a v4 snapshot with the per-particle material "
                f"tag `spec`; {snaps[0]} is v{s_first.version}. Binary runs "
                f"(`sph_newtonian binary`) write v4; merge runs do not. Drop --by-material "
                f"for the ordinary single-material movie.")
        if len(spec_tags) < 2:
            print(f"[views] note: every particle carries material tag "
                  f"{spec_tags[0] if spec_tags else 0} in both the first and the "
                  f"last snapshot, so --by-material has nothing to distinguish "
                  f"(single-material run, or a mixed pair with --no-burning that "
                  f"never converted).\n        Falling back to the ordinary "
                  f"rendering.")
            args.by_material = False
        else:
            mat = {"cmaps": mm.material_cmaps(rundir), "names": mat_names}
            hue = [_hue_name(c) for c in mat["cmaps"]]
            print(f"[views] by-material: {mat_names[0][0]} (tag 0, {hue[0]}) and "
                  f"{mat_names[1][0]} (tag 1, {hue[1]}); "
                  f"t=0 counts {int((s_first.spec == 0).sum())} / "
                  f"{int((s_first.spec == 1).sum())}, final "
                  f"{int((s_last.spec == 0).sum())} / "
                  f"{int((s_last.spec == 1).sum())}")

    # --- windows ------------------------------------------------------------
    if args.span is None:
        rr = np.sqrt(s_first.x ** 2 + s_first.y ** 2 + s_first.z ** 2)
        args.span = 1.25 * float(rr.max()) * KM
    ref_wide = s_last if s_last.N else s_first
    if args.wide_span is None:
        rr = np.sqrt(ref_wide.x ** 2 + ref_wide.y ** 2 + ref_wide.z ** 2) * KM
        w = float(np.percentile(rr, 99.5)) * 1.15 if rr.size else args.span * 5
        args.wide_span = max(w, args.span * 2.5)

    dirname = os.path.basename(os.path.normpath(rundir))
    title = dirname if str(name) in ("custom", "", "None") else f"{dirname}  [{name}]"
    # Resolve the ceiling ONCE, here, and carry it on args: cfg["args"] is what
    # crosses the process boundary to the frame workers (_worker_init), so a
    # module global would not propagate but an attribute does. Scoring an XCFC
    # run against the Newtonian H_MAX_CODE over-counts pinned particles.
    args.h_ceiling = resolve_h_ceiling(rundir)
    fh = frac_at_h_ceiling(ref_wide, args.h_ceiling)
    if fh > 0.2:
        print(f"[views] WARNING: {100 * fh:.0f}% of the surviving particles sit at "
              f"the h ceiling ({args.h_ceiling:.6g} code = "
              f"{args.h_ceiling * KM:.2f} km), so "
              f"their rho is set by the clamp, not measured. Masses are "
              f"unaffected; density/temperature of the diffuse outflow are not "
              f"physical there.")
    print(f"[views] {title}: mode={args.mode}  "
          + (f"SINGLE PANEL {single[0]} ({single[1]})  " if single
             else f"views={views}  ")
          + f"close={args.span:.1f} km  wide={args.wide_span:.1f} km  "
            f"{len(snaps)} frames")

    # --- the baryon ledger ---------------------------------------------------
    # Default ON for binary runs, opt-in for merge runs so the published strips
    # are unchanged. Loading it warns whenever the invariant had to be derived,
    # so a drift-prone number can never pass as the stored one.
    is_binary = (str(info.get("mode", "")).strip().lower() == "binary"
                 or bool(info.get("star0")))
    want_bar = (args.baryons if args.baryons is not None
                else is_binary) and not args.no_masses
    led = None
    if want_bar:
        try:
            led = baryons.load(rundir, info)
        except SystemExit as exc:
            print(f"[views] note: baryon ledger unavailable ({exc}); the strip "
                  f"will show sum(m_i) only, which is currency-mixed across "
                  f"species if this run has two.")
        else:
            print(f"[views] baryons: invariant source '{led.source}'"
                  + ("  *** DERIVED FROM AN EVOLVED STATE: every baryon number "
                     "in this movie is DRIFT-PRONE ***" if led.drift_prone
                     else ""))
    if not args.no_masses:
        # The first bit names the CRITERION, because it is the only line of the
        # startup log that says what "bound" will mean in this movie.
        if not relativistic:
            bits = ["ejecta.py partition (E>0 | bound"
                    + (f", r_acc={racc_mult:g} r_g" if has_bh else "") + ")"]
        elif n_eps:
            bits = [f"eps partition (eps > {reader.EPS_UNBOUND:.4g} | bound), "
                    f"the evolver's own criterion, from the .eps sidecars"]
        else:
            bits = ["NO fate cells: relativistic run with no eps sidecars"]
        if star_tags:
            bits.append(f"origin stars {star_tags}")
        if len(spec_tags) > 1:
            bits.append("materials " + " / ".join(n[1] for n in mat_names))
            bits.append("ejecta by material (= ejecta.py's ejecta_by_material)")
        if args.remnant_radius is not None:
            bits.append(f"remnant/disc split at {args.remnant_radius:g} km "
                        f"(a CHOICE, not a measurement)")
        print("[views] mass strip: " + "; ".join(bits))

    n = args.grid
    g_close = np.linspace(-args.span, args.span, n) / KM        # code units
    g_wide = np.linspace(-args.wide_span, args.wide_span, n) / KM

    # --- fixed colour scales ------------------------------------------------
    # close: from the first frame, where the star is intact and densest
    # wide:  from the frame where matter is farthest out
    # Unaffected by --by-material: the per-material maps sum to this same field.
    def _scan(snap, g):
        mm_, ss = 0.0, 0.0
        for v in views:
            f, _, sig, _ = view_map(snap, v, g, g, args.mode)
            mm_ = max(mm_, float(f.max()))
            if sig is not None:
                ss = max(ss, float(sig.max()))
        return mm_, ss

    pk, sig_close = _scan(s_first, g_close)
    vmax = math.log10(max(pk, 1e-300)); vmin = vmax - args.range_dex
    pk, sig_wide = _scan(ref_wide, g_wide)
    wvmax = math.log10(max(pk, 1e-300)); wvmin = wvmax - args.wide_range_dex
    # opacity references, fixed for the whole movie: a per-frame reference would
    # make the faded discs grow as particles are accreted (a fixed reference)
    sig_close = math.log10(max(sig_close, 1e-300))
    sig_wide = math.log10(max(sig_wide, 1e-300))

    if args.mode == "column":
        unit, logu = "g cm$^{-2}$", math.log10(SIGMA_U_CGS)
        sym = r"$\log_{10}\ \Sigma$"
    else:
        unit, logu = "g cm$^{-3}$", math.log10(reader.RHO_U_CGS)
        sym = r"$\log_{10}\ \rho$" if args.mode == "slice" \
            else r"$\log_{10}\ \langle\rho\rangle$"

    out = args.out or os.path.join(
        rundir,
        f"movie_{single[0]}_{single[1]}_{args.mode}.mp4" if single
        else f"movie_views_{args.mode}.mp4")
    writer = imageio.get_writer(out, fps=args.fps, codec="libx264",
                                quality=8, macro_block_size=None)
    # Everything a worker needs, as primitives: `mat` and `led` are rebuilt on
    # the other side (see _worker_init), not shipped.
    # --- the lapse series (relativistic runs): alpha_min per accepted step
    # from diag.csv, plus the collapse trigger from the science receipt
    # (hold_collapse_alpha_threshold) or run_info's collapse block. Resolved
    # in the parent and shipped as plain data, same discipline as cmark. The
    # Newtonian diag's alpha_* columns are ARTIFICIAL-VISCOSITY coefficients,
    # not the lapse, so this is gated on `relativistic` and never guessed.
    lapse = None
    if relativistic:
        dpath = os.path.join(rundir, "diag.csv")
        try:
            with open(dpath, "r", encoding="utf-8") as f:
                drows = list(csv.DictReader(f))
            if drows and "alpha_min" in drows[0]:
                lt = np.array([float(r["t"]) for r in drows])
                la = np.array([float(r["alpha_min"]) for r in drows])
                good = np.isfinite(lt) & np.isfinite(la)
                trig = None
                sr = info.get("science_receipt")
                if isinstance(sr, str):
                    try:
                        with open(os.path.join(rundir, sr), "r",
                                  encoding="utf-8") as f:
                            trig = json.load(f).get(
                                "hold_collapse_alpha_threshold")
                    except (OSError, ValueError):
                        trig = None
                if trig is None:
                    c = info.get("collapse")
                    if isinstance(c, dict):
                        trig = c.get("threshold_alpha")
                trig = float(trig) if isinstance(trig, (int, float)) else None
                if good.any():
                    lapse = {"t": lt[good], "a": la[good], "trigger": trig}
        except OSError:
            lapse = None

    cfg = dict(rundir=rundir, args=args, views=views, pot=pot, title=title,
               vmin=vmin, vmax=vmax, wvmin=wvmin, wvmax=wvmax,
               sym=sym, unit=unit, logu=logu, rho0=rho0,
               has_bh=has_bh, racc_mult=racc_mult,
               sig_close=sig_close, sig_wide=sig_wide,
               m_bh0=m_bh0, m_fluid0=m_fluid0, mat_names=mat_names, esc=esc,
               spec_tags=spec_tags, star_tags=star_tags, nframes=len(snaps),
               want_mat=bool(args.by_material), want_bar=bool(want_bar),
               # Both resolved in the parent and shipped as plain data: a
               # worker must not re-parse run_info.json, or a malformed
               # collapse block would print its one-time warning once PER
               # PROCESS and the stamp decision could differ between frames.
               relativistic=bool(relativistic), cmark=cmark, lapse=lapse,
               eps_rmin=float(args.ejecta_rmin) / KM, single=single,
               stamp_final=stamp_final)

    # Auto is deliberately BELOW the logical core count: the work is memory
    # bound, so hyperthreads buy little, and each worker's direct-sum
    # temporaries are ~330 MB. 1 reproduces the sequential original exactly.
    jobs = args.jobs if args.jobs > 0 else max(1, min(5, (os.cpu_count() or 2) // 2))
    jobs = max(1, min(jobs, len(snaps)))
    print(f"[views] {jobs} worker" + ("s" if jobs > 1 else " (sequential)")
          + ("; --check-prefilter ON: the full O(N^2) sum runs too, so this "
             "render is SLOWER than the original" if args.check_prefilter else ""))

    worst = 0.0
    n_cand_max = 0

    def _consume(results):
        nonlocal worst, n_cand_max
        for i, frame, budget, msg in results:
            if budget is not None:
                worst = max(worst, budget["resid"])
                if budget["n_cand"] is not None:
                    n_cand_max = max(n_cand_max, budget["n_cand"])
                if budget["resid"] > CLOSURE_TOL:
                    print(f"[views] WARNING frame {i}: mass budget does not close, "
                          f"residual {budget['resid']:.3e} Msun")
                if budget["check"]:
                    print(f"[views] WARNING frame {i}: the O(N) bound and the full "
                          f"O(N^2) sum disagree on {budget['check']} particle(s) "
                          f"-- the prefilter is UNSOUND on this run; report it "
                          f"(the bound's derivation is in the SPEED note) and "
                          f"do not quote this movie's fate numbers")
            writer.append_data(frame)
            if i == len(snaps) - 1:
                for _ in range(max(0, args.hold - 1)):
                    writer.append_data(frame)
            if i % 20 == 0 or i == len(snaps) - 1:
                print(msg)

    try:
        if jobs == 1:
            _worker_init(cfg, reuse={"mat": mat, "led": led})
            _consume(_frame_job(t) for t in enumerate(snaps))
        else:
            ex = ProcessPoolExecutor(max_workers=jobs, initializer=_worker_init,
                                     initargs=(cfg,))
            try:
                _consume(_ordered(ex, snaps, 2 * jobs))
            except BaseException:
                # Ctrl-C must not wait for every queued frame to finish drawing.
                ex.shutdown(wait=False, cancel_futures=True)
                raise
            else:
                ex.shutdown()
    finally:
        writer.close()
    if not args.no_masses:
        # The prefilter line is a statement about the NEWTONIAN direct sum. On
        # the eps path no such sum runs, and printing "at most 0 particles"
        # there would read as "nothing was unbound", which is a different
        # claim entirely.
        if not relativistic:
            print(f"[views] prefilter: the exact direct sum ran on at most "
                  f"{n_cand_max} particle(s) in any frame "
                  f"(the original ran it on all {s_first.N} in every frame)")
        print(f"[views] mass closure: worst residual over all frames "
              f"{worst:.3e} Msun (tolerance {CLOSURE_TOL:.0e})"
              + (f"; includes {esc['m_total']:.5f} Msun removed by the "
                 f"evolver in {esc['n']} event(s)" if esc is not None else ""))
    print(f"[views] wrote {out}  ({os.path.getsize(out) / 1e6:.1f} MB)")
    return 0


# ---------------------------------------------------------------------------
def _panel(ax, s, args, view, g, span, lo, hi, rho0, has_bh, racc_mult, label,
           sig_ref=None, mat=None):
    ax.set_facecolor("black")
    ua, va, wa = VIEWS[view]
    vm, w0, sig, frac = view_map(s, view, g, g, args.mode,
                                 by_material=bool(mat))
    with np.errstate(divide="ignore"):
        fmap = np.log10(np.maximum(vm, 1e-300))
    alpha = None
    if sig is not None and sig_ref is not None:
        # fade where little mass lies along the line of sight, on a fixed scale
        with np.errstate(divide="ignore"):
            ls = np.log10(np.maximum(sig, 1e-300))
        dex = max(args.alpha_dex, 1e-6)
        alpha = np.clip((ls - (sig_ref - dex)) / dex, 0.10, 1.0)
        alpha[vm <= 0.0] = 0.0
    if mat is not None:
        # Brightness on exactly the same fixed lo..hi log scale the magma render
        # uses, so the close pair and the wide pair each keep their own single
        # scale for the whole movie; only the hue is new.
        norm = np.clip((fmap - lo) / max(hi - lo, 1e-12), 0.0, 1.0)
        rgba = mm.blend_materials(norm, frac, mat["cmaps"])
        rgba[..., 3] = alpha if alpha is not None else (vm > 0.0).astype(float)
        im = ax.imshow(rgba, origin="lower", extent=[-span, span, -span, span],
                       interpolation="bilinear")
    else:
        im = ax.imshow(fmap, origin="lower", cmap=resolve_cmap(args.cmap),
                       vmin=lo, vmax=hi,
                       alpha=alpha, extent=[-span, span, -span, span],
                       interpolation="bilinear")
    if args.mode == "slice" and rho0 is not None and s.N and \
            fmap.max() >= math.log10(rho0):
        ax.contour(g * KM, g * KM, fmap, levels=[math.log10(rho0)],
                   colors="white", linewidths=1.0)
    if has_bh:
        # Draw what the panel actually shows, or real matter gets hidden. In
        # slice mode the panel is a plane, so the hole is that plane's
        # intersection with the sphere -- radius sqrt(r_acc^2 - dw^2), and
        # nothing at all when the plane misses it (filling is safe: no fluid
        # survives inside r_acc). In the projected modes the map integrates the
        # whole line of sight, including matter in FRONT of the hole, so a
        # filled disk would erase signal: outline only.
        cu, cv = _bh(s, ua) * KM, _bh(s, va) * KM
        r_acc = racc_mult * 2.0 * s.M_BH * KM
        if args.mode == "slice":
            dw = ((w0 - _bh(s, wa)) * KM) if w0 is not None else 0.0
            if r_acc * r_acc > dw * dw:
                rr = math.sqrt(r_acc * r_acc - dw * dw)
                ax.add_patch(plt.Circle((cu, cv), rr, color="black", zorder=5))
                ax.add_patch(plt.Circle((cu, cv), rr, fill=False, ec="0.45",
                                        lw=0.8, zorder=6))
        else:
            ax.add_patch(plt.Circle((cu, cv), r_acc, fill=False, ec="0.5",
                                    lw=0.9, ls="--", zorder=6))
    fh = frac_at_h_ceiling(s, getattr(args, "h_ceiling", H_MAX_CODE))
    if fh > 0.2 and "wide" in label:
        ax.text(0.03, 0.95, f"rho clamp-limited: {100 * fh:.0f}% at h_max",
                transform=ax.transAxes, color="#ffb3b3", fontsize=8,
                va="top", ha="left")
    if w0 is not None:
        ax.text(0.97, 0.03, f"slice {wa} = {w0 * KM:+.1f} km",
                transform=ax.transAxes, color="0.6", fontsize=7.5,
                ha="right", va="bottom")
    ax.set_xlim(-span, span); ax.set_ylim(-span, span); ax.set_aspect("equal")
    ax.set_xlabel(f"{ua} [km]", color="0.8", fontsize=9)
    ax.set_ylabel(f"{va} [km]", color="0.8", fontsize=9)
    ax.tick_params(colors="0.6", labelsize=8)
    for sp in ax.spines.values():
        sp.set_color("0.35")
    ax.set_title(label, color="0.92", fontsize=11, pad=5)
    return im


def _style_bar(cb, lo, hi, logu, ticklabels=True):
    """Relabel a log10(code) bar in cgs without touching vmin/vmax."""
    ticks = [t for t in cb.get_ticks() if lo <= t <= hi]
    if ticks:
        cb.set_ticks(ticks)
        cb.set_ticklabels([f"{t + logu:.1f}" if ticklabels else ""
                           for t in ticks])
    cb.ax.tick_params(colors="0.7", labelsize=8)
    cb.outline.set_edgecolor("0.4")
    return cb


def _colour_bars(fig, im, y, h, lo, hi, sym, unit, logu, sub, mat):
    """The colour key for one panel pair, in the reserved right margin.

    One magma bar normally; with --by-material one THIN bar per material, side by
    side on the identical numeric scale, each captioned with its MATERIAL NAME
    (never the tag number) so the hue is decodable without reading the docs. Only
    the outer bar is tick-labelled: the numbers are the same on both and printing
    them twice would leave no room for the frame.
    """
    if mat is None:
        cb = fig.colorbar(im, cax=fig.add_axes([0.868, y, 0.017, h]))
        cb.set_label(f"{sym}  [{unit}]\n{sub}", color="0.85", fontsize=9)
        _style_bar(cb, lo, hi, logu)
        return
    norm = Normalize(vmin=lo, vmax=hi)
    for k, x in ((0, 0.8565), (1, 0.8775)):
        sm = plt.cm.ScalarMappable(cmap=mat["cmaps"][k], norm=norm)
        cb = fig.colorbar(sm, cax=fig.add_axes([x, y, 0.0145, h]))
        _style_bar(cb, lo, hi, logu, ticklabels=(k == 1))
        if k == 1:
            cb.set_label(f"{sym}  [{unit}]\n{sub}", color="0.85", fontsize=9)
        fig.text(x + 0.0072, y + h + 0.008, mat["names"][k][1], rotation=90,
                 color="0.85", fontsize=8, ha="center", va="bottom")


_VIEW_LABEL = {"polar": "polar (face-on)", "equatorial": "equatorial (edge-on)",
               "transverse": "transverse (edge-on)"}


def _render_single(s, args, single, gc, gw, vmin, vmax, wvmin, wvmax, sym, unit,
                   logu, rho0, has_bh, racc_mult, title, budget,
                   sig_close, sig_wide, mat, cmark, force_stamp=False):
    """One panel, everything else identical to the 2x2 render.

    The panel is drawn by the SAME _panel() on the SAME grid, fixed colour
    scale and opacity reference as the corresponding 2x2 panel, so a single-
    panel frame is that panel, larger — not a differently normalised picture.
    The mass strip, the colour key, the title and the collapse stamp are the
    shared implementations.
    """
    view, zoom = single
    g, span, lo, hi, sref = ((gc, args.span, vmin, vmax, sig_close)
                             if zoom == "close" else
                             (gw, args.wide_span, wvmin, wvmax, sig_wide))
    fig = plt.figure(figsize=(8.2, 8.8), dpi=args.dpi)
    fig.patch.set_facecolor("black")
    rows = _strip_rows(budget)
    strip_y, strip_h = ((0.012, 0.0), (0.012, 0.076), (0.010, 0.112),
                        (0.008, 0.150))[rows]
    bottom = 0.10 if rows == 0 else strip_y + strip_h + 0.046
    top = 0.905
    gs = fig.add_gridspec(1, 1, left=0.085, right=0.845, bottom=bottom, top=top)
    vlab = _VIEW_LABEL[view] + (" — wide field" if zoom == "wide" else "")
    im = _panel(fig.add_subplot(gs[0, 0]), s, args, view, g, span,
                lo, hi, rho0, has_bh, racc_mult, vlab, sref, mat)
    _colour_bars(fig, im, bottom, top - bottom, lo, hi, sym, unit, logu,
                 f"{zoom} panel", mat)
    if budget is not None:
        _mass_strip(fig, s, budget, has_bh, rows, strip_y, strip_h)
    fig.suptitle(f"{title}    t = {s.t_ms:.4f} ms    N = {s.N}",
                 color="white", fontsize=13, y=0.982)
    if cmark is not None and (s.t >= cmark["t"] or force_stamp):
        mm.stamp_collapse_figure(fig, cmark)
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    return buf


def _render(s, args, views, gc, gw, vmin, vmax, wvmin, wvmax, sym, unit, logu,
            rho0, has_bh, racc_mult, title, budget, sig_close=None, sig_wide=None,
            mat=None, cmark=None, single=None, force_stamp=False):
    if single is not None:
        return _render_single(s, args, single, gc, gw, vmin, vmax, wvmin, wvmax,
                              sym, unit, logu, rho0, has_bh, racc_mult, title,
                              budget, sig_close, sig_wide, mat, cmark,
                              force_stamp)
    fig = plt.figure(figsize=(11.4, 10.4), dpi=args.dpi)
    fig.patch.set_facecolor("black")
    # Strip geometry first: a second strip row (origin star / material) has to
    # come out of the panels' height, not overlap them. The 0.042 clearance is
    # what the wide panels' tick labels plus their "x [km]" need; with less the
    # axis label is clipped by the strip's top border.
    rows = _strip_rows(budget)
    strip_y, strip_h = ((0.012, 0.0), (0.012, 0.076), (0.010, 0.112),
                        (0.008, 0.150))[rows]
    bottom = 0.115 if rows == 0 else strip_y + strip_h + 0.042
    top = 0.915
    # Explicit geometry: letting fig.colorbar() steal space from a list of axes
    # puts the two bars on top of each other, because the second call re-shrinks
    # axes the first already shrank. Reserve the right margin, place by hand.
    hspace = 0.28
    gs = fig.add_gridspec(2, 2, left=0.065, right=0.845, bottom=bottom, top=top,
                          wspace=0.20, hspace=hspace)
    row_h = (top - bottom) / (2.0 + hspace)
    ims = {}
    for col, view in enumerate(views):
        vlab = _VIEW_LABEL[view]
        ims[("close", col)] = _panel(
            fig.add_subplot(gs[0, col]), s, args, view, gc, args.span,
            vmin, vmax, rho0, has_bh, racc_mult, vlab, sig_close, mat)
        ax = fig.add_subplot(gs[1, col])
        ims[("wide", col)] = _panel(
            ax, s, args, view, gw, args.wide_span, wvmin, wvmax, rho0, has_bh,
            racc_mult, f"{vlab.split(' ')[0]} — wide field", sig_wide, mat)
        ax.add_patch(plt.Rectangle((-args.span, -args.span), 2 * args.span,
                                   2 * args.span, fill=False, ec="0.5",
                                   lw=0.7, ls=":", zorder=4))

    _colour_bars(fig, ims[("close", 0)], top - row_h, row_h, vmin, vmax,
                 sym, unit, logu, "close panels", mat)
    _colour_bars(fig, ims[("wide", 0)], bottom, row_h, wvmin, wvmax,
                 sym, unit, logu, "wide panels", mat)

    if budget is not None:
        _mass_strip(fig, s, budget, has_bh, rows, strip_y, strip_h)

    fig.suptitle(f"{title}    t = {s.t_ms:.4f} ms    N = {s.N}",
                 color="white", fontsize=13, y=0.982)

    # --- POST-COLLAPSE INVALIDITY STAMP --------------------------------------
    # Drawn LAST, after every panel, the colour bars, the strip and the title,
    # so nothing can cover it. Frames before the marked time are untouched --
    # byte-identical to an unmarked render -- which is what makes the stamp
    # informative rather than decorative: it appears exactly when the run
    # stopped being trustworthy and not one frame earlier.
    #
    # FIGURE-LEVEL, not per panel: this layout has four of them, and a banner
    # repeated four times at a quarter of the width each would sit on top of
    # the matter and read as an axis annotation. The band between the panel
    # titles (~0.935) and the suptitle (0.982) is free in every frame, so the
    # banner fits without moving anything -- the panels are identical whether
    # or not the frame is stamped, so the picture does not jump mid-movie.
    # The wording and the cage live in movie_common.stamp_collapse_figure, the
    # one shared implementation, so two renders cannot describe the same fact
    # in two different sentences.
    if cmark is not None and (s.t >= cmark["t"] or force_stamp):
        mm.stamp_collapse_figure(fig, cmark)

    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    return buf


def _strip_rows(budget):
    """0 (no strip), 1 (fate), 2 (+ provenance/composition), 3 (+ baryons).

    The baryon row is row 3 rather than extra columns on row 2 because it is a
    DIFFERENT LEDGER, not another partition of the same total: putting N_B on
    the same line as a set of M_sph slices would invite exactly the reading the
    row exists to prevent.
    """
    if budget is None:
        return 0
    n = 2 if (budget.get("by_star") or budget.get("by_spec")) else 1
    return n + 1 if budget.get("baryons") else n


def _lapse_cell(budget):
    """(label, value, hot) for the FATE row, or None when no lapse is known.

    The band words are QUALITATIVE anchors calibrated on this project's own
    measured states (isolated 1.35 Msun stars sit at alpha_min ~ 0.60-0.65,
    merger compression peaks at 0.48-0.50 without collapse, the NSQS collapse
    run tripped at 0.25); the raw number is always printed beside the word so
    the anchor can never replace the measurement. Below the trigger the run
    is in RUNAWAY CONTRACTION -- the same statement the red collapse stamp
    makes, deliberately in the same vocabulary. A trip means runaway, not
    (by itself) black-hole formation: there is no horizon finder here.
    """
    a = budget.get("lapse_now")
    if a is None:
        return None
    trig = budget.get("lapse_trigger")
    if trig is not None and a < trig:
        band, hot = "RUNAWAY", True
    elif trig is not None and a < trig + 0.05:
        band, hot = "NEAR TRIGGER", True
    elif a < 0.40:
        band, hot = "deep compression", True
    elif a < 0.55:
        band, hot = "compression", False
    else:
        band, hot = "stellar depth", False
    d = budget.get("lapse_trend", 0.0)
    arrow = "↓" if d < -1e-3 else ("↑" if d > 1e-3 else "→")
    lab = "lapse $\\alpha_{min}$" + (f" (runaway<{trig:g})"
                                     if trig is not None else "")
    return (lab, f"{a:.3f} {arrow} {band}", hot)


def _mass_strip(fig, s, budget, has_bh, rows, strip_y, strip_h):
    """Label/value columns along the bottom. All masses in Msun.

    Row 1 is FATE (where the mass went), row 2 is PROVENANCE and COMPOSITION
    (what it is made of): two questions, two lines, so neither has to be read out
    of a single over-long row. Row 2 is omitted entirely when the run carries
    neither tag.
    """
    mf = budget["m_fluid"]
    row1 = []
    if has_bh:
        acc = float(s.M_BH) - budget["m_bh0"]
        row1.append(("M_BH", f"{s.M_BH:.4f}", False))
        row1.append(("accreted", f"{acc:.4f} ({100 * acc / budget['m_fluid0']:.1f}%)",
                     False))
    row1.append(("fluid left", f"{mf:.4f}", False))
    rem = budget.get("removed")
    if rem is not None:
        # Escaper removal: the mass the EVOLVER took out of the box, by
        # channel.  Not part of the surviving fluid the other cells partition,
        # and NOT the UNBOUND cell (gone vs still here); drawn hot once it is
        # non-zero so the eye is told where the missing mass went.
        row1.append((f"REMOVED ({budget['n_removed_esc']} esc|"
                     f"{budget['n_removed_out']} out)",
                     f"{rem:.4f} ({100.0 * rem / budget['m_fluid0']:.2f}%)",
                     rem > 0.0))
    # WHICH CRITERION SPLIT THIS MASS is part of the label, never left implicit:
    # the same two words ("bound", "UNBOUND") stand for E = 0.5 v^2 + Phi_self > 0
    # on a Newtonian run and for eps > 1 + 1e-3 on a relativistic one, and the
    # numbers are not comparable. The Newtonian labels are the ones this strip
    # has always drawn, so Newtonian frames are unchanged to the pixel.
    crit = budget.get("crit")
    if crit is None:
        # Relativistic run, no sidecar for this frame. The cells are dropped
        # rather than filled from the Newtonian formula -- which here would be
        # a different quantity with the same units, i.e. a plausible wrong
        # number -- and the gap is LABELLED, so an empty fate row cannot be
        # read as "nothing was unbound".
        row1.append(("bound | UNBOUND (no eps sidecar)", "NOT MEASURED", True))
    else:
        # Named on the UNBOUND cell, which is the one a reader quotes and the
        # one drawn hot; every other fate cell is its complement within the
        # surviving fluid, so one naming fixes the meaning of the whole row.
        eps_lab = None
        if crit == "eps":
            eps_lab = f"eps>{reader.EPS_UNBOUND:.4g}"
            # The gate belongs ON the cell: "unbound" without it would be the
            # interior-contaminated number (see mass_budget).
            g = budget.get("eps_rmin", 0.0)
            eps_lab += (f", r>{g * KM:.0f} km" if g > 0.0 else ", UNGATED")
        if budget["remnant"] is None:
            row1.append(("bound (remnant+disc)", f"{budget['bound']:.4f}", False))
        else:
            r = budget["r_rem"]
            row1.append((f"remnant (<{r:g} km)", f"{budget['remnant']:.4f}", False))
            row1.append((f"disc (>{r:g} km)", f"{budget['disc']:.4f}", False))
        if budget["infall"] > 0.0:
            row1.append(("inside r_acc", f"{budget['infall']:.4f}", False))
        row1.append(("UNBOUND (%s)" % (eps_lab or "ejecta"),
                     f"{budget['ejecta']:.5f}", True))
    lc = _lapse_cell(budget)
    if lc is not None:
        row1.append(lc)
    ej_spec = budget.get("ejecta_by_spec")
    if ej_spec:
        # material names, never tag numbers; M_sph values — the additive (N_B)
        # version of this split lives on the BARYONS row
        nm = budget["names"]
        row1.append(("ejecta: " + " | ".join(
            (nm[k][1] if nm and k < len(nm) else f"mat {k}")
            for k in sorted(ej_spec)),
            " | ".join(f"{ej_spec[k]:.5f}" for k in sorted(ej_spec)), False))

    row2 = []
    if budget["by_star"]:
        # Name each star by its BIRTH material: on both engines' mixed routes
        # star k's particles are born species k (union assembly / --star0
        # order), and "born" stays true even on a burning run where the
        # mutable spec tag later flips — the star tag never does.
        nm_star = budget.get("names")
        for k in sorted(budget["by_star"]):
            born = (f" (born {nm_star[k][1]})"
                    if nm_star and k < len(nm_star) else "")
            row2.append((f"from star {k}{born}",
                         _pct(budget["by_star"][k], mf), False))
    if budget["by_spec"]:
        names = budget["names"]
        for k in sorted(budget["by_spec"]):
            lab = names[k][0] if names and k < len(names) else f"material {k}"
            row2.append((lab, _pct(budget["by_spec"][k], mf), False))

    # ROW 3 — the OTHER ledger. Rows 1 and 2 slice sum(m_i), which cannot move;
    # these are the numbers that do. N_B and M_B_mn are labelled so neither can
    # be read as a second mass, and nb_gap travels with them so no baryon number
    # is quoted without its error bar.
    row3 = []
    rep = budget.get("baryons")
    if rep:
        row3.append(("N$_B$ (conserved)", "%.4e" % rep["N_B"], True))
        row3.append(("M$_{B,m_n}$ = N$_B$m$_n$", "%.4f" % rep["M_B_mn"], False))
        if budget.get("N_B_removed") is not None:
            # what left the box, in the additive currency; the surviving N_B
            # above is no longer "conserved" on its own on a removal run
            row3.append(("N$_B$ removed", "%.4e" % budget["N_B_removed"], False))
        if rep.get("EA_bar_MeV") is not None:
            row3.append(("E/A cold [MeV]", "%.1f" % rep["EA_bar_MeV"], True))
        row3.append(("E$_{chem}$ [M$_\\odot$c$^2$]", "%.4f" % rep["E_chem"], True))
        if rep.get("f_B_conv") is not None and rep["n_conv"]:
            row3.append(("converted f$_B$ | f$_M$",
                         "%.3f | %.3f" % (rep["f_B_conv"], rep["f_M_conv"]),
                         False))
        if rep.get("nb_gap") is not None:
            row3.append(("n$_B$ gap (EOS vs inv.)",
                         "%+.1f%%" % (100.0 * rep["nb_gap"]), False))
        nbe = budget.get("N_B_ejecta_by_spec")
        if nbe:
            nm = budget["names"]
            row3.append(("N$_B$ ejecta " + "|".join(
                (nm[k][1] if nm and k < len(nm) else f"mat {k}")
                for k in sorted(nbe)),
                "|".join("%.2e" % nbe[k] for k in sorted(nbe)), True))

    ax = fig.add_axes([0.065, strip_y, 0.78, strip_h])
    ax.set_facecolor("black"); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color("0.3")
    # Only non-empty rows are laid out, so a merge run with --baryons gets
    # FATE + BARYONS (two rows) rather than an empty MADE OF band.
    drawn = [(t, c) for t, c in (("FATE", row1), ("MADE OF", row2),
                                 ("BARYONS", row3)) if c]
    nrow = max(1, len(drawn))
    ys = {1: ((0.74, 0.28),),
          2: ((0.85, 0.60), (0.36, 0.11)),
          3: ((0.90, 0.73), (0.57, 0.40), (0.24, 0.07))}[min(nrow, 3)]
    for ri, (tag, cols) in enumerate(drawn[:3]):
        ylab, yval = ys[ri]
        # 7+ cells (e.g. a removal run's REMOVED cell beside the lapse and
        # the ejecta split) need one more step down or the labels collide.
        fs_l = 8.5 if len(cols) <= 5 else (7.6 if len(cols) <= 6 else 6.4)
        fs_v = 11.5 if nrow == 1 else (10.0 if nrow == 2 else 9.2)
        if len(cols) > 6:
            fs_v -= 1.6
        for j, (lab, val, hot) in enumerate(cols):
            x = (j + 0.5) / len(cols)
            ax.text(x, ylab, lab, transform=ax.transAxes, ha="center",
                    va="center", color="0.95" if hot else "0.62", fontsize=fs_l)
            ax.text(x, yval, val, transform=ax.transAxes, ha="center",
                    va="center", color="#ffd27f" if hot else "0.92",
                    fontsize=fs_v, family="monospace")
        if nrow > 1:
            ax.text(0.004, (ylab + yval) / 2, tag, transform=ax.transAxes,
                    ha="left", va="center", color="0.42", fontsize=6.5,
                    rotation=90)
    # stops short of the right edge so the unit marker is not struck through
    for k in range(1, min(nrow, 3)):
        ax.axhline(1.0 - k / min(nrow, 3), xmax=0.962, color="0.3", lw=0.7)
    ax.text(0.997, 0.5, r"M$_\odot$", transform=ax.transAxes, ha="right",
            va="center", color="0.5", fontsize=8)


def _pct(m, tot):
    return f"{m:.4f} ({100 * m / tot:.1f}%)" if tot > 0 else f"{m:.4f}"


if __name__ == "__main__":
    sys.exit(main())
