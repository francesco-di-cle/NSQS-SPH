"""movie_common.py — the SHARED movie-rendering contract, in one place.

Everything here used to live in make_movie.py, whose single-panel renderer
was retired on 2026-08-12 (make_movie_views2.py --single is its replacement,
and make_movie_views.py, the superseded 2x2 original, went with it). These
are the pieces every renderer must agree on and therefore must not
reimplement:

  * the material colour convention (quark BLUE, nuclear AMBER, resolved from
    the EOS KIND so swapping --star0/--star1 cannot invert what a colour
    means), the ramps, the blend, and the material name resolution;
  * the run_info.json parsers for run kind, the relativistic marker and the
    collapse marker (a malformed collapse block warns once and stamps
    NOTHING — inventing a time would mislabel valid frames as invalid);
  * the post-collapse invalidity stamp: wording and figure-level drawing.

Every docstring below is the original contract, moved verbatim.
"""
from __future__ import annotations

import dataclasses
import json
import csv
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402
import temperature  # noqa: E402
from plot_frames import midplane_density  # noqa: E402


# ---------------------------------------------------------------------------
# Per-material colouring (--by-material)
# ---------------------------------------------------------------------------
# Two sequential ramps, black -> saturated -> pale, so LUMINANCE still carries the
# field exactly as magma/inferno do, and only the HUE says which material it is.
# Blue vs orange is the pair that survives every common form of colour-vision
# deficiency (they differ in the S-cone/luminance directions, not on the red-green
# axis), and neither ramp ends at pure white: if both did, the densest and most
# interesting matter would lose its hue precisely where the answer matters.
# Both start at (near) black on purpose: a pixel with no kernel support clips to
# the bottom of the scale, and the background must stay black there.
#
# THE CONVENTION IS FIXED AND IT IS BY MATERIAL, NOT BY TAG:
#     quark / strange matter -> BLUE,   nuclear (pp, poly) -> ORANGE/AMBER.
# It is resolved from the sidecar EOS kind (material_cmaps below), so building the
# pair the other way round -- `--star0` the quark star instead of the neutron star
# -- cannot silently invert what the colours mean.
CMAP_QUARK = LinearSegmentedColormap.from_list("quark_blue", [
    (0.00, "#000308"), (0.18, "#0b2f6b"), (0.42, "#1470bd"),
    (0.68, "#35b6dc"), (0.87, "#8fe6f4"), (1.00, "#e2fbff")])
CMAP_NUCLEAR = LinearSegmentedColormap.from_list("nuclear_amber", [
    (0.00, "#080200"), (0.18, "#5c1806"), (0.42, "#ad430b"),
    (0.68, "#f28a12"), (0.87, "#ffc857"), (1.00, "#fff3cd")])

# Sidecar "eos" string -> the ramp that material always gets.
_CMAP_BY_KIND = {"quark": CMAP_QUARK, "qm": CMAP_QUARK,
                 "pp": CMAP_NUCLEAR, "poly": CMAP_NUCLEAR}

# Per-TAG fallback pair, in `spec` order, used ONLY when the EOS kinds cannot be
# resolved (no star sidecars) or when both tags are the same kind and the hue has
# to separate two species of one material rather than two materials. The canonical
# mixed pair is `--star0 <neutron star>` (tag 0) + `--star1 <quark star>` (tag 1),
# so this ordering agrees with the convention above in the usual case.
CMAP_MATERIAL = (CMAP_NUCLEAR, CMAP_QUARK)

# Sidecar "eos" string -> (long name for the caption, short name for the colorbar)
_MATERIAL_NAMES = {
    "pp": ("nuclear matter", "nuclear"),
    "poly": ("polytropic matter", "polytrope"),
    "quark": ("quark matter", "quark"),
    "qm": ("quark matter", "quark"),
}


#: run_info.json "mode" values that describe a run with NO BLACK HOLE IN IT.
#: They are rendered identically — the distinction the renderer needs is
#: "is there a hole", not "how many stars" — so run_kind maps them all to
#: "binary", the name that branch has carried since binary mode existed.
#: "single" is the relativistic ONE-STAR hold (--bu-hold; mass shedding).
#: Renaming the returned string would touch every `kind == "binary"` test in
#: the consumers and in nothing else's favour; adding the mode here is the
#: whole change, and it is additive: a mode this set does not know still falls
#: through to "merge" exactly as before.
_FLUID_ONLY_MODES = ("binary", "single")


def run_kind(info):
    """'binary' or 'merge', from run_info.json — never from M_BH == 0.

    A binary run has no black hole at all, so the BH furniture (the absorbing
    boundary circle and the M_BH caption) is meaningless there. Testing M_BH is
    the wrong probe: it is 0 in a binary run for the same reason it is 0 in a
    corrupt header, and a merge run whose hole has not yet grown is not a binary.
    The mode is written explicitly since binary mode existed; the star0/star1 and
    M_BH_initial/racc_mult keys identify the two modes on older files. Anything
    unrecognised (including a missing run_info.json) is treated as a MERGE run,
    which is what every pre-binary run is and keeps their frames unchanged.

    'single' (the one-star relativistic hold) maps to 'binary': see
    _FLUID_ONLY_MODES. That routing decides the BH furniture only."""
    mode = str(info.get("mode", "")).strip().lower()
    if mode == "merge":
        return mode
    if mode in _FLUID_ONLY_MODES:
        return "binary"
    if info.get("star0") or info.get("star1"):
        return "binary"
    return "merge"


def run_is_relativistic(info):
    """True for an XCFC (relativistic) run, from run_info.json — never inferred.

    WHAT DEPENDS ON IT.  The Newtonian ejecta partition is E = 0.5 v^2 +
    Phi_self, a FLAT-SPACE criterion. On XCFC data it is wrong in four
    independent ways at once — v is the coordinate velocity w^i = alpha v^i -
    beta^i and the physical 3-speed carries a psi^4 in the norm; there is no
    lapse anywhere in it; `self_potential` is a flat direct sum -sum m_j/r_ij
    over CONFORMAL coordinates; and m is REST mass, not gravitational mass.
    It does not fail on such a run, it prints a confident wrong number. The
    correct variable is the Killing energy eps, which the relativistic evolver
    already carries per particle and writes to a sidecar (reader.read_eps_sidecar).

    Keyed on an EXPLICIT marker written by the relativistic driver. Deliberately
    NOT inferred from the presence of a "collapse" block: that block is about
    the DETECTOR, not about the route, and a Newtonian run that grew one would
    silently switch criteria. A missing key means Newtonian, which is what every
    pre-XCFC run is, so their frames and numbers are untouched."""
    if not isinstance(info, dict):
        return False
    return bool(info.get("relativistic")) or \
        str(info.get("route", "")).strip().lower() == "xcfc"


_REMOVAL_WARNED = set()


def escaper_removal_ledger(rundir, info):
    """The run's per-removal record (escaper removal armed), or None.

    Keyed on the EXPLICIT `escaper_removal` block the relativistic driver writes
    to run_info.json (src/xcfc_main.cpp, emitted only when the binary removal
    seam actually armed) — never on a stray escaper_events.csv, so a run
    without removal cannot acquire a ledger by having a file lying around.

    WHY A MOVIE NEEDS IT.  With removal armed, N shrinks across snapshots: the
    evolver takes certified-unbound particles (eps > 1+1e-3, r > 0.8 L,
    outward) and face outflow (|x|_inf > 0.88 L, outward) OUT of the box and
    books their rest mass, energy, J and P into receipted ledgers.  A mass
    budget that compares each frame's sum(m_i) with the t=0 total then does
    not close by exactly that removed mass — which is not a closure failure
    but a missing TERM.  This reader supplies it: the budget adds the rest
    mass removed up to the frame's time, and the strip shows it as its own
    cell, so the mass that left is on screen instead of buried in a residual.

    Returns a dict of numpy arrays SORTED BY EVENT TIME — `t`, `step`, `id`
    (persistent t=0 array index), `star` (0 = A, 1 = B), `channel` (1 =
    certified escaper, 2 = face outflow), `m` — plus `n` and `m_total`.  The
    CSV is written ONCE at the end of the run from the evolver's own event
    records (the receipt's hold_escaper_events_ledger_pass certifies
    events <-> totals), so an armed run killed before its receipt has no
    file: that returns None WITH one stderr warning, because such a movie's
    budget cannot close and the viewer must be told why rather than shown a
    residual.
    """
    if not isinstance(info, dict):
        return None
    blk = info.get("escaper_removal")
    if not isinstance(blk, dict) or not blk.get("selected"):
        return None
    path = os.path.join(rundir, str(blk.get("events_csv") or "escaper_events.csv"))
    if not os.path.exists(path):
        if rundir not in _REMOVAL_WARNED:
            _REMOVAL_WARNED.add(rundir)
            print(f"[movie] WARNING: run_info.json says escaper removal was "
                  f"armed ({blk.get('n_removed', '?')} removed, "
                  f"{blk.get('n_outflow', '?')} outflow) but {path} is "
                  f"missing -- the event record is written at the END of the "
                  f"run, so this run probably never reached its receipt. The "
                  f"mass budget will NOT close by the removed mass and no "
                  f"REMOVED cell can be drawn.", file=sys.stderr)
        return None
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            rows.append((float(r["t"]), int(float(r["step"])), int(float(r["id"])),
                         int(float(r["star"])), int(float(r["channel"])),
                         float(r["m"])))
    rows.sort(key=lambda r: (r[0], r[1]))
    led = {
        "t": np.array([r[0] for r in rows], dtype=float),
        "step": np.array([r[1] for r in rows], dtype=np.int64),
        "id": np.array([r[2] for r in rows], dtype=np.int64),
        "star": np.array([r[3] for r in rows], dtype=np.int64),
        "channel": np.array([r[4] for r in rows], dtype=np.int64),
        "m": np.array([r[5] for r in rows], dtype=float),
    }
    led["n"] = int(len(rows))
    led["m_total"] = float(led["m"].sum()) if rows else 0.0
    return led


def removed_until(led, t):
    """Cumulative removal up to frame time `t` (inclusive).

    The evolver's removal seam runs AFTER t += dt and BEFORE the diagnostic
    deep copy that becomes the snapshot, so an event stamped at the frame's
    own time is already absent from that frame: `side="right"` with a
    relative tolerance of 1e-9 on the stamp.  Returns m / m_esc / m_out and
    the three counts; every value is 0 before the first event.
    """
    tol = 1.0e-9 * max(1.0, abs(float(t)))
    k = int(np.searchsorted(led["t"], float(t) + tol, side="right"))
    ch = led["channel"][:k]
    m = led["m"][:k]
    esc = ch == 1
    return {"n": k, "m": float(m.sum()),
            "n_esc": int(esc.sum()), "m_esc": float(m[esc].sum()),
            "n_out": int((~esc).sum()), "m_out": float(m[~esc].sum())}


def collapse_marker(info):
    """The run's BLACK-HOLE-FORMATION marker, or None if the run has none.

    CONTRACT (written by the relativistic driver into run_info.json; the
    Newtonian code never writes it and its frames are untouched):

        "collapse": {"detected": true, "t": <code time>, "t_ms": <ms>,
                     "criterion": "alpha_min < 0.20", "alpha_min": 0.198}

    WHY THE MOVIE CARES.  Past horizon formation this code has no validity:
    there is no apparent-horizon finder and no excision, so whatever the
    frames show after that moment is numerics, not physics.  A silent movie
    of that material is the worst possible instrument — it looks exactly like
    a result.  Every frame at or after `t` is therefore stamped.

    REFUSES rather than guesses: a "collapse" block that is present but
    malformed (no finite t) is reported once on stderr and treated as absent,
    because inventing a stamp time would mislabel valid frames as invalid and
    vice versa.  detected=false means the run never tripped the detector.
    """
    c = info.get("collapse") if isinstance(info, dict) else None
    if not isinstance(c, dict) or not c.get("detected"):
        return None
    t = c.get("t")
    try:
        t = float(t)
    except (TypeError, ValueError):
        t = None
    if t is None or not np.isfinite(t):
        key = id(info)
        if key not in _COLLAPSE_WARNED:
            _COLLAPSE_WARNED.add(key)
            print("WARNING: run_info.json has a collapse block with no finite "
                  "'t'; frames will NOT be stamped (refusing to guess when "
                  "the run stopped being trustworthy)", file=sys.stderr)
        return None
    return {"t": t, "t_ms": c.get("t_ms"), "criterion": c.get("criterion")}


def collapse_stamp_text(cmark):
    """The WORDING of the post-collapse stamp: (banner, criterion line or None).

    Lives here, beside the parser, because every renderer draws this stamp and
    a viewer holding two of those movies side by side must not find two
    different sentences describing the same fact. Only the WORDS are shared;
    WHERE they go is the renderer's business, which is why this returns
    strings instead of drawing.

    `t_ms` is optional in the contract, so the banner degrades to the bare
    statement rather than inventing a time — the same refusal collapse_marker
    makes about `t`. The criterion is returned separately because it is
    subordinate: it says HOW the code decided, and it must never crowd out the
    sentence that says the frames are not physics.
    """
    tms = cmark["t_ms"]
    when = (" AT t = %.3f ms" % tms) if isinstance(tms, (int, float)) else ""
    banner = ("BLACK HOLE FORMED%s -- SIMULATION NOT TRUSTWORTHY BEYOND "
              "THIS POINT" % when)
    crit = ("detector: %s" % cmark["criterion"]) if cmark["criterion"] else None
    return banner, crit


def _fit_text_width(fig, txt, width_frac):
    """Shrink `txt` until it spans at most `width_frac` of the figure width.

    The criterion string comes from the DRIVER, not from here, so its length is
    not ours to assume: at the shipped figure size a 12-pt banner carrying
    "alpha_min < 0.25" already runs off both edges, and a clipped warning is a
    warning a reader can dispute. Measured against the real renderer rather than
    estimated from a characters-per-inch guess, which is font dependent.

    Returns the resulting font size. A backend with no renderer (nothing in this
    repo, but the helper must not be the thing that breaks a render) leaves the
    text alone: an oversized banner is still a banner, and the cage is drawn
    either way.
    """
    try:
        rend = fig.canvas.get_renderer()
    except AttributeError:
        return txt.get_fontsize()
    want = width_frac * fig.get_window_extent().width
    for _ in range(8):                     # geometric, converges in 2-3
        w = txt.get_window_extent(rend).width
        if w <= want or w <= 0.0:
            break
        txt.set_fontsize(max(1.0, txt.get_fontsize() * want / w))
    return txt.get_fontsize()


def stamp_collapse_figure(fig, cmark, y=0.9485, fontsize=12.0, min_fontsize=8.0,
                          width_frac=0.90, cage_lw=5.0):
    """Draw the stamp at FIGURE level: one banner across the top, plus a cage.

    A per-panel banner in a multi-panel layout would be drawn FOUR times, at a
    quarter of the width each, over the very matter the viewer is looking at,
    and the eye reads four repetitions of a warning as decoration. One
    figure-wide banner is read once, cannot be mistaken for a panel
    annotation, and — being in figure coordinates — is unaffected by whatever
    the panels do.

    THE CAGE is a figure-border rectangle, not a set of axes spines: with four
    panels the spines are interior lines and a red one reads as part of the
    plot. A border around the whole frame cannot be read as data. It is drawn
    with a zorder above everything, and both artists are added AFTER the panels
    so nothing can cover them.
    """
    banner, crit = collapse_stamp_text(cmark)
    txt = fig.text(0.5, y, "%s    [%s]" % (banner, crit) if crit else banner,
                   ha="center", va="center", color="white",
                   fontsize=fontsize, fontweight="bold",
                   bbox=dict(boxstyle="square,pad=0.35", facecolor="#a80000",
                             edgecolor="white", linewidth=1.0, alpha=0.95),
                   zorder=1000)
    if _fit_text_width(fig, txt, width_frac) < min_fontsize and crit:
        # The criterion squeezed the sentence below legibility. It is the
        # SUBORDINATE half of the stamp -- it says how the code decided, while
        # the other half says the frames are not physics -- so it is the half
        # that goes, and it is still on stderr at startup and in run_info.json.
        # Truncating it instead would be worse than dropping it: half a
        # criterion is a claim about a detector that does not exist.
        txt.set_text(banner)
        txt.set_fontsize(fontsize)
        _fit_text_width(fig, txt, width_frac)
    fig.add_artist(plt.Rectangle((0.0, 0.0), 1.0, 1.0, transform=fig.transFigure,
                                 fill=False, edgecolor="#a80000", linewidth=cage_lw,
                                 zorder=999, clip_on=False))


def _material_kinds(rundir):
    """EOS kind string per spec tag ([kind0, kind1]); None where unknown.

    A kind counts as KNOWN only when run_info.json led to a star sidecar: the
    binary star0/star1 branch of load_run_eos_pair (which resolves from
    sidecars or dies, never fabricates), or a star_file whose sidecar exists.
    Anything else — run_info.json missing, or naming nothing resolvable — must
    come back [None, None]: load_run_eos_pair's last resort fabricates
    {"eos": "quark"} from a preset rho0 (run_rho0 infers the family from the
    FIRST LETTER of the directory name), which is the pricing default the
    temperature law needs on pre-sidecar archives, NOT a species measurement,
    and passing it on would let the legend guess. material_cmaps is unaffected
    by the refusal: the fabricated kind can only ever fill slot 0, and one
    unresolved slot already forces the CMAP_MATERIAL fallback either way."""
    info = reader.read_run_info(rundir)
    # XCFC binary runs: the science receipt carries authoritative per-star
    # EOS kinds written by the driver (star_A_eos = "strange:...", star_B_eos
    # = "pp:SFHoHD"); spec tag 0 is star A, tag 1 is star B on that route.
    # This is a measurement, not a guess: absent or malformed keys fall
    # through to the sidecar chain below, and "strange" maps to the quark
    # family because a strange-bag star IS quark matter.
    if info.get("route") == "xcfc" and isinstance(info.get("science_receipt"),
                                                  str):
        rp = os.path.join(rundir, info["science_receipt"])
        try:
            with open(rp, "r", encoding="utf-8") as f:
                receipt = json.load(f)
        except (OSError, ValueError):
            receipt = {}
        fam = {"strange": "quark", "qm": "quark", "quark": "quark",
               "pp": "pp", "poly": "poly"}
        kinds = []
        for key in ("star_A_eos", "star_B_eos"):
            v = receipt.get(key)
            head = v.split(":", 1)[0] if isinstance(v, str) else None
            kinds.append(fam.get(head))
        if kinds[0] is not None or kinds[1] is not None:
            return kinds
    if not (info.get("mode") == "binary" or info.get("star0")
            or temperature._sidecar(rundir, info.get("star_file")) is not None):
        return [None, None]
    try:
        eoslist, _ = temperature.load_run_eos_pair(rundir)
    except (SystemExit, Exception):        # sidecars are a nicety here, not data
        eoslist = []
    return [eoslist[k].get("eos") if k < len(eoslist) else None for k in range(2)]


def select_particles(snap, mask):
    """A Snapshot holding only the masked particles (N updated).

    midplane_density() only reads N, x, y, z, m, h, but every per-particle array
    is sliced so the result is a valid Snapshot for any consumer."""
    mask = np.asarray(mask, dtype=bool)
    cut = {k: (None if getattr(snap, k, None) is None else getattr(snap, k)[mask])
           for k in ("x", "y", "z", "vx", "vy", "vz", "m", "rho", "h", "u",
                     "spec", "star", "id", "mB")}
    return dataclasses.replace(snap, N=int(mask.sum()), **cut)


def material_maps(snap, xg, yg, ntag=2):
    """Mid-plane density map per material tag: [rho_0, rho_1] (code units).

    Summing them reproduces the single-material map exactly (the kernel sum is
    linear in the particles), so the total used for brightness and for the
    surface contour is the same field the ordinary render draws."""
    if snap.spec is None:
        raise SystemExit(f"{snap.path}: no per-particle material tag `spec` "
                         f"(snapshot v{snap.version}); --by-material needs v4")
    out = []
    for k in range(ntag):
        sub = select_particles(snap, snap.spec == k)
        out.append(midplane_density(sub, xg, yg)
                   if sub.N else np.zeros((yg.size, xg.size)))
    return out


def material_fraction(dens):
    """f = rho_1 / (rho_0 + rho_1) per pixel; 0 where there is no matter at all."""
    total = dens[0] + dens[1]
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.where(total > 0.0, dens[1] / np.maximum(total, 1e-300), 0.0)
    return np.clip(f, 0.0, 1.0)


def blend_materials(norm, frac, cmaps=None):
    """RGBA image from a normalised field (0..1) and a material fraction f.

    Both colormaps are evaluated at the SAME normalised field value and mixed
    (1-f)*C_0 + f*C_1, so brightness is the field and hue is the composition;
    neither depends on the frame. Alpha is left at 1 for the caller to set.
    `cmaps` is the (tag 0, tag 1) ramp pair from material_cmaps(); it defaults to
    CMAP_MATERIAL, i.e. the canonical nuclear-then-quark tag order."""
    cmaps = cmaps or CMAP_MATERIAL
    c0 = cmaps[0](norm)
    c1 = cmaps[1](norm)
    w = frac[..., None]
    rgba = (1.0 - w) * c0 + w * c1
    rgba[..., 3] = 1.0
    return rgba


def material_cmaps(rundir):
    """(ramp for tag 0, ramp for tag 1), chosen by MATERIAL KIND, not by tag.

    quark/qm always render blue and pp/poly always amber, so swapping --star0 and
    --star1 relabels the tags without touching what a colour means. Falls back to
    the tag-ordered CMAP_MATERIAL when the kinds are unavailable, or when both
    tags are the same kind (two strange-matter species, ROADMAP #7b0) and the two
    ramps have to separate species rather than materials."""
    cm = [_CMAP_BY_KIND.get(k) for k in _material_kinds(rundir)]
    if cm[0] is None or cm[1] is None or cm[0] is cm[1]:
        return tuple(CMAP_MATERIAL)
    return (cm[0], cm[1])


_UNLABELLED_WARNED = set()   # run_info paths already warned about: ONE line each


def material_labels(rundir):
    """(long, short) name per spec tag, from the star sidecars; generic if absent.

    When NEITHER kind is known — run_info.json missing, or not leading to a
    star sidecar (_material_kinds refuses the fabricated fallback) — the names
    stay the neutral "material k" and exactly one line on stderr names the
    file: an instrument refuses rather than guesses. When run_info.json does
    resolve the kinds, nothing here behaves differently — frames byte-equal."""
    kinds = _material_kinds(rundir)
    if kinds[0] is None and kinds[1] is None:
        p = os.path.join(rundir, "run_info.json") if os.path.isdir(rundir) \
            else rundir
        if p not in _UNLABELLED_WARNED:
            _UNLABELLED_WARNED.add(p)
            state = ("missing" if not os.path.exists(p)
                     else "does not lead to a star sidecar")
            print(f"WARNING: material labels not established: {p} is {state}; "
                  f"legend uses neutral 'material 0'/'material 1'",
                  file=sys.stderr)
    names = []
    for k, kind in enumerate(kinds):
        names.append(_MATERIAL_NAMES.get(kind, (f"material {k}", f"mat {k}")))
    if names[0] == names[1]:               # same material both sides: disambiguate
        names = [(f"{n[0]} (tag {k})", f"{n[1]} {k}") for k, n in enumerate(names)]
    return names
