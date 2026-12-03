#!/usr/bin/env python3
"""run_report.py -- ONE command, every instrument this repository has, one run.

    python tools/run_report.py runs/<TAG>
    python tools/run_report.py runs/<TAG> --full          # no cost caps
    python tools/run_report.py runs/<TAG> --fast          # receipts only
    python tools/run_report.py runs/<TAG> --no-plots      # strict read-only
    python tools/run_report.py runs/<TAG> --report r.json --out r.txt
    python tools/run_report.py --selftest

WHAT THIS IS
------------
The project already declares that post-run reading is ONE command
(tools/explain_run.py).  This is the SUPERSET orchestrator: it reads the
receipts directly and DELEGATES every physics question to the instrument that
already owns it.  It re-implements NO physics.  The delegation map is:

    tools/explain_run.py              narrative + stop diagnosis   (imported)
    tools/xcfc_gw_flux.py             GW fluxes/strain + receipt checks
    tools/remnant_omega_profile.py    Omega(r), J transport, nu_eff
    tools/remnant_profile.py          azimuthal density profile, R_peak
    tools/tidal_love.py               analytic k2/Lambda + measured comparison
    tools/gr_ejecta.py                unbound rest mass from the eps sidecars
    tools/xcfc_burnfront.py           delivered burn-front speed, called
                                      DIRECTLY from section 3 whenever the run
                                      has burn_ignitions.csv (never through
                                      explain_run, whose verdict CACHE write
                                      the read-only guard blocks)
    tools/xcfc_gw_plot.py             waveform/flux profile + spectrogram PNGs,
                                      section 7 (the ONLY sub-tool allowed to
                                      write, and only to two whitelisted paths)
    analysis/ejecta.py                bound-disc/ejecta budget (Newtonian route)
    analysis/reader.py                snapshots, eps sidecars, AND every
                                      code-to-physical unit conversion

PHYSICAL UNITS (the whole report, not a footnote)
------------------------------------------------
Receipts, csvs and snapshots are all in CODE units (G = c = Msun = 1), so the
code value is what has provenance and it is NEVER dropped: every dimensional
row prints `<code value> code = <physical value> <unit>`.  The conversion
factors are IMPORTED from analysis/reader.py -- this file defines none of its
own, so it cannot drift from the rest of the repository (see cp()/cpj() below
and the CONVERSIONS table).  Quantities that are pure numbers are marked
`(dimensionless)` in as many words, because an unlabelled 0.176 invites a unit.
If analysis/reader.py cannot be imported (numpy missing) every conversion is
replaced by an explicit "physical units UNAVAILABLE" note; nothing is guessed.

WHAT THIS TOOL REFUSES TO READ (exit 2, never a half-report)
------------------------------------------------------------
  * a directory with neither run_info.json nor a readable receipt;
  * run_info.json whose named receipt is missing or unparseable;
  * a directory whose only JSON is not an EVOLVE receipt at all -- it must
    carry one of RECEIPT_MARKER_KEYS.  A t=0 CHECK artifact
    (t0.json: star_M, t0b_*, no stop_reason) or another tool's analysis
    report is not one; each of them used to yield a full report of "not
    recorded" whose stop classifier announced NORMAL_COMPLETION.

Everything this file adds is (a) resolution of which receipt/window/artifact a
sub-tool should be pointed at, (b) formatting, and (c) the refusal logic that
turns a sub-tool crash into a printed reason instead of a dead report.

HANDOFF Sec. 3 BINDS THIS FILE
------------------------------
  * Every section prints either its numbers or an explicit
    `SKIPPED / NOT_EVALUABLE (reason)`.  Silence is a bug.
  * Every number carries its provenance tag and its unit -- code AND physical;
    numbers whose meaning depends on a window/bin print the window/bin beside
    them.
  * `--selftest` has arms that MUST be able to fail (a stop-reason classifier
    control, a write-guard probe, an exit-2 refusal), not just arms that pass.
  * EXACTLY TWO FILES are ever written into the run directory, and only when
    the GW series exist: `gw_profile.png` and `gw_spectrogram.png`, drawn by
    tools/xcfc_gw_plot.py.  Section 7 prints both paths and says which were
    written.  `--no-plots` restores strict read-only.  Every other write --
    including that tool's own gw_plot.json sidecar, explain_run.py's
    burnfront_verdict.json and the Omega tool's --report -- is REFUSED by the
    write guard and redirected to scratch, and selftest arm Q proves both
    halves (the whitelisted name is written, a neighbouring name is refused).

PROVENANCE TAGS used in the value column
    [R:key]        science receipt key
    [I:key]        run_info.json key
    [D:col]        diag.csv column (last accepted row unless said otherwise)
    [C:file:col]   another csv in the run directory
    [X:name]       sidecar / artifact file
    [T:tool]       computed by the named sub-tool, this invocation
    [!]            derived HERE from the tagged inputs on the same line

COST POLICY (stated, not implied).  Measured on this repository, 2026-08-19:
    xcfc_gw_flux.analyse        12.7 s for 1983 gw.csv rows  -> capped at
                                GW_ROW_CAP rows by default
    remnant_omega_profile        0.3 s for 58 snapshots      -> the post-merger
                                window is strided down to OMEGA_SNAP_CAP frames
    tidal_love.compare_run       0.9 s for 427 snapshots     -> capped at
                                TIDAL_SNAP_CAP snapshots
    gr_ejecta / remnant_profile  <0.1 s (one frame)          -> never capped
    xcfc_gw_plot.main            2-5 s for 5k flux rows      -> NOT capped; it
                                 reads the flux CSV the run already has, so it
                                 still runs under --fast.  --no-plots skips it.
`--full` removes every cap (and drops the Omega stride to 1); `--fast` skips
all of the capped tools and keeps only receipt reading, the one-frame tools and
the analytic tidal side.  Every skip prints the exact command that runs it.

THE SCREENS THAT CAN FAIL (and their measured controls)
-------------------------------------------------------
  * stop-reason classifier -- selftest arms D/E are a matched pair: an
    instrument endpoint must NOT be called a failure, and `diverged` MUST be.
  * write guard -- selftest arm G writes into a run directory and requires the
    PermissionError; arm Q repeats it with the PLOT whitelist armed and
    requires that the whitelisted PNG lands and a non-whitelisted neighbour in
    the same directory still raises.
  * unit conversions -- selftest arm R checks three independent anchors
    (1 Msun = 1.4766250 km, 1 code time = 4.9254909e-3 ms, rho_u = 6.17583e17
    g/cc) against the IMPORTED reader symbols, and requires cp() to refuse an
    unknown kind rather than print a bare code number with no unit.
  * GW extraction quotability -- three pre-registered screens (energy budget
    vs the t=0 ADM mass, differentiator control spread, closed-source stop).
    Measured control 2026-08-19: a neutron-star merger test passes all
    three; a quark star + neutron star test FAILS all three (E_GW came out at
    682x the system's ADM mass because the run ended on `mass_left_grid`).
    A screen that cannot run is reported as COULD NOT RUN, never as a pass.
  * receipt-shape refusal -- arm L feeds the t=0 artifact shape and requires
    exit 2; arm A is its control (a real receipt in the same directory shape
    must still report), so L cannot pass by refusing everything.
  * completed-boundary flag -- arm N is a matched pair against the SOURCE
    whitelist: `collapse_imminent` must be true and `rr_bt_operator_refused`
    must be FALSE (src/xcfc_main.cpp:11735-11739).
  * non-finite receipt fields -- arm M requires that NaN/inf produce
    NOT_EVALUABLE, never a merger verdict or a science-tier verdict.
  * arm K compares each synthetic run directory's listing before and after,
    so a sub-tool writing ANY file (including *.json) that is not one of the
    two whitelisted plot names fails it.

NUMBERS THAT ARE NOT NUMBERS
----------------------------
Absent -> the single token "not recorded"; NaN/inf -> "NON-FINITE (...) --
unusable".  Every verdict (merger, science tier, force cap, plateau) is gated
on isfin(): a claim is never derived from a value the receipt did not carry,
because NaN silently compares False against every bound and would otherwise
fall through into the negative branch of each verdict.
"""
from __future__ import annotations

import argparse
import builtins
import csv
import datetime
import glob
import io
import json
import math
import os
import shutil
import sys
import tempfile
import time
import traceback

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_HERE, os.path.join(_ROOT, "analysis")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

WIDTH = 100

# ===========================================================================
#  PHYSICAL UNITS.  analysis/reader.py is the ONE authority; this file defines
#  no conversion factor of its own.  Everything below is either a reader
#  symbol or a product of reader symbols, so nothing here can drift from the
#  rest of the repository -- and when reader cannot be imported (numpy
#  missing) every conversion says UNAVAILABLE instead of guessing.
# ===========================================================================
try:
    import reader as _RD
    _UNITS_REASON = ""
except Exception as _exc:                    # numpy missing, or a broken tree
    _RD = None
    _UNITS_REASON = "%s: %s" % (type(_exc).__name__, _exc)

UNITS_OK = _RD is not None
UNITS_UNAVAILABLE = (
    "PHYSICAL UNITS UNAVAILABLE -- analysis/reader.py could not be imported "
    "(%s). Every value below is in CODE units only; this tool refuses to "
    "convert with a forked constant." % (_UNITS_REASON or "unknown reason"))

# The three factors used outside the cp()/cpj() table (tms(), the fallbacks).
# The literals are the EXACT double reader computes, so the no-numpy fallback
# prints the same digits it would with reader present -- but only for time,
# and the physical column is suppressed everywhere else.
T0_MS = float(_RD.T0_MS) if UNITS_OK else 4.925490948309319e-3
KM_PER_CODE = float(_RD.L0_KM) if UNITS_OK else 1.4766250382504016
RHO_U_CGS = float(_RD.RHO_U_CGS) if UNITS_OK else 6.1758284775866573e+17

# kind -> ((unit label, code->physical callable), ...).  The FIRST entry of
# each kind is its default unit.  Every callable is a reader helper, so the
# factor lives in exactly one file; the three marked [derived] are products of
# reader symbols that reader itself has no named helper for.
if UNITS_OK:
    import math as _math
    _TWO_PI = 2.0 * _math.pi
    _P0_MOM = float(_RD.MSUN_G) * float(_RD.C_CGS)       # Msun c  -> g cm/s
    _P0_TRQ = float(_RD.J0_CGS) / float(_RD.T0_S)        # J/t     -> g cm^2/s^2
    _P0_NU = float(_RD.L0_CM) ** 2 / float(_RD.T0_S)     # L^2/t   -> cm^2/s
    CONVERSIONS = {
        "time":            (("ms", _RD.t_to_ms), ("us", _RD.t_to_us),
                            ("s", _RD.t_to_s)),
        "length":          (("km", _RD.len_to_km), ("cm", _RD.len_to_cm)),
        "mass":            (("Msun", lambda x: x), ("g", _RD.mass_to_g)),
        "density":         (("g/cm^3", _RD.rho_to_cgs),
                            ("rho_nuc", _RD.rho_to_nuc),
                            ("MeV/fm^3", _RD.rho_to_mev_fm3)),
        "pressure":        (("dyn/cm^2", _RD.p_to_cgs),
                            ("MeV/fm^3", _RD.p_to_mev_fm3)),
        "energy":          (("Msun c^2", lambda x: x), ("erg", _RD.e_to_erg),
                            ("MeV", _RD.e_to_mev)),
        "specific_energy": (("erg/g", _RD.u_to_erg_per_g),),
        "velocity":        (("c", lambda x: x), ("km/s", _RD.v_to_kms)),
        "frequency":       (("kHz", _RD.f_to_khz), ("Hz", _RD.f_to_hz)),
        "ang_frequency":   (("kHz", _RD.omega_to_khz), ("Hz", _RD.omega_to_hz)),
        "angular_momentum": (("g cm^2/s", _RD.j_to_cgs),),
        "number_density":  (("fm^-3", _RD.nb_to_fm3),),
        # [derived] -- products of reader symbols, no reader helper exists
        "momentum":        (("g cm/s", lambda x: float(x) * _P0_MOM),),
        "torque":          (("g cm^2/s^2", lambda x: float(x) * _P0_TRQ),),
        "viscosity":       (("cm^2/s", lambda x: float(x) * _P0_NU),),
    }
else:
    CONVERSIONS = {}

UNIT_KINDS = ("time", "length", "mass", "density", "pressure", "energy",
              "specific_energy", "velocity", "frequency", "ang_frequency",
              "angular_momentum", "number_density", "momentum", "torque",
              "viscosity")

# The distance the report quotes strain at.  Stated, never implied: h is
# meaningless without one.  reader.strain_at() REQUIRES a distance argument
# for exactly this reason.
STRAIN_MPC = 100.0

# --- cost caps (see COST POLICY in the module docstring) --------------------
GW_ROW_CAP = 20000            # gw.csv rows above which the flux tool is skipped
OMEGA_SNAP_CAP = 120          # frames kept in the Omega window (stride derived)
OMEGA_SCAN_CAP = 2500         # frames scanned by the merger detector
TIDAL_SNAP_CAP = 4000         # snapshots above which the measured side is skipped
SMALL_EJECTA_N = 20           # below this particle count the ejecta is a caveat


class Refuse(Exception):
    """This directory cannot be read as a run.  Exit 2, never a traceback."""


# ===========================================================================
#  Read-only guard.  The report must not mutate the run directory, but two
#  delegated tools legitimately write (explain_run stores burnfront_verdict.json;
#  remnant_omega_profile/remnant_profile take --report).  Rather than forking
#  their code, run them with writes confined to an allow-list of scratch paths.
#  Selftest arm G proves this guard can fire.
#
#  ONE deliberate exception, added 2026-08-19: the GW plot step (section 7) is
#  MEANT to leave two files in the run directory.  It gets an EXACT-PATH
#  whitelist -- `allow_files` matches one absolute filename each, never a
#  directory prefix -- so `gw_profile.png` lands while `gw_profile.png.bak`,
#  `gw_plot.json` and every other name in the same directory still raise.
#  Selftest arm Q is the matched pair that proves both halves.
# ===========================================================================
PLOT_WHITELIST = ("gw_profile.png", "gw_spectrogram.png")


class WriteGuard:
    _WRITE_CHARS = set("wax+")

    def __init__(self, allow_roots=(), allow_files=()):
        self.allow = [os.path.abspath(p) for p in allow_roots]
        self.allow_files = set(os.path.abspath(p) for p in allow_files)
        self.blocked = []
        self._saved = None

    def _permitted(self, path):
        try:
            ap = os.path.abspath(os.fspath(path))
        except TypeError:
            return True          # a file descriptor / object: not a path write
        if ap in self.allow_files:
            return True
        return any(ap == a or ap.startswith(a + os.sep) for a in self.allow)

    def __enter__(self):
        real_b, real_io = builtins.open, io.open
        guard = self

        def wrapper(file, mode="r", *a, **kw):
            if any(c in guard._WRITE_CHARS for c in str(mode)) and \
                    not guard._permitted(file):
                guard.blocked.append(str(file))
                raise PermissionError(
                    "run_report.py write guard: refusing to write %r "
                    "(the report is read-only on the run directory)" % (file,))
            return real_b(file, mode, *a, **kw)

        self._saved = (real_b, real_io)
        builtins.open = wrapper
        io.open = wrapper
        return self

    def __exit__(self, *exc):
        builtins.open, io.open = self._saved
        return False


# ===========================================================================
#  Sub-tool bookkeeping
# ===========================================================================
class ToolRun:
    """One delegated instrument: what it was asked, what happened, how long."""

    def __init__(self, name, command):
        self.name = name
        self.command = command
        self.status = "PENDING"
        self.seconds = 0.0
        self.reason = ""

    def as_json(self):
        return {"tool": self.name, "status": self.status,
                "seconds": round(self.seconds, 3), "reason": self.reason,
                "equivalent_command": self.command}


class Ledger:
    def __init__(self):
        self.runs = []

    def start(self, name, command):
        tr = ToolRun(name, command)
        self.runs.append(tr)
        tr._t0 = time.time()
        return tr

    def done(self, tr, status, reason=""):
        tr.seconds = time.time() - getattr(tr, "_t0", time.time())
        tr.status = status
        tr.reason = reason
        return tr


# ===========================================================================
#  Formatting
# ===========================================================================
class Out:
    """Plain ASCII, aligned, terminal-friendly.  No colour codes, ever."""

    LAB = 34
    VAL = 34

    def __init__(self):
        self.lines = []

    def __call__(self, s=""):
        self.lines.append(s.rstrip())

    def rule(self, ch="-"):
        self(ch * WIDTH)

    def banner(self, title):
        self("")
        self.rule("=")
        self(" " + title)
        self.rule("=")

    def head(self, n, title):
        self("")
        self.rule("-")
        self(" %d. %s" % (n, title))
        self.rule("-")

    def row(self, label, value, prov=""):
        value = "not recorded" if value is None else str(value)
        lab = label if len(label) <= self.LAB else label[:self.LAB - 1] + "~"
        if len(value) <= self.VAL:
            line = "  %-*s %-*s %s" % (self.LAB, lab, self.VAL, value, prov)
            self(line)
        else:
            self("  %-*s %s" % (self.LAB, lab, value))
            if prov:
                self("  %-*s %-*s %s" % (self.LAB, "", self.VAL, "", prov))

    def note(self, text, indent=4):
        for ln in _wrap(text, WIDTH - indent):
            self(" " * indent + ln)

    def bullet(self, text, indent=2):
        wrapped = _wrap(text, WIDTH - indent - 2)
        if not wrapped:
            return
        self(" " * indent + "* " + wrapped[0])
        for ln in wrapped[1:]:
            self(" " * (indent + 2) + ln)

    def skip(self, what, reason, command=None):
        self("  %-*s %s" % (self.LAB, what, "SKIPPED / NOT_EVALUABLE"))
        self.note("reason: " + reason)
        if command:
            self.note("run it with: " + command)

    def text(self):
        return "\n".join(self.lines) + "\n"


def _wrap(text, width):
    out, line = [], ""
    for word in str(text).split():
        if not line:
            line = word
        elif len(line) + 1 + len(word) <= width:
            line += " " + word
        else:
            out.append(line)
            line = word
    if line:
        out.append(line)
    return out or [""]


MISSING = "not recorded"


def isfin(x):
    """True only for a REAL number.  bool is not a measurement, and neither is
    NaN/inf: every verdict below is gated on this so a corrupt receipt field
    can never be turned into a physics claim."""
    return (isinstance(x, (int, float)) and not isinstance(x, bool)
            and math.isfinite(x))


# The baryon mass the combustion module uses for BOTH species, so a species
# flip conserves baryon mass (src/xcfc_main.cpp, --combustion-help contract).
# Used only to render a per-baryon reading of energies the receipt stores in
# Msun c^2; it is a display factor, never an input to a measurement.
M_B_MEV = 939.56542052

# The seven per-event ledger closures.  They are CONSTRUCTED to be identically
# zero (matter delta + radiation booking cancel component by component), so
# any nonzero value is a defect rather than a tolerance to be compared.
_COMBUSTION_CLOSURE_KEYS = ("energy", "px", "py", "pz", "jx", "jy", "jz")


def _finite(x):
    """True for a real, finite number -- bools and strings are not numbers."""
    return (not isinstance(x, bool) and isinstance(x, (int, float))
            and math.isfinite(x))


def _finite_pos(x):
    return _finite(x) and x > 0


def _worst_closure(g):
    """Largest |closure| over the seven components, or None if none present."""
    worst = None
    for k in _COMBUSTION_CLOSURE_KEYS:
        v = g("combustion_event_%s_closure" % k)
        if _finite(v) and (worst is None or abs(v) > worst):
            worst = abs(v)
    return worst


def num(x, fmt="%.6g", unit=""):
    """Format one value.  A value the receipt does not carry prints as the
    single token MISSING -- never as the Python literal `None`, which reads
    like a measured object."""
    if x is None:
        return MISSING
    if isinstance(x, bool):
        return "true" if x else "false"
    if isinstance(x, (int, float)):
        if isinstance(x, float) and not math.isfinite(x):
            return "NON-FINITE (%s)" % x
        s = fmt % x
        return s + (" " + unit if unit else "")
    return str(x)


def _is_missing(p):
    return p is None or p == MISSING


def joinv(parts, sep=" / ", unit=""):
    """Join several already-formatted values, but collapse to MISSING when the
    receipt carried none of them: "not recorded / not recorded" is not a
    measurement either."""
    if all(_is_missing(p) for p in parts):
        return None
    txt = sep.join(MISSING if p is None else str(p) for p in parts)
    return txt + (" " + unit if unit else "")


def joinn(values, fmt="%.6g", sep=" / ", unit=""):
    """joinv over RAW values: formats each with num() first.  This is the
    only correct way to print an 'A / B' pair whose halves may be absent."""
    return joinv([num(v, fmt) for v in values], sep=sep, unit=unit)


def pct(x, digits=3):
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return None
    if not math.isfinite(x):
        return "NON-FINITE (%s)" % x
    return "%.*g%%" % (digits, 100.0 * x)


def _phys_only(x, kind, units=None, pfmt="%.4g"):
    """The physical half of a value: "9.943e+14 g/cm^3 = 3.68 rho_nuc".

    Raises ValueError on an unknown kind or unit -- a silently wrong unit
    label is worse than a traceback, and selftest arm R requires the refusal.
    """
    if kind not in UNIT_KINDS:
        raise ValueError("cp: unknown kind %r; known: %s"
                         % (kind, ", ".join(UNIT_KINDS)))
    if not UNITS_OK:
        return None
    opts = CONVERSIONS[kind]
    want = (opts[0][0],) if units is None else tuple(units)
    out = []
    for label in want:
        match = [o for o in opts if o[0] == label]
        if not match:
            raise ValueError("cp: kind %r has no unit %r; available: %s"
                             % (kind, label, ", ".join(o[0] for o in opts)))
        out.append("%s %s" % (pfmt % float(match[0][1](float(x))), label))
    return " = ".join(out)


def cp(x, kind, units=None, fmt="%.6g", pfmt="%.4g", code_unit="code"):
    """One dimensional value: "<code> code = <physical> <unit>".

    The CODE value is never dropped -- receipts, csvs and snapshots all store
    code units, so it is the number with provenance and the physical value is
    the reading aid.  Absent -> MISSING; NaN/inf -> the non-finite token, with
    no conversion attempted.  Every factor comes from analysis/reader.py.
    """
    if x is None:
        return None
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return num(x)
    if not math.isfinite(x):
        return "NON-FINITE (%s)" % x
    head = "%s %s" % (fmt % x, code_unit)
    tail = _phys_only(x, kind, units, pfmt)
    if tail is None:
        return head + "  [physical units unavailable]"
    return "%s = %s" % (head, tail)


def cpj(values, kind, units=None, fmt="%.6g", pfmt="%.4g", sep=" / ",
        code_unit="code"):
    """A pair/list of same-kind values: "a / b code = A / B unit".

    Collapses to MISSING when the receipt carried none of them, exactly as
    joinv does -- "not recorded / not recorded" is not a measurement.
    """
    vals = list(values)
    if all(_is_missing(v) for v in vals):
        return None
    if kind not in UNIT_KINDS:
        raise ValueError("cpj: unknown kind %r; known: %s"
                         % (kind, ", ".join(UNIT_KINDS)))
    ok = [v for v in vals if isfin(v)]
    head = sep.join(num(v, fmt) for v in vals) + " " + code_unit
    if not UNITS_OK:
        return head + "  [physical units unavailable]"
    if not ok:
        return head
    opts = CONVERSIONS[kind]
    want = (opts[0][0],) if units is None else tuple(units)
    tails = []
    for label in want:
        match = [o for o in opts if o[0] == label]
        if not match:
            raise ValueError("cpj: kind %r has no unit %r; available: %s"
                             % (kind, label, ", ".join(o[0] for o in opts)))
        conv = match[0][1]
        tails.append(sep.join(
            (pfmt % float(conv(float(v)))) if isfin(v) else num(v, fmt)
            for v in vals) + " " + label)
    return head + " = " + " = ".join(tails)


def dl(x, fmt="%.6g", what=""):
    """A DIMENSIONLESS number, said in as many words.  An unlabelled 0.176
    invites a unit; this tool never leaves that to the reader."""
    s = num(x, fmt)
    if s == MISSING or s.startswith("NON-FINITE"):
        return s
    return "%s (dimensionless%s)" % (s, (" " + what) if what else "")


def tms(t):
    """Code time -> "<code> code = <ms> ms".  T0_MS is reader.T0_MS."""
    if not isinstance(t, (int, float)) or isinstance(t, bool):
        return None
    if not math.isfinite(t):
        return "NON-FINITE (%s)" % t
    return "%.6g code = %.4f ms" % (t, t * T0_MS)


def tier(x, good=0.01, ok=0.03):
    """The project's ~1% science tier, restated so a drift never prints bare.
    A non-number (absent, NaN, inf) gets NO verdict: a tier statement derived
    from a non-measurement would be a fabricated claim."""
    if not isfin(x):
        return ("NOT_EVALUABLE -- the input is %s, so no tier verdict is made"
                % (MISSING if x is None else "non-finite (%s)" % x))
    a = abs(x)
    if a <= good:
        return "within the 1% science tier"
    if a <= ok:
        return "ABOVE the 1% tier -- quote it beside any claim"
    return "WELL ABOVE the 1% tier -- dependent claims are unreliable"


# ===========================================================================
#  Receipts
# ===========================================================================
def load_json(path):
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


# One of these keys is present in EVERY receipt the XCFC evolver writes --
# the full science ledger, the compact failure receipt and the t=0-only launch
# receipt alike.  A JSON carrying none of them is some other tool's product
# (a t0.json is a t=0 CHECK artifact; another directory may hold an
# analysis report), and reporting it as a run manufactured a whole run out of
# a file that never described one.
RECEIPT_MARKER_KEYS = ("stop_reason", "mode", "receipt_argv", "hold_steps",
                       "hold_t_end_reached", "hold_tmax", "blew_up")


def looks_like_receipt(rec):
    return isinstance(rec, dict) and any(k in rec for k in RECEIPT_MARKER_KEYS)


def resolve_receipt(rundir):
    """(receipt dict, receipt path, receipt-source label, run_info dict).
    Delegates the search rule to tools/explain_run.find_receipt so this tool
    and the narrative reader can never disagree about which JSON is the
    receipt -- and reports HOW the path was resolved, because tagging a
    glob-found file as [I:science_receipt] when there is no run_info.json is a
    provenance claim the directory does not support."""
    info = load_json(os.path.join(rundir, "run_info.json")) or {}
    rpath, rsrc = None, "not resolved"
    name = info.get("science_receipt")
    if isinstance(name, str) and os.path.exists(os.path.join(rundir, name)):
        rpath = os.path.join(rundir, name)
        rsrc = "[I:science_receipt]"
    try:
        import explain_run
        rec, info2 = explain_run.find_receipt(rundir)
        if info2:
            info = info2
    except Exception:
        rec = load_json(rpath) if rpath else None
    if rpath is None and rec is not None:
        cands = [p for p in glob.glob(os.path.join(rundir, "*.json"))
                 if os.path.basename(p) not in ("run_info.json",
                                                "thermodynamics.json")]
        tag = os.path.basename(os.path.normpath(rundir)).lower()
        for p in cands:
            if os.path.splitext(os.path.basename(p))[0].lower() == tag:
                rpath = p
                rsrc = "[!] the only *.json whose stem equals the directory name"
                break
        if rpath is None and len(cands) == 1:
            rpath = cands[0]
            rsrc = "[!] the ONLY *.json in the directory (no run_info.json " \
                   "names it)"
    return rec, rpath, rsrc, info


def diag_last_row(rundir):
    """The last row of diag.csv as {column: raw string}, plus the row count."""
    path = os.path.join(rundir, "diag.csv")
    if not os.path.exists(path):
        return None, 0
    last, n = None, 0
    try:
        with open(path, "r", newline="", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh):
                last = row
                n += 1
    except OSError:
        return None, 0
    return last, n


def diag_float(row, col):
    if not row:
        return None
    v = row.get(col)
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def csv_rows(path):
    try:
        with open(path, "r", newline="", encoding="utf-8", errors="replace") as fh:
            return list(csv.DictReader(fh))
    except OSError:
        return []


# ===========================================================================
#  Stop-reason classification.  The whitelist below is the evolver's own
#  `completed_boundary_stop` list, src/xcfc_main.cpp:11714-11733 -- the stops
#  that leave a COMPLETE science ledger.  Class (b) instrument endpoints are a
#  subset of it; class (c) failures are everything else.
# ===========================================================================
# ONLY `t_end`.  A missing stop_reason is NOT a normal completion: the t=0
# check artifacts under runs/ (t0.json files) carry no
# stop_reason at all, and reading their absence as "the run reached the
# requested end time" invented an evolution that never ran.
NORMAL_STOPS = {"t_end"}

INSTRUMENT_ENDPOINTS = {
    "collapse_imminent": (
        "the COLLAPSE DETECTOR tripped (minimum lapse below the trigger). "
        "src/xcfc_evolve.cpp:23260 states it in as many words: 'this is an "
        "instrument, not a guard -- it does not claim the run went wrong, it "
        "claims the run went past where this code is valid.' It certifies "
        "RUNAWAY CONTRACTION, not a horizon: no apparent-horizon finder "
        "exists here. Frames past the trip are non-physics."),
    "mass_left_grid": (
        "more than 3e-3 Msun of baryon mass left the metric box "
        "(src/xcfc_evolve.cpp:23242). The XCFC solve has no valid exterior "
        "for that matter, so the run stops at the last step where the metric "
        "was still solvable. It is a domain-validity endpoint, not a "
        "numerical blowup -- but everything the escaped mass carried "
        "(J, ADM, ejecta) is undercounted from that step onward."),
    "binary_rho_core_catastrophe": (
        "the MERGER-GUARD central-density band (0.01x .. 10x the t=0 core "
        "density) was violated with merger guards armed "
        "(src/xcfc_evolve.cpp:23282). The detector is certified and it fired "
        "correctly; what it certifies is that the state left the band, which "
        "tools/explain_run.py reads as a genuine numerical blowup rather "
        "than a policy stop. The run ENDED here on purpose; do not trust "
        "state past it."),
    "endpoint_replay_final_failed": (
        "the FINAL ADM ENDPOINT REPLAY refused (src/xcfc_evolve.cpp:23570). "
        "The evolution itself reached its ordinary end; the replay operates "
        "only on deep clones, so the physics is intact and only the "
        "endpoint-conservation CERTIFICATE is missing. "
        "src/xcfc_main.cpp:11733 lists it as a completed-boundary stop for "
        "exactly this reason."),
    "endpoint_replay_final_material_failed": (
        "the final ADM endpoint replay refused during exact-material "
        "reconstruction; as above, a missing certificate rather than a "
        "damaged evolution (src/xcfc_main.cpp:11734)."),
    "rr_bt_operator_refused": (
        "the bt25 radiation-reaction operator refused fail-closed "
        "(src/xcfc_rr_bt_bridge.cpp, Production::accepted_rest_mass_endpoint) "
        "-- an evidence-class or hard refusal raised BEFORE the outer "
        "commit. With --gw-reaction-fade an evidence-class refusal would "
        "have faded to zero force instead of stopping the run."),
    "rr_bt_particle_set_changed": (
        "the bt25 bridge saw the particle set change (count or total mass) "
        "under a live application anchor WITHOUT a v2 notification. On the "
        "binary route that is escaper removal composed with the reaction "
        "without --gw-reaction-requal-on-removal; the upfront gate normally "
        "refuses the pair, so reaching this stop means the flag-off "
        "fixed-particle-set contract held mid-run (no stale impulse was "
        "applied)."),
    "remove_escapers_conflicts_rr_bt": (
        "upfront refusal: --remove-escapers and --gw-reaction bt25 were both "
        "armed without the composition switch "
        "--gw-reaction-requal-on-removal (v2, 2026-08-20). Nothing evolved."),
    "rr_bt_requal_requires_rr_bt_and_removal": (
        "upfront refusal: --gw-reaction-requal-on-removal needs BOTH "
        "--gw-reaction bt25 and --remove-escapers; it is the composition "
        "switch, not a behaviour of either partner alone. Nothing evolved."),
    "rr_bt_requal_requires_binary_hold": (
        "upfront refusal: --gw-reaction-requal-on-removal outside the binary "
        "hold, where neither the removal seam nor the reaction exists. "
        "Nothing evolved."),
    "rr_bt_requal_notify_refused": (
        "the removal seam could not hand a compaction to the reaction (a "
        "proposal was still pending, or the count was zero) -- a "
        "transaction-order defect in the code, not physics. Report it; do "
        "not trust the run past the last applied step."),
    "rr_bt_requal_derivative_wait_exceeded": (
        "after an escaper removal the reaction re-entered the startup "
        "contract on the survivor set and its derivative evidence did not "
        "certify within one history span (fade disabled). With "
        "--gw-reaction-fade such rows fade to zero force and the run "
        "continues; the trajectory up to the stop is intact."),
    "rr_bt_requal_startup_qualification_exceeded": (
        "after an escaper removal the survivor set did not re-earn the "
        "continuous startup-qualification interval inside the bounded "
        "deadline (fade disabled). With --gw-reaction-fade this opens a "
        "fade episode instead of stopping; the trajectory up to the stop "
        "is intact."),
    "escaper_seam_arrays_misaligned": (
        "the removal seam found a per-particle array out of alignment and "
        "refused BEFORE booking or compacting anything (state and ledgers "
        "untouched) -- a plumbing defect, report it."),
    "binary_rho_core_20pct": (
        "the EQUILIBRIUM-HOLD guard stopped the run: a core density left the "
        "+/-20% band with merger guards NOT armed (src/xcfc_evolve.cpp:23282). "
        "On a run meant to merge this is a policy mismatch (--bin-merger), "
        "not a physics result."),
    "binary_hold_max_steps": (
        "the step budget ran out before t_end; the ledger is complete up to "
        "the last accepted step (src/xcfc_main.cpp:11723)."),
    "snapshot_refused": (
        "the snapshot writer refused and stopped the run at a completed step "
        "boundary (src/xcfc_main.cpp:11715)."),
    "shadow_metric_probe": (
        "a deliberate shadow-metric probe stop (src/xcfc_main.cpp:11724)."),
}

# A post-run ADMISSION refusal: the evolution itself ended ordinarily and the
# receipt-writing path then refused to let the run be scored as radiating
# (src/xcfc_main.cpp:12253, `bail(...)`).  The whole sentence is the stop
# token, so it is matched by prefix.
NO_IMPULSE_STOP_PREFIX = "--gw-reaction bt25 armed and fed accepted endpoints"

# TRANSCRIBED, not inferred, from `completed_boundary_stop` in
# src/xcfc_main.cpp:11714-11733.  This is the evolver's OWN whitelist of stops
# that keep a complete science ledger.  It is deliberately NOT
# `set(INSTRUMENT_ENDPOINTS)`: the same source block states that every FATAL
# bt25 refusal (`rr_bt_operator_refused` and friends) is raised before the
# outer commit and "therefore receives the compact failure receipt below,
# NEVER completed-boundary science salvage" -- so claiming salvage for those
# stops both mis-cited the source and contradicted this report's own
# "COMPACT (failure-path) receipt" line printed two rows below it.
SALVAGE_STOPS = {
    "snapshot_refused", "diverged", "mass_left_grid", "repair_energy_budget",
    "rho_core_20pct", "binary_core_guard_unarmed", "collapse_imminent",
    "binary_rho_core_catastrophe", "binary_rho_core_20pct",
    "binary_hold_max_steps", "shadow_metric_probe",
    "endpoint_replay_final_failed", "endpoint_replay_final_material_failed"}


def classify_stop(stop, blew_up):
    """(class, headline, interpretation).  Class is one of
    NORMAL_COMPLETION / INSTRUMENT_ENDPOINT / FAILURE / UNKNOWN."""
    if stop in NORMAL_STOPS and not blew_up:
        return ("NORMAL_COMPLETION",
                "(a) the run reached the requested end time",
                "`t_end` with blew_up=false is the only unqualified normal "
                "termination of the hold route (src/xcfc_main.cpp:11694). "
                "Everything in this report is inside the run's own envelope.")
    if stop in NORMAL_STOPS and blew_up:
        return ("FAILURE",
                "(c) a genuine failure: t_end was recorded but blew_up is set",
                "A t_end stop with blew_up=true is contradictory and means a "
                "guard set the flag without renaming the stop. Treat the run "
                "as unaccepted and report the receipt.")
    if stop in INSTRUMENT_ENDPOINTS:
        return ("INSTRUMENT_ENDPOINT",
                "(b) a certified INSTRUMENT ENDPOINT, not a failure",
                INSTRUMENT_ENDPOINTS[stop])
    if isinstance(stop, str) and stop.startswith(NO_IMPULSE_STOP_PREFIX):
        return ("INSTRUMENT_ENDPOINT",
                "(b) a POST-RUN ADMISSION REFUSAL, not a crash",
                "The evolution reached its ordinary end; the refusal was "
                "raised while WRITING the receipt (src/xcfc_main.cpp:12253): "
                "--gw-reaction bt25 was armed and fed accepted endpoints but "
                "never committed a reaction impulse, because the causal "
                "multiscale warm-up or a quality gate never completed. The "
                "run therefore did NOT radiate by reaction and must not be "
                "scored as if it did; passive extraction may still be "
                "nonzero. The receipt is the compact failure receipt (this "
                "stop is not in the completed-boundary whitelist), and every "
                "hold_rr_bt_no_impulse_* key exists to say WHY the gate never "
                "opened.")
    if isinstance(stop, str) and stop.startswith("combustion_"):
        return ("FAILURE",
                "(c) a combustion admission/consistency refusal",
                "The burning envelope is strict (synchronized KDK, AV off, "
                "mandatory ignition floor, pressure-jump cap). The full "
                "refusal-to-fix table is docs/EXAMPLES_XCFC.md Example 3f.")
    if isinstance(stop, str) and stop:
        # A sentence-form stop is a bail() message, not a grep-able token;
        # quote only its first words so the hint stays runnable.
        needle = " ".join(stop.split()[:4]) if len(stop.split()) > 4 else stop
        return ("FAILURE" if blew_up else "UNKNOWN",
                ("(c) a genuine failure" if blew_up else
                 "UNKNOWN class -- this tool has no entry for this stop token"),
                "Every stop in this code is fail-closed and named at its "
                "source: `grep -rn \"%s\" src/` shows the guard and its "
                "comment. This tool refuses to guess which class it is in "
                "rather than mislabel it." % needle)
    return ("UNKNOWN", "NO stop reason was recorded -- this is not a "
                       "completed evolution",
            "The receipt carries no `stop_reason` at all. Every XCFC evolve "
            "receipt records one (the compact failure receipt included), so "
            "its absence means the JSON is truncated, or is not an evolve "
            "receipt (the t=0 check artifacts under runs/ are the common "
            "case). NOTHING in this report may be read as 'the run completed "
            "normally'.")


# ===========================================================================
#  Report builder
# ===========================================================================
class Report:
    def __init__(self, rundir, opts):
        self.rundir = os.path.normpath(rundir)
        self.tag = os.path.basename(self.rundir)
        self.opts = opts
        self.o = Out()
        self.ledger = Ledger()
        self.j = {}
        self.scratch = opts.scratch
        self.skipped = []            # (what, enabling flag/command)
        self._snapscan = None

    # -- receipt access ----------------------------------------------------
    def g(self, key, default=None):
        if not self.rec:
            return default
        v = self.rec.get(key, default)
        return default if v is None else v

    def has(self, key):
        return bool(self.rec) and key in self.rec

    # -- guarded sub-tool call --------------------------------------------
    def call(self, name, command, fn, *a, **kw):
        """Run a delegated instrument.  A refusal or a crash becomes a printed
        reason; one broken instrument never kills the report.

        `_allow_roots` / `_allow_files` widen the write guard for THIS call
        only; `_allow_files` is an exact-path whitelist (section 7's two PNGs).
        """
        allow_roots = [self.scratch] + list(kw.pop("_allow_roots", ()))
        allow_files = list(kw.pop("_allow_files", ()))
        tr = self.ledger.start(name, command)
        buf = io.StringIO()
        try:
            with WriteGuard(allow_roots, allow_files):
                saved = sys.stdout
                sys.stdout = buf
                try:
                    res = fn(*a, **kw)
                finally:
                    sys.stdout = saved
            self.ledger.done(tr, "OK")
            return tr, res, buf.getvalue()
        except Exception as exc:            # noqa: BLE001 -- deliberate
            kind = type(exc).__name__
            msg = str(exc).strip() or kind
            status = "REFUSED" if kind in ("Refusal", "Refuse") else "ERROR"
            self.ledger.done(tr, status, "%s: %s" % (kind, msg))
            if self.opts.debug:
                traceback.print_exc()
            return tr, None, buf.getvalue()
        except SystemExit as exc:           # argparse/sys.exit inside a tool
            self.ledger.done(tr, "REFUSED", "SystemExit(%s)" % exc.code)
            return tr, None, buf.getvalue()

    def skip(self, what, reason, command=None, flag=None):
        self.o.skip(what, reason, command)
        self.skipped.append({"what": what, "reason": reason,
                             "command": command, "flag": flag})

    # ======================================================================
    def build(self):
        rundir = self.rundir
        if not os.path.isdir(rundir):
            raise Refuse("%s is not a directory" % rundir)
        self.rec, self.rpath, self.rsrc, self.info = resolve_receipt(rundir)
        if self.rec is None and not self.info:
            present = []
            for pat, what in (("*.json", "JSON file"), ("diag.csv", "diag.csv"),
                              ("gw.csv", "gw.csv"), ("snap_*.bin", "snapshot")):
                n = len(glob.glob(os.path.join(rundir, pat)))
                if n:
                    present.append("%d %s%s" % (n, what, "s" if n > 1 else ""))
            hint = (" What IS here: %s -- but a report needs the provenance, "
                    "and this tool will not reconstruct a run from its data "
                    "files alone." % ", ".join(present)) if present else ""
            raise Refuse(
                "no run_info.json and no readable science receipt in %s -- "
                "this is not a run directory this tool can read.%s "
                "(A Newtonian sph_newtonian.exe run uses a different receipt schema and "
                "is out of scope; tools/explain_run.py says the same.)"
                % (rundir, hint))
        if self.rec is None:
            raise Refuse(
                "%s has run_info.json but its science receipt (%s) is missing "
                "or unparseable. Refusing rather than reporting a run from "
                "half its provenance." % (rundir, self.info.get(
                    "science_receipt", "unnamed")))
        # SHAPE CHECK.  A parseable JSON is not a receipt.  Without this the
        # t=0 check directories under runs/ (t0.json: star_M, t0b_*, no
        # stop_reason) and analysis-report directories each
        # produced a full report whose every line read "not recorded" and
        # whose stop classifier said NORMAL_COMPLETION.
        if not looks_like_receipt(self.rec):
            keys = list(self.rec)[:6] if isinstance(self.rec, dict) else []
            raise Refuse(
                "%s: the JSON found here (%s, %s key(s), resolved as %s) is "
                "NOT an XCFC evolve receipt -- it carries none of %s. Its "
                "first keys are %s. This is a t=0 check artifact or another "
                "tool's report, and reporting it as a run would invent an "
                "evolution that never happened. If you meant to read a t=0 "
                "check, read the JSON directly; there is no run to report."
                % (rundir, os.path.basename(self.rpath or "?"),
                   len(self.rec) if isinstance(self.rec, dict) else "?",
                   self.rsrc, ", ".join(RECEIPT_MARKER_KEYS),
                   ", ".join(keys) or "(none)"))
        route_ok = (self.info.get("route") == "xcfc" or
                    self.info.get("relativistic") or
                    self.has("gw_extraction_model") or self.has("grid_n"))
        self.relativistic = bool(route_ok)

        self.diag_row, self.diag_n = diag_last_row(rundir)
        self.snaps = []
        try:
            import reader
            self.snaps = reader.find_snapshots(rundir)
        except Exception:
            self.snaps = sorted(glob.glob(os.path.join(rundir, "snap_*.bin")))

        self.o.banner("RUN REPORT  --  %s" % self.tag)
        self.o("  tools/run_report.py  (superset orchestrator; every number "
               "carries its source)")
        self.o("  generated %s   mode=%s"
               % (datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                  "full" if self.opts.full else
                  ("fast" if self.opts.fast else "default")))
        self.o("  provenance tags: [R:key]=science receipt  [I:key]=run_info  "
               "[D:col]=diag.csv last row")
        self.o("                   [C:file:col]=named csv  [X:..]=artifact/"
               "sidecar  [T:tool]=sub-tool  [!]=derived here")
        self.o("  units: receipts store CODE units (G = c = Msun = 1); every "
               "dimensional row prints")
        self.o("         '<code> code = <physical> <unit>' with the factors "
               "IMPORTED from analysis/reader.py,")
        self.o("         and pure numbers are marked (dimensionless). "
               "rho_nuc = %.3g g/cm^3 BY CONVENTION."
               % (float(_RD.RHO_NUC_CGS) if UNITS_OK else float("nan")))
        if not UNITS_OK:
            self.o("")
            self.o("  " + UNITS_UNAVAILABLE)
        if not self.relativistic:
            self.o("")
            self.o("  WARNING: run_info does not mark this run relativistic "
                   "(route != 'xcfc'). The XCFC-specific sections below will "
                   "refuse rather than misread a Newtonian receipt.")

        # Each section is run behind its own guard.  Sections 5-9 read
        # sub-tool report dicts key by key; one unexpected shape there used to
        # abort build(), which main() turned into a bare "REFUSED" with NO
        # report at all -- the worst possible failure mode for a reader whose
        # whole promise is that a broken instrument degrades to a printed
        # reason.  A section that dies now says so and the rest still prints.
        for n, fn in ((1, self.sec1_identity), (2, self.sec2_how_it_ended),
                      (3, self.sec3_physics_armed), (4, self.sec4_conservation),
                      (5, self.sec5_merger), (6, self.sec6_ejecta),
                      (7, self.sec7_gw), (8, self.sec8_rotation),
                      (9, self.sec9_tidal)):
            self._guarded_section(n, fn)
        self._guarded_section(10, self.sec10_footer)
        return self

    def _guarded_section(self, n, fn):
        try:
            fn()
        except Exception as exc:            # noqa: BLE001 -- deliberate
            self.o("")
            self.o("  SECTION %d FAILED IN THIS TOOL -- %s: %s"
                   % (n, type(exc).__name__, exc))
            self.o.note("This is a defect in tools/run_report.py, not a "
                        "result about the run. Nothing in this section may be "
                        "read as a measurement. Re-run with --debug for the "
                        "traceback, and read the instrument directly.")
            if self.opts.debug:
                traceback.print_exc()
            self.j.setdefault("section_failures", []).append(
                {"section": n, "error": "%s: %s" % (type(exc).__name__, exc)})

    # ======================================================================
    def sec1_identity(self):
        o, g = self.o, self.g
        o.head(1, "IDENTITY -- what was run, from what, with what")
        j = {}
        o.row("run directory", self.rundir, "[!] argument")
        o.row("tag", g("tag") or self.info.get("tag"), "[R:tag] / [I:tag]")
        o.row("science receipt", os.path.basename(self.rpath or "?"),
              self.rsrc)
        o.row("receipt keys", len(self.rec), "[!] count")
        o.row("run class / mode", g("mode") or self.info.get("mode"),
              "[R:mode]")
        o.row("route / coordinates",
              "%s / %s" % (self.info.get("route", "?"),
                           self.info.get("coordinates", "?")),
              "[I:route] [I:coordinates]")
        j["tag"] = g("tag")
        j["receipt_path"] = self.rpath
        j["mode"] = g("mode")

        argv = g("receipt_argv")
        if isinstance(argv, list):
            cmd = " ".join(str(x) for x in argv)
            o("")
            o("  raw command line                 [R:receipt_argv]")
            for ln in _wrap(cmd, WIDTH - 6):
                o("    " + ln)
            j["argv"] = argv
        else:
            o.row("raw command line", None, "[R:receipt_argv]")
        o("")
        o.row("executable", g("receipt_executable_argv0"),
              "[R:receipt_executable_argv0]")
        o.row("built", "%s %s (compiler %s)" % (g("receipt_compile_date", "?"),
                                                g("receipt_compile_time", "?"),
                                                g("receipt_compiler", "?")),
              "[R:receipt_compile_*]")
        o.row("working directory", g("receipt_working_directory"),
              "[R:receipt_working_directory]")
        o.row("config file", g("config_file"), "[R:config_file]")
        o.row("config content hash (FNV-1a64)", g("config_file_fnv1a64"),
              "[R:config_file_fnv1a64]")
        j["config_file"] = g("config_file")
        j["config_file_fnv1a64"] = g("config_file_fnv1a64")

        # -- stars
        o("")
        mixed = g("binary_mixed_eos")
        stars = {}
        for w in ("A", "B"):
            art = g("binary_star_%s_artifact" % w)
            eos = g("star_%s_eos" % w) or g("cold_eos")
            m = g("star_%s_M" % w)
            m0 = g("star_%s_M0" % w)
            rbar = g("star_%s_Rbar" % w)
            n = g("N_realized_%s" % w)
            side = None
            if isinstance(art, str):
                sp = os.path.join(_ROOT, art.replace("\\", "/")) + ".json"
                side = load_json(sp)
            r_areal = side.get("R_areal") if isinstance(side, dict) else None
            o.row("star %s artifact" % w, art,
                  "[R:binary_star_%s_artifact]" % w)
            o.row("   EOS", eos, "[R:star_%s_eos]/[R:cold_eos]" % w)
            o.row("   M_grav / M0_baryon",
                  cpj([m, m0], "mass", ("Msun", "g"), "%.6g"),
                  "[R:star_%s_M] [R:star_%s_M0]" % (w, w))
            o.row("   Rbar (isotropic) / R_areal",
                  cpj([rbar, r_areal], "length", ("km",), "%.5g"),
                  "[R:star_%s_Rbar] [X:*.xstar.json:R_areal]" % w)
            o.row("   particles realized / target",
                  joinn([n, g("N_target_%s" % w)], unit="(a count)"),
                  "[R:N_realized_%s] [R:N_target_%s]" % (w, w))
            if g("star_%s_strange_B14_MeV" % w) is not None:
                o.row("   quark EOS parameters",
                      "B^1/4=%s MeV (physical) a4=%s (dimensionless) "
                      "m_s=%s MeV gap=%s MeV"
                      % (g("star_%s_strange_B14_MeV" % w),
                         g("star_%s_strange_a4" % w),
                         g("star_%s_strange_ms_MeV" % w),
                         g("star_%s_strange_gap_MeV" % w)),
                      "[R:star_%s_strange_*]" % w)
                o.note("Those four are ALREADY physical: B^1/4, m_s and the "
                       "gap are MeV as written in the receipt and a4 is "
                       "dimensionless. Converting B^1/4 to a pressure needs "
                       "hbar c, which analysis/reader.py does not carry, so "
                       "this tool does not do it.")
            stars[w] = {"artifact": art, "eos": eos, "M_grav": m,
                        "M0_baryon": m0, "Rbar": rbar, "R_areal": r_areal,
                        "N_realized": n}
        o.row("mixed-EOS pair", num(mixed), "[R:binary_mixed_eos]")
        if mixed:
            o.note("Two different equations of state: per-particle species "
                   "dispatch, one shared metric solve. Spec tag 0 is star A, "
                   "spec tag 1 is star B (build order).")
        j["stars"] = stars
        j["binary_mixed_eos"] = mixed

        o("")
        o.row("metric grid",
              ("%s^3 cells (a count), box half-width %s"
               % (num(g("grid_n")), cp(g("grid_L"), "length", ("km",), "%.6g"))
               if g("grid_n") is not None else None),
              "[R:grid_n] [R:grid_L]")
        o.row("   cell size dx", cp(g("grid_dx"), "length", ("km",), "%.4g"),
              "[R:grid_dx]")
        o.row("cells per Rbar (A / B)",
              joinn([g("cells_per_Rbar_A"), g("cells_per_Rbar_B")], "%.4g",
                    unit="(dimensionless)"),
              "[R:cells_per_Rbar_*]")
        o.row("particles total", num(g("N_total"), unit="(a count)"),
              "[R:N_total]")
        o.row("neighbours (nngb)", num(g("nngb"), unit="(a count)"),
              "[R:nngb]")
        o.row("threads", num(g("hold_threads")), "[R:hold_threads]")
        steps = g("hold_steps")
        steps_src = "[R:hold_steps]"
        if steps is None:
            steps = diag_float(self.diag_row, "step")
            steps_src = "[D:step] last row -- no hold_steps in this receipt"
        o.row("accepted steps", num(steps, "%d") if steps is not None else None,
              steps_src)
        o.row("dt min / mean / max",
              cpj([g("hold_dt_min"), g("hold_dt_mean"), g("hold_dt_max")],
                  "time", ("us",), "%.4g"),
              "[R:hold_dt_*]")
        o.row("courant", dl(g("hold_courant")), "[R:hold_courant]")
        w_tot = g("wall_seconds_total")
        o.row("wall time total",
              "%.1f s = %.2f h" % (w_tot, w_tot / 3600.) if isfin(w_tot)
              else num(w_tot),
              "[R:wall_seconds_total]")
        o.row("   of which evolve / per step",
              joinv([num(g("evolve_seconds"), "%.1f s"),
                     num(g("sec_per_step"), "%.4g s")]),
              "[R:evolve_seconds] [R:sec_per_step]")
        t_reached = g("hold_t_end_reached")
        t_src = "[R:hold_t_end_reached]"
        if t_reached is None:
            t_reached = diag_float(self.diag_row, "t")
            t_src = "[D:t] last row -- the receipt records no hold_t_end_reached"
        t_req = g("hold_tmax")
        o.row("t reached", tms(t_reached), t_src)
        o.row("t requested", tms(t_req), "[R:hold_tmax]")
        if isfin(t_reached) and isfin(t_req) and t_req > 0:
            o.row("   fraction of requested window",
                  "%.4g%% (dimensionless)" % (100.0 * t_reached / t_req), "[!]")
        o.row("orbital period (initial)", tms(g("hold_orbital_period")),
              "[R:hold_orbital_period]")
        o.row("snapshots written / on disk",
              "%s / %d" % (num(g("hold_snapshots_written")), len(self.snaps)),
              "[R:hold_snapshots_written] [!] glob snap_*.bin")
        o.row("diag.csv rows", self.diag_n, "[!] count")
        j.update({"grid_n": g("grid_n"), "grid_L": g("grid_L"),
                  "N_total": g("N_total"), "threads": g("hold_threads"),
                  "steps": steps, "wall_seconds_total": w_tot,
                  "t_reached": t_reached, "t_requested": t_req,
                  "snapshots_on_disk": len(self.snaps),
                  "diag_rows": self.diag_n})
        self.j["identity"] = j

    # ======================================================================
    def sec2_how_it_ended(self):
        o, g = self.o, self.g
        o.head(2, "HOW IT ENDED -- stop reason and what class it is in")
        stop = self.rec.get("stop_reason")
        blew = bool(g("blew_up"))
        cls, headline, interp = classify_stop(stop, blew)
        o.row("stop_reason", stop if stop is not None else "not recorded",
              "[R:stop_reason]")
        o.row("blew_up flag", num(blew), "[R:blew_up]")
        o.row("CLASS", cls, "[!] classifier, see below")
        o("")
        o("  INTERPRETATION: " + headline)
        o.note(interp)
        salvage = stop in SALVAGE_STOPS or stop in NORMAL_STOPS
        o("")
        o.row("completed-boundary stop", num(bool(salvage)),
              "[!] whitelist transcribed from src/xcfc_main.cpp:11714-11733")
        o.note("A completed-boundary stop leaves a COMPLETE science ledger "
               "(hold_ts_*, jdec_*, hold_rr_*, M_adm_*). Any other stop gets "
               "the compact failure receipt, and most of sections 4 and 7 "
               "below will read 'not recorded' for that reason alone.")
        if not salvage and cls == "INSTRUMENT_ENDPOINT":
            o.note("NOTE: this stop is an instrument endpoint but is NOT on "
                   "the salvage whitelist. src/xcfc_main.cpp:11735-11739 says "
                   "so explicitly for the bt25 family: every FATAL bt25 "
                   "refusal is raised before the outer step/time commit and "
                   "'therefore receives the compact failure receipt below, "
                   "never completed-boundary science salvage'. The already "
                   "committed applied-sink totals are still emitted and are "
                   "safe to read; the rest of the ledger is genuinely absent.")
        compact = not self.has("hold_J0") and not self.has("hold_ts_J")
        o.row("receipt completeness", "COMPACT (failure-path) receipt" if compact
              else "FULL science ledger",
              "[!] presence of hold_J0 / hold_ts_J")
        if compact and salvage:
            o.note("A completed-boundary stop with a COMPACT receipt means "
                   "the ledger salvage did not fire for this run -- either "
                   "the receipt predates the salvage path (it was written "
                   "by an older binary) "
                   "or the time series was empty. "
                   "Conservation keys are absent from the RECEIPT; where "
                   "diag.csv exists this report falls back to it and says so "
                   "with a [D:col] tag.")
        elif compact:
            o.note("This is the compact failure receipt this stop is supposed "
                   "to get, so conservation keys are absent from the RECEIPT "
                   "by design. Where diag.csv exists this report falls back "
                   "to it and says so with a [D:col] tag.")
        coll = self.info.get("collapse") if isinstance(
            self.info.get("collapse"), dict) else {}
        if coll:
            o.row("collapse detector armed", num(bool(coll.get("detector_armed"))),
                  "[I:collapse.detector_armed]")
            o.row("collapse detected", num(bool(coll.get("detected"))),
                  "[I:collapse.detected]")
            if coll.get("detected"):
                o.row("   trip time", tms(coll.get("t")), "[I:collapse.t]")
                o.row("   criterion", coll.get("criterion"),
                      "[I:collapse.criterion]")

        # delegate the plain-language diagnosis
        try:
            import explain_run
            tr, lines, _ = self.call(
                "explain_run._diagnose_stop",
                "python tools/explain_run.py %s" % self.rundir,
                explain_run._diagnose_stop, stop, self.g, blew)
            if lines:
                o("")
                o("  tools/explain_run.py diagnosis:")
                for ln in lines:
                    if ln.startswith("#"):
                        continue
                    o.note(ln.lstrip("- ").strip(), indent=4)
        except Exception as exc:
            o.note("tools/explain_run.py diagnosis unavailable: %s" % exc)

        self.j["how_it_ended"] = {
            "stop_reason": stop, "blew_up": blew, "class": cls,
            "headline": headline, "interpretation": interp,
            "completed_boundary_stop": bool(salvage),
            "receipt_is_compact_failure_receipt": compact,
            "collapse": coll or None}

    # ======================================================================
    def sec3_physics_armed(self):
        o, g = self.o, self.g
        o.head(3, "PHYSICS ARMED -- which operators were on, and how")
        j = {}

        # --- artificial viscosity
        o("  Artificial viscosity")
        av_on = g("hold_bin_av", g("hold_av_on"))
        o.row("   AV armed", num(av_on), "[R:hold_bin_av]")
        if av_on:
            o.row("   operator (one token)", g("hold_av_scheme"),
                  "[R:hold_av_scheme]")
            o.row("   Balsara shear limiter", num(g("hold_av_balsara")),
                  "[R:hold_av_balsara]")
            o.row("   time-dependent alpha",
                  num(g("hold_av_time_dependent_alpha")),
                  "[R:hold_av_time_dependent_alpha]")
            if g("hold_av_time_dependent_alpha"):
                o.row("      alpha bounds [min, max]",
                      "[%s, %s] (dimensionless)"
                      % (num(g("hold_av_alpha_min")),
                         num(g("hold_av_alpha_max"))),
                      "[R:hold_av_alpha_min/max]")
                o.row("      alpha realised [min, max] over the run",
                      "[%s, %s] (dimensionless)"
                      % (num(g("hold_av_alpha_min_run"), "%.4g"),
                         num(g("hold_av_alpha_max_run"), "%.4g")),
                      "[R:hold_av_alpha_*_run]")
            else:
                o.row("      constant alpha / beta",
                      "%s / %s (both dimensionless)"
                      % (num(g("hold_av_alpha")),
                         num(g("hold_av_beta"))),
                      "[R:hold_av_alpha] [R:hold_av_beta]")
            o.row("   mu_max over the run",
                  cp(g("hold_av_mu_max_run"), "velocity", ("c", "km/s"),
                     "%.4g"),
                  "[R:hold_av_mu_max_run] AV mu has a velocity dimension")
            o.row("   div_min over the run",
                  cp(g("hold_av_div_min_run"), "frequency", ("Hz",), "%.4g",
                     code_unit="code (1/time)"),
                  "[R:hold_av_div_min_run] read Hz as s^-1: div w is a RATE, "
                  "not a cycle count")
            o.row("   coefficients calibrated",
                  num(g("hold_av_coefficients_calibrated")),
                  "[R:hold_av_coefficients_calibrated]")
            if not g("hold_av_balsara"):
                o.note("NO shear limiter: AV dissipates in pure orbital shear "
                       "where there is no shock to capture. That is the "
                       "documented tidal spin-up suspect (MANUAL_MERGER.md "
                       "Sec. 5) -- quote it with any result from this run.")
        j["av"] = {"armed": av_on, "scheme": g("hold_av_scheme"),
                   "balsara": g("hold_av_balsara"),
                   "time_dependent_alpha": g("hold_av_time_dependent_alpha"),
                   "alpha_min": g("hold_av_alpha_min"),
                   "alpha_max": g("hold_av_alpha_max")}

        # --- cohesive tensile
        o("")
        o("  Cohesive tensile stabiliser")
        sel = g("cohesive_tensile_selected")
        o.row("   selected", num(sel), "[R:cohesive_tensile_selected]")
        o.row("   model", g("cohesive_tensile_model"),
              "[R:cohesive_tensile_model]")
        pol = g("cohesive_tensile_default_policy")
        o.row("   AUTO selector resolved as", pol,
              "[R:cohesive_tensile_default_policy]")
        if pol:
            eosnames = [str(g("star_A_eos") or g("cold_eos") or ""),
                        str(g("star_B_eos") or g("cold_eos") or "")]
            cohesive = [e for e in eosnames if e.startswith("strange")]
            o.note("The AUTO rule is 'default ON for a cohesive (self-bound) "
                   "EOS'. This pair's EOS families are %s, of which %d are "
                   "cohesive, so AUTO resolved to %s."
                   % (" + ".join(e.split(":")[0] or "?" for e in eosnames),
                      len(cohesive), "ON" if sel else "OFF"))
        elif sel is not None:
            o.note("No cohesive_tensile_default_policy key: this receipt "
                   "predates the 2026-08-18 auto selector, so the switch was "
                   "whatever the command line said, not an AUTO resolution.")
        if sel:
            o.row("   pair potential final / max",
                  cpj([g("hold_cohesive_tensile_potential_final"),
                       g("hold_cohesive_tensile_potential_max")],
                      "energy", ("Msun c^2", "erg"), "%.4g"),
                  "[R:hold_cohesive_tensile_potential_*]")
            o.row("   potential budget / exceeded",
                  "%s (dimensionless fraction) / %s"
                  % (num(g("hold_cohesive_tensile_potential_budget")),
                     num(g("hold_cohesive_tensile_potential_budget_exceeded"))),
                  "[R:hold_cohesive_tensile_potential_budget*]")
            o.row("   ledger residual max",
                  dl(g("hold_cohesive_tensile_resid_max"), "%.4g", "relative"),
                  "[R:hold_cohesive_tensile_resid_max]")
            o.note("cohesive_tensile_is_physical_surface_tension = %s: this is "
                   "a numerical stabiliser with a receipted energy ledger, "
                   "not a physical surface tension."
                   % num(g("cohesive_tensile_is_physical_surface_tension")))
        j["cohesive_tensile"] = {"selected": sel,
                                 "model": g("cohesive_tensile_model"),
                                 "default_policy": pol}

        # --- integrator / sampling
        o("")
        o("  Integrator, sampling and energy route")
        o.row("   C1 sampling: all / beta / consistent",
              joinn([g("hold_c1_all"), g("hold_c1_beta"),
                     g("hold_c1_consistent")]),
              "[R:hold_c1_all] [R:hold_c1_beta] [R:hold_c1_consistent]")
        o.row("   C1 scalar mode", g("hold_c1_scalar_mode"),
              "[R:hold_c1_scalar_mode]")
        o.row("   C1 stencil fallbacks (scalar/beta/value)",
              joinn([g("hold_c1_scalar_stencil_fallbacks"),
                     g("hold_c1_beta_stencil_fallbacks"),
                     g("hold_c1_value_stencil_fallbacks")]),
              "[R:hold_c1_*_stencil_fallbacks]")
        ik_passes = g("hold_implicit_kick2_passes")
        o.row("   implicit kick2",
              "ON (%s passes, %s iters, rel_tol %s)"
              % (num(ik_passes), num(g("hold_implicit_kick2_iters")),
                 num(g("hold_implicit_kick2_rel_tol")))
              if ik_passes else num(bool(ik_passes)),
              "[R:hold_implicit_kick2_*]")
        o.row("      residual max (abs code / rel)",
              joinn([g("hold_implicit_kick2_resid_max"),
                     g("hold_implicit_kick2_resid_rel_max")], "%.3g",
                    unit="(abs is a code velocity change; rel dimensionless)"),
              "[R:hold_implicit_kick2_resid*]")
        route = "cohesive-material (derived eps)" if \
            g("hold_cohesive_material_formulation_selected") else (
                "constrained midpoint" if g("hold_constrained_midpoint_selected")
                else ("generalized leapfrog" if g("hold_generalized_leapfrog_selected")
                      else "ordinary KDK"))
        o.row("   energy route", route,
              "[R:hold_cohesive_material_formulation_selected] etc.")
        o.row("   energy coordinate",
              g("hold_cohesive_material_energy_coordinate"),
              "[R:hold_cohesive_material_energy_coordinate]")
        o.row("   eps budget status", g("eps_budget_status"),
              "[R:eps_budget_status]")
        o.row("   merger guards armed", num(g("hold_merger_guards")),
              "[R:hold_merger_guards]")
        o.row("   collapse trigger (min lapse)",
              dl(g("hold_collapse_alpha_threshold"), what="lapse"),
              "[R:hold_collapse_alpha_threshold]")
        o.row("   equilibrium import (eq-rescale)",
              num(g("binary_eq_rescale_selected")),
              "[R:binary_eq_rescale_selected]")
        o.row("   Gamma_th (A / B)",
              joinn([g("star_A_Gamma_th", g("cold_eos_Gamma_th")),
                     g("star_B_Gamma_th", g("cold_eos_Gamma_th"))],
                    unit="(dimensionless adiabatic index)"),
              "[R:*_Gamma_th]")
        o.row("   artificial conductivity alpha_u",
              dl(g("hold_cond_alpha")), "[R:hold_cond_alpha]")
        o.row("   endpoint ADM replay armed",
              num(g("hold_endpoint_adm_replay", g("M_adm_endpoint_replay_selected"))),
              "[R:hold_endpoint_adm_replay]")
        j["integrator"] = {"c1_all": g("hold_c1_all"),
                           "c1_beta": g("hold_c1_beta"),
                           "implicit_kick2_passes": ik_passes,
                           "energy_route": route,
                           "eps_budget_status": g("eps_budget_status"),
                           "endpoint_adm_replay": g("hold_endpoint_adm_replay")}

        # --- GW
        o("")
        o("  Gravitational waves")
        o.row("   extraction model", g("gw_extraction_model", "off"),
              "[R:gw_extraction_model]")
        o.row("   extraction cadence",
              num(g("gw_extraction_every_accepted_steps"),
                  unit="accepted steps (a count)"),
              "[R:gw_extraction_every_accepted_steps]")
        o.row("   reaction model", g("gw_reaction_model", "off"),
              "[R:gw_reaction_model]")
        o.row("   reaction selected in evolve", num(g("hold_rr_bt")),
              "[R:hold_rr_bt]")
        fade = g("hold_rr_bt_fade_enabled", g("gw_reaction_bt25_fade_enabled"))
        o.row("   --gw-reaction-fade", num(bool(fade)),
              "[R:hold_rr_bt_fade_enabled]")
        if fade:
            o.note("With fade enabled an EVIDENCE-class refusal after "
                   "readiness cuts the reaction force to exact zero and the "
                   "run continues (hard failures still stop). Faded rows "
                   "carry zero force and FREEZE the applied ledger; their "
                   "flux is unavailable-not-zero.")
        requal = g("hold_rr_bt_requal_on_removal_enabled",
                   g("gw_reaction_bt25_requal_on_removal_enabled"))
        o.row("   --gw-reaction-requal-on-removal", num(bool(requal)),
              "[R:hold_rr_bt_requal_on_removal_enabled]")
        if requal:
            o.note("Removal + reaction composition v2 (2026-08-20): each "
                   "escaper-removal compaction re-qualifies the reaction on "
                   "the survivor set (anchor and derivative history dropped, "
                   "startup contract re-entered, zero-force requal rows, "
                   "fresh C2 ramp). The removed-J and applied-sink ledgers "
                   "are SEPARATE channels; never sum them.")
        o.row("   derivative-evidence schema",
              num(g("gw_reaction_bt25_derivative_evidence_schema")),
              "[R:gw_reaction_bt25_derivative_evidence_schema]")
        o.row("   exact Q5 used",
              num(g("gw_reaction_bt25_exact_Q5_used")),
              "[R:gw_reaction_bt25_exact_Q5_used]")

        # --- diagnostic brake
        o("")
        o("  Diagnostic angular-momentum brake")
        brake = self.has("hold_diag_brake_jdot")
        o.row("   armed", num(brake), "[R:hold_diag_brake_jdot present]")
        if brake:
            o.row("      prescribed jdot",
                  cp(g("hold_diag_brake_jdot"), "torque", ("g cm^2/s^2",),
                     "%.6g", code_unit="code (Msun^2 / code time)"),
                  "[R:hold_diag_brake_jdot]")
            o.row("      start time", tms(g("hold_diag_brake_start")),
                  "[R:hold_diag_brake_start]")
            o.row("      first / last applied",
                  cpj([g("hold_diag_brake_first_time"),
                       g("hold_diag_brake_last_time")], "time", ("ms",),
                      "%.6g"),
                  "[R:hold_diag_brake_first_time/last_time]")
            o.row("      steps applied",
                  num(g("hold_diag_brake_steps"), unit="(a count)"),
                  "[R:hold_diag_brake_steps]")
            o.note("hold_diag_brake_semantics = %s. It is a PARAMETER-STUDY "
                   "sink, never scorable as radiated GW."
                   % g("hold_diag_brake_semantics", "not recorded"))
        j["gw_armed"] = {"extraction": g("gw_extraction_model", "off"),
                         "reaction": g("gw_reaction_model", "off"),
                         "fade": bool(fade), "brake_armed": brake,
                         "brake_jdot": g("hold_diag_brake_jdot")}

        # --- combustion
        o("")
        o("  Combustion (species conversion)")
        comb = g("combustion_selected")
        o.row("   selected", num(bool(comb)), "[R:combustion_selected]")
        if comb:
            o.row("      reaction", g("combustion_reaction"),
                  "[R:combustion_reaction]")
            o.row("      product EOS", g("combustion_product_eos"),
                  "[R:combustion_product_eos]")
            o.row("      speed law", g("combustion_speed_law"),
                  "[R:combustion_speed_law]")
            av_split = g("combustion_av_event_time_split")
            o.row("      AV composed (--combustion-av-split)",
                  num(bool(av_split)),
                  "[R:combustion_av_event_time_split]")
            if av_split:
                o.row("      re-based particles / events / sigma ratio max",
                      "%s / %s / %s"
                      % (num(g("combustion_av_split_rebased_particles")),
                         num(g("combustion_av_split_events")),
                         num(g("combustion_av_split_sigma_ratio_max"))),
                      "[R:combustion_av_split_*]")
                o.note("EVENT-TIME ENTROPY SPLIT: "
                       "at each conversion the half-step material base of the "
                       "CONVERTED particles only is re-based onto the product "
                       "EOS at the endpoint density, exactly in specific "
                       "internal energy. sigma_ratio_max > 1 is the binding "
                       "release appearing as heat, not an error.")
            if not g("M_adm_endpoint_replay_selected"):
                o.note("NO source-closed endpoint ADM pair on this run. "
                       "Combustion no longer refuses the endpoint replay "
                       "(the gate was lifted and the replay is "
                       "species-aware), so the cause is this run's own "
                       "ending -- see the ADM section's allow_reason. "
                       "Every ADM number here is a stage diagnostic.")
            o.row("      events attempted / committed",
                  joinn([g("combustion_events_attempted"),
                         g("combustion_events_hydro_committed",
                           g("combustion_events_accepted"))]),
                  "[R:combustion_events_*]")
            o.row("      events rejected",
                  num(g("combustion_events_rejected")),
                  "[R:combustion_events_rejected]")
            conv = g("combustion_converted_baryon_mass")
            o.row("      converted baryon mass",
                  cp(conv, "mass", ("Msun", "g"), "%.5g"),
                  "[R:combustion_converted_baryon_mass]")

            # --- energy budget of the conversion -------------------------
            # The affinity is what the EOS pair makes available; the retained
            # part is what stayed in the fluid.  They differ only when prompt
            # radiation is armed.  Per-baryon is the reading everyone wants
            # and it is nowhere on the receipt, so derive it and TAG it.
            avail = g("combustion_cold_affinity_available")
            ret = g("combustion_nominal_binding_retained")
            o.row("      cold affinity available",
                  cp(avail, "energy", ("Msun c^2", "erg"), "%.4g"),
                  "[R:combustion_cold_affinity_available]")
            o.row("      nominal binding retained",
                  cp(ret, "energy", ("Msun c^2", "erg"), "%.4g"),
                  "[R:combustion_nominal_binding_retained]")
            if _finite_pos(conv):
                if _finite(avail):
                    o.row("      release per baryon (available)",
                          "%.2f MeV" % (avail / conv * M_B_MEV),
                          "[D:cold_affinity_available"
                          "/converted_baryon_mass]")
                if _finite(ret):
                    o.row("      release per baryon (retained as heat)",
                          "%.2f MeV" % (ret / conv * M_B_MEV),
                          "[D:nominal_binding_retained"
                          "/converted_baryon_mass]")
            o.row("      affinity definition",
                  g("combustion_cold_affinity_definition"),
                  "[R:combustion_cold_affinity_definition]")

            # --- prompt radiation (the neutrino-loss stand-in) ------------
            frac = g("combustion_radiated_binding_fraction")
            o.row("      radiated fraction F"
                  " (--burn-radiated-fraction)",
                  num(frac),
                  "[R:combustion_radiated_binding_fraction]")
            if _finite_pos(frac):
                o.row("      prompt radiation enabled / active",
                      joinn([g("combustion_prompt_radiation_enabled"),
                             g("combustion_prompt_radiation_active")]),
                      "[R:combustion_prompt_radiation_*]")
                o.row("      radiated (comoving)",
                      cp(g("combustion_prompt_radiated_comoving"), "energy",
                         ("Msun c^2", "erg"), "%.4g"),
                      "[R:combustion_prompt_radiated_comoving]")
                o.row("      matter canonical energy change",
                      cp(g("combustion_matter_delta_canonical_energy"),
                         "energy", ("Msun c^2", "erg"), "%.4g"),
                      "[R:combustion_matter_delta_canonical_energy]")
                o.row("      radiation ledger energy",
                      cp(g("combustion_radiation_energy"), "energy",
                         ("Msun c^2", "erg"), "%.4g"),
                      "[R:combustion_radiation_energy]")
                worst = _worst_closure(g)
                o.row("      event E/P/J closure (worst of 7)",
                      num(worst) if worst is not None else None,
                      "[R:combustion_event_*_closure]")
                if worst is not None and worst != 0.0:
                    o.note("RADIATION LEDGER DOES NOT CLOSE EXACTLY: the "
                           "seven per-event closures are constructed to be "
                           "identically zero, so a nonzero worst case is a "
                           "defect, not a tolerance.")
                o.note("PROMPT RADIATION ARMED: F of the cold-isobar "
                       "affinity leaves the fluid at each conversion, so "
                       "the gravitational mass the metric sees DECREASES "
                       "while baryon mass stays bit-fixed. This is a "
                       "stand-in for neutrino losses with the correct "
                       "ledger but no spectra, no opacity and no transport "
                       "delay -- it is a bracket, not a measurement.")
            else:
                o.note("PROMPT RADIATION OFF (F=0): the entire binding "
                       "release stays in the fluid as heat. There is NO "
                       "neutrino transport in this code, so this is the "
                       "most pressure-supporting -- hence most "
                       "collapse-resistant -- assumption available. If the "
                       "remnant's survival matters, bracket it by "
                       "re-running with --burn-radiated-fraction > 0 "
                       "(docs/CONFIG_MANUAL.md Sec. 1, combustion).")

            o.row("      ignition CSV written OK",
                  num(g("combustion_ignition_csv_ok")),
                  "[R:combustion_ignition_csv_ok]")
        j["combustion_selected"] = bool(comb)
        j["burnfront"] = self._burnfront(bool(comb))
        self.j["physics_armed"] = j

    def _burnfront(self, comb):
        """DELIVERED front speed -- tools/xcfc_burnfront.py, called directly.

        The module docstring promised this instrument and the tool never ran
        it: the only route to it was tools/explain_run.py, which computes the
        verdict and then WRITES burnfront_verdict.json into the run directory
        -- a write this report's guard (correctly) blocks, so on a burning run
        the verdict was silently lost.  xcfc_burnfront.analyze() itself writes
        nothing, so it is called here and the verdict is printed.
        """
        o, g = self.o, self.g
        csv_path = os.path.join(self.rundir, "burn_ignitions.csv")
        cmd = "python tools/xcfc_burnfront.py %s" % self.rundir
        if not os.path.exists(csv_path):
            if comb:
                self.skip("delivered burn-front speed",
                          "combustion was selected but there is no "
                          "burn_ignitions.csv in the run directory "
                          "(combustion_ignition_csv_ok = %s)"
                          % num(g("combustion_ignition_csv_ok")), cmd)
            return {"status": "NOT_APPLICABLE",
                    "reason": "no burn_ignitions.csv"}
        try:
            import xcfc_burnfront as BF
        except Exception as exc:
            self.skip("delivered burn-front speed",
                      "cannot import tools/xcfc_burnfront.py: %s" % exc, cmd)
            return {"status": "ERROR", "reason": str(exc)}
        tr, v, _ = self.call("xcfc_burnfront.analyze", cmd,
                             BF.analyze, csv_path, self.rec, 0.0)
        if v is None:
            self.skip("delivered burn-front speed", tr.reason, cmd)
            return {"status": tr.status, "reason": tr.reason}
        o("")
        o("  Delivered burn-front speed (tools/xcfc_burnfront.py)")
        o.row("      ignition events / chain pairs",
              joinn([v.get("events"), v.get("chain_pairs")], unit="(counts)"),
              "[T:xcfc_burnfront] over [C:burn_ignitions.csv]")
        o.row("      window",
              cpj([v.get("t_first"), v.get("t_last")], "time", ("ms",),
                  "%.6g", sep=" .. "),
              "[T:xcfc_burnfront] QUOTE THIS beside every speed below")
        o.row("      malformed CSV rows skipped",
              num(v.get("malformed_csv_rows_skipped")), "[T:xcfc_burnfront]")
        o.row("      superluminal pairs excluded",
              num(v.get("superluminal_pairs_excluded")),
              "[T:xcfc_burnfront] same-shell ignition artifacts")
        for key, lab in (("delivered_coordinate_speed",
                          "delivered speed (coordinate)"),
                         ("delivered_proper_speed",
                          "delivered speed (proper)"),
                         ("prescribed_local_speed",
                          "prescribed local speed"),
                         ("delivered_over_prescribed_coordinate",
                          "delivered / prescribed (coordinate)")):
            d = v.get(key) or {}
            ratio_row = key.startswith("delivered_over_")
            if d.get("n"):
                o.row("      %s" % lab,
                      "median %s over n = %s, range [%s, %s]"
                      % (dl(d.get("median"), "%.4g") if ratio_row else
                         cp(d.get("median"), "velocity", ("c", "km/s"),
                            "%.4g"),
                         num(d.get("n")),
                         num(d.get("min"), "%.3g"), num(d.get("max"), "%.3g")),
                      "[T:xcfc_burnfront:%s] range in code units%s" %
                      (key, "" if ratio_row else " (v/c)"))
            else:
                o.row("      %s" % lab, "NOT_EVALUABLE",
                      "[T:xcfc_burnfront:%s] no qualifying pair" % key)
        rr = (v.get("delivered_over_prescribed_coordinate") or {}).get("median")
        if isfin(rr):
            o.note("Quote the PRESCRIBED speed only together with this ratio: "
                   "a ratio >> 1 means interface advection, not the prescribed "
                   "flame speed, set the burned mass.")
        for c in v.get("caveats") or []:
            o.note("CAVEAT: " + c)
        return dict(v, status="OK")

    # ======================================================================
    def sec4_conservation(self):
        o, g = self.o, self.g
        o.head(4, "CONSERVATION -- how well the books close")
        j = {}
        d = self.diag_row

        # --- J
        o("  Angular momentum J  (s-based canonical J, code units Msun^2)")
        J0 = g("hold_J0")
        J1 = g("hold_J_end")
        src = "[R:hold_J0] [R:hold_J_end]"
        if J0 is None and d:
            J0, J1 = diag_float(d, "J0"), diag_float(d, "J")
            src = "[D:J0] [D:J]"
        o.row("   J0 / J_end",
              cpj([J0, J1], "angular_momentum", ("g cm^2/s",), "%.8g",
                  code_unit="code (Msun^2 G/c)"), src)
        dj = g("hold_dJ_rel_end")
        if dj is None and d:
            dj = diag_float(d, "dJ_rel")
            djsrc = "[D:dJ_rel]"
        else:
            djsrc = "[R:hold_dJ_rel_end]"
        o.row("   dJ / J0 at the end", pct(dj), djsrc)
        o.row("   dJ / J0 worst over the run", pct(g("hold_dJ_rel_max_abs")),
              "[R:hold_dJ_rel_max_abs]")
        bal = g("hold_dJ_balance_residual_over_J0")
        # The sink witness has three spellings across receipt vintages; a
        # compact bt25 receipt carries only the committed-* pair, and reading
        # its absence as "no sink" would call a radiating run's drift purely
        # numerical.  Fall through, and say which key answered.
        sink = g("hold_rr_dJ_over_J0")
        sink_src = "[R:hold_rr_dJ_over_J0]"
        if sink is None:
            sink = g("hold_rr_bt_dJz_over_J0")
            sink_src = "[R:hold_rr_bt_dJz_over_J0]"
        if sink is None:
            cdj_key = ("hold_rr_bt_committed_dJz"
                       if self.has("hold_rr_bt_committed_dJz")
                       else "hold_diag_brake_dJz")
            cdj = g("hold_rr_bt_committed_dJz", g("hold_diag_brake_dJz"))
            if isfin(cdj) and isfin(J0) and J0:
                sink = cdj / J0
                # Name the J0 that was used: on a compact receipt it is the
                # diag.csv column, not a receipt key, and "/ J0" alone did not
                # say which.
                sink_src = ("[!] [R:%s] / %s -- the over-J0 key is absent from "
                            "this receipt"
                            % (cdj_key,
                               "[R:hold_J0]" if self.has("hold_J0")
                               else "[D:J0] (last diag.csv row)"))
        applied_steps = g("hold_rr_bt_applied_steps",
                          g("hold_rr_bt_committed_steps"))
        reaction_applied = (isfin(applied_steps) and applied_steps > 0) \
            or self.has("hold_diag_brake_jdot")
        o.row("   applied sink dJ_rr / J0", pct(sink), sink_src)
        o.row("   balance residual / J0 (numerical part)", pct(bal),
              "[R:hold_dJ_balance_residual_over_J0]")
        if bal is not None:
            o.note("Verdict on the NUMERICAL part: %s." % tier(bal))
        if isfin(bal) and isfin(sink) and sink:
            o.row("   residual / |applied sink|",
                  dl(abs(bal / sink), "%.4g"), "[!]")
            frac = abs(bal / sink)
            o.note("The residual is %.3g%% of the deliberate sink: %s."
                   % (100.0 * frac,
                      "the sink dominates the change, which is what an "
                      "applied reaction run must show" if frac < 0.25 else
                      "the sink does NOT dominate -- the numerical residual "
                      "is a comparable fraction of it, so do not present the "
                      "J change of this run as an applied-sink measurement"))
        elif dj is not None and not sink and not reaction_applied:
            o.note("With no applied sink there is NO physical J drain, so the "
                   "whole change is numerical -- %s." % tier(dj))
        elif dj is not None and reaction_applied and bal is None:
            o.note("A sink WAS applied (%s committed reaction step(s)) but "
                   "this receipt records no balance residual, so the "
                   "numerical and physical parts of the %s change are NOT "
                   "separable here. Do not quote the total as a conservation "
                   "error." % (num(applied_steps), pct(dj)))
        o.row("   J split end: orbital / spin A / spin B",
              cpj([g("hold_J_orb_end"), g("hold_J_spin_A_end"),
                   g("hold_J_spin_B_end")], "angular_momentum",
                  ("g cm^2/s",), "%.5g", code_unit="code (Msun^2 G/c)"),
              "[R:hold_J_orb_end] [R:hold_J_spin_*_end]")
        o.row("   orbital/spin split residual (max abs)",
              cp(g("hold_J_orbital_spin_split_residual_abs_max"),
                 "angular_momentum", ("g cm^2/s",), "%.3g",
                 code_unit="code (Msun^2 G/c)"),
              "[R:hold_J_orbital_spin_split_residual_abs_max]")
        j["J"] = {"J0": J0, "J_end": J1, "dJ_rel_end": dj,
                  "dJ_rel_max_abs": g("hold_dJ_rel_max_abs"),
                  "balance_residual_over_J0": bal,
                  "applied_sink_over_J0": sink,
                  "applied_sink_source": sink_src,
                  "reaction_applied": reaction_applied,
                  "residual_over_sink": (abs(bal / sink)
                                         if isinstance(bal, (int, float))
                                         and isinstance(sink, (int, float))
                                         and sink else None)}

        # --- ADM
        o("")
        o("  ADM mass-energy")
        fo = g("M_adm_falloff_rel_drift")
        sph = g("M_adm_falloff_sphavg_rel_drift")
        vol = g("M_adm_constraint_volume_stage_rel_change")
        if fo is None and sph is None and vol is None:
            self.skip("ADM drift", "this receipt records no M_adm_* keys "
                      "(compact failure-path receipt, see section 2)")
        else:
            o.row("   falloff drift (six-axis)", pct(fo),
                  "[R:M_adm_falloff_rel_drift]")
            o.row("   falloff drift (sphere-averaged)", pct(sph),
                  "[R:M_adm_falloff_sphavg_rel_drift]")
            o.note("The sphere-averaged number is the axis-free one the "
                   "verdict uses; cubature = %s"
                   % g("M_adm_falloff_sphavg_cubature", "not recorded"))
            o.row("   constraint-volume stage change", pct(vol),
                  "[R:M_adm_constraint_volume_stage_rel_change]")
            o.row("   falloff shell clearance",
                  cp(g("M_adm_falloff_shell_clearance"), "length", ("km",),
                     "%.4g"),
                  "[R:M_adm_falloff_shell_clearance]")
            o.row("   outermost particle radius (end)",
                  cp(g("M_adm_falloff_max_particle_radius_end"), "length",
                     ("km",), "%.4g"),
                  "[R:M_adm_falloff_max_particle_radius_end]")
            clear = g("M_adm_falloff_shell_clearance")
            if isinstance(clear, (int, float)) and clear < 1.0:
                o.note("CLEARANCE BELOW 1 code unit: matter is close to the "
                       "0.85 L falloff shell, so the falloff estimate is "
                       "contaminated by near-zone matter. Do not quote the "
                       "ADM drift of this run as a pure numerical verdict.")
            tsrc = sph if sph is not None else fo
            if tsrc is not None:
                o.note("Verdict: %s." % tier(tsrc))
        o.row("   endpoint replay selected", num(g("M_adm_endpoint_replay_selected")),
              "[R:M_adm_endpoint_replay_selected]")
        # A BURNING run has no source-closed endpoint ADM pair: combustion
        # refuses the endpoint replay (the event was never taught to it), and
        # since 2026-08-20 the compiled default YIELDS rather than refusing
        # the run.  The certificate is missing, not merely unreported, so it
        # is stated here beside the selector rather than left to be inferred
        # from a zero.
        if g("combustion_selected") and not g("M_adm_endpoint_replay_selected"):
            o.note("BURNING RUN: there is NO source-closed endpoint ADM pair. "
                   "Combustion refuses --endpoint-adm-replay, so the ADM "
                   "numbers above come from the falloff/stage diagnostics on "
                   "a KDK half-state, never from an accepted-endpoint "
                   "constraint replay. Quote them as stage diagnostics and "
                   "say the certificate is absent; do not compare them with "
                   "the endpoint-replay drift of a non-burning run.")
        rp_calls = g("M_adm_endpoint_replay_final_calls")
        o.row("   endpoint replay pair (t0 / final calls)",
              joinv([num(g("M_adm_endpoint_replay_t0_calls")), num(rp_calls)]),
              "[R:M_adm_endpoint_replay_*_calls]")
        o.row("   endpoint replay rsrc (t0 / final)",
              joinn([g("M_adm_endpoint_replay_t0_rsrc"),
                     g("M_adm_endpoint_replay_final_rsrc")], "%.3g",
                    unit="(dimensionless: R_src is the RELATIVE constraint-"
                         "source residual, src/xcfc_evolve.cpp:2438)"),
              "[R:M_adm_endpoint_replay_*_rsrc]")
        o.row("   endpoint replay drift", pct(g("M_adm_endpoint_replay_rel_drift")),
              "[R:M_adm_endpoint_replay_rel_drift]")
        o.row("   endpoint replay phase / allow reason",
              joinv([g("M_adm_endpoint_replay_phase"),
                     g("M_adm_endpoint_replay_final_allow_reason")]),
              "[R:M_adm_endpoint_replay_phase/_final_allow_reason]")
        fr = g("M_adm_endpoint_replay_final_failure_reason")
        if fr:
            o.row("   endpoint replay FAILURE reason", fr,
                  "[R:M_adm_endpoint_replay_final_failure_reason]")
        o.row("   endpoint replay scoring allowed",
              num(g("M_adm_endpoint_replay_scoring_allowed")),
              "[R:M_adm_endpoint_replay_scoring_allowed]")
        j["ADM"] = {"falloff_rel_drift": fo, "sphavg_rel_drift": sph,
                    "constraint_volume_stage_rel_change": vol,
                    "shell_clearance": g("M_adm_falloff_shell_clearance"),
                    "replay_final_calls": rp_calls,
                    "replay_final_rsrc": g("M_adm_endpoint_replay_final_rsrc"),
                    "replay_rel_drift": g("M_adm_endpoint_replay_rel_drift"),
                    "replay_scoring_allowed": g("M_adm_endpoint_replay_scoring_allowed")}

        # --- baryons + thermodynamics
        o("")
        o("  Baryon mass and thermodynamic closure")
        thermo = load_json(os.path.join(self.rundir, "thermodynamics.json")) or {}

        def tg(key):
            v = self.rec.get(key)
            return thermo.get(key) if v is None else v

        m0a, m0b = g("binary_M0_A"), g("binary_M0_B")
        o.row("   per-star rest mass A / B",
              cpj([m0a, m0b], "mass", ("Msun", "g"), "%.8g"),
              "[R:binary_M0_A] [R:binary_M0_B]")
        t0m, t1m = tg("thermo_t0_M0_total"), tg("thermo_final_M0_total")
        o.row("   total M0 t0 / final",
              cpj([t0m, t1m], "mass", ("Msun", "g"), "%.10g"),
              "[R:thermo_t0_M0_total] [R:thermo_final_M0_total]")
        if isinstance(t0m, (int, float)) and isinstance(t1m, (int, float)):
            dm = t1m - t0m
            o.row("   M0 change",
                  "%s%s" % (cp(dm, "mass", ("Msun", "g"), "%.3e"),
                            " -- EXACTLY ZERO" if dm == 0.0 else ""), "[!]")
        o.row("   baryon conservation flag",
              num(tg("thermodynamics_baryon_mass_conservation_pass")),
              "[R:thermodynamics_baryon_mass_conservation_pass]")
        vstat = tg("thermodynamics_validation_status")
        o.row("   thermodynamics validation status", vstat,
              "[R:thermodynamics_validation_status]")
        if vstat == "RUN_NOT_ACCEPTED":
            o.note("RUN_NOT_ACCEPTED is a WHOLE-RUN gate (the run ended on a "
                   "detector/guard stop), not a statement that the totals "
                   "moved. Read the M0 change line above as the measurement.")
        for k, lab in (("thermodynamics_material_sigma_tail_energy_closure_pass",
                        "entropy-tail energy closure"),
                       ("thermodynamics_material_authority_pass",
                        "material authority"),
                       ("thermodynamics_compensated_material_authority_pass",
                        "compensated material authority"),
                       ("thermodynamics_material_cache_consistency_pass",
                        "material cache consistency"),
                       ("thermodynamics_run_accepted_pass", "run accepted")):
            v = tg(k)
            if v is not None:
                o.row("   %s" % lab, "PASS" if v else "FAIL", "[R:%s]" % k)
        ebs = g("eps_budget_status", "")
        o.row("   eps budget applicable", num(g("eps_budget_applicable")),
              "[R:eps_budget_applicable]")
        o.row("   eps budget status", ebs or None, "[R:eps_budget_status]")
        if "NOT_EVALUABLE" in str(ebs):
            o.note("NOT_EVALUABLE BY DESIGN on this route: energy is derived "
                   "from the entropy coordinate, so the legacy per-step "
                   "budget has nothing to close. The honest instrument is the "
                   "compensated entropy-tail closure printed above -- a "
                   "REPRESENTATION closure, not an independent viscous "
                   "work-energy balance.")
        else:
            o.row("   eps budget closure / M0",
                  num(g("eps_budget_identity_closure_over_M0"), "%.3e",
                      unit="(dimensionless)"),
                  "[R:eps_budget_identity_closure_over_M0]")
        o.row("   eps_tot relative drift", pct(g("eps_tot_rel_drift")),
              "[R:eps_tot_rel_drift] (dimensionless ratio, shown as %)")
        o.row("   launch residual |P|",
              cp(g("binary_init_P_total_norm"), "momentum", ("g cm/s",),
                 "%.3e", code_unit="code (Msun c)"),
              "[R:binary_init_P_total_norm]")
        o.row("   mass outside the box (max)",
              cp(g("hold_m_out_box_max"), "mass", ("Msun", "g"), "%.4g"),
              "[R:hold_m_out_box_max]")
        j["baryons"] = {"M0_A": m0a, "M0_B": m0b, "M0_t0": t0m, "M0_final": t1m,
                        "conservation_pass": tg("thermodynamics_baryon_mass_conservation_pass"),
                        "validation_status": vstat,
                        "eps_budget_status": ebs,
                        "eps_tot_rel_drift": g("eps_tot_rel_drift"),
                        "m_out_box_max": g("hold_m_out_box_max")}
        self.j["conservation"] = j

    # ======================================================================
    def _snapshot_scan(self):
        """One pass over the snapshots with the Omega tool's OWN two-star
        detector (tools/remnant_omega_profile.merger_state). Cached; used by
        sections 5 and 8 so the merger time and the Omega window can never
        disagree."""
        if self._snapscan is not None:
            return self._snapscan
        out = {"available": False, "reason": "", "rows": []}
        if not self.snaps:
            out["reason"] = "no snap_*.bin in the run directory"
            self._snapscan = out
            return out
        n = len(self.snaps)
        stride = 1 if n <= OMEGA_SCAN_CAP else max(1, n // OMEGA_SCAN_CAP)
        try:
            import reader
            import remnant_omega_profile as ROP
        except Exception as exc:
            out["reason"] = "cannot import the snapshot/Omega modules: %s" % exc
            self._snapscan = out
            return out
        tr = self.ledger.start(
            "remnant_omega_profile.merger_state (snapshot scan)",
            "python tools/remnant_omega_profile.py %s --tmin <t> " % self.rundir)
        rows = []
        try:
            with WriteGuard([self.scratch]):
                for i in range(0, n, stride):
                    s = reader.read_snapshot(self.snaps[i])
                    ps = ROP.pset_from_snapshot(s)
                    sep, rhalf, ratio = ROP.merger_state(ps)
                    rows.append({"i": i, "t": float(s.t), "sep_AB": sep,
                                 "r_half": rhalf, "sep_over_rhalf": ratio})
            self.ledger.done(tr, "OK")
            out.update(available=True, rows=rows, stride=stride,
                       n_scanned=len(rows), n_snapshots=n)
        except Exception as exc:
            self.ledger.done(tr, "ERROR", "%s: %s" % (type(exc).__name__, exc))
            out["reason"] = "%s: %s" % (type(exc).__name__, exc)
        self._snapscan = out
        return out

    def _post_merger_window(self, sep_factor=1.0):
        """(tmin, tmax, n_frames, reason).  The tail of frames the Omega tool's
        own detector calls post-merger; None when there is no such tail."""
        scan = self._snapshot_scan()
        if not scan["available"]:
            return None, None, 0, scan["reason"]
        rows = scan["rows"]
        bad = [k for k, r in enumerate(rows)
               if r["sep_over_rhalf"] is None or r["sep_over_rhalf"] > sep_factor]
        last_bad = bad[-1] if bad else -1
        tail = rows[last_bad + 1:]
        if not tail:
            r = rows[-1]
            return (None, None, 0,
                    "the LAST frame (t = %.4g) still shows two separated star "
                    "groups: sep_AB/r_half = %s > %.2f. The remnant has not "
                    "reached the single-object state this instrument requires."
                    % (r["t"], num(r["sep_over_rhalf"], "%.4g"), sep_factor))
        return tail[0]["t"], rows[-1]["t"], len(tail), ""

    # ======================================================================
    def sec5_merger(self):
        o, g = self.o, self.g
        o.head(5, "MERGER OUTCOME -- did they merge, and what is left")
        j = {}
        s0 = g("binary_sep_t0", g("hold_sep_t0"))
        s1 = g("binary_sep_end", g("hold_sep_end"))
        ra, rb = g("star_A_Rbar"), g("star_B_Rbar")
        contact = (ra + rb) if (isfin(ra) and isfin(rb)) else None
        o.row("separation t0 -> end",
              cpj([s0, s1], "length", ("km",), "%.5g", sep=" -> "),
              "[R:binary_sep_t0] [R:binary_sep_end]")
        o.row("contact separation Rbar_A + Rbar_B",
              cp(contact, "length", ("km",), "%.5g"), "[!] [R:star_*_Rbar]")
        # The verdict is gated on isfin(): NaN compares False against every
        # bound, and an ungated chain would have fallen through to
        # "DID NOT MERGE" -- a physics claim manufactured from a non-number.
        verdict = "NOT_EVALUABLE"
        verdict_why = ("the receipt records no usable final separation "
                       "and/or no Rbar pair to form the contact separation")
        if isfin(s1) and isfin(contact):
            verdict_why = ""
            if s1 < 0.8 * contact:
                verdict = "MERGED (final separation well inside contact)"
            elif s1 < contact:
                verdict = "IN CONTACT (final separation inside contact, but " \
                          "not deep inside)"
            elif isfin(s0) and s1 < 0.5 * s0:
                verdict = "SHRANK but did not reach contact in this window"
            else:
                verdict = "DID NOT MERGE in this window"
        o.row("merger verdict", verdict, "[!] receipt separations vs contact")
        if verdict_why:
            o.note("reason: " + verdict_why)
        o.row("sep_end / sep_t0", dl(g("binary_sep_end_over_sep"), "%.4g"),
              "[R:binary_sep_end_over_sep]")

        # merger time, from the receipt time series if present
        ts_t, ts_s = g("hold_ts_t"), g("hold_ts_sep")
        t_merge = None
        if isinstance(ts_t, list) and isinstance(ts_s, list) and contact:
            for tt, ss in zip(ts_t, ts_s):
                if isinstance(ss, (int, float)) and ss < contact:
                    t_merge = tt
                    break
            o.row("contact time (sep < Rbar_A+Rbar_B)", tms(t_merge),
                  "[R:hold_ts_t] [R:hold_ts_sep] [!] first crossing")
        else:
            o.row("contact time (sep < Rbar_A+Rbar_B)", None,
                  "[R:hold_ts_sep] absent from this receipt")
        scan = self._snapshot_scan()
        if s1 is None and scan["available"] and scan["rows"]:
            s1 = scan["rows"][-1]["sep_AB"]
            o.row("final separation (fallback)",
                  cp(s1, "length", ("km",), "%.5g"),
                  "[T:remnant_omega_profile.merger_state] star-tag COM "
                  "separation of the LAST FRAME -- a different estimator from "
                  "the receipt's binary_sep_end, used because this compact "
                  "receipt records none")
            if isfin(s1) and isfin(contact):
                verdict = ("MERGED (final separation well inside contact)"
                           if s1 < 0.8 * contact else
                           ("IN CONTACT" if s1 < contact else
                            "DID NOT MERGE in this window"))
                o.row("merger verdict (from the fallback)", verdict,
                      "[!] last-frame sep_AB vs contact")
        if scan["available"]:
            rows = scan["rows"]
            first_ok = next((r for r in rows
                             if r["sep_over_rhalf"] is not None
                             and r["sep_over_rhalf"] <= 1.0), None)
            o.row("single-object time (sep_AB <= r_half)",
                  tms(first_ok["t"]) if first_ok else
                  "never within the frames on disk",
                  "[T:remnant_omega_profile.merger_state] over %d frames "
                  "(stride %d)" % (scan["n_scanned"], scan["stride"]))
            last = rows[-1]
            o.row("last frame sep_AB / r_half",
                  "%s (ratio %s)"
                  % (cpj([last["sep_AB"], last["r_half"]], "length", ("km",),
                         "%.4g"),
                     dl(last["sep_over_rhalf"], "%.4g")),
                  "[T:remnant_omega_profile.merger_state] last frame")
            j["single_object_time"] = first_ok["t"] if first_ok else None
            j["last_frame_sep_over_rhalf"] = last["sep_over_rhalf"]
        else:
            self.skip("snapshot merger detector", scan["reason"])

        o("")
        o("  Remnant state at the end")
        o.row("central density A / B (end)",
              cpj([g("hold_rho_core_A_end"), g("hold_rho_core_B_end")],
                  "density", ("g/cm^3", "rho_nuc"), "%.5g"),
              "[R:hold_rho_core_*_end]")
        o.row("central density A / B (t0)",
              cpj([g("hold_rho_core_A_t0"), g("hold_rho_core_B_t0")],
                  "density", ("g/cm^3", "rho_nuc"), "%.5g"),
              "[R:hold_rho_core_*_t0]")
        r0, r1 = g("thermo_t0_rho_max"), g("thermo_final_rho_max")
        o.row("peak density t0 -> final",
              cpj([r0, r1], "density", ("g/cm^3", "rho_nuc"), "%.5g",
                  sep=" -> "),
              "[R:thermo_t0_rho_max] [R:thermo_final_rho_max]")
        if isfin(r0) and isfin(r1) and r0:
            o.row("   growth factor",
                  "%.3fx (dimensionless)" % (r1 / r0), "[!]")
            o.row("   final peak, energy-density face",
                  cp(r1, "density", ("MeV/fm^3",), "%.5g"),
                  "[!] rho c^2 in MeV/fm^3 (analysis/reader.P0_MEVFM3); "
                  "rho_u = %.9g g/cm^3" % RHO_U_CGS)
            o.note("rho_nuc = %.3g g/cm^3 is this repo's READABILITY "
                   "CONVENTION (analysis/reader.RHO_NUC_CGS), not a physical "
                   "constant: never quote a rho_nuc multiple to better than "
                   "~10%%." % (float(_RD.RHO_NUC_CGS) if UNITS_OK
                               else float("nan")))
        amin = g("alpha_min_run")
        if amin is None:
            amin = diag_float(self.diag_row, "alpha_min")
            asrc = "[D:alpha_min]"
        else:
            asrc = "[R:alpha_min_run]"
        thr = g("hold_collapse_alpha_threshold")
        o.row("minimum lapse over the run", dl(amin, "%.5g"), asrc)
        o.row("collapse trigger", dl(thr),
              "[R:hold_collapse_alpha_threshold]")
        if isfin(amin) and isfin(thr) and thr:
            o.row("   margin above the trigger",
                  "%.4g (dimensionless, %.1f%% above)"
                  % (amin - thr, 100.0 * (amin - thr) / thr), "[!]")
            if amin - thr < 0.06:
                o.note("NEAR MISS: less than 0.06 in lapse from the collapse "
                       "trigger. A longer window may still collapse.")
        o.row("max Lorentz factor W", dl(g("W_max_run"), "%.5g"),
              "[R:W_max_run]")
        wmax = g("W_max_run")
        if isfin(wmax) and wmax >= 1.0:
            v = math.sqrt(max(0.0, 1.0 - 1.0 / (wmax * wmax)))
            o.row("   the speed that W implies",
                  cp(v, "velocity", ("c", "km/s"), "%.5g"),
                  "[!] v = sqrt(1 - 1/W^2) from [R:W_max_run]")
        # NOT a fraction in [0, 1]: src/xcfc_main.cpp:13689-13695 states it is
        # the mass-weighted SIGNED (u - u_cold)/u_cold, so 7.97 means the
        # thermal offset is ~8x the cold internal energy and a NEGATIVE value
        # is the sub-cold pathology.  Labelling it "fraction" invited reading
        # it as a share of something.
        o.row("mass-weighted (u-u_cold)/u_cold (end)",
              dl(g("hold_uth_frac_massw_end"), "%.5g", "ratio"),
              "[R:hold_uth_frac_massw_end]")
        o.note("SIGNED thermal offset from the cold curve, mass-weighted "
               "(src/xcfc_main.cpp:13689-13695) -- not a fraction of the "
               "total energy and not bounded by 1. Negative = the sub-cold "
               "recovery pathology; positive = shock heat.")
        o.row("total thermal energy (end)",
              cp(g("hold_u_th_tot_end"), "energy", ("Msun c^2", "erg"),
                 "%.4g"),
              "[R:hold_u_th_tot_end]")
        o.row("collapse detected", num(bool(g("collapse_detected"))),
              "[R:collapse_detected]")
        o.note("The lapse trigger certifies RUNAWAY CONTRACTION. Calling it a "
               "black hole needs an apparent-horizon finder this code does "
               "not have.")
        j.update({"sep_t0": s0, "sep_end": s1, "contact": contact,
                  "verdict": verdict, "contact_time": t_merge,
                  "rho_core_A_end": g("hold_rho_core_A_end"),
                  "rho_core_B_end": g("hold_rho_core_B_end"),
                  "rho_max_final": r1, "alpha_min_run": amin,
                  "collapse_threshold": thr, "W_max_run": g("W_max_run"),
                  "uth_frac_massw_end": g("hold_uth_frac_massw_end"),
                  "collapse_detected": bool(g("collapse_detected"))})

        # -- remnant density profile (one frame, never capped)
        o("")
        o("  Azimuthal density profile of the final frame "
          "(tools/remnant_profile.py)")
        if not self.snaps:
            self.skip("remnant_profile", "no snapshots on disk",
                      "python tools/remnant_profile.py %s" % self.rundir)
        else:
            try:
                import reader
                import remnant_profile as RP
                tr, res, _ = self.call(
                    "remnant_profile.profile",
                    "python tools/remnant_profile.py %s --bin-km 0.59" % self.rundir,
                    self._remnant_profile, reader, RP)
                if res is None:
                    self.skip("remnant_profile", tr.reason,
                              "python tools/remnant_profile.py %s" % self.rundir)
                else:
                    o.row("   snapshot", res["snapshot"],
                          "[T:remnant_profile] last frame, t = %s" % tms(res["t"]))
                    o.row("   binning", "%.2f km bins (%.4g code), slab |z| < %s"
                          % (res["bin_km"], res["bin_km"] / KM_PER_CODE,
                             cp(res["slab"], "length", ("km",), "%.2f")),
                          "[!] tools/remnant_profile.py defaults")
                    rp = res["R_peak_parabolic"] if res["refined"] else None
                    o.row("   R_peak (argmax / parabolic)",
                          "%.4f code = %.3f km  /  %s"
                          % (res["R_peak_argmax"] / KM_PER_CODE,
                             res["R_peak_argmax"],
                             ("%.4f code = %.3f km" % (rp / KM_PER_CODE, rp))
                             if rp is not None else "NOT REFINED"),
                          "[T:remnant_profile.parabolic_peak] the tool bins in "
                          "km; the code column is [!] / reader.L0_KM")
                    if not res["refined"]:
                        o.note("parabolic refinement refused: " + res["why"])
                    o.row("   rho_peak / rho_centre",
                          cpj([res.get("rho_peak_code"),
                               res.get("rho_centre_code")], "density",
                              ("g/cm^3", "rho_nuc"), "%.4g"),
                          "[T:remnant_profile] azimuthal-mean density")
                    o.row("   rho_centre / rho_peak",
                          dl(res["rho_centre_over_peak"], "%.4g"),
                          "[T:remnant_profile]")
                    o.row("   particles in innermost populated bin",
                          "%d (a count)" % res["N_inner"],
                          "[T:remnant_profile]")
                    if res["N_inner"] < 20:
                        o.note("That ratio is an average over %d particles. "
                               "Do not quote it to three figures."
                               % res["N_inner"])
                    if res["rho_centre_over_peak"] < 1.0:
                        o.note("rho_centre/rho_peak < 1 means an OFF-CENTRE "
                               "density maximum (a ring/torus-like remnant at "
                               "this binning).")
                    j["remnant_profile"] = res
            except Exception as exc:
                self.skip("remnant_profile", "%s: %s" % (type(exc).__name__, exc),
                          "python tools/remnant_profile.py %s" % self.rundir)
        self.j["merger_outcome"] = j

    def _remnant_profile(self, reader, RP):
        path = self.snaps[-1]
        snap = reader.read_snapshot(path)
        bin_km, slab, rmax_km = 0.59, 1.0, 25.0
        centres, dens, count = RP.profile(snap, bin_km, slab, rmax_km)
        import numpy as np
        r_para, refined, why = RP.parabolic_peak(centres, dens)
        good = np.isfinite(dens)
        i_arg = int(np.nanargmax(dens))
        rho_peak = float(dens[i_arg])
        rho_centre = float(dens[good][0])
        return {"snapshot": os.path.basename(path), "t": float(snap.t),
                "bin_km": bin_km, "slab": slab, "rmax_km": rmax_km,
                "R_peak_argmax": float(centres[i_arg]),
                "R_peak_parabolic": r_para if refined else None,
                "refined": bool(refined), "why": why,
                "rho_peak_code": rho_peak, "rho_centre_code": rho_centre,
                "rho_centre_over_peak": rho_centre / rho_peak if rho_peak else None,
                "N_inner": int(count[good][0]),
                "N_inside_R_peak": int(count[:i_arg + 1].sum())}

    # ======================================================================
    def sec6_ejecta(self):
        o, g = self.o, self.g
        o.head(6, "EJECTA -- unbound rest mass, by species and by origin star")
        j = {}
        o("  Criterion: eps > 1 + 1e-3, the EVOLVER'S OWN Killing-energy test")
        o("  (ESC_MARGIN hysteresis, src/xcfc_evolve.cpp; "
          "analysis/reader.EPS_UNBOUND).")
        o("")
        # -- analysis/ejecta.py applicability, stated rather than assumed
        o.row("analysis/ejecta.py", "NOT_APPLICABLE on this route",
              "[!] tested, see below")
        o.note("analysis/ejecta.py implements the NEWTONIAN pseudo-potential "
               "budget (E = v^2/2 + Phi_bh + Phi_self) and reads M_fluid / "
               "N_alive / M_BH from diag.csv. The XCFC diag.csv has none of "
               "those columns and carries status STRINGS that its numeric "
               "reader refuses ('could not convert string OK to float64'). "
               "Its criterion is also not a worse estimate of the same thing "
               "on this route: w^i is a coordinate velocity, there is no "
               "lapse in E, and u is already inside eps. The GR-native "
               "instrument is tools/gr_ejecta.py, used below.")

        if not self.snaps:
            self.skip("gr_ejecta", "no snap_*.bin in the run directory",
                      "python tools/gr_ejecta.py --run %s --out ejecta.json"
                      % self.rundir)
            self.j["ejecta"] = {"status": "SKIPPED", "reason": "no snapshots"}
            return
        try:
            import gr_ejecta as GE
        except Exception as exc:
            self.skip("gr_ejecta", "cannot import tools/gr_ejecta.py: %s" % exc,
                      "python tools/gr_ejecta.py --run %s --out ejecta.json"
                      % self.rundir)
            self.j["ejecta"] = {"status": "ERROR", "reason": str(exc)}
            return

        # last frame + a plateau scan over the last quarter (4 frames, cheap)
        idx = [len(self.snaps) - 1]
        if len(self.snaps) >= 8:
            lo = int(0.5 * len(self.snaps))
            step = max(1, (len(self.snaps) - 1 - lo) // 3)
            idx = sorted(set(list(range(lo, len(self.snaps), step))
                             + [len(self.snaps) - 1]))[-4:]
        tr, frames, _ = self.call(
            "gr_ejecta.frame_report",
            "python tools/gr_ejecta.py --run %s --out ejecta.json" % self.rundir,
            lambda: [GE.frame_report(self.snaps[i], 0.0) for i in idx])
        if frames is None:
            self.skip("gr_ejecta", tr.reason,
                      "python tools/gr_ejecta.py --run %s --out ejecta.json"
                      % self.rundir)
            self.j["ejecta"] = {"status": tr.status, "reason": tr.reason}
            return

        fin = frames[-1]
        o.row("final frame", "%s at t = %s" % (fin["snapshot"], tms(fin["t"])),
              "[T:gr_ejecta.frame_report]")
        o.row("particles N", "%s (a count)" % fin["N"], "[T:gr_ejecta]")
        o.row("total rest mass in the box",
              cp(fin["M_total"], "mass", ("Msun", "g"), "%.8g"),
              "[T:gr_ejecta:M_total]")
        o.row("eps range over the frame",
              "[%s, %s] (dimensionless: eps is -u_t, the Killing energy per "
              "unit rest mass)" % (num(fin["eps_min"], "%.5g"),
                                   num(fin["eps_max"], "%.5g")),
              "[X:snap_*.eps sidecar]")
        o.row("UNBOUND rest mass",
              cp(fin["M_unbound"], "mass", ("Msun", "g"), "%.6g"),
              "[T:gr_ejecta:M_unbound] eps > 1+1e-3, ungated in radius")
        o.row("UNBOUND particle count",
              "%s (a count)" % fin["n_unbound"], "[T:gr_ejecta]")
        m_part = fin["M_total"] / fin["N"] if fin["N"] else None
        o.row("particle mass (mass resolution)",
              cp(m_part, "mass", ("Msun", "g"), "%.4g"), "[!] M_total / N")
        if fin["M_total"]:
            o.row("unbound fraction of the box",
                  pct(fin["M_unbound"] / fin["M_total"]), "[!]")

        # -- species split
        o("")
        o("  Species split (particle material tag)")
        eos_a = str(g("star_A_eos") or g("cold_eos") or "")
        eos_b = str(g("star_B_eos") or g("cold_eos") or "")

        def family(e):
            f = e.split(":", 1)[0]
            return {"strange": "QUARK (self-bound strange matter)",
                    "pp": "HADRONIC (nuclear, piecewise polytrope)",
                    "poly": "polytropic"}.get(f, e or "unknown")

        spec = fin.get("M_unbound_by_spec")
        if spec is None:
            o.row("   by species", "NOT_EVALUABLE",
                  "[!] the snapshot carries no `spec` array")
            o.note("This is a homogeneous-EOS run written with an empty "
                   "species array (binary_species_semantics = %s), so every "
                   "particle is the single material %s. The unbound mass "
                   "above is entirely that species."
                   % (g("binary_species_semantics", "not recorded"),
                      family(eos_a)))
            j["species_split"] = {"status": "single_species",
                                  "species": family(eos_a)}
        else:
            for k, e in ((0, eos_a), (1, eos_b)):
                o.row("   spec tag %d = %s" % (k, family(e)),
                      cp(spec[k], "mass", ("Msun", "g"), "%.6g"),
                      "[T:gr_ejecta:M_unbound_by_spec[%d]]" % k)
            j["species_split"] = {"spec_0_eos": eos_a, "spec_1_eos": eos_b,
                                  "M_unbound_by_spec": spec}
            if not g("combustion_selected"):
                o.note("Combustion was OFF, so a particle's spec tag is its "
                       "BIRTH material: this split is 'which star's matter "
                       "became unbound', in the frozen-composition "
                       "approximation, not a burning product inventory.")
        by_orig = fin.get("M_unbound_by_origin")
        if by_orig is not None:
            o("")
            o("  Origin-star split (birth tag, independent of material)")
            for k, w in ((0, "A"), (1, "B")):
                o.row("   from star %s" % w,
                      cp(by_orig[k], "mass", ("Msun", "g"), "%.6g"),
                      "[T:gr_ejecta:M_unbound_by_origin[%d]]" % k)
            o.row("   partition closure residual",
                  cp(fin.get("origin_closure_resid"), "mass", ("Msun", "g"),
                     "%.3g"),
                  "[T:gr_ejecta:origin_closure_resid]")
            j["origin_split"] = by_orig

        # -- resolution caveat, always printed
        o("")
        n_ej = fin["n_unbound"]
        if n_ej == 0:
            o.note("RESOLUTION: zero particles are unbound. The measurable "
                   "floor is one particle = %s Msun; this run cannot "
                   "distinguish 'no ejecta' from 'ejecta below %s Msun'."
                   % (num(m_part, "%.3g"), num(m_part, "%.3g")))
        elif n_ej < SMALL_EJECTA_N:
            o.note("RESOLUTION CAVEAT: the ejecta is %d particle(s). It is an "
                   "INTEGER number of equal-mass parcels, so its resolution "
                   "is one particle = %s Msun and its counting error is "
                   "~1/sqrt(%d) = %.0f%%. Do not quote this mass to more than "
                   "one significant figure."
                   % (n_ej, num(m_part, "%.3g"), n_ej, 100.0 / math.sqrt(n_ej)))
        else:
            o.note("RESOLUTION: %d particles, counting error ~1/sqrt(N) = "
                   "%.1f%%; mass resolution one particle = %s Msun."
                   % (n_ej, 100.0 / math.sqrt(n_ej), num(m_part, "%.3g")))

        # -- plateau
        if len(frames) >= 2:
            o("")
            o("  Plateau check (is the unbound mass still growing?)")
            o("    %-14s %-12s %-16s %-14s %s"
              % ("t [code]", "t [ms]", "M_unbound [Msun]", "M_unbound [g]",
                 "n_unbound [count]"))
            for f in frames:
                o("    %-14.5g %-12.4f %-16.6g %-14.4g %d"
                  % (f["t"], f["t"] * T0_MS, f["M_unbound"],
                     f["M_unbound"] * (float(_RD.MSUN_G) if UNITS_OK
                                       else float("nan")),
                     f["n_unbound"]))
            first, last = frames[0], frames[-1]
            if last["M_unbound"] > 0:
                growth = (last["M_unbound"] - first["M_unbound"]) / last["M_unbound"]
                o.row("   relative growth over the scan", pct(growth),
                      "[!] dimensionless ratio, shown as %")
                o.note("Converged to 5%%: %s. Unbound mass keeps creeping up "
                       "while the bound tail is still being accreted, so a "
                       "run stopped before this saturates reports an ejecta "
                       "that is TOO LOW."
                       % ("yes" if abs(growth) < 0.05 else "NO"))
                j["plateau_rel_growth"] = growth
            j["plateau_frames"] = frames

        # -- the escaper/undercount caveats that travel with the number
        o("")
        mob = g("hold_m_out_box_max")
        esc_sel = g("hold_escaper_removal_selected")
        o.note("UNDERCOUNT: this is the unbound mass STILL IN THE BOX. "
               + ("Escaper removal was ARMED on this run "
                  "(hold_escaper_removal_selected): removed particles are "
                  "booked in the hold_escaper_* ledgers (M0_removed/outflow) "
                  "and are NOT in this sum -- "
                  if esc_sel else
                  "Escaper removal was not armed on this run (the binary "
                  "route admits it since 2026-08-19), so the sum is "
                  "complete -- ")
               + "but %s, and anything past the grid is outside every "
               "number here."
               % ("hold_m_out_box_max = %s of matter left the metric grid"
                  % cp(mob, "mass", ("Msun", "g"), "%.4g") if isfin(mob) else
                  "this receipt does not record hold_m_out_box_max, so how "
                  "much matter left the metric grid is UNKNOWN here"))
        o.note("INTERIOR CAVEAT: eps is a boundness statement only on the "
               "nearly stationary EXTERIOR. Entries inside the remnant are "
               "not. This report uses the UNGATED threshold (rmin = 0); for "
               "the radius-gated number run "
               "`python tools/gr_ejecta.py --run %s --rmin <r> --out e.json`."
               % self.rundir)
        j["final_frame"] = fin
        self.j["ejecta"] = j

    # ======================================================================
    def sec7_gw(self):
        o, g = self.o, self.g
        o.head(7, "GRAVITATIONAL WAVES -- extraction and reaction, "
                  "as INDEPENDENT estimators")
        j = {}
        o.note("gw_extraction_and_reaction_ledgers_independent = %s. "
               "Extraction is a passive far-zone quadrupole estimate; "
               "reaction is an applied matter sink. COMPARE them; NEVER add "
               "them as two losses."
               % num(g("gw_extraction_and_reaction_ledgers_independent")),
               indent=2)

        # ---------------- extraction ----------------
        o("")
        o("  (a) EXTRACTION -- tools/xcfc_gw_flux.py")
        gwcsv = os.path.join(self.rundir, "gw.csv")
        cmd = ("python tools/xcfc_gw_flux.py %s --receipt %s"
               % (gwcsv, self.rpath))
        if g("gw_extraction_model", "off") in ("off", None):
            self.skip("GW extraction", "gw_extraction_model = off: this run "
                      "wrote no quadrupole stream", cmd)
        elif not os.path.exists(gwcsv):
            self.skip("GW extraction", "gw_extraction_model = %s but there is "
                      "no gw.csv in the run directory"
                      % g("gw_extraction_model"), cmd)
        else:
            nrows = max(0, sum(1 for _ in open(gwcsv, "r", errors="replace")) - 1)
            if self.opts.fast:
                self.skip("GW extraction", "--fast: the flux tool differentiates "
                          "the stream three times (measured 12.7 s for 1983 "
                          "rows; this stream has %d)" % nrows, cmd, "--full")
            elif nrows > GW_ROW_CAP and not self.opts.full:
                self.skip("GW extraction", "gw.csv has %d rows, above the "
                          "default cap of %d (cost scales with rows x window; "
                          "measured 12.7 s at 1983 rows)" % (nrows, GW_ROW_CAP),
                          cmd, "--full")
            else:
                j["extraction"] = self._gw_extraction(gwcsv, nrows, cmd)

        # ---------------- plots ----------------
        o("")
        o("  (a2) PLOTS -- tools/xcfc_gw_plot.py (the ONE thing this report "
          "writes)")
        j["plots"] = self._gw_plots(j.get("extraction") or {})

        # ---------------- reaction ----------------
        o("")
        o("  (b) REACTION -- the applied matter sink (receipt + gw_rr_bt.csv)")
        model = g("gw_reaction_model", "off")
        o.row("   reaction model", model, "[R:gw_reaction_model]")
        if model in ("off", None) and not g("hold_rr_bt"):
            if self.has("hold_diag_brake_jdot"):
                o.note("No RADIATION-reaction operator was selected. This run "
                       "is nevertheless NOT sink-free: the DIAGNOSTIC BRAKE "
                       "in (c) below applied a prescribed torque, which is a "
                       "deliberate J/E sink and is why section 4's dJ is "
                       "large. It is a parameter-study sink and must never be "
                       "scored as radiated GW.")
            else:
                o.note("No reaction operator was selected: there is NO "
                       "physical J/E sink in this run, and every J/ADM change "
                       "reported in section 4 is numerical.")
            j["reaction"] = {"model": "off",
                             "diagnostic_brake_supplies_the_sink":
                                 self.has("hold_diag_brake_jdot")}
        else:
            j["reaction"] = self._gw_reaction()

        # ---------------- diagnostic brake ----------------
        o("")
        o("  (c) DIAGNOSTIC BRAKE ledger")
        if not self.has("hold_diag_brake_jdot"):
            self.skip("diagnostic brake ledger",
                      "the brake was not armed (no hold_diag_brake_jdot key)")
        else:
            o.row("   prescribed jdot",
                  cp(g("hold_diag_brake_jdot"), "torque", ("g cm^2/s^2",),
                     "%.6g", code_unit="code (Msun^2 / code time)"),
                  "[R:hold_diag_brake_jdot]")
            o.row("   window",
                  cpj([g("hold_diag_brake_first_time"),
                       g("hold_diag_brake_last_time")], "time", ("ms",),
                      "%.6g", sep=" .. "),
                  "[R:hold_diag_brake_first_time/last_time]")
            o.row("   applied dJz",
                  cp(g("hold_diag_brake_dJz"), "angular_momentum",
                     ("g cm^2/s",), "%.6g", code_unit="code (Msun^2 G/c)"),
                  "[R:hold_diag_brake_dJz]")
            o.row("   applied dJz / J0", pct(g("hold_diag_brake_dJz_over_J0")),
                  "[R:hold_diag_brake_dJz_over_J0] dimensionless, shown as %")
            o.row("   applied dEps",
                  cp(g("hold_diag_brake_dEps"), "energy",
                     ("Msun c^2", "erg"), "%.6g"),
                  "[R:hold_diag_brake_dEps]")
            o.row("   steps applied",
                  num(g("hold_diag_brake_steps"), unit="(a count)"),
                  "[R:hold_diag_brake_steps]")
            o.row("   net-impulse residual (max)",
                  dl(g("hold_diag_brake_net_impulse_rel_max"), "%.3g"),
                  "[R:hold_diag_brake_net_impulse_rel_max]")
            o.row("   prescription defect (max)",
                  dl(g("hold_diag_brake_prescription_defect_rel_max"), "%.3g"),
                  "[R:hold_diag_brake_prescription_defect_rel_max]")
            o.row("   work defect (max)",
                  dl(g("hold_diag_brake_work_defect_rel_max"), "%.3g"),
                  "[R:hold_diag_brake_work_defect_rel_max]")
            o.note("SEMANTICS: %s" % g("hold_diag_brake_semantics", "not recorded"))
            j["brake"] = {"jdot": g("hold_diag_brake_jdot"),
                          "start": g("hold_diag_brake_start"),
                          "dJz": g("hold_diag_brake_dJz"),
                          "dJz_over_J0": g("hold_diag_brake_dJz_over_J0"),
                          "dEps": g("hold_diag_brake_dEps"),
                          "steps": g("hold_diag_brake_steps")}
        self.j["gravitational_waves"] = j

    def _gw_extraction(self, gwcsv, nrows, cmd):
        o = self.o
        try:
            import xcfc_gw_flux as GF
            from pathlib import Path
        except Exception as exc:
            self.skip("GW extraction", "cannot import tools/xcfc_gw_flux.py: %s"
                      % exc, cmd)
            return {"status": "ERROR", "reason": str(exc)}
        win, deg = 21, 7
        tr, res, _ = self.call(
            "xcfc_gw_flux.analyse", cmd, GF.analyse, Path(gwcsv), win, deg,
            receipt=Path(self.rpath) if self.rpath else None)
        if res is None:
            self.skip("GW extraction", tr.reason, cmd)
            return {"status": tr.status, "reason": tr.reason}
        rep, arrays = res
        self._flux_res = (rep, arrays, win, deg)   # reused by _gw_plots
        o.row("   window / degree", "%d samples / degree %d (both counts)"
              % (win, deg),
              "[!] tool defaults; QUOTE THESE beside any flux")
        o.row("   samples / primary interval",
              "%d rows, t = %s"
              % (rep["samples"],
                 cpj([rep["t_primary_start"], rep["t_primary_end"]], "time",
                     ("ms",), "%.5g", sep=" .. ")),
              "[T:xcfc_gw_flux]")
        o.row("   coordinate frame", rep["coordinate_frame"]["name"],
              "[T:xcfc_gw_flux:coordinate_frame]")
        o.row("   E_GW radiated (primary interval)",
              cp(rep["E_GW_out_primary"], "energy", ("Msun c^2", "erg"),
                 "%.6g"),
              "[T:xcfc_gw_flux:E_GW_out_primary]")
        o.row("      one-sided edge control",
              cp(rep["E_GW_out_one_sided_edge_control"], "energy",
                 ("Msun c^2", "erg"), "%.4g"),
              "[T:xcfc_gw_flux] edge-extrapolated control, not the answer")
        jz = rep["J_GW_out_primary_xyz"]
        o.row("   Jz_GW radiated (primary interval)",
              cp(jz[2], "angular_momentum", ("g cm^2/s",), "%.6g",
                 code_unit="code (Msun^2 G/c)"),
              "[T:xcfc_gw_flux:J_GW_out_primary_xyz[2]]")
        o.row("      Jx / Jy (should be ~0)",
              cpj([jz[0], jz[1]], "angular_momentum", ("g cm^2/s",), "%.2e",
                  code_unit="code (Msun^2 G/c)"),
              "[T:xcfc_gw_flux]")
        o.row("   differentiator control spread",
              "E %s / Jz %s (full span over |median|, both dimensionless)"
              % (num(rep["E_control_spread"].get("full_span_over_abs_median"),
                     "%.3g"),
                 num(rep["Jz_control_spread"].get("full_span_over_abs_median"),
                     "%.3g")),
              "[T:xcfc_gw_flux:*_control_spread]")
        o.note("That spread is the ANALYSIS uncertainty of taking three time "
               "derivatives: a family of window/degree controls, not a "
               "physical error bar. A spread of order 1 means the flux is "
               "differentiator-limited at this cadence.")
        o.row("   estimated GW angular frequency",
              cp(rep["estimated_gw_angular_frequency"], "ang_frequency",
                 ("kHz",), "%.5g", code_unit="code rad/time"),
              "[T:xcfc_gw_flux] the kHz face is CYCLES/s (omega / 2 pi), "
              "reader.omega_to_khz")
        gwp = rep["estimated_gw_period"]
        o.row("   estimated GW period",
              tms(gwp) if gwp else None, "[T:xcfc_gw_flux]")
        if isfin(gwp) and gwp:
            o.row("      = GW cycle frequency",
                  cp(1.0 / gwp, "frequency", ("kHz",), "%.5g"),
                  "[!] 1 / [T:xcfc_gw_flux:estimated_gw_period], cycles/s")
        o.row("   fit window / GW period",
              dl(rep["fit_window_duration_over_gw_period"], "%.4g"),
              "[T:xcfc_gw_flux] must stay well below 1")
        o.row("   fit residual (relative, max)",
              dl(rep["fit_residual_relative_max"], "%.3g"),
              "[T:xcfc_gw_flux]")
        o.row("   quadrupole trace / |Q| (max)",
              dl(rep["quadrupole_trace_rel_max"], "%.3g"),
              "[T:xcfc_gw_flux] STF integrity floor")

        # strain
        strain = {}
        try:
            hp, hc = GF.strain_tt(arrays["q2"], los="z")
            import numpy as np
            amp = np.hypot(hp, hc)
            # The strain is built from the SAME twice-differentiated series
            # the source-discontinuity guard protects, so a contaminated
            # window produces a spurious amplitude peak.  Mask those rows
            # before taking the maximum (2026-08-19: in one merger test the raw peak
            # landed at t = 390.06, inside the excluded interval).
            tt = np.asarray(arrays["t"], dtype=float)
            guard = rep.get("source_discontinuity_guard") or {}
            valid = (guard.get("valid_time_intervals")
                     or guard.get("integrated_time_intervals") or [])
            keep = np.zeros(tt.shape, dtype=bool)
            for iv in valid:
                try:
                    lo, hi = float(iv[0]), float(iv[1])
                except (TypeError, ValueError, IndexError):
                    continue
                keep |= (tt >= lo) & (tt <= hi)
            if keep.any() and not keep.all():
                search = np.where(keep, amp, -np.inf)
                o.note("strain peak searched ONLY inside the flux tool's "
                       "valid interval(s) (%d of %d samples kept): both the "
                       "one-sided edge rows and any guard-excluded window "
                       "are differentiation artifacts, not waves. The raw "
                       "unmasked maximum here is %.6g at t = %.5g."
                       % (int(keep.sum()), int(keep.size),
                          float(amp[int(np.argmax(amp))]),
                          float(tt[int(np.argmax(amp))])))
            else:
                search = amp
            i = int(np.argmax(search))
            rh = float(amp[i])
            # reader.strain_at() REQUIRES a distance: h without one is not a
            # number.  It is also the only conversion here that is not a pure
            # code-unit factor, which is why the distance is printed.
            h100 = (float(_RD.strain_at(rh, mpc=STRAIN_MPC)) if UNITS_OK
                    else float("nan"))
            o.row("   peak |r h| (line of sight z)",
                  cp(rh, "length", ("km",), "%.6g",
                     code_unit="code (r h in Msun of length)"),
                  "[T:xcfc_gw_flux.strain_tt] at t = %s"
                  % tms(float(arrays["t"][i])))
            o.row("      strain h at %g Mpc" % STRAIN_MPC,
                  "%.3e (DIMENSIONLESS strain)" % h100,
                  "[!] reader.strain_at(r h, mpc=%g) = r h * L0_CM / D"
                  % STRAIN_MPC)
            o.note("r*h is a distance-scaled amplitude in code LENGTH (1 code "
                   "length = 1 Msun = %.7g km); h is dimensionless only once a "
                   "distance is named, and %g Mpc is this report's stated "
                   "choice. It is a LEADING-ORDER quadrupole amplitude on the "
                   "z axis, not a detector-ready waveform."
                   % (KM_PER_CODE, STRAIN_MPC))
            strain = {"peak_r_h_code": rh,
                      "peak_r_h_km": rh * KM_PER_CODE,
                      "t_peak": float(arrays["t"][i]),
                      "t_peak_ms": float(arrays["t"][i]) * T0_MS,
                      "strain_distance_Mpc": STRAIN_MPC,
                      "h_at_100Mpc": h100}
        except Exception as exc:
            o.note("strain: NOT_EVALUABLE (%s: %s)" % (type(exc).__name__, exc))

        # receipt checks
        rc = rep.get("receipt_consistency") or {}
        checks = rc.get("checks") or {}
        npass = sum(1 for v in checks.values() if v)
        o("")
        o.row("   receipt consistency checks",
              "%d / %d PASS (overall %s)"
              % (npass, len(checks), "PASS" if rc.get("pass") else "FAIL"),
              "[T:xcfc_gw_flux:receipt_consistency]")
        for f in (rc.get("failures") or []):
            o.note("FAILED CHECK: %s" % f)
        cert = rep.get("certification") or {}
        o.row("   J status", cert.get("J_status"),
              "[T:xcfc_gw_flux:certification.J_status]")
        if cert.get("J_not_evaluable_reason"):
            o.note("J: " + cert["J_not_evaluable_reason"])
        o.row("   ADM status", cert.get("ADM_status"),
              "[T:xcfc_gw_flux:certification.ADM_status]")
        if cert.get("ADM_not_evaluable_reason"):
            o.note("ADM: " + cert["ADM_not_evaluable_reason"])
        o.row("   independent pi/2 phase windows",
              (cert.get("sliding_phase_windows") or {}).get(
                  "independent_nonoverlapping_windows"),
              "[T:xcfc_gw_flux:certification]")
        o.row("   campaign certified", num(rep.get("campaign_certified")),
              "[T:xcfc_gw_flux:campaign_certified]")
        o.note(rep.get("campaign_certification_reason", ""))
        o.row("   extraction balance eligible",
              num(self.g("gw_extraction_balance_eligible")),
              "[R:gw_extraction_balance_eligible]")
        if self.g("gw_extraction_balance_eligible") is False:
            o.note("reason: %s"
                   % self.g("gw_extraction_balance_eligibility_reason",
                            "not recorded"))
        # ---- QUOTABILITY SCREEN.  An extraction number that cannot fail is
        # decoration.  Two pre-registered rules, both able to reject:
        #   (1) energy budget: a slow-motion quadrupole estimate that exceeds
        #       10% of the system's t=0 ADM mass-energy is not a measurement of
        #       this system -- an NS-NS merger radiates ~1e-2 Msun c^2;
        #   (2) differentiator spread: the window/degree control family must
        #       agree to better than 50% of the median, or the third derivative
        #       is not resolved at this cadence.
        o("")
        madm = self.g("t0_M_adm_falloff", self.g("t0_M_adm_falloff_sphavg"))
        e_gw = rep["E_GW_out_primary"]
        espread = rep["E_control_spread"].get("full_span_over_abs_median")
        fails, ran, unavailable = [], [], []
        ratio_e = None
        # e_gw is None when the flux tool's source-discontinuity guard
        # ruled the integral NOT_EVALUABLE (added to xcfc_gw_flux.py
        # 2026-08-19).  A missing measurement must skip the screen, not
        # crash it and not manufacture a verdict.
        if not isinstance(e_gw, (int, float)):
            unavailable.append(
                "energy budget: the flux tool reports no primary E_GW "
                "(source-discontinuity guard NOT_EVALUABLE, or the key is "
                "absent) -- no budget verdict is made")
        elif isinstance(madm, (int, float)) and madm:
            ran.append("energy budget")
            ratio_e = e_gw / madm
            o.row("   M_ADM at t0", cp(madm, "mass", ("Msun", "g"), "%.6g"),
                  "[R:t0_M_adm_falloff]")
            o.row("   E_GW / M_ADM(t0)", dl(ratio_e, "%.4g"),
                  "[!] [T:xcfc_gw_flux] / [R:t0_M_adm_falloff]")
            if abs(ratio_e) > 0.10:
                fails.append("E_GW is %.3g x the system's t=0 ADM mass-energy "
                             "(rule: <= 0.10)" % ratio_e)
        else:
            unavailable.append("energy budget (no t0_M_adm_falloff in this "
                               "receipt)")
            o.row("   E_GW / M_ADM(t0)", None,
                  "[R:t0_M_adm_falloff] absent -- the budget rule cannot run")
        if isinstance(espread, (int, float)):
            ran.append("differentiator spread")
            if espread > 0.5:
                fails.append("the differentiator control family spans %.3g of "
                             "the median (rule: <= 0.5), so the third "
                             "derivative is not resolved at this cadence"
                             % espread)
        else:
            unavailable.append("differentiator spread")
        ran.append("closed-source")
        if self.rec.get("stop_reason") == "mass_left_grid":
            fails.append("the run stopped on `mass_left_grid`, so the "
                         "constraint-source quadrupole is NOT the moment of a "
                         "closed system over the whole primary interval")
        if fails:
            verdict = "NOT QUOTABLE -- %d of %d screen(s) failed" % (
                len(fails), len(ran))
        elif unavailable:
            verdict = ("QUOTABLE on the %d screen(s) that could run; %d could "
                       "NOT run" % (len(ran), len(unavailable)))
        else:
            verdict = "QUOTABLE (all %d screens pass)" % len(ran)
        o.row("   EXTRACTION QUOTABILITY", verdict,
              "[!] pre-registered screens, see below")
        for f in fails:
            o.note("FAILED: " + f)
        for u in unavailable:
            o.note("COULD NOT RUN: %s -- absence of a screen is not a pass." % u)
        if fails:
            o.note("The E_GW/Jz_GW numbers above are printed for the record "
                   "and MUST NOT be quoted as this run's radiated energy. "
                   "Re-run the flux tool with a wider --window / lower "
                   "--degree, or on a run whose matter stayed on the grid.")
        comp = rep.get("applied_reaction_comparison") or {}
        if comp:
            o("")
            o("   Extraction vs applied reaction (a COMPARISON, never a sum)")
            o.row("      flux Jz / applied Jz sink",
                  dl(comp.get("flux_over_primary_interval_applied_canonical_Jz_source"),
                     "%.5g"),
                  "[T:xcfc_gw_flux:applied_reaction_comparison]")
            o.row("      flux E / applied eps work",
                  dl(comp.get("flux_over_applied_canonical_eps_work_control"),
                     "%.5g"),
                  "[T:xcfc_gw_flux] canonical_eps_work_is_adm_flux = false")
            if comp.get("fade_note"):
                o.note("FADE: " + comp["fade_note"])
        return {"status": "OK", "window": win, "degree": deg,
                "quotable": not fails, "quotability_failures": fails,
                "quotability_screens_run": ran,
                "quotability_screens_unavailable": unavailable,
                "E_GW_over_M_ADM_t0": ratio_e,
                "E_control_full_span_over_abs_median": espread,
                "E_GW_out_primary": rep["E_GW_out_primary"],
                "J_GW_out_primary_xyz": jz,
                "t_primary": [rep["t_primary_start"], rep["t_primary_end"]],
                "gw_period": gwp, "strain": strain,
                "receipt_checks_pass": npass, "receipt_checks_total": len(checks),
                "certification": {k: cert.get(k) for k in
                                  ("J_status", "ADM_status", "campaign_certified")},
                "applied_reaction_comparison": comp}

    # ----------------------------------------------------------------- plots
    #  THE ONE PLACE THIS REPORT WRITES.  tools/xcfc_gw_plot.py draws two PNGs
    #  and, by default, a gw_plot.json sidecar.  Only the two PNG names are
    #  whitelisted in the write guard; the sidecar is redirected to scratch
    #  with --metadata-out, so a run directory can gain those two files and
    #  nothing else.  --no-plots restores the strict read-only contract.
    # -------------------------------------------------------------------------
    def _flux_pair_for_plots(self):
        """(flux_csv, report_json, report_dict, provenance) or (None,...,why).

        The plot tool needs a MATCHED gw_flux.csv / gw_flux.json pair: it
        re-integrates the CSV and refuses if the report's samples, time bounds
        and primary integrals do not reproduce.  Two sources, in order:
          1. a pair already in the run directory (written together by
             tools/xcfc_gw_flux.py), under either of its two spellings;
          2. this invocation's own analyse() result, written to SCRATCH.
        Never a mix of the two -- a stale csv against a fresh report is
        exactly what that tool's validator exists to catch.
        """
        for csv_name, json_name in (("gw_flux.csv", "gw_flux.json"),
                                    ("gw.flux.csv", "gw.flux.json")):
            c = os.path.join(self.rundir, csv_name)
            r = os.path.join(self.rundir, json_name)
            if os.path.exists(c) and os.path.exists(r):
                rep = load_json(r)
                if isinstance(rep, dict):
                    return c, r, rep, ("[X:%s]+[X:%s] already in the run "
                                       "directory" % (csv_name, json_name))
        res = getattr(self, "_flux_res", None)
        if res is None:
            return None, None, None, (
                "no gw_flux.csv/gw_flux.json pair in the run directory and "
                "the flux analysis did not run in this invocation (--fast, "
                "the row cap, or a refusal above), so there is nothing "
                "self-consistent to plot")
        rep, arrays, win, deg = res
        try:
            import xcfc_gw_flux as GF
            from pathlib import Path
            c = os.path.join(self.scratch, "gw_flux_%s.csv" % self.tag)
            r = os.path.join(self.scratch, "gw_flux_%s.json" % self.tag)
            GF._write_flux_csv(Path(c), arrays)
            with open(r, "w", encoding="utf-8") as fh:
                json.dump(rep, fh, default=lambda v: float(v)
                          if hasattr(v, "__float__") else str(v))
        except Exception as exc:                 # noqa: BLE001 -- deliberate
            return None, None, None, (
                "could not stage a flux csv/json pair in scratch: %s: %s"
                % (type(exc).__name__, exc))
        return c, r, rep, ("[T:xcfc_gw_flux] window %d / degree %d, written "
                           "to SCRATCH by this invocation (the run directory "
                           "holds no matched pair)" % (win, deg))

    def _stage_plot_report(self, XP, csvp, repp, rep):
        """(report path to hand the plot tool, note, error).

        tools/xcfc_gw_plot.py re-integrates the flux CSV and REFUSES unless
        the report's E_GW/Jz over the primary interval reproduce -- a
        stale-input check, and a good one.  But when the source-discontinuity
        guard fires, the flux tool's E_GW_out_primary is deliberately NOT that
        plain integral: it is the sum over the source-CONTINUOUS sub-intervals
        only.  The two disagree by construction, and the run whose waveform
        one most wants to look at is exactly the contaminated one.

        So: when (and only when) they disagree, a COPY of the report is
        written to scratch with those two fields replaced by the plain
        trapezoid the plot tool is about to draw, and the difference is
        printed.  The run directory's own report is never modified, and the
        guarded number stays the one the report quotes as E_GW.
        """
        try:
            from pathlib import Path
            data = XP.read_flux_csv(Path(csvp))
            ps, pe = XP.validate_report_against_flux(rep, data["t"],
                                                     Path(repp))
        except Exception as exc:                 # noqa: BLE001 -- deliberate
            return None, None, "%s: %s" % (type(exc).__name__, exc)
        mask = (data["t"] >= ps) & (data["t"] <= pe)
        e_plain = float(XP.cumulative_trapezoid(
            data["t"][mask], data["F_E_out"][mask])[-1])
        j_plain = float(XP.cumulative_trapezoid(
            data["t"][mask], data["F_Jz_out"][mask])[-1])
        e_rep = rep.get("E_GW_out_primary")
        j_rep = (rep.get("J_GW_out_primary_xyz") or [None, None, None])[2]
        same = (isinstance(e_rep, (int, float))
                and isinstance(j_rep, (int, float))
                and math.isclose(e_plain, e_rep, rel_tol=1e-9, abs_tol=1e-13)
                and math.isclose(j_plain, j_rep, rel_tol=1e-9, abs_tol=1e-13))
        if same:
            return repp, None, None
        out = os.path.join(self.scratch, "gw_plot_report_%s.json" % self.tag)
        patched = dict(rep)
        patched["E_GW_out_primary"] = e_plain
        xyz = list(rep.get("J_GW_out_primary_xyz") or [0.0, 0.0, 0.0])
        while len(xyz) < 3:
            xyz.append(0.0)
        xyz[2] = j_plain
        patched["J_GW_out_primary_xyz"] = xyz
        patched["run_report_note"] = (
            "COPY staged by tools/run_report.py for plotting only: "
            "E_GW_out_primary and J_GW_out_primary_xyz[2] were replaced by "
            "the PLAIN trapezoid over the primary interval, because the "
            "source-discontinuity guard makes the original a sum over "
            "source-continuous sub-intervals that no plain re-integration of "
            "the CSV can reproduce. The run directory's report is unmodified.")
        try:
            with open(out, "w", encoding="utf-8") as fh:
                json.dump(patched, fh, default=lambda v: float(v)
                          if hasattr(v, "__float__") else str(v))
        except OSError as exc:
            return None, None, "could not stage the plot report: %s" % exc
        note = ("the plotted cumulative curves are the PLAIN integral over "
                "the primary interval (E = %s, Jz = %s), which INCLUDES the "
                "guard-excluded rows; the flux tool's guarded numbers -- the "
                "ones quoted as E_GW above -- are E = %s, Jz = %s. The two "
                "differ because the guard drops intervals, not because the "
                "arithmetic disagrees."
                % (num(e_plain, "%.6g"), num(j_plain, "%.6g"),
                   num(e_rep, "%.6g"), num(j_rep, "%.6g")))
        return out, note, None

    def _gw_plots(self, extraction):
        o = self.o
        prof = os.path.join(self.rundir, PLOT_WHITELIST[0])
        spec = os.path.join(self.rundir, PLOT_WHITELIST[1])
        meta = os.path.join(self.scratch, "gw_plot_%s.json" % self.tag)
        base_cmd = ("python tools/xcfc_gw_plot.py --run %s --profile-out %s "
                    "--spectrogram-out %s --metadata-out %s"
                    % (self.rundir, prof, spec, meta))
        o.row("   plot targets (run directory)",
              "%s , %s" % (PLOT_WHITELIST[0], PLOT_WHITELIST[1]),
              "[!] the ONLY two paths this report may write")
        if self.opts.no_plots:
            self.skip("GW plots", "--no-plots: strict read-only mode, so "
                      "nothing at all is written into the run directory",
                      base_cmd)
            return {"status": "SKIPPED", "reason": "--no-plots"}
        if self.g("gw_extraction_model", "off") in ("off", None):
            self.skip("GW plots", "gw_extraction_model = off: this run wrote "
                      "no quadrupole stream, so there is no waveform to draw",
                      base_cmd)
            return {"status": "NOT_APPLICABLE", "reason": "no GW extraction"}
        csvp, repp, rep, prov = self._flux_pair_for_plots()
        if csvp is None:
            self.skip("GW plots", prov,
                      "python tools/xcfc_gw_flux.py %s --receipt %s "
                      "--flux-csv gw_flux.csv --report gw_flux.json  &&  %s"
                      % (os.path.join(self.rundir, "gw.csv"), self.rpath,
                         base_cmd))
            return {"status": "NOT_EVALUABLE", "reason": prov}
        try:
            import xcfc_gw_plot as XP        # imported OUTSIDE the guard: the
            import matplotlib                # first matplotlib import may
        except Exception as exc:             # populate its own font cache
            self.skip("GW plots",
                      "cannot import tools/xcfc_gw_plot.py (matplotlib?): "
                      "%s: %s" % (type(exc).__name__, exc), base_cmd)
            return {"status": "ERROR", "reason": str(exc)}

        # CONTAMINATION LABEL.  The flux tool's source-discontinuity guard can
        # rule the integral NOT_EVALUABLE or exclude intervals from it. The
        # SERIES still exist, so the plots are still drawn -- and they are
        # labelled here as covering data the flux integral refused, because a
        # picture of a contaminated stream that says so is evidence and one
        # that stays silent is a claim.
        guard = (rep or {}).get("source_discontinuity_guard") or {}
        contaminated = bool(guard.get("exclusion_applied")
                            or guard.get("event_count")
                            or not isinstance((rep or {}).get(
                                "E_GW_out_primary"), (int, float)))
        repp_use, stage_note, stage_err = self._stage_plot_report(
            XP, csvp, repp, rep or {})
        if repp_use is None:
            self.skip("GW plots",
                      "the flux csv/json pair could not be validated against "
                      "each other, so plotting them would draw a stale or "
                      "mismatched series: %s" % stage_err, base_cmd)
            return {"status": "NOT_EVALUABLE", "reason": stage_err}
        repp = repp_use

        markers = []
        t_contact = (self.j.get("merger_outcome") or {}).get("contact_time")
        if isfin(t_contact):
            markers += ["--marker", "%.6g:contact" % t_contact]
        argv = ["--run", self.rundir, "--flux-csv", csvp, "--report", repp,
                "--profile-out", prof, "--spectrogram-out", spec,
                "--metadata-out", meta] + markers
        cmd = "python tools/xcfc_gw_plot.py " + " ".join(argv)
        before = {p: os.path.getmtime(os.path.join(self.rundir, p))
                  for p in os.listdir(self.rundir)}
        allow_roots = []
        for fn in ("get_cachedir", "get_configdir"):
            try:
                allow_roots.append(getattr(matplotlib, fn)())
            except Exception:                    # noqa: BLE001 -- optional
                pass
        tr, code, out = self.call(
            "xcfc_gw_plot.main", cmd, XP.main, argv,
            _allow_files=[prof, spec], _allow_roots=allow_roots)
        after = set(os.listdir(self.rundir))
        written = [p for p in PLOT_WHITELIST
                   if p in after and (p not in before
                                      or os.path.getmtime(
                                          os.path.join(self.rundir, p))
                                      > before[p])]
        stray = sorted(p for p in after
                       if p not in before and p not in PLOT_WHITELIST)
        if code != 0 or tr.status != "OK":
            self.skip("GW plots", "the plot tool refused: %s"
                      % (tr.reason or "exit %s" % code), cmd)
            return {"status": tr.status, "reason": tr.reason,
                    "files_written": written}
        o.row("   files WRITTEN into the run directory",
              ", ".join(written) or "none (nothing changed on disk)",
              "[T:xcfc_gw_plot] whitelisted in the write guard")
        for p in (prof, spec):
            o.row("      %s" % os.path.basename(p), p,
                  "[T:xcfc_gw_plot] %s"
                  % ("written this run" if os.path.basename(p) in written
                     else "unchanged / not produced"))
        o.row("   metadata sidecar (NOT in the run dir)", meta,
              "[!] --metadata-out redirects gw_plot.json to scratch")
        o.row("   flux series plotted", prov, "[!] provenance of the inputs")
        if stage_note:
            o.note("PLOTTED INTEGRAL: " + stage_note)
        if stray:
            o.note("WARNING: %d file(s) appeared in the run directory that "
                   "are NOT on the plot whitelist: %s. The write guard should "
                   "have refused them; treat this report's read-only claim as "
                   "BROKEN and read tools/run_report.py before trusting it."
                   % (len(stray), ", ".join(stray)))
        if contaminated:
            o.note("CONTAMINATED DATA: the flux tool's source-discontinuity "
                   "guard fired on this stream (%d event(s), %s excluded from "
                   "the primary integral%s). The plots above cover the WHOLE "
                   "series including those rows -- they are a picture of what "
                   "the run produced, not of a certified waveform, and any "
                   "feature inside %s is a source discontinuity, not a wave."
                   % (guard.get("event_count", 0),
                      num(guard.get("excluded_samples_in_primary", 0), "%d"),
                      "" if isinstance((rep or {}).get("E_GW_out_primary"),
                                       (int, float))
                      else "; the primary E_GW itself came back NOT_EVALUABLE",
                      guard.get("excluded_time_intervals") or "the excluded "
                      "interval(s) listed in the flux report"))
        for ln in (out or "").splitlines():
            if ln.strip().startswith("spectrogram:"):
                o.note("[T:xcfc_gw_plot] " + ln.strip())
        return {"status": "OK", "profile": prof, "spectrogram": spec,
                "metadata": meta, "files_written": written,
                "unexpected_files": stray, "inputs": prov,
                "covers_contaminated_data": contaminated,
                "markers": markers, "command": cmd}

    def _gw_reaction(self):
        o, g = self.o, self.g
        j = {}
        o.row("   selected in evolve", num(g("hold_rr_bt")), "[R:hold_rr_bt]")
        o.row("   module", g("gw_reaction_bt25_module"),
              "[R:gw_reaction_bt25_module]")
        o.row("   source moments", g("gw_reaction_bt25_source"),
              "[R:gw_reaction_bt25_source]")
        o.row("   derivative-evidence schema",
              num(g("gw_reaction_bt25_derivative_evidence_schema")),
              "[R:gw_reaction_bt25_derivative_evidence_schema]")
        applied = g("hold_rr_bt_applied_steps")
        if applied is None and g("hold_rr_bt_no_impulse_rows") is not None:
            applied = 0
        o.row("   telemetry rows / warm-up rows",
              joinn([g("hold_rr_bt_rows"), g("hold_rr_bt_warmup_rows")],
                    unit="(counts)"),
              "[R:hold_rr_bt_rows] [R:hold_rr_bt_warmup_rows]")
        o.row("   COMMITTED impulse steps", num(applied, unit="(a count)"),
              "[R:hold_rr_bt_applied_steps]")
        o.row("   ever ready / first ready",
              "%s / step %s (t = %s)"
              % (num(g("hold_rr_bt_ever_ready")),
                 num(g("hold_rr_bt_first_ready_step")),
                 tms(g("hold_rr_bt_first_ready_time"))),
              "[R:hold_rr_bt_ever_ready] [R:hold_rr_bt_first_ready_*]")
        o.row("   startup qualification complete",
              num(g("hold_rr_bt_startup_qualification_complete")),
              "[R:hold_rr_bt_startup_qualification_complete]")
        o.row("      duration / required",
              cpj([g("hold_rr_bt_startup_qualification_duration"),
                   g("hold_rr_bt_startup_qualification_required")], "time",
                  ("ms",), "%.4g"),
              "[R:hold_rr_bt_startup_qualification_*]")
        o.row("      resets",
              num(g("hold_rr_bt_startup_qualification_resets"),
                  unit="(a count)"),
              "[R:hold_rr_bt_startup_qualification_resets]")
        djz = g("hold_rr_bt_dJz", g("hold_rr_bt_committed_dJz"))
        deps = g("hold_rr_bt_dEps_canonical_work", g("hold_rr_bt_committed_dEps"))
        o.row("   APPLIED dJz (committed matter change)",
              cp(djz, "angular_momentum", ("g cm^2/s",), "%.6g",
                 code_unit="code (Msun^2 G/c)"),
              "[R:hold_rr_bt_dJz] / [R:hold_rr_bt_committed_dJz]")
        djz_rel = g("hold_rr_bt_dJz_over_J0")
        djz_rel_src = "[R:hold_rr_bt_dJz_over_J0]"
        if djz_rel is None and isinstance(djz, (int, float)):
            J0 = g("hold_J0", diag_float(self.diag_row, "J0"))
            if isinstance(J0, (int, float)) and J0:
                djz_rel = djz / J0
                djz_rel_src = ("[!] [R:hold_rr_bt_committed_dJz] / J0 -- the "
                               "over-J0 key is absent from this receipt")
        o.row("   APPLIED dJz / J0", pct(djz_rel), djz_rel_src)
        o.row("   APPLIED dEps (canonical work)",
              cp(deps, "energy", ("Msun c^2", "erg"), "%.6g"),
              "[R:hold_rr_bt_dEps_canonical_work]")
        o.note("dEps is the actual post-reconstruction particle-energy "
               "transaction (%s). It is NOT an ADM or Bondi energy loss and "
               "must not be subtracted from the ADM drift to 'correct' it."
               % g("hold_rr_bt_dEps_semantics", "semantics not recorded"))
        o.row("   force cap: unactivated RMS rate / pattern accel",
              dl(g("hold_rr_bt_unactivated_reaction_to_pattern_accel_max"),
                 "%.4g", "ratio"),
              "[R:hold_rr_bt_unactivated_reaction_to_pattern_accel_max]")
        cap = g("gw_reaction_bt25_max_unactivated_RMS_canonical_rate_ratio")
        ratio = g("hold_rr_bt_unactivated_reaction_to_pattern_accel_max")
        # A screen that cannot fail is decoration: when either side is absent
        # this used to print "within the cap", i.e. a PASS manufactured out of
        # a missing measurement.
        if isfin(cap) and isfin(ratio):
            cap_verdict = "EXCEEDED" if ratio > cap else "within the cap"
        else:
            cap_verdict = ("NOT_EVALUABLE -- %s not recorded, so no cap "
                           "verdict is made"
                           % ("neither the cap nor the realised ratio"
                              if not isfin(cap) and not isfin(ratio)
                              else ("the cap" if not isfin(cap)
                                    else "the realised ratio")))
        o.row("      hard cap / verdict",
              "%s / %s" % (dl(cap), cap_verdict),
              "[R:gw_reaction_bt25_max_unactivated_RMS_canonical_rate_ratio]")
        o.row("   torque / energy projection residual (max)",
              joinn([g("hold_rr_bt_torque_projection_residual_max"),
                     g("hold_rr_bt_energy_projection_residual_max")], "%.4g",
                    unit="(dimensionless fractions)"),
              "[R:hold_rr_bt_*_projection_residual_max]")
        o.row("      budgets (torque / energy)",
              joinn([g("gw_reaction_bt25_max_torque_projection_fraction"),
                     g("gw_reaction_bt25_max_energy_unmatched_fraction")],
                    unit="(dimensionless fractions)"),
              "[R:gw_reaction_bt25_max_*_fraction]")
        o.row("   last bounded-operator state",
              g("hold_rr_bt_operator_code_last"),
              "[R:hold_rr_bt_operator_code_last]")
        o.row("   raw Q2 bias / Q3 spread / Q3 SNR",
              "%s / %s / %s (all dimensionless)"
              % (num(g("hold_rr_bt_raw_Qdd_disagreement_max"), "%.4g"),
                 num(g("hold_rr_bt_raw_Q3_disagreement_max"), "%.4g"),
                 num(g("hold_rr_bt_raw_Q3_snr_last"), "%.4g")),
              "[R:hold_rr_bt_raw_*] all-row maxima, NOT ready-only")
        o.note("Those receipt maxima INCLUDE refused pre-qualification "
               "candidates, so an all-row maximum can exceed its gate with no "
               "ready row accepted out of bounds. For ready-only extrema "
               "filter gw_rr_bt.csv to physical_flux_valid=1.")

        # fade ledger
        fade = g("hold_rr_bt_fade_enabled", g("gw_reaction_bt25_fade_enabled"))
        o("")
        o.row("   --gw-reaction-fade enabled", num(bool(fade)),
              "[R:hold_rr_bt_fade_enabled]")
        if fade:
            o.row("      faded rows / intervals / reactivations",
                  joinn([g("hold_rr_bt_faded_rows"),
                         g("hold_rr_bt_fade_intervals"),
                         g("hold_rr_bt_reactivations")], unit="(counts)"),
                  "[R:hold_rr_bt_faded_rows/fade_intervals/reactivations]")
            o.row("      first fade / last applied",
                  "t = %s / step %s (t = %s)"
                  % (tms(g("hold_rr_bt_fade_first_time")),
                     num(g("hold_rr_bt_last_applied_step")),
                     tms(g("hold_rr_bt_last_applied_time"))),
                  "[R:hold_rr_bt_fade_first_time] [R:hold_rr_bt_last_applied_*]")
            o.note("Faded rows carry EXACTLY zero reaction force and FREEZE "
                   "the applied dJ_rr_cum/dEps_rr_cum ledgers; their flux is "
                   "unavailable-not-zero. There is no partial-force taper. A "
                   "returning signal must re-earn qualification (counted as a "
                   "reactivation).")

        # removal + reaction composition v2 ledger (strictly key-gated: a
        # receipt without hold_rr_bt_requal_* prints nothing here)
        requal = g("hold_rr_bt_requal_on_removal_enabled")
        if requal:
            o("")
            o.row("   --gw-reaction-requal-on-removal enabled", num(True),
                  "[R:hold_rr_bt_requal_on_removal_enabled]")
            o.row("      requal episodes / restarts / reactivations",
                  joinn([g("hold_rr_bt_requal_episodes"),
                         g("hold_rr_bt_requal_restarts"),
                         g("hold_rr_bt_requal_reactivations")],
                        unit="(counts)"),
                  "[R:hold_rr_bt_requal_episodes/restarts/reactivations]")
            o.row("      requal rows / zero-force time",
                  "%s / %s" % (num(g("hold_rr_bt_requal_rows")),
                               tms(g("hold_rr_bt_requal_zero_force_time"))),
                  "[R:hold_rr_bt_requal_rows] "
                  "[R:hold_rr_bt_requal_zero_force_time]")
            o.row("      particles removed under the reaction / last event",
                  "%s / step %s (t = %s)"
                  % (num(g("hold_rr_bt_requal_removed_particles")),
                     num(g("hold_rr_bt_requal_last_event_step")),
                     tms(g("hold_rr_bt_requal_last_event_time"))),
                  "[R:hold_rr_bt_requal_removed_particles] "
                  "[R:hold_rr_bt_requal_last_event_*]")
            o.row("      operator resets == episodes + restarts",
                  num(g("hold_rr_bt_requal_reset_ledger_pass")),
                  "[R:hold_rr_bt_requal_reset_ledger_pass]")
            if g("hold_rr_bt_requal_active_at_end"):
                o.note("The reaction was STILL RE-QUALIFYING when the run "
                       "ended: since the last removal it applied no impulse "
                       "(zero force, by design) because the survivor set "
                       "had not re-earned the startup interval. Quote the "
                       "zero-force time beside any applied-sink total.")
            o.note("Removed-J (hold_escaper_Jz_removed, dJ_removed_cum) and "
                   "applied-sink (hold_rr_bt_committed_dJz) are SEPARATE "
                   "ledgers; never sum them.")

        # per-row ledger from the telemetry csv
        tel = os.path.join(self.rundir, "gw_rr_bt.csv")
        o("")
        if not os.path.exists(tel):
            self.skip("per-row reaction ledger",
                      "no gw_rr_bt.csv in the run directory "
                      "(hold_rr_bt_telemetry_path = %s)"
                      % g("hold_rr_bt_telemetry_path", "not recorded"))
        else:
            rows = csv_rows(tel)
            if not rows:
                self.skip("per-row reaction ledger", "gw_rr_bt.csv is empty")
            else:
                def count(col, pred):
                    return sum(1 for r in rows if pred(r.get(col, "")))
                n_applied = count("applied", lambda v: v.strip() == "1")
                n_faded = count("energy_route", lambda v: v.strip() == "faded")
                n_ready = count("flux_code", lambda v: v.strip() == "ready")
                n_valid = count("physical_flux_valid", lambda v: v.strip() == "1")
                o.row("   telemetry rows on disk", len(rows),
                      "[C:gw_rr_bt.csv]")
                if "requal_row" in rows[0]:
                    n_requal = count("requal_row",
                                     lambda v: v.strip() == "1")
                    o.row("   requal rows (column requal_row)", n_requal,
                          "[C:gw_rr_bt.csv] cross-check "
                          "[R:hold_rr_bt_requal_rows]")
                o.row("   applied / faded / ready / flux-valid rows",
                      "%d / %d / %d / %d" % (n_applied, n_faded, n_ready, n_valid),
                      "[C:gw_rr_bt.csv:applied|energy_route|flux_code|"
                      "physical_flux_valid]")
                codes = {}
                for r in rows:
                    codes[r.get("flux_code", "?")] = \
                        codes.get(r.get("flux_code", "?"), 0) + 1
                o.row("   flux_code census",
                      ", ".join("%s=%d" % kv for kv in
                                sorted(codes.items(), key=lambda kv: -kv[1])),
                      "[C:gw_rr_bt.csv:flux_code] authoritative refusal column")
                last = rows[-1]
                o.row("   last row cumulative dJz / dEps",
                      "%s / %s" % (last.get("dJz_bt_cum", "?"),
                                   last.get("dEps_bt_cum", "?")),
                      "[C:gw_rr_bt.csv:dJz_bt_cum|dEps_bt_cum]")
                j.update({"telemetry_rows": len(rows), "applied_rows": n_applied,
                          "faded_rows": n_faded, "ready_rows": n_ready,
                          "flux_valid_rows": n_valid, "flux_code_census": codes})
        j.update({"model": g("gw_reaction_model"),
                  "applied_steps": applied, "dJz": djz,
                  "dJz_over_J0": djz_rel,
                  "dJz_over_J0_source": djz_rel_src, "dEps": deps,
                  "fade_enabled": bool(fade),
                  "fade_intervals": g("hold_rr_bt_fade_intervals"),
                  "reactivations": g("hold_rr_bt_reactivations"),
                  "operator_code_last": g("hold_rr_bt_operator_code_last"),
                  "force_cap_ratio": ratio, "force_cap": cap})
        return j

    # ======================================================================
    def sec8_rotation(self):
        o = self.o
        o.head(8, "ROTATION / VISCOSITY -- Omega(r), J transport, nu_eff")
        base = ("python tools/remnant_omega_profile.py %s --tmin <t> --bin 0.5 "
                "--rmax 10 --min-count 15" % self.rundir)
        if self.opts.fast:
            self.skip("Omega(r) profile", "--fast: this instrument reads every "
                      "snapshot in the post-merger window", base, "--full")
            self.j["rotation"] = {"status": "SKIPPED", "reason": "--fast"}
            return
        tmin, tmax, nframes, why = self._post_merger_window()
        if tmin is None:
            self.skip("Omega(r) profile", why,
                      base + "  # add --post-merger-tmin <t> to override the "
                             "two-star detector, if you are sure")
            o.note("This is the instrument's OWN fail-closed refusal "
                   "(tools/remnant_omega_profile.analyze_window): a window "
                   "containing two separated star groups would report the "
                   "orbital motion as a rotation profile.")
            self.j["rotation"] = {"status": "NOT_EVALUABLE", "reason": why}
            return
        stride = 1 if self.opts.full else max(1, nframes // OMEGA_SNAP_CAP)
        used = len(range(0, nframes, stride))
        cmd = ("python tools/remnant_omega_profile.py %s --tmin %.6g --tmax %.6g "
               "--stride %d --bin 0.5 --rmax 10 --min-count 15"
               % (self.rundir, tmin, tmax, stride))
        import argparse as _ap
        rep_path = os.path.join(self.scratch, "omega_%s.json" % self.tag)
        args = _ap.Namespace(rundir=self.rundir, tmin=tmin - 1e-9,
                             tmax=tmax + 1e-9, bin=0.5, rmax=10.0,
                             min_count=15, stride=stride,
                             post_merger_tmin=None, sep_factor=1.0,
                             report=rep_path)
        try:
            import remnant_omega_profile as ROP
        except Exception as exc:
            self.skip("Omega(r) profile", "cannot import the tool: %s" % exc, cmd)
            self.j["rotation"] = {"status": "ERROR", "reason": str(exc)}
            return
        tr, res, stdout = self.call("remnant_omega_profile.run_analysis", cmd,
                                    ROP.run_analysis, args)
        if res is None:
            self.skip("Omega(r) profile", tr.reason, cmd)
            self.j["rotation"] = {"status": tr.status, "reason": tr.reason}
            return
        rep = load_json(rep_path) or {}
        w = rep.get("window", {})
        o.row("window (auto-derived)",
              cpj([w.get("tmin", tmin), w.get("tmax", tmax)], "time", ("ms",),
                  "%.5g", sep=" .. "),
              "[!] tail where sep_AB <= r_half [T:merger_state]")
        o.row("   snapshots / stride",
              joinn([w.get("n_snapshots"), w.get("stride")],
                    unit="(counts)"), "[T:remnant_omega_profile]")
        o.row("   mean cadence",
              cp(w.get("mean_cadence_code"), "time", ("ms",), "%.4g"),
              "[T:remnant_omega_profile]")
        b = rep.get("binning", {})
        o.row("   binning",
              "%s cylindrical bins, rmax %s, min-count %d (a count)"
              % (cp(b.get("bin_width_code", 0), "length", ("km",), "%.2f"),
                 cp(b.get("rmax_code", 0), "length", ("km",), "%.1f"),
                 b.get("min_count", 0)),
              "[T:remnant_omega_profile] QUOTE THIS beside every number below")
        o.note("CURRENCY: snapshot velocities are w = alpha v - beta "
               "(coordinate transport velocity). Omega is coordinate "
               "dphi/dt and Jz_w is a kinematic proxy, NOT the booked "
               "s-based J of diag.csv. Compare SHAPES across currencies, "
               "never magnitudes.")
        profs = rep.get("profiles") or []
        if profs:
            o("")
            o("    %-12s %-11s %-16s %-11s %-14s %s"
              % ("t [code]", "t [ms]", "Omega [code rad/t]", "Omega [kHz]",
                 "resid/Omega []", "verdict"))
            for p, lab in zip(profs, ("start", "middle", "end")):
                o("    %-12.5g %-11.4f %-16.5g %-11.4g %-14.4g %s"
                  % (p.get("t", float("nan")),
                     (p.get("t") or float("nan")) * T0_MS,
                     p.get("Omega_rigid_code") or float("nan"),
                     p.get("Omega_rigid_kHz") or float("nan"),
                     p.get("rigid_resid_rel") or float("nan"),
                     p.get("verdict", "?")))
            o.note("Omega [kHz] is the tool's own column: CYCLES per second "
                   "(Omega / 2 pi), the same convention as "
                   "analysis/reader.omega_to_khz. resid/Omega is "
                   "dimensionless.")
            o.note("verdict rule: %s"
                   % profs[-1].get("verdict_rule", "not recorded"))
        wr = rep.get("window_rates", {})
        o("")
        o.row("   d(Jz_w)/dt total (measured)",
              "%s +- %s"
              % (cp(wr.get("dJz_w_dt_total"), "torque", ("g cm^2/s^2",),
                    "%.5g", code_unit="code (Msun^2 / code time)"),
                 num(wr.get("dJz_w_dt_total_se"), "%.2g")),
              "[T:remnant_omega_profile] w-currency")
        sb = rep.get("sink_bookkeeping", {}) or {}
        bk = sb.get("booked") or {}
        if bk:
            o.row("   dJ/dt booked (s-based)",
                  cp(bk.get("dJ_dt_booked"), "torque", ("g cm^2/s^2",),
                     "%.5g", code_unit="code (Msun^2 / code time)"),
                  "[D:J] over the same window")
            o.row("   sink rate booked",
                  cp(bk.get("sink_rate_booked"), "torque", ("g cm^2/s^2",),
                     "%.5g", code_unit="code (Msun^2 / code time)"),
                  "[D:dJ_rr_cum] over the same window")
            o.row("   Jz_w / J_booked at window start",
                  dl(sb.get("Jz_w_over_J_booked_at_window_start"), "%.4g"),
                  "[!] the metric factor separating the two currencies")
        for key, lab in (("nu_eff", "nu_eff EULERIAN (advection-contaminated)"),
                         ("nu_eff_lagrangian",
                          "nu_eff LAGRANGIAN (torque-only, the honest headline)")):
            n = rep.get(key) or {}
            o("")
            if n.get("status") == "EVALUABLE":
                o.row("   %s" % lab,
                      "median %.3e code = %.3e cm^2/s"
                      % (n.get("median_code", float("nan")),
                         n.get("median_cm2_s", float("nan"))),
                      "[T:remnant_omega_profile:%s] the tool's own cgs "
                      "column (L0_CM^2 / T0_S)" % key)
                o.row("      range / n",
                      "%s over %s shell(s)"
                      % (cpj([n.get("min_code"), n.get("max_code")],
                             "viscosity", ("cm^2/s",), "%.2e",
                             sep=" .. "),
                         n.get("n_edges", n.get("n_shells"))),
                      "[T:remnant_omega_profile]")
                o.note("ORDER OF MAGNITUDE ONLY, in the w-currency, over the "
                       "window and bin printed above. Negative means "
                       "up-gradient transport, which is not viscosity.")
            else:
                o.row("   %s" % lab, "NOT_EVALUABLE",
                      "[T:remnant_omega_profile:%s.status]" % key)
                o.note("reason: %s" % n.get("reason", "not recorded"))
        self.j["rotation"] = {"status": "OK", "window": w, "binning": b,
                              "profiles": profs, "window_rates": wr,
                              "nu_eff": rep.get("nu_eff"),
                              "nu_eff_lagrangian": rep.get("nu_eff_lagrangian"),
                              "sink_bookkeeping": sb, "command": cmd,
                              "report_json": rep_path}

    # ======================================================================
    def sec9_tidal(self):
        o, g = self.o, self.g
        o.head(9, "TIDAL DEFORMABILITY -- analytic k2/Lambda and the measured "
                  "comparison")
        j = {}
        cmd = "python tools/tidal_love.py --run %s" % self.rundir
        try:
            import tidal_love as TL
        except Exception as exc:
            self.skip("tidal_love", "cannot import tools/tidal_love.py: %s" % exc,
                      cmd)
            self.j["tidal"] = {"status": "ERROR", "reason": str(exc)}
            return
        art_a = g("binary_star_A_artifact")
        art_b = g("binary_star_B_artifact")
        if not art_a or not art_b:
            self.skip("tidal_love", "the receipt names no "
                      "binary_star_A/B_artifact, and k2 needs the star "
                      "artifacts (M_grav and R come from their sidecars)",
                      cmd + " --star-a <a.xstar> --star-b <b.xstar>")
            self.j["tidal"] = {"status": "NOT_EVALUABLE",
                               "reason": "no star artifacts in the receipt"}
            return

        # --- analytic side: always available, needs only the artifacts
        o("  (a) ANALYTIC -- tools/tidal_love_tov.py through tidal_love.py")
        ana = {}
        for w, art in (("A", art_a), ("B", art_b)):
            tr, res, _ = self.call(
                "tidal_love.analytic_for_artifact(%s)" % w,
                "python tools/tidal_love.py --star %s" % art,
                TL.analytic_for_artifact, art)
            if res is None:
                o.row("   star %s" % w, "REFUSED", "[T:tidal_love]")
                o.note(tr.reason)
                continue
            ana[w] = res
            o.row("   star %s EOS" % w, res.get("eos"), "[T:tidal_love_tov]")
            o.row("      M (gravitational)",
                  cp(res["M"], "mass", ("Msun", "g"), "%.6g"),
                  "[T:tidal_love_tov] TOV re-integration")
            o.row("      R (areal)", cp(res["R"], "length", ("km",), "%.5g"),
                  "[T:tidal_love_tov] R_km = %s" % num(res.get("R_km"), "%.4g"))
            o.row("      compactness M/R", dl(res["C"], "%.5g"),
                  "[T:tidal_love_tov]")
            o.row("      k2", dl(res["k2"], "%.6g"), "[T:tidal_love_tov:k2]")
            o.row("      Lambda", dl(res["Lambda"], "%.6g"),
                  "[T:tidal_love_tov:Lambda]")
            o.row("      surface jump applied / fired",
                  "%s / %s" % (num(res.get("jump_applied")),
                               num(res.get("jump_fired"))),
                  "[T:tidal_love_tov] Damour-Nagar/Postnikov eps jump")
            if res.get("k2_jump_effect_ratio") is not None:
                o.row("      k2 WITH / WITHOUT the surface jump",
                      "%s / %s (ratio %s, all dimensionless)"
                      % (num(res["k2"], "%.6g"),
                         num(res["k2_without_surface_jump"], "%.6g"),
                         num(res["k2_jump_effect_ratio"], "%.6g")),
                      "[T:tidal_love_tov]")
                lam_nj = res.get("Lambda_without_surface_jump")
                if lam_nj is not None:
                    o.row("      Lambda WITH / WITHOUT the surface jump",
                          "%s / %s (both dimensionless)"
                          % (num(res["Lambda"], "%.6g"),
                             num(lam_nj, "%.6g")),
                          "[T:tidal_love_tov:Lambda_without_surface_jump]")
                if res.get("jump_fired"):
                    o.note("HEADLINE for a SELF-BOUND (quark) star: the "
                           "surface energy-density jump multiplies k2 by "
                           "%s. The no-jump number is what a smooth-surface "
                           "treatment would give and is printed so the "
                           "contrast is visible; only the WITH-jump value is "
                           "the right analytic comparison for this EOS "
                           "(Damour-Nagar / Postnikov, Dy = %s)."
                           % (num(res["k2_jump_effect_ratio"], "%.4g"),
                              num(res.get("jump_dy"), "%.4g")))
        j["analytic"] = {w: {k: v for k, v in a.items()
                             if not isinstance(v, (list, dict))}
                         for w, a in ana.items()}

        # --- measured side
        o("")
        o("  (b) MEASURED -- tools/tidal_love_measure.py through tidal_love.py")
        if self.opts.fast:
            self.skip("tidal measured comparison",
                      "--fast: the measurement reads the pre-contact "
                      "snapshots", cmd, "--full")
            self.j["tidal"] = dict(j, status="ANALYTIC_ONLY")
            return
        if not self.snaps:
            self.skip("tidal measured comparison", "no snapshots on disk", cmd)
            self.j["tidal"] = dict(j, status="ANALYTIC_ONLY")
            return
        if len(self.snaps) > TIDAL_SNAP_CAP and not self.opts.full:
            self.skip("tidal measured comparison",
                      "%d snapshots is above the default cap of %d"
                      % (len(self.snaps), TIDAL_SNAP_CAP), cmd, "--full")
            self.j["tidal"] = dict(j, status="ANALYTIC_ONLY")
            return
        tr, res, _ = self.call("tidal_love.compare_run", cmd, TL.compare_run,
                               self.rundir, star_a=art_a, star_b=art_b)
        if res is None:
            self.skip("tidal measured comparison", tr.reason, cmd)
            self.j["tidal"] = dict(j, status="ANALYTIC_ONLY",
                                   measured_refusal=tr.reason)
            return
        mj = res.get("measured", {}) or {}
        # compare_run() returns the measurement under "measured"; the JSON
        # report tools/tidal_love.py writes renames the same dict
        # "measured_full".  Accept either, so this section works on a live
        # call and on a saved report.
        full = res.get("measured_full") or mj or {}
        win = (mj.get("window") or full.get("window") or {})
        if isinstance(win, dict) and win:
            o.row("   measurement window",
                  "%s, %s snapshots, stride %s"
                  % (cpj([win.get("t_start"), win.get("t_end")], "time",
                         ("ms",), "%.5g", sep=" .. "),
                     num(win.get("n_snapshots_geometric")),
                     num(win.get("stride"))),
                  "[T:tidal_love_measure:window]")
            o.row("      window start rule", win.get("tmin_source"),
                  "[T:tidal_love_measure:window.tmin_source]")
            o.row("      contact factor / SNR floor",
                  "%s / %s (both dimensionless)"
                  % (num(win.get("contact_factor")),
                     num(win.get("snr_min"))),
                  "[T:tidal_love_measure:window]")
            o.note("The measurement is made on the PRE-CONTACT inspiral: k2 "
                   "is a static response coefficient, so the window and its "
                   "adiabaticity verdict travel with every number below.")
        else:
            o.row("   measurement window", "not reported by the tool",
                  "[T:tidal_love_measure]")
        o.row("   overall verdict", res.get("overall_verdict"),
              "[T:tidal_love:overall_verdict]")
        j["per_star"] = {}
        for lab, c in sorted((res.get("comparison") or {}).items()):
            j["per_star"][lab] = self._tidal_star_numbers(lab, c, full)
        for gf in (res.get("gate_failures") or []):
            o.note("GATE FAILURE: %s" % gf)
        for lab, why in (res.get("comparison_refusals") or {}).items():
            o.note("star %s refused: %s" % (lab, why))
        rr = res.get("resolution") or {}
        o("")
        o.row("   resolution ladder", rr.get("ladder_status"),
              "[T:tidal_love.resolution_context]")
        o.note(rr.get("ladder_note", ""))
        j["measured_overall_verdict"] = res.get("overall_verdict")
        j["comparison"] = {lab: {k: v for k, v in c.items()
                                 if not isinstance(v, (list, dict))}
                           for lab, c in (res.get("comparison") or {}).items()}
        j["resolution_ladder"] = rr.get("ladder_status")
        self.j["tidal"] = dict(j, status="OK")

    def _tidal_star_numbers(self, lab, c, full):
        """Print the NUMBERS for one star, always, with the caveat kept in
        front of them.

        The verdict alone (usually NOT_EVALUABLE_NONADIABATIC) told the reader
        that k2 is not certified here and then hid every measurement that made
        that judgement.  Both belong on the page: the numbers are what the
        window actually contains, the verdict is what may be claimed from it,
        and the two are printed together so neither can be quoted alone.
        """
        o = self.o
        a = c.get("analytic") or {}
        m = c.get("measured") or {}
        rat = c.get("ratios") or {}
        adia = m.get("adiabaticity") or {}
        star = ((full.get("stars") or {}).get(lab) or {})
        out = {}
        o("")
        o.row("   star %s verdict" % lab, c.get("verdict"),
              "[T:tidal_love:comparison]")
        o.note("reason: %s" % c.get("verdict_reason", "not recorded"))
        o.note("THE NUMBERS BELOW ARE PRINTED FOR COMPARISON ONLY. This "
               "verdict says they are NOT a certified Love number: k2 is "
               "defined in the ADIABATIC limit and this window is not it, so "
               "quote them as 'the measured response over the stated window', "
               "never as k2 of this EOS.")
        o.row("      consistency", c.get("consistency"),
              "[T:tidal_love:comparison.consistency]")
        o.row("      analytic inside the measured interval",
              num(c.get("analytic_inside_interval")),
              "[T:tidal_love:comparison] admitted interval %s"
              % (joinn(c.get("admitted_interval_k2_analytic") or
                       [None, None], "%.5g", sep=" .. ") or "not reported"))

        # -- window, quoted beside every number (HANDOFF Sec. 3)
        ser = star.get("series") or []
        ds = [r.get("d") for r in ser if isinstance(r, dict) and isfin(r.get("d"))]
        o.row("      WINDOW t",
              cpj([m.get("t_start", star.get("t_start")),
                   m.get("t_end", star.get("t_end"))], "time", ("ms",),
                  "%.5g", sep=" .. "),
              "[T:tidal_love_measure] every number below is a window mean")
        o.row("      WINDOW snapshots",
              num(m.get("n_snapshots", star.get("n_snapshots")),
                  unit="(a count)"), "[T:tidal_love_measure]")
        o.row("      WINDOW separation range",
              cpj([min(ds), max(ds)], "length", ("km",), "%.5g", sep=" .. ")
              if ds else "not reported by the tool",
              "[T:tidal_love_measure:series.d] star-COM separation")
        out["window"] = {"t_start": m.get("t_start", star.get("t_start")),
                         "t_end": m.get("t_end", star.get("t_end")),
                         "n_snapshots": m.get("n_snapshots",
                                              star.get("n_snapshots")),
                         "sep_min": min(ds) if ds else None,
                         "sep_max": max(ds) if ds else None}

        # -- the matched pair: analytic vs measured, k2 then Lambda
        for key, mkey, alab in (("k2", "k2_areal", "k2"),
                                ("Lambda", "Lambda", "Lambda")):
            ms = m.get(mkey) or {}
            av = a.get(alab)
            o.row("      %s ANALYTIC" % key, dl(av, "%.6g"),
                  "[T:tidal_love_tov] TOV areal-R convention")
            o.row("      %s MEASURED (window mean +- sigma)" % key,
                  "%s +- %s (dimensionless)"
                  % (num(ms.get("mean"), "%.6g"), num(ms.get("std"), "%.3g"))
                  if ms.get("mean") is not None else None,
                  "[T:tidal_love_measure:%s.mean/.std] over the window above"
                  % mkey)
            o.row("      %s MEASURED (min .. max)" % key,
                  joinn([ms.get("min"), ms.get("max")], "%.6g", sep=" .. ",
                        unit="(dimensionless)"),
                  "[T:tidal_love_measure:%s.min/.max]" % mkey)
            o.row("      %s ratio measured / analytic" % key,
                  dl(rat.get(key if key == "k2" else "Lambda"), "%.6g"),
                  "[T:tidal_love:ratios.%s]" % (key if key == "k2"
                                                else "Lambda"))
            o.row("      %s plateau verdict / rel scatter" % key,
                  "%s / %s" % (ms.get("verdict", MISSING),
                               dl(ms.get("rel_scatter"), "%.3g")),
                  "[T:tidal_love_measure:%s.verdict]" % mkey)
            out[key] = {"analytic": av, "measured_mean": ms.get("mean"),
                        "measured_std": ms.get("std"),
                        "measured_min": ms.get("min"),
                        "measured_max": ms.get("max"),
                        "ratio_measured_over_analytic":
                            rat.get(key if key == "k2" else "Lambda"),
                        "plateau_verdict": ms.get("verdict")}
        o.row("      k2 ratio over the window (min .. max)",
              joinn([rat.get("k2_over_window_min"),
                     rat.get("k2_over_window_max")], "%.5g", sep=" .. ",
                    unit="(dimensionless)"),
              "[T:tidal_love:ratios.k2_over_window_*]")

        # -- the quark-star headline: analytic k2 WITHOUT the surface jump
        sj = c.get("surface_jump_discriminant") or {}
        if a.get("k2_without_surface_jump") is not None:
            o.row("      k2 ANALYTIC without the surface jump",
                  dl(a.get("k2_without_surface_jump"), "%.6g"),
                  "[T:tidal_love_tov:k2_without_surface_jump]")
            o.row("      Lambda ANALYTIC without the surface jump",
                  dl(a.get("Lambda_without_surface_jump"), "%.6g"),
                  "[T:tidal_love_tov:Lambda_without_surface_jump]")
            fac = sj.get("analytic_jump_factor")
            o.row("      jump factor k2(with) / k2(without)",
                  dl(fac, "%.6g"), "[T:tidal_love:surface_jump_discriminant]")
            o.row("      surface-jump discriminant", sj.get("status"),
                  "[T:tidal_love:surface_jump_discriminant.status]")
            if sj.get("reason"):
                o.note(sj["reason"])
            elif isfin(fac) and fac > 1.5:
                o.note("HEADLINE: for this SELF-BOUND star the two analytic "
                       "values differ by %.3gx. That factor, not the "
                       "measured/analytic ratio, is the largest number on "
                       "this page -- and the measurement above is what "
                       "discriminates between them (%s)."
                       % (fac, sj.get("status", "status not reported")))
            out["surface_jump"] = {
                "k2_without": a.get("k2_without_surface_jump"),
                "Lambda_without": a.get("Lambda_without_surface_jump"),
                "jump_factor": fac, "discriminant": sj.get("status")}

        # -- adiabaticity: the reason the verdict is what it is
        o.row("      adiabaticity A_orb / A_rad (max)",
              joinn([adia.get("A_orb_max"), adia.get("A_rad_max")], "%.4g",
                    unit="(dimensionless; ADIABATIC needs both < 0.10)"),
              "[T:tidal_love_measure:adiabaticity]")
        o.row("      tidal-bulge lag max / mean",
              joinn([adia.get("max_abs_lag_deg"), adia.get("mean_lag_deg")],
                    "%.4g", unit="degrees (ADIABATIC needs |lag| < 15 deg)"),
              "[T:tidal_love_measure:adiabaticity.*_lag_deg]")
        o.row("      f-mode omega used",
              cp(adia.get("omega_f_used"), "ang_frequency", ("kHz",), "%.5g",
                 code_unit="code rad/time"),
              "[T:tidal_love_measure:adiabaticity.omega_f_used]")
        o.note("omega_f source: %s" % adia.get("omega_f_source",
                                               "not recorded"))
        o.row("      adiabaticity verdict", adia.get("verdict"),
              "[T:tidal_love_measure:adiabaticity.verdict]")
        o.note("rule: %s" % adia.get("rule", "not recorded"))
        for fl in (m.get("flags") or star.get("flags") or []):
            o.note("FLAG: %s" % fl)
        out["adiabaticity"] = {k: adia.get(k) for k in
                               ("A_orb_max", "A_rad_max", "max_abs_lag_deg",
                                "mean_lag_deg", "omega_f_used", "verdict")}
        out["verdict"] = c.get("verdict")
        out["verdict_reason"] = c.get("verdict_reason")
        return out

    # ======================================================================
    def sec10_footer(self):
        o, g = self.o, self.g
        o.head(10, "FOOTER -- what this run showed, and what was not run")

        # -- plain-language summary
        idt = self.j.get("identity", {})
        end = self.j.get("how_it_ended", {})
        mo = self.j.get("merger_outcome", {})
        cons = self.j.get("conservation", {})
        ej = self.j.get("ejecta", {})
        gw = self.j.get("gravitational_waves", {})
        rot = self.j.get("rotation", {})
        stars = idt.get("stars", {})

        def eosname(w):
            e = str((stars.get(w) or {}).get("eos") or "")
            return {"strange": "quark star", "pp": "neutron star",
                    "poly": "polytropic star"}.get(e.split(":")[0], "star")

        bits = []
        wall = idt.get("wall_seconds_total")
        bits.append(
            "%s evolved a %s (%s Msun) and a %s (%s Msun) from separation "
            "%s for %s, on a %s^3 metric grid with %s particles "
            "and %s threads, costing %s of wall time."
            % (self.tag, eosname("A"),
               num((stars.get("A") or {}).get("M_grav"), "%.3g"),
               eosname("B"),
               num((stars.get("B") or {}).get("M_grav"), "%.3g"),
               cp(mo.get("sep_t0"), "length", ("km",), "%.4g"),
               tms(idt.get("t_reached")) or "a time the receipt does not record",
               num(idt.get("grid_n")), num(idt.get("N_total")),
               num(idt.get("threads")),
               "%.2f h" % (wall / 3600.0) if isfin(wall)
               else "an unrecorded amount"))
        bits.append(
            "It ended with `%s`, which this report classes as %s -- %s."
            % (end.get("stop_reason"), end.get("class"),
               str(end.get("headline", "")).rstrip(".")))
        vtxt = str(mo.get("verdict", "NOT_EVALUABLE")).split(" (")[0]
        if vtxt == "NOT_EVALUABLE" or not isfin(mo.get("sep_end")):
            bits.append("Whether the pair merged is NOT_EVALUABLE here: the "
                        "final separation reads %s and the contact separation "
                        "reads %s (code units)."
                        % (num(mo.get("sep_end"), "%.4g"),
                           num(mo.get("contact"), "%.4g")))
        else:
            bits.append(
                "The pair %s; the final separation was %s against a contact "
                "separation of %s."
                % (vtxt.lower(), cp(mo.get("sep_end"), "length", ("km",),
                                    "%.4g"),
                   cp(mo.get("contact"), "length", ("km",), "%.4g")))
        if mo.get("alpha_min_run") is not None:
            bits.append(
                "The minimum lapse reached %s against a collapse trigger of "
                "%s, and the collapse detector %s."
                % (num(mo.get("alpha_min_run"), "%.4g"),
                   num(mo.get("collapse_threshold")),
                   "TRIPPED" if mo.get("collapse_detected") else "never tripped"))
        Jd = (cons.get("J") or {})
        if not isfin(Jd.get("dJ_rel_end")) and Jd.get("dJ_rel_end") is not None:
            bits.append("The angular-momentum change of this run is %s, so no "
                        "conservation statement is made."
                        % num(Jd.get("dJ_rel_end")))
        elif Jd.get("dJ_rel_end") is not None:
            if isfin(Jd.get("applied_sink_over_J0")) \
                    and Jd.get("applied_sink_over_J0"):
                if Jd.get("balance_residual_over_J0") is None:
                    bits.append(
                        "Angular momentum changed %s and a deliberate sink of "
                        "%s was applied, but this receipt records no balance "
                        "residual, so the numerical and physical parts are "
                        "NOT separable here."
                        % (pct(Jd["dJ_rel_end"]),
                           pct(Jd["applied_sink_over_J0"])))
                else:
                    bits.append(
                        "Angular momentum changed %s, of which %s was a "
                        "deliberate applied sink; the numerical residual after "
                        "removing it is %s, %s."
                        % (pct(Jd["dJ_rel_end"]),
                           pct(Jd["applied_sink_over_J0"]),
                           pct(Jd["balance_residual_over_J0"]),
                           tier(Jd["balance_residual_over_J0"])))
            elif Jd.get("reaction_applied"):
                bits.append(
                    "Angular momentum changed %s; a sink WAS applied but this "
                    "receipt does not quantify it over J0, so the numerical "
                    "and physical parts are NOT separable here."
                    % pct(Jd["dJ_rel_end"]))
            else:
                bits.append(
                    "Angular momentum changed %s with no applied sink, so all "
                    "of it is numerical -- %s."
                    % (pct(Jd["dJ_rel_end"]), tier(Jd["dJ_rel_end"])))
        adm = (cons.get("ADM") or {})
        if adm.get("sphavg_rel_drift") is not None:
            bits.append("The sphere-averaged ADM mass drifted %s (%s)."
                        % (pct(adm["sphavg_rel_drift"]),
                           tier(adm["sphavg_rel_drift"])))
        fin = ej.get("final_frame") or {}
        if fin:
            bits.append(
                "At the final frame %s in %d particle(s) were unbound by "
                "the evolver's own eps > 1+1e-3 test."
                % (cp(fin.get("M_unbound"), "mass", ("Msun", "g"), "%.4g"),
                   fin.get("n_unbound", 0)))
        ext = (gw.get("extraction") or {})
        rea = (gw.get("reaction") or {})
        if ext.get("E_GW_out_primary") is not None and not ext.get("quotable"):
            bits.append(
                "Passive quadrupole extraction ran but FAILED its quotability "
                "screens (%s), so no radiated energy is claimed for this run."
                % "; ".join(ext.get("quotability_failures") or ["unstated"]))
        elif ext.get("E_GW_out_primary") is not None:
            bits.append(
                "Passive quadrupole extraction gives E_GW = %s and "
                "Jz_GW = %s over its primary interval"
                % (cp(ext["E_GW_out_primary"], "energy", ("Msun c^2", "erg"),
                      "%.4g"),
                   cp((ext.get("J_GW_out_primary_xyz")
                       or [None, None, None])[2], "angular_momentum",
                      ("g cm^2/s",), "%.4g", code_unit="code (Msun^2 G/c)"))
                + (", against an APPLIED reaction sink of dJz = %s -- two "
                   "INDEPENDENT estimators, never a sum."
                   % num(rea.get("dJz"), "%.4g") if rea.get("dJz") is not None
                   else "; no reaction sink was applied."))
        elif rea.get("dJz") is not None:
            bits.append("The applied reaction sink removed dJz = %s (%s of J0) "
                        "over %s committed steps; passive extraction was not "
                        "evaluated here."
                        % (num(rea["dJz"], "%.4g"), pct(rea.get("dJz_over_J0")),
                           num(rea.get("applied_steps"))))
        if rot.get("status") == "OK":
            profs = rot.get("profiles") or []
            v = profs[-1].get("verdict") if profs else "?"
            bits.append("The remnant's rotation profile is %s at the end of "
                        "the auto-derived post-merger window." % v)
        elif rot.get("reason"):
            bits.append("The rotation profile was NOT_EVALUABLE: %s"
                        % rot["reason"])
        pl = (gw.get("plots") or {})
        if pl.get("status") == "OK":
            bits.append(
                "The GW waveform/flux profile and the spectrogram were drawn "
                "into the run directory (%s)%s."
                % (", ".join(pl.get("files_written") or ["nothing new"]),
                   "; they cover data the flux tool's source-discontinuity "
                   "guard flagged, so read them as a picture of the stream, "
                   "not of a certified waveform"
                   if pl.get("covers_contaminated_data") else ""))
        td = self.j.get("tidal") or {}
        if td.get("measured_overall_verdict"):
            per = (td.get("per_star") or {})
            k2s = "; ".join(
                "%s: measured k2 %s vs analytic %s (ratio %s)"
                % (lab, num((v.get("k2") or {}).get("measured_mean"), "%.4g"),
                   num((v.get("k2") or {}).get("analytic"), "%.4g"),
                   num((v.get("k2") or {}).get(
                       "ratio_measured_over_analytic"), "%.3g"))
                for lab, v in sorted(per.items()))
            bits.append("The measured tidal response reads %s%s -- printed "
                        "FOR COMPARISON, not as a certified Love number."
                        % (td["measured_overall_verdict"],
                           (" [" + k2s + "]") if k2s else ""))
        o("")
        o("  PLAIN-LANGUAGE SUMMARY")
        o.note(" ".join(b for b in bits if b), indent=4)

        # -- sub-tool ledger
        o("")
        o("  SUB-TOOL LEDGER (wall time of every delegated instrument)")
        o("    %-46s %-14s %9s" % ("tool", "status", "seconds"))
        total = 0.0
        for tr in self.ledger.runs:
            total += tr.seconds
            o("    %-46s %-14s %9.2f" % (tr.name[:46], tr.status, tr.seconds))
            if tr.reason:
                o.note(tr.reason, indent=6)
        o("    %-46s %-14s %9.2f" % ("TOTAL", "", total))

        # -- skipped
        o("")
        o("  SKIPPED / NOT_EVALUABLE, and what would enable each")
        if not self.skipped:
            o("    (nothing was skipped)")
        for s in self.skipped:
            o("    * %s" % s["what"])
            o.note("why: %s" % s["reason"], indent=6)
            if s.get("flag"):
                o.note("enable with: %s" % s["flag"], indent=6)
            if s.get("command"):
                o.note("or run directly: %s" % s["command"], indent=6)

        o("")
        o("  ALWAYS TRUE OF THIS ROUTE")
        o.bullet("Snapshot w^i is a coordinate velocity, not the conserved "
                 "momentum; snapshots are analysis products, not restart "
                 "points.")
        o.bullet("The lapse trigger certifies runaway contraction; calling it "
                 "a black hole needs a horizon finder this code does not have.")
        o.bullet("Extraction and reaction are independent estimators of the "
                 "same radiation. Compare them; adding them double counts.")
        o.bullet("This report screens ONE run. No convergence, resolution or "
                 "campaign certification claim can be made from it.")
        o.bullet("Every dimensional number above is printed as "
                 "'<code> code = <physical> <unit>' with the factors imported "
                 "from analysis/reader.py; the CODE value is the one the "
                 "receipts store and the one to quote back at them.")
        plots = (self.j.get("gravitational_waves") or {}).get("plots") or {}
        if plots.get("files_written"):
            o.bullet("THIS REPORT WROTE %d file(s) into %s: %s. Those two "
                     "names are the only writes it is allowed; --no-plots "
                     "makes it strictly read-only."
                     % (len(plots["files_written"]), self.rundir,
                        ", ".join(plots["files_written"])))
        else:
            o.bullet("Nothing was written into %s by this report (%s)."
                     % (self.rundir,
                        "the GW plots were not produced -- see section 7"
                        if not self.opts.no_plots else "--no-plots"))
        if not self.opts.no_narrative:
            self._appendix_narrative()
        else:
            o("")
            o("  (tools/explain_run.py narrative suppressed by --no-narrative)")
        self.j["subtools"] = [t.as_json() for t in self.ledger.runs]
        self.j["skipped"] = self.skipped
        self.j["summary_paragraph"] = " ".join(b for b in bits if b)

    def _appendix_narrative(self):
        o = self.o
        o.banner("APPENDIX -- tools/explain_run.py narrative (verbatim)")
        try:
            import explain_run
        except Exception as exc:
            o.note("unavailable: %s" % exc)
            return
        tr, lines, _ = self.call(
            "explain_run.explain",
            "python tools/explain_run.py %s" % self.rundir,
            explain_run.explain, self.rundir)
        if lines is None:
            o.note("tools/explain_run.py refused: %s" % tr.reason)
            return
        # RECONCILIATION.  The appendix is printed VERBATIM, so where it
        # contradicts a section above, the contradiction is printed too --
        # and an unreconciled contradiction inside one document is a lie by
        # omission.  Measured case (2026-08-19): on every diagnostic-brake run
        # explain_run.py says "With GW reaction off there is NO physical J
        # sink, so all of this is numerical", because it keys on
        # gw_reaction_model; section 4 reads the receipted brake ledger and
        # finds a -74.6% applied sink. Section 4 is the one with the receipt
        # keys behind it.
        text = "\n".join(lines)
        Jd = ((self.j.get("conservation") or {}).get("J") or {})
        sink = Jd.get("applied_sink_over_J0")
        if isfin(sink) and sink and ("NO physical J sink" in text
                                     or "no physical J sink" in text):
            o("")
            o("  RECONCILIATION -- read this BEFORE the appendix below")
            o.note("The appendix states that this run has NO physical J sink "
                   "because it keys on gw_reaction_model, which is off here. "
                   "Section 4 of this report reads the receipt's APPLIED sink "
                   "ledger (%s = %s of J0) and finds one: the diagnostic "
                   "angular-momentum brake. Where the two disagree, section 4 "
                   "is the statement with the receipt key behind it, and the "
                   "appendix sentence 'all of this is numerical' does NOT "
                   "hold for this run. The brake is still a PARAMETER-STUDY "
                   "sink and is never scorable as radiated GW."
                   % (Jd.get("applied_sink_source", "the applied-sink key"),
                      pct(sink)), indent=4)
            self.j.setdefault("contradictions", []).append(
                {"between": ["section 4 applied sink", "explain_run narrative"],
                 "resolution": "section 4 (receipt key)",
                 "applied_sink_over_J0": sink})
        o("")
        for ln in lines:
            o("  " + ln if ln else "")


# ===========================================================================
#  Selftest.  Every arm below has a stated way to FAIL.
# ===========================================================================
def _mk_run(root, name, receipt, info=None, files=()):
    d = os.path.join(root, name)
    os.makedirs(d, exist_ok=True)
    tag = name if receipt is None else receipt.get("tag", name)
    if receipt is not None:
        with open(os.path.join(d, tag + ".json"), "w", encoding="utf-8") as fh:
            json.dump(receipt, fh)
    base_info = {"tag": tag, "route": "xcfc", "relativistic": True,
                 "mode": "binary_superpose_hold",
                 "science_receipt": tag + ".json",
                 "coordinates": "isotropic",
                 "collapse": {"detector_armed": True, "detected": False}}
    if info is not None:
        base_info.update(info)
    if info is not False:
        with open(os.path.join(d, "run_info.json"), "w", encoding="utf-8") as fh:
            json.dump(base_info, fh)
    for fn, content in files:
        with open(os.path.join(d, fn), "w", encoding="utf-8") as fh:
            fh.write(content)
    return d


SYNTH_RECEIPT = {
    "tag": "SYNTH1", "mode": "binary_superpose_hold", "stop_reason": "t_end",
    "blew_up": False, "grid_n": 32, "grid_L": 20.0, "grid_dx": 1.25,
    "N_total": 200, "N_realized_A": 100, "N_realized_B": 100,
    "hold_threads": 4, "hold_steps": 111, "wall_seconds_total": 12.5,
    "hold_tmax": 50.0, "hold_t_end_reached": 50.0,
    "config_file": "configs/synth.cfg", "config_file_fnv1a64": "deadbeefcafe0001",
    "receipt_argv": ["synth.exe", "merge", "--tmax", "50"],
    "star_A_M": 1.2, "star_B_M": 1.3, "star_A_Rbar": 6.0, "star_B_Rbar": 6.5,
    "cold_eos": "strange:generic_bag_ms_gap",
    "hold_J0": 4.0, "hold_J_end": 3.9, "hold_dJ_rel_end": -0.025,
    "hold_dJ_balance_residual_over_J0": 0.0005,
    "binary_sep_t0": 18.5, "binary_sep_end": 2.5,
    "alpha_min_run": 0.40, "hold_collapse_alpha_threshold": 0.25,
    "W_max_run": 1.4, "collapse_detected": False,
    "gw_extraction_model": "off", "gw_reaction_model": "off",
    "eps_budget_status": "NOT_EVALUABLE_DERIVED_EPS_COHESIVE_MATERIAL_FORMULATION",
    "thermo_t0_M0_total": 2.5, "thermo_final_M0_total": 2.5,
    "thermodynamics_validation_status": "PASS",
}


def selftest(workdir=None, keep=False):
    root = workdir or tempfile.mkdtemp(prefix="run_report_selftest_")
    os.makedirs(root, exist_ok=True)
    root = os.path.join(root, "rr_selftest_%d" % os.getpid())
    os.makedirs(root, exist_ok=True)
    scratch = os.path.join(root, "_scratch")
    os.makedirs(scratch, exist_ok=True)
    results = []

    def report(name, ok, detail):
        results.append((name, bool(ok), detail))
        print("  [%s] %-42s %s" % ("PASS" if ok else "FAIL", name, detail))

    def opts(**kw):
        base = dict(full=False, fast=True, debug=False, scratch=scratch,
                    no_narrative=True, no_plots=True)
        base.update(kw)
        return argparse.Namespace(**base)

    listings = {}

    def mk(name, receipt, **kw):
        """_mk_run + record the directory listing BEFORE any report reads it,
        so arm K can compare and actually fail on a stray file."""
        dd = _mk_run(root, name, receipt, **kw)
        listings[dd] = sorted(os.listdir(dd))
        return dd

    def quiet_main(args):
        """main() with its report text swallowed: the selftest asserts on the
        EXIT CODE, and printing four full reports would bury the arms."""
        saved, sys.stdout = sys.stdout, io.StringIO()
        try:
            return main(args)
        finally:
            sys.stdout = saved

    print("run_report.py selftest -- workdir %s" % root)

    # ---- arm A: a synthetic minimal run must produce the expected fields
    d = mk("SYNTH1", SYNTH_RECEIPT)
    try:
        rep = Report(d, opts()).build()
        j = rep.j
        want = {
            "identity.tag": ("SYNTH1", j["identity"]["tag"]),
            "identity.grid_n": (32, j["identity"]["grid_n"]),
            "identity.N_total": (200, j["identity"]["N_total"]),
            "identity.steps": (111, j["identity"]["steps"]),
            "identity.config_hash": ("deadbeefcafe0001",
                                     j["identity"]["config_file_fnv1a64"]),
            "how_it_ended.class": ("NORMAL_COMPLETION", j["how_it_ended"]["class"]),
            "conservation.J.J0": (4.0, j["conservation"]["J"]["J0"]),
            "merger.contact": (12.5, j["merger_outcome"]["contact"]),
        }
        bad = ["%s want %r got %r" % (k, a, b) for k, (a, b) in want.items()
               if a != b]
        report("A synthetic run yields expected fields", not bad,
               "8 fields checked" if not bad else "; ".join(bad))
    except Exception as exc:
        report("A synthetic run yields expected fields", False,
               "%s: %s" % (type(exc).__name__, exc))

    # ---- arm B: every required section is present and none is silent
    try:
        rep = Report(d, opts()).build()
        text = rep.o.text()
        heads = [" %d. " % i for i in range(1, 11)]
        missing = [h for h in heads if h not in text]
        report("B all ten sections printed", not missing,
               "sections 1-10 present" if not missing
               else "missing %s" % missing)
    except Exception as exc:
        report("B all ten sections printed", False, str(exc))

    # ---- arm C: a directory with no receipt must exit 2
    empty = os.path.join(root, "NOT_A_RUN")
    os.makedirs(empty, exist_ok=True)
    with open(os.path.join(empty, "notes.txt"), "w") as fh:
        fh.write("hello")
    code = quiet_main([empty, "--fast", "--no-narrative", "--scratch", scratch])
    report("C missing receipt exits 2", code == 2, "exit code %s" % code)

    # ---- arm D: an INSTRUMENT ENDPOINT must not be classed as a failure
    r2 = dict(SYNTH_RECEIPT, tag="SYNTH_COLLAPSE",
              stop_reason="collapse_imminent", blew_up=True,
              collapse_detected=True)
    d2 = mk("SYNTH_COLLAPSE", r2,
                 info={"collapse": {"detector_armed": True, "detected": True,
                                    "t": 42.0, "t_ms": 0.207,
                                    "criterion": "alpha_min < 0.25"}})
    try:
        j = Report(d2, opts()).build().j["how_it_ended"]
        ok = (j["class"] == "INSTRUMENT_ENDPOINT" and
              j["headline"].startswith("(b)") and j["class"] != "FAILURE")
        report("D collapse_imminent classed as instrument", ok,
               "class=%s" % j["class"])
    except Exception as exc:
        report("D collapse_imminent classed as instrument", False, str(exc))

    # ---- arm E: the CONTROL -- a genuine failure must be classed FAILURE.
    #      Without this arm, arm D would pass for a classifier that says
    #      "instrument endpoint" for everything.
    r3 = dict(SYNTH_RECEIPT, tag="SYNTH_DIVERGED", stop_reason="diverged",
              blew_up=True)
    d3 = mk("SYNTH_DIVERGED", r3)
    try:
        j = Report(d3, opts()).build().j["how_it_ended"]
        ok = j["class"] == "FAILURE"
        report("E control: diverged classed as FAILURE", ok,
               "class=%s" % j["class"])
    except Exception as exc:
        report("E control: diverged classed as FAILURE", False, str(exc))

    # ---- arm F: endpoint_replay_final_failed is an instrument endpoint
    r4 = dict(SYNTH_RECEIPT, tag="SYNTH_REPLAY",
              stop_reason="endpoint_replay_final_failed", blew_up=True)
    d4 = mk("SYNTH_REPLAY", r4)
    try:
        j = Report(d4, opts()).build().j["how_it_ended"]
        ok = j["class"] == "INSTRUMENT_ENDPOINT" and j["completed_boundary_stop"]
        report("F endpoint_replay_* is an instrument endpoint", ok,
               "class=%s salvage=%s" % (j["class"], j["completed_boundary_stop"]))
    except Exception as exc:
        report("F endpoint_replay_* is an instrument endpoint", False, str(exc))

    # ---- arm G: the write guard must actually block a write into a run dir
    probe = os.path.join(d, "GUARD_PROBE.txt")
    blocked = False
    read_ok = False
    try:
        with WriteGuard([scratch]):
            try:
                with open(probe, "w") as fh:
                    fh.write("x")
            except PermissionError:
                blocked = True
            with open(os.path.join(d, "run_info.json"), "r") as fh:
                read_ok = bool(fh.read())
            with open(os.path.join(scratch, "allowed.txt"), "w") as fh:
                fh.write("ok")
    except Exception as exc:
        report("G write guard blocks run-dir writes", False, str(exc))
    else:
        report("G write guard blocks run-dir writes",
               blocked and read_ok and not os.path.exists(probe),
               "blocked=%s reads_still_work=%s no_file_created=%s"
               % (blocked, read_ok, not os.path.exists(probe)))

    # ---- arm H: a run with no snapshots / no gw.csv must not traceback and
    #      must say SKIPPED rather than print nothing
    try:
        rep = Report(d, opts()).build()
        text = rep.o.text()
        ok = ("SKIPPED / NOT_EVALUABLE" in text and
              rep.j["ejecta"].get("status") == "SKIPPED")
        report("H empty run degrades to SKIPPED, no traceback", ok,
               "ejecta status=%s" % rep.j["ejecta"].get("status"))
    except Exception as exc:
        report("H empty run degrades to SKIPPED, no traceback", False, str(exc))

    # ---- arm I: a corrupt receipt must refuse (exit 2), not half-report
    d5 = os.path.join(root, "SYNTH_CORRUPT")
    os.makedirs(d5, exist_ok=True)
    with open(os.path.join(d5, "run_info.json"), "w") as fh:
        json.dump({"tag": "C", "route": "xcfc", "relativistic": True,
                   "science_receipt": "C.json"}, fh)
    with open(os.path.join(d5, "C.json"), "w") as fh:
        fh.write("{not json at all")
    code = quiet_main([d5, "--fast", "--no-narrative", "--scratch", scratch])
    report("I corrupt receipt exits 2", code == 2, "exit code %s" % code)

    # ---- arm J: --report writes valid JSON carrying the provenance blocks
    rjson = os.path.join(scratch, "arm_j.json")
    code = quiet_main([d, "--fast", "--no-narrative", "--scratch", scratch,
                       "--report", rjson,
                       "--out", os.path.join(scratch, "arm_j.txt")])
    try:
        obj = json.load(open(rjson))
        need = ["identity", "how_it_ended", "physics_armed", "conservation",
                "merger_outcome", "ejecta", "gravitational_waves", "rotation",
                "tidal", "subtools", "skipped", "summary_paragraph"]
        miss = [k for k in need if k not in obj]
        report("J --report emits every section block", code == 0 and not miss,
               "exit %s, missing %s" % (code, miss or "none"))
    except Exception as exc:
        report("J --report emits every section block", False, str(exc))

    # ---- arm L: a directory whose only JSON is NOT an evolve receipt (the
    #      t=0 check artifact shape that 24 directories under runs/ have) must
    #      REFUSE.  Control: arm A's real receipt in the same shape of
    #      directory reports fine, so this cannot pass by refusing everything.
    d6 = os.path.join(root, "T0_ARTIFACT")
    os.makedirs(d6, exist_ok=True)
    with open(os.path.join(d6, "t0.json"), "w", encoding="utf-8") as fh:
        json.dump({"test": "t0", "star_M": 1.35, "star_R": 7.9,
                   "t0b_static_max_v": 1e-9, "t0c_vs_static_forces_rel": 1e-7},
                  fh)
    code = quiet_main([d6, "--fast", "--no-narrative", "--scratch", scratch])
    report("L t=0 check artifact refuses (exit 2)", code == 2,
           "exit code %s" % code)

    # ---- arm M: a receipt whose key fields are NaN/inf must not be turned
    #      into physics claims.  NaN compares False against every bound, so an
    #      ungated classifier reports "DID NOT MERGE" and "WELL ABOVE the 1%
    #      tier" from a non-measurement.
    #      TWO sub-cases, because each gate must be exercised separately: (a)
    #      the contact separation itself is unformable (NaN Rbar), (b) the
    #      contact separation is PERFECTLY FINE and only the final separation
    #      is NaN -- (b) is the one an `is not None` test lets through, and it
    #      is the one that prints "DID NOT MERGE" about a non-measurement.
    nan = float("nan")
    r7 = dict(SYNTH_RECEIPT, tag="SYNTH_NAN", binary_sep_end=nan,
              star_A_Rbar=nan, hold_dJ_rel_end=nan,
              hold_dJ_balance_residual_over_J0=float("inf"),
              M_adm_falloff_sphavg_rel_drift=nan, alpha_min_run=nan)
    d7 = mk("SYNTH_NAN", r7)
    r7b = dict(SYNTH_RECEIPT, tag="SYNTH_NAN_SEP", binary_sep_end=nan)
    d7b = mk("SYNTH_NAN_SEP", r7b)
    try:
        rep = Report(d7, opts()).build()
        text = rep.o.text()
        mo = rep.j["merger_outcome"]
        rep_b = Report(d7b, opts()).build()
        mo_b = rep_b.j["merger_outcome"]
        bad = []
        if mo.get("verdict") != "NOT_EVALUABLE":
            bad.append("(a) merger verdict is %r, not NOT_EVALUABLE"
                       % mo.get("verdict"))
        if not isfin(mo_b.get("contact")):
            bad.append("(b) test is vacuous: the contact separation is not "
                       "finite, so the sep_end gate was never reached")
        if mo_b.get("verdict") != "NOT_EVALUABLE":
            bad.append("(b) NaN sep_end with a FINITE contact gave verdict "
                       "%r instead of NOT_EVALUABLE" % mo_b.get("verdict"))
        if "science tier" in text and "NON-FINITE" not in text:
            bad.append("a tier verdict was printed with no non-finite marker")
        if "nan%" in text or "inf%" in text:
            bad.append("a bare nan%/inf% number was printed")
        report("M non-finite receipt fields make no claims", not bad,
               "both sub-cases NOT_EVALUABLE (contact %s finite in (b))"
               % ("is" if isfin(mo_b.get("contact")) else "is NOT")
               if not bad else "; ".join(bad))
    except Exception as exc:
        report("M non-finite receipt fields make no claims", False,
               "%s: %s" % (type(exc).__name__, exc))

    # ---- arm P: a receipt that IS a receipt (mode, receipt_argv) but records
    #      NO stop_reason must NOT be called a normal completion.  This is the
    #      classifier defect on its own, independent of the arm-L shape check:
    #      NORMAL_STOPS used to contain None, so every stop-less JSON printed
    #      "CLASS NORMAL_COMPLETION -- the run reached the requested end time".
    r10 = {k: v for k, v in SYNTH_RECEIPT.items() if k != "stop_reason"}
    r10["tag"] = "SYNTH_NOSTOP"
    d10 = mk("SYNTH_NOSTOP", r10)
    try:
        jh = Report(d10, opts()).build().j["how_it_ended"]
        ok = (jh["class"] == "UNKNOWN" and
              not jh["completed_boundary_stop"] and
              "NORMAL" not in jh["headline"].upper())
        report("P missing stop_reason is UNKNOWN, not normal", ok,
               "class=%s salvage=%s" % (jh["class"],
                                        jh["completed_boundary_stop"]))
    except Exception as exc:
        report("P missing stop_reason is UNKNOWN, not normal", False, str(exc))

    # ---- arm N: the completed-boundary flag must follow the SOURCE
    #      whitelist, not the instrument-endpoint table.  Matched pair:
    #      collapse_imminent IS on it, rr_bt_operator_refused is NOT
    #      (src/xcfc_main.cpp:11735-11739 says every fatal bt25 refusal gets
    #      the compact receipt instead).  N fails if either half is wrong.
    r8 = dict(SYNTH_RECEIPT, tag="SYNTH_RRBT",
              stop_reason="rr_bt_operator_refused", blew_up=True)
    d8 = mk("SYNTH_RRBT", r8)
    try:
        a = Report(d2, opts()).build().j["how_it_ended"]
        b = Report(d8, opts()).build().j["how_it_ended"]
        ok = (a["completed_boundary_stop"] is True and
              b["completed_boundary_stop"] is False and
              b["class"] == "INSTRUMENT_ENDPOINT")
        report("N salvage flag follows the source whitelist", ok,
               "collapse_imminent=%s rr_bt_operator_refused=%s (class %s)"
               % (a["completed_boundary_stop"], b["completed_boundary_stop"],
                  b["class"]))
    except Exception as exc:
        report("N salvage flag follows the source whitelist", False, str(exc))

    # ---- arm O: the burn-front instrument must actually run when the run has
    #      burn_ignitions.csv (it is named in the module docstring; before this
    #      it was only reachable through explain_run, whose cache WRITE the
    #      guard blocks, so the verdict was lost).
    rows = ["t,index,x,y,z,rho_fuel,u_fuel,v_front_local,psi,alpha,W"]
    for k in range(12):
        rows.append("%.4f,%d,%.4f,0,0,3e-3,1e-2,0.01,1.12,0.72,1.0"
                    % (100.0 + 0.5 * k, k, 0.1 * k))
    r9 = dict(SYNTH_RECEIPT, tag="SYNTH_BURN", combustion_selected=True,
              combustion_speed_law="constant_local",
              combustion_constant_local_speed=0.01)
    d9 = mk("SYNTH_BURN", r9,
                 files=(("burn_ignitions.csv", "\n".join(rows) + "\n"),))
    try:
        jb = Report(d9, opts()).build().j["physics_armed"]["burnfront"]
        ok = (jb.get("status") == "OK" and jb.get("events") == 12 and
              (jb.get("delivered_coordinate_speed") or {}).get("n"))
        report("O burn-front instrument runs on burn_ignitions.csv", ok,
               "status=%s events=%s" % (jb.get("status"), jb.get("events")))
    except Exception as exc:
        report("O burn-front instrument runs on burn_ignitions.csv", False,
               "%s: %s" % (type(exc).__name__, exc))

    # ---- arm Q: THE PLOT WRITE CONTRACT, as a matched pair.  The report is
    #      allowed to leave exactly two files in a run directory, so this arm
    #      requires BOTH halves: the whitelisted name must land, and a
    #      neighbouring name in the SAME directory must still raise. Without
    #      the second half a guard that permits everything would pass; without
    #      the first, a guard that permits nothing would.
    #      It then drives the real section-7 path end to end on a synthetic
    #      flux csv/json pair, because a plot feature that is never rendered
    #      in the selftest is an untested feature.
    #      The literal pair below is PINNED here on purpose: arm K uses
    #      PLOT_WHITELIST as its oracle, so widening that tuple would make
    #      arm K bless a third file silently. This is the control for that.
    CONTRACT = ("gw_profile.png", "gw_spectrogram.png")
    if tuple(PLOT_WHITELIST) != CONTRACT:
        report("Q whitelist is exactly the two documented plot files", False,
               "PLOT_WHITELIST = %r, but the docstring, --help and the "
               "read-only claim all promise %r" % (PLOT_WHITELIST, CONTRACT))
    else:
        report("Q whitelist is exactly the two documented plot files", True,
               "%s, %s" % CONTRACT)
    d11 = mk("SYNTH_GWPLOT", dict(SYNTH_RECEIPT, tag="SYNTH_GWPLOT",
                                  gw_extraction_model="constraint_source"))
    probe_ok = probe_refused = False
    try:
        with WriteGuard([scratch], [os.path.join(d11, PLOT_WHITELIST[0])]):
            with open(os.path.join(d11, PLOT_WHITELIST[0]), "wb") as fh:
                fh.write(b"\x89PNG placeholder")
            probe_ok = True
            for evil in (PLOT_WHITELIST[0] + ".bak", "gw_plot.json",
                         PLOT_WHITELIST[1].replace(".png", ".PNG.txt")):
                try:
                    with open(os.path.join(d11, evil), "w") as fh:
                        fh.write("x")
                except PermissionError:
                    probe_refused = True
                else:
                    probe_refused = False
                    break
    except Exception as exc:                     # noqa: BLE001
        report("Q1 plot whitelist: allows 2, refuses the rest", False,
               str(exc))
    else:
        made = [f for f in PLOT_WHITELIST if os.path.exists(
            os.path.join(d11, f))]
        strayed = [f for f in os.listdir(d11)
                   if f not in listings[d11] and f not in PLOT_WHITELIST]
        report("Q1 plot whitelist: allows 2, refuses the rest",
               probe_ok and probe_refused and made == [PLOT_WHITELIST[0]]
               and not strayed,
               "whitelisted write ok=%s, non-whitelisted refused=%s, "
               "created=%s, stray=%s"
               % (probe_ok, probe_refused, made, strayed or "none"))

    # ---- arm Q2: the plots are actually DRAWN, through the same code path
    #      section 7 uses, and land only on the whitelisted names.
    try:
        import xcfc_gw_plot as _XP
        import numpy as _np
        n = 400
        tt = _np.arange(n, dtype=float) * 0.5
        fcode = 0.02
        rhp = 0.3 * _np.sin(2.0 * _np.pi * fcode * tt)
        rhc = 0.3 * _np.cos(2.0 * _np.pi * fcode * tt)
        fe = 1.0e-4 * (1.0 + 0.5 * _np.sin(0.05 * tt))
        fj = 2.0e-3 * (1.0 + 0.5 * _np.cos(0.05 * tt))
        edge = 5
        cpath = os.path.join(scratch, "arm_q_flux.csv")
        rpath = os.path.join(scratch, "arm_q_flux.json")
        with open(cpath, "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh)
            wr.writerow(["t", "F_E_out", "F_Jz_out", "rh_plus_z",
                         "rh_cross_z"])
            for k in range(n):
                wr.writerow([tt[k], fe[k], fj[k], rhp[k], rhc[k]])
        mask = (tt >= tt[edge]) & (tt <= tt[n - 1 - edge])
        e_pr = float(_XP.cumulative_trapezoid(tt[mask], fe[mask])[-1])
        j_pr = float(_XP.cumulative_trapezoid(tt[mask], fj[mask])[-1])
        with open(rpath, "w", encoding="utf-8") as fh:
            json.dump({"samples": n, "t_start": float(tt[0]),
                       "t_end": float(tt[-1]),
                       "t_primary_start": float(tt[edge]),
                       "t_primary_end": float(tt[n - 1 - edge]),
                       "primary_excludes_edge_samples_each_side": edge,
                       "E_GW_out_primary": e_pr,
                       "J_GW_out_primary_xyz": [0.0, 0.0, j_pr],
                       "campaign_certified": False,
                       "constraint_source_consistent_all": True}, fh)
        d12 = mk("SYNTH_GWPLOT2", dict(SYNTH_RECEIPT, tag="SYNTH_GWPLOT2",
                                       gw_extraction_model="constraint_source"))
        prof = os.path.join(d12, PLOT_WHITELIST[0])
        spec = os.path.join(d12, PLOT_WHITELIST[1])
        import matplotlib as _mpl
        roots = [scratch]
        for _fn in ("get_cachedir", "get_configdir"):
            try:
                roots.append(getattr(_mpl, _fn)())
            except Exception:                    # noqa: BLE001
                pass
        _saved, sys.stdout = sys.stdout, io.StringIO()
        try:
            with WriteGuard(roots, [prof, spec]):
                rc = _XP.main(["--run", d12, "--flux-csv", cpath,
                               "--report", rpath, "--profile-out", prof,
                               "--spectrogram-out", spec, "--metadata-out",
                               os.path.join(scratch, "arm_q_meta.json"),
                               "--window-code", "60"])
        finally:
            sys.stdout = _saved
        strayed = [f for f in os.listdir(d12)
                   if f not in listings[d12] and f not in PLOT_WHITELIST]
        sizes = [os.path.getsize(p) for p in (prof, spec)
                 if os.path.exists(p)]
        report("Q2 GW plots render to the whitelisted paths only",
               rc == 0 and len(sizes) == 2 and min(sizes) > 5000
               and not strayed,
               "exit=%s, png bytes=%s, stray=%s"
               % (rc, sizes, strayed or "none"))
    except Exception as exc:                     # noqa: BLE001
        report("Q2 GW plots render to the whitelisted paths only", False,
               "%s: %s" % (type(exc).__name__, exc))

    # ---- arm R: the unit layer.  Three INDEPENDENT anchors (the same ones
    #      analysis/reader.py self-checks against) plus a refusal control: a
    #      formatter that silently prints a bare code number for an unknown
    #      kind would let a unitless claim through, so cp() must raise.
    bad = []
    if not UNITS_OK:
        bad.append("analysis/reader.py did not import (%s), so this report "
                   "cannot print physical units at all" % _UNITS_REASON)
    else:
        anchors = [("1 code length = 1.4766250 km", KM_PER_CODE, 1.4766250,
                    1e-7),
                   ("1 code time = 4.9254909e-3 ms", T0_MS, 4.9254909e-3,
                    1e-7),
                   ("1 code density = 6.17583e17 g/cm^3", RHO_U_CGS,
                    6.17583e17, 1e-5),
                   ("1 code velocity = 299792.458 km/s",
                    float(_RD.v_to_kms(1.0)), 299792.458, 1e-12)]
        for name, got, want, tol in anchors:
            if abs(got / want - 1.0) > tol:
                bad.append("%s: got %.10g (rel %.3g)"
                           % (name, got, abs(got / want - 1.0)))
        if "km" not in (cp(1.0, "length", ("km",)) or ""):
            bad.append("cp() dropped the physical column for a length")
        if "code" not in (cp(1.0, "length", ("km",)) or ""):
            bad.append("cp() dropped the CODE value, which is the one with "
                       "provenance")
        for kind, unit in (("furlongs", None), ("length", "furlongs")):
            try:
                cp(1.0, kind, (unit,) if unit else None)
            except ValueError:
                pass
            else:
                bad.append("cp() accepted kind=%r unit=%r instead of raising"
                           % (kind, unit))
        if dl(0.5) != "0.5 (dimensionless)":
            bad.append("dl() does not mark a pure number dimensionless")
    report("R unit conversions anchored to reader.py", not bad,
           "4 anchors + 2 refusal controls" if not bad else "; ".join(bad))

    # ---- arm K: NOTHING was written into any synthetic run directory except
    #      the two whitelisted plot files.  The listing is compared against the
    #      one taken BEFORE the reports ran.  The earlier version of this arm
    #      ignored every *.json, which is exactly the extension the sub-tools
    #      write (burnfront_verdict.json, omega_<TAG>.json, gw_flux.json) --
    #      so it could not fail for the only writes that actually happen.
    #      It now also fails on a DELETION, and on any new name that is not
    #      exactly one of PLOT_WHITELIST.
    stray = []
    allowed = []
    for dd, before in listings.items():
        after = sorted(os.listdir(dd))
        for f in after:
            if f in before:
                continue
            (allowed if f in PLOT_WHITELIST else stray).append(
                "%s: +%s" % (dd, f))
        stray += ["%s: -%s" % (dd, f) for f in before if f not in after]
    report("K only the whitelisted plot files were created", not stray,
           "%d directories compared before/after; whitelisted additions: %s; "
           "stray: %s" % (len(listings), allowed or "none", stray or "none"))

    ok = all(r[1] for r in results)
    print("")
    print("  %d/%d arms passed -- %s" % (sum(1 for r in results if r[1]),
                                         len(results),
                                         "PASS" if ok else "FAIL"))
    if not keep:
        shutil.rmtree(root, ignore_errors=True)
    else:
        print("  workdir kept: %s" % root)
    return 0 if ok else 1


# ===========================================================================
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="One command: every instrument this repository has, on one "
                    "run directory.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rundir", nargs="?", default=None,
                    help="the run directory, e.g. runs/MYRUN")
    ap.add_argument("--full", action="store_true",
                    help="remove every cost cap (stride 1 for Omega, no gw.csv "
                         "row cap, no snapshot cap)")
    ap.add_argument("--fast", action="store_true",
                    help="skip every capped sub-tool; receipts, the one-frame "
                         "tools and the analytic tidal side only")
    ap.add_argument("--report", default=None,
                    help="write the whole report as JSON here")
    ap.add_argument("--out", default=None,
                    help="mirror the terminal text to this file")
    ap.add_argument("--no-narrative", action="store_true",
                    help="suppress the tools/explain_run.py appendix")
    ap.add_argument("--no-plots", action="store_true",
                    help="STRICT READ-ONLY: do not draw the section-7 GW "
                         "plots. Without this flag the report writes exactly "
                         "two files into the run directory -- gw_profile.png "
                         "and gw_spectrogram.png -- and nothing else; every "
                         "other write, including that tool's gw_plot.json, is "
                         "refused by the write guard and sent to --scratch.")
    ap.add_argument("--scratch", default=None,
                    help="directory for sub-tool scratch receipts "
                         "(default: a temporary directory)")
    ap.add_argument("--debug", action="store_true",
                    help="print sub-tool tracebacks to stderr")
    ap.add_argument("--selftest", action="store_true",
                    help="run the self-tests and exit 0 only if all arms pass")
    ap.add_argument("--selftest-dir", default=None,
                    help="where the selftest builds its synthetic runs")
    ap.add_argument("--keep-selftest", action="store_true")
    a = ap.parse_args(argv)

    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, ValueError):
        pass

    if a.selftest:
        return selftest(a.selftest_dir, a.keep_selftest)
    if not a.rundir:
        ap.print_usage()
        print("REFUSED: a run directory is required (or --selftest).")
        return 2
    if a.full and a.fast:
        print("REFUSED: --full and --fast contradict each other.")
        return 2

    tmp = None
    if not a.scratch:
        tmp = tempfile.mkdtemp(prefix="run_report_")
        a.scratch = tmp
    os.makedirs(a.scratch, exist_ok=True)

    try:
        rep = Report(a.rundir, a).build()
    except Refuse as exc:
        print("REFUSED: %s" % exc)
        if tmp:
            shutil.rmtree(tmp, ignore_errors=True)
        return 2
    except Exception as exc:                    # never a traceback at the user
        print("REFUSED: run_report.py could not read %s -- %s: %s"
              % (a.rundir, type(exc).__name__, exc))
        if a.debug:
            traceback.print_exc()
        if tmp:
            shutil.rmtree(tmp, ignore_errors=True)
        return 2

    text = rep.o.text()
    sys.stdout.write(text)
    if a.out:
        try:
            with open(a.out, "w", encoding="utf-8") as fh:
                fh.write(text)
            print("\nwrote %s" % a.out)
        except OSError as exc:
            print("\ncould not write %s: %s" % (a.out, exc))
    if a.report:
        try:
            with open(a.report, "w", encoding="utf-8") as fh:
                json.dump(rep.j, fh, indent=2, default=str)
            print("wrote %s" % a.report)
        except OSError as exc:
            print("could not write %s: %s" % (a.report, exc))
    if tmp:
        shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
