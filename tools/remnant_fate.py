# remnant_fate.py — is the remnant OSCILLATING about an equilibrium, or is it
# RUNNING AWAY toward collapse?
#
# WHY THIS EXISTS, and why it is not a threshold.
# The collapse detector in the evolver watches the minimum lapse and stops at a
# FIXED value (0.25).  That works — it caught the first merger's collapse nine
# time units before the run would otherwise have died — but it is a fixed cut on
# a GAUGE-DEPENDENT quantity, and it cannot be right at every rotation rate: a
# rapidly rotating remnant is held up at a deeper potential than a static one,
# so the same lapse means different things for different stars.  The owner's
# objection, and it is correct.
#
# This tool answers the same question with no threshold and no critical density,
# using the one statement that does not care how the star is supported:
#
#     a star that is STABLE oscillates about an equilibrium;
#     a star that is COLLAPSING rises monotonically and does not come back.
#
# So the classification is STRUCTURAL — sign reversals of d(rho_c)/dt, and how
# much of the window is spent going one way — not a comparison against any
# critical value.  Rotation, thermal support and EOS stiffness all change WHERE
# the equilibrium is; none of them change the fact that a stable star returns to
# it and a collapsing one does not.
#
# WHAT IT READS.  Preferentially the per-star recentred core densities in a run
# receipt (`hold_ts_rho_core_A/B`), which are the physically meaningful series.
# Failing that, the `rho_c` column of an evolver stdout log — that one is binned
# on the BOX ORIGIN, which is vacuum for a binary before contact, so the tool
# refuses to interpret anything before the first nonzero sample.
#
# WHAT IT CANNOT DO.  It sees the star, not the spacetime: it says "this object
# is running away", not "a horizon has formed".  The definitive statement needs
# an apparent-horizon finder (docs/FUTURE_UPDATES.md Sec. 9d).  It also cannot
# classify a window shorter than a few dynamical times — with too few samples
# after the merger it REFUSES rather than guessing from noise.
import argparse
import json
import os
import re
import sys

import numpy as np

# Minimum post-merger samples before a verdict is allowed.  Below this a
# monotone stretch is indistinguishable from half an oscillation.
MIN_SAMPLES = 60
# A reversal only counts if the excursion between consecutive turning points is
# above this fraction of the window's own amplitude, so that round-off wiggles
# on a monotone collapse cannot be counted as "oscillation".
REVERSAL_FRAC = 0.05


def from_receipt(path):
    with open(path) as f:
        d = json.load(f)
    t = d.get("hold_ts_t")
    a = d.get("hold_ts_rho_core_A")
    b = d.get("hold_ts_rho_core_B")
    if not t or not a:
        return None
    rho = (np.asarray(a, float) + np.asarray(b, float)) / 2.0 if b else \
        np.asarray(a, float)
    return np.asarray(t, float), rho, "per-star recentred core density (mean of A and B)"


_LOG = re.compile(r"\[evo\]\s+step\s+\d+\s+t\s+([-\d.eE+]+)\s+dt\s+[-\d.eE+]+"
                  r"\s+rho_c\s+([-\d.eE+]+)")


def from_log(path):
    ts, rs = [], []
    with open(path, errors="replace") as f:
        for line in f:
            m = _LOG.search(line)
            if m:
                ts.append(float(m.group(1)))
                rs.append(float(m.group(2)))
    if not ts:
        return None
    t, r = np.asarray(ts), np.asarray(rs)
    keep = r > 0.0          # origin-binned: vacuum before contact, see header
    if keep.sum() < 2:
        return None
    return t[keep], r[keep], "origin-binned central density from the stdout log"


def classify(t, rho, tail_frac=0.5):
    """Structural verdict on the last `tail_frac` of the series."""
    n = len(t)
    i0 = int(n * (1.0 - tail_frac))
    tw, rw = t[i0:], rho[i0:]
    if len(tw) < MIN_SAMPLES:
        return {"verdict": "NOT_EVALUABLE",
                "why": "only %d samples in the analysis window (need %d): a "
                       "monotone stretch this short is indistinguishable from "
                       "half an oscillation" % (len(tw), MIN_SAMPLES)}
    amp = float(rw.max() - rw.min())
    # Turning points of a lightly smoothed series: reversals of the sign of the
    # increment, keeping only excursions worth a fraction of the amplitude.
    k = max(3, len(rw) // 50)
    ker = np.ones(k) / k
    sm = np.convolve(rw, ker, mode="valid")
    d = np.diff(sm)
    sign = np.sign(d)
    turns, last_extreme, cur = 0, sm[0], sign[0] if len(sign) else 0.0
    for i in range(1, len(sign)):
        if sign[i] != 0 and sign[i] != cur:
            if abs(sm[i] - last_extreme) > REVERSAL_FRAC * max(amp, 1e-300):
                turns += 1
                last_extreme, cur = sm[i], sign[i]
    # Net trend over the window, normalised by its own mean level.
    slope = float(np.polyfit(tw, rw, 1)[0])
    rel_rise = float((rw[-1] - rw[0]) / max(abs(rw.mean()), 1e-300))
    monotone_frac = float((d > 0).mean()) if len(d) else 0.0
    if turns >= 2:
        v, why = "OSCILLATING", (
            "%d turning points in the window: the object returns toward an "
            "equilibrium rather than running away" % turns)
    elif rel_rise > 0.0 and monotone_frac > 0.9:
        v, why = "RUNAWAY", (
            "no reversals and %.0f%% of the window rising: the central density "
            "climbs and does not come back" % (100 * monotone_frac))
    elif rel_rise < 0.0 and monotone_frac < 0.1:
        v, why = "EXPANDING", (
            "no reversals and %.0f%% of the window falling: the object is "
            "dispersing, not collapsing" % (100 * (1 - monotone_frac)))
    else:
        v, why = "INDETERMINATE", (
            "%d reversals, %.0f%% rising, relative change %.2e: neither a "
            "clean oscillation nor a clean runaway" % (turns, 100 * monotone_frac,
                                                       rel_rise))
    return {"verdict": v, "why": why, "turning_points": turns,
            "monotone_rising_fraction": monotone_frac,
            "relative_change_over_window": rel_rise,
            "slope_per_unit_t": slope,
            "window_t": [float(tw[0]), float(tw[-1])],
            "window_samples": len(tw),
            "amplitude_over_mean": float(amp / max(abs(rw.mean()), 1e-300))}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--receipt", help="run receipt JSON with hold_ts_* series")
    ap.add_argument("--log", help="evolver stdout log (fallback source)")
    ap.add_argument("--tail-frac", type=float, default=0.5,
                    help="fraction of the series to classify (default: the "
                         "second half, which for a merger run is post-contact)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    src = None
    if a.receipt:
        src = from_receipt(a.receipt)
    if src is None and a.log:
        src = from_log(a.log)
    if src is None:
        sys.exit("REFUSED: no usable density series in the given inputs "
                 "(receipt needs hold_ts_rho_core_A; log needs [evo] lines "
                 "with a nonzero rho_c)")
    t, rho, what = src
    rep = {"_generated_by": "tools/remnant_fate.py",
           "_what": "structural, threshold-free classification of a remnant's "
                    "fate: oscillation about an equilibrium versus monotone "
                    "runaway toward collapse",
           "source": a.receipt or a.log, "series": what,
           "n_samples_total": len(t), "t_range": [float(t[0]), float(t[-1])]}
    rep.update(classify(t, rho, a.tail_frac))
    rep["caveat"] = ("this sees the STAR, not the spacetime: a RUNAWAY verdict "
                     "says the object is collapsing, not that a horizon has "
                     "formed. The definitive test is an apparent-horizon "
                     "finder (docs/FUTURE_UPDATES.md Sec. 9d).")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(rep, f, indent=1)
    print("wrote", a.out)
    print("  source   :", what)
    print("  window   : t = %.1f .. %.1f  (%d samples)"
          % (rep["window_t"][0], rep["window_t"][1], rep["window_samples"]))
    print("  turning  : %d" % rep.get("turning_points", -1))
    print("  rising   : %.0f%% of the window" %
          (100 * rep.get("monotone_rising_fraction", 0)))
    print("  VERDICT  : %s" % rep["verdict"])
    print("             %s" % rep["why"])


if __name__ == "__main__":
    main()
