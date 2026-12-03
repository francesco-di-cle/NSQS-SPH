#!/usr/bin/env python3
"""Full-matter quadrupole flux analysis for the XCFC binary route.

The evolution code writes ``gw.csv`` from the source of the Hamiltonian
constraint,

    rho_Q = E*/psi + Ahat_ij Ahat^ij/(16 pi psi^7),

which is both the constraint-volume ADM integrand and ``-2 S_psi`` in the
slow-motion CFC quadrupole used by Oechslin, Rosswog & Thielemann (2002).
This tool differentiates the six STF components locally and evaluates

    F_E    = (1/5) Q_ij^(3) Q_ij^(3),
    F_J_i  = (2/5) eps_ijk Q_jm^(2) Q_km^(3),

with positive values directed *out* of the simulated matter/near-zone system.

It is intentionally an extractor, not a radiation-reaction prescription.
Adding its flux to an already-applied RR ledger would double count radiation.
The local polynomial window/degree spread is reported because taking three
time derivatives of particle/grid data is a measurement with a real analysis
uncertainty, not an exact algebraic identity.

Usage examples
--------------
    python tools/xcfc_gw_flux.py runs/CASE/gw.csv
    python tools/xcfc_gw_flux.py runs/CASE/gw.csv --window 21 --degree 7
    python tools/xcfc_gw_flux.py runs/CASE/gw.csv --receipt runs/CASE/CASE.json \
        --report runs/CASE/gw_flux.json --flux-csv runs/CASE/gw_flux.csv
    python tools/xcfc_gw_flux.py --selftest

Only NumPy is required.  Fits use the actual (possibly nonuniform) sample
times; no constant-dt fiction is introduced.

A source-discontinuity guard (2026-08-19) runs on every analysis: a discrete
jump in the source -- matter leaving the metric grid, a re-grid, a dropped
particle block -- is smeared over one differentiation stencil and, because
F_E ~ |Q^(3)|^2 is positive definite, can only ADD energy.  Contaminated
samples are excluded from every flux integral and from the sliding-window
screens, the surviving intervals are named, and a run whose surviving
intervals cannot support the analysis is reported NOT_EVALUABLE rather than
as a number.  See ``_detect_source_discontinuities``.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import tempfile
from pathlib import Path
from typing import Iterable

import numpy as np


Q_NAMES = ("Qxx", "Qyy", "Qzz", "Qxy", "Qxz", "Qyz")
GW_COLUMNS = (
    "step", "t", "phase", "source_age_steps", "source_consistent",
    "M_q", "D_x", "D_y", "D_z", *Q_NAMES, "trace_abs", "J_endpoint",
    "dJ_rr_cum", "dEps_rr_cum",
)
GW_MODEL = "cfc_slow_motion_constraint_source_stf_quadrupole"
ORBITAL_PHASE_WINDOW = math.pi / 2.0
PATTERN_PHASE_WINDOW = 2.0 * ORBITAL_PHASE_WINDOW
# The m=2 phase is undefined when its amplitude is only roundoff relative to
# the full STF tensor.  This is an integrity floor, not a science tolerance.
PHASE_AMPLITUDE_REL_MIN = 1.0e-8

# --- source-discontinuity guard (2026-08-19) -------------------------------
# WHY.  The flux is built from causal/centred numerical time derivatives, and
# F_E = (1/5)|Q^(3)|^2 is POSITIVE DEFINITE.  A single discrete jump in the
# source is therefore not noise that averages out: it is smeared over one
# differentiation stencil and can only ACCUMULATE.  This is the same failure
# class the project recorded for the old bt25 Q^(5) design.
# MEASURED (2026-08-19, a quark star + neutron star merger test): one M_q step of
# -1.429e-3 at t = 389.93219 (matter left the metric grid; the run later
# stopped with mass_left_grid) put 99.6% of the reported energy into 23 of
# 4984 rows and returned E_GW_out_primary = 1818.2 Msun for a 2.667 Msun
# system -- 682x the total mass.
#
# CRITERION.  For each channel (source mass M_q, and the analysed quadrupole
# as ONE tensor) form the increments D_i = c[i+1]-c[i], the rates
# R_i = D_i/(t[i+1]-t[i]) and
#
#   baseline   B_i = mean( median(R[i-H:i]), median(R[i+1:i+1+H]) )
#   statistic  A_i = |R_i - B_i| * (t[i+1]-t[i])        [units of c]
#   scale      S   = median_i |D_i|                     [the run's own scale]
#   event      A_i > FACTOR * S
#
# The row itself is left OUT of its own baseline, so a bad row cannot defend
# itself, and both sides are median-filtered and averaged, so a LEVEL SHIFT
# (what matter leaving the grid looks like) trips as hard as an isolated
# spike.  The threshold is the data's own median absolute increment times a
# fixed factor -- never an absolute constant -- so it transfers between runs.
STEP_GUARD_BASELINE_HALF = 5
# CALIBRATION of the two factors, measured 2026-08-19 with H=5 on three real
# runs plus this file's own synthetic fixtures.  Reported as
# A_i/S (the statistic in units of the median absolute increment):
#
#   channel      real event            loudest measured NON-event excursion
#   M_q                285.8           8.68  (NS-NS test t=191.99, one-sided end)
#                                      7.76  (QS-QS test t=139.12)
#   quadrupole           7.22          0.74  (this file's coarsest fixture,
#                                             50 samples/orbit; curvature
#                                             leakage, scales as dt^2)
#                                      0.15  (launch transients)
#
# The factors below sit 4.6x / 3.4x above the loudest measured non-event and
# 7.1x / 2.9x below the measured real event.  They are deliberately biased
# towards sensitivity: a false positive costs excluded samples and is
# reported loudly, while a false negative is exactly the 682x defect.
STEP_GUARD_FACTOR_MASS = 40.0
STEP_GUARD_FACTOR_QUADRUPOLE = 2.5
# Beyond this excluded fraction of the primary interval the run is not a run
# with a hole in it any more, and the correct output is NOT_EVALUABLE.
STEP_GUARD_MAX_EXCLUDED_FRACTION = 0.10


def _q_norm(q6: np.ndarray) -> np.ndarray:
    """Frobenius norm of symmetric tensors stored as six components."""
    return np.sqrt(np.sum(q6[:, :3] * q6[:, :3], axis=1) +
                   2.0 * np.sum(q6[:, 3:] * q6[:, 3:], axis=1))


def _read_csv(path: Path) -> tuple[dict[str, np.ndarray], list[str]]:
    with path.open(newline="", encoding="utf-8") as f:
        reader=csv.DictReader(f)
        header=tuple(reader.fieldnames or ())
        rows = list(reader)
    if not rows:
        raise ValueError(f"{path}: no data rows")
    if header != GW_COLUMNS:
        missing=sorted(set(GW_COLUMNS)-set(header))
        extra=sorted(set(header)-set(GW_COLUMNS))
        detail=[]
        if missing: detail.append("missing="+",".join(missing))
        if extra: detail.append("extra="+",".join(extra))
        if not detail: detail.append("column order or duplicate header differs")
        raise ValueError(f"{path}: expected exact v1 gw.csv schema ({'; '.join(detail)})")
    names = set(header)

    numeric: dict[str, np.ndarray] = {}
    for key in ("step", "t", *Q_NAMES, "M_q", "D_x", "D_y", "D_z",
                "trace_abs", "source_age_steps", "source_consistent", "J_endpoint",
                "dJ_rr_cum", "dEps_rr_cum"):
        if key in names:
            try:
                numeric[key] = np.asarray([float(r[key]) for r in rows], dtype=float)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path}: non-numeric {key}") from exc
    phases = [r.get("phase", "unspecified") for r in rows]

    for key, values in numeric.items():
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{path}: non-finite {key}")

    step = numeric["step"]
    expected_step = np.arange(len(step), dtype=float)
    if not np.array_equal(step, expected_step):
        raise ValueError(
            f"{path}: step must be contiguous integer rows 0..{len(step)-1}")
    if "source_age_steps" in numeric:
        age = numeric["source_age_steps"]
        if np.any(age < 0.0) or not np.array_equal(age, np.rint(age)):
            raise ValueError(f"{path}: source_age_steps must be non-negative integers")
    if "source_consistent" in numeric and not np.all(
            (numeric["source_consistent"] == 0.0) |
            (numeric["source_consistent"] == 1.0)):
        raise ValueError(f"{path}: source_consistent must contain only 0 or 1")
    if np.any(numeric["M_q"] <= 0.0):
        raise ValueError(f"{path}: M_q must remain positive")

    t = numeric["t"]
    q = np.column_stack([numeric[k] for k in Q_NAMES])
    if len(t) < 7 or np.any(np.diff(t) <= 0.0):
        raise ValueError(f"{path}: need at least 7 strictly increasing samples")
    if phases[0] == "unspecified" or any(not p or "," in p for p in phases):
        raise ValueError(f"{path}: missing or malformed phase column")
    return numeric, phases


def _stf_outer(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """STF of a_i b_j + b_i a_j for row-vector series a,b."""
    sym = np.einsum("ni,nj->nij", a, b) + np.einsum("ni,nj->nij", b, a)
    tr3 = np.einsum("nii->n", sym) / 3.0
    for k in range(3):
        sym[:, k, k] -= tr3
    return sym


def _inertial_frame_quadrupole(
        t: np.ndarray, q6: np.ndarray, mass: np.ndarray, dipole: np.ndarray,
        fit_samples: int) -> tuple[np.ndarray, dict[str, object]]:
    """Translate raw moments to one inertial COM tangent fixed at launch.

    The reference is x_ref(t)=x0+v0(t-t0), fitted only over the launch block.
    It never follows the instantaneous centroid, which would be an accelerating
    noisy frame and could erase recoil or manufacture Q^(3).
    """
    n = len(t)
    fit_samples = max(3, min(int(fit_samples), n))
    if np.any(~np.isfinite(mass)) or np.any(mass <= 0.0):
        raise ValueError("M_q must remain finite and positive")
    com = dipole / mass[:, None]
    tref = t[:fit_samples] - t[0]
    x0 = np.empty(3)
    v0 = np.empty(3)
    for k in range(3):
        v0[k], x0[k] = np.polyfit(tref, com[:fit_samples, k], 1)
    a = x0[None, :] + (t - t[0])[:, None] * v0[None, :]

    qmat = _matrix(q6)
    # I'(a)=I-a D^T-D a^T+M aa^T.  Apply STF directly to the terms; Q is
    # already STF.  _stf_outer(a,a)=2 STF(aa), hence the factor 1/2.
    qmat = qmat - _stf_outer(a, dipole) + \
        0.5 * mass[:, None, None] * _stf_outer(a, a)
    qout = np.column_stack((qmat[:, 0, 0], qmat[:, 1, 1], qmat[:, 2, 2],
                            qmat[:, 0, 1], qmat[:, 0, 2], qmat[:, 1, 2]))
    residual = com - a
    info: dict[str, object] = {
        "name": "launch_com_inertial_tangent",
        "fit_samples": fit_samples,
        "x_ref_t0": x0.tolist(),
        "v_ref": v0.tolist(),
        "com_residual_rms": np.sqrt(np.mean(residual * residual, axis=0)).tolist(),
        "com_residual_abs_max": float(np.max(np.abs(residual))),
    }
    return qout, info


def _fit_derivatives(t: np.ndarray, q: np.ndarray, window: int,
                     degree: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return Q^(2), Q^(3), and local reconstruction residual at every row.

    The window is centred where possible and becomes one-sided only at the
    ends.  Edge values are useful controls but are not included in the primary
    integrated flux reported by :func:`analyse`.
    """
    n = len(t)
    if window < 7 or window % 2 == 0 or window > n:
        raise ValueError("window must be odd, >=7, and <= the sample count")
    if degree < 3 or degree >= window:
        raise ValueError("degree must satisfy 3 <= degree < window")
    half = window // 2
    q2 = np.empty_like(q)
    q3 = np.empty_like(q)
    resid = np.empty(n, dtype=float)
    for i in range(n):
        lo = max(0, min(i - half, n - window))
        hi = lo + window
        tw = t[lo:hi]
        worst = 0.0
        # One physical tensor scale for all six components.  Scaling each
        # component independently makes harmless Qxz/Qyz roundoff dominate a
        # planar waveform's fit residual.
        scale = max(float(np.max(_q_norm(q[lo:hi]))), 1e-300)
        for k in range(6):
            fit = np.polynomial.chebyshev.Chebyshev.fit(tw, q[lo:hi, k], degree)
            q2[i, k] = fit.deriv(2)(t[i])
            q3[i, k] = fit.deriv(3)(t[i])
            worst = max(worst,
                        float(np.max(np.abs(fit(tw) - q[lo:hi, k]))) / scale)
        resid[i] = worst
    return q2, q3, resid


def _matrix(q6: np.ndarray) -> np.ndarray:
    out = np.empty((len(q6), 3, 3), dtype=float)
    out[:, 0, 0] = q6[:, 0]
    out[:, 1, 1] = q6[:, 1]
    out[:, 2, 2] = q6[:, 2]
    out[:, 0, 1] = out[:, 1, 0] = q6[:, 3]
    out[:, 0, 2] = out[:, 2, 0] = q6[:, 4]
    out[:, 1, 2] = out[:, 2, 1] = q6[:, 5]
    return out


def _fluxes(q2: np.ndarray, q3: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a2, a3 = _matrix(q2), _matrix(q3)
    fe = np.einsum("nij,nij->n", a3, a3) / 5.0
    # F_J_i = (2/5) epsilon_ijk Q^(2)_jm Q^(3)_km.
    fj = np.empty((len(q2), 3), dtype=float)
    fj[:, 0] = (2.0 / 5.0) * np.einsum(
        "nm,nm->n", a2[:, 1, :], a3[:, 2, :]) - (2.0 / 5.0) * np.einsum(
        "nm,nm->n", a2[:, 2, :], a3[:, 1, :])
    fj[:, 1] = (2.0 / 5.0) * np.einsum(
        "nm,nm->n", a2[:, 2, :], a3[:, 0, :]) - (2.0 / 5.0) * np.einsum(
        "nm,nm->n", a2[:, 0, :], a3[:, 2, :])
    fj[:, 2] = (2.0 / 5.0) * np.einsum(
        "nm,nm->n", a2[:, 0, :], a3[:, 1, :]) - (2.0 / 5.0) * np.einsum(
        "nm,nm->n", a2[:, 1, :], a3[:, 0, :])
    return fe, fj


def _trap(y: np.ndarray, t: np.ndarray) -> np.ndarray | float:
    # NumPy 2 removed the old ``trapz`` spelling, while older project
    # environments predate ``trapezoid``.  Support both without SciPy.
    fn = getattr(np, "trapezoid", None)
    if fn is not None:
        return fn(y, t, axis=0)
    return np.trapz(y, t, axis=0)  # type: ignore[attr-defined]


def _hole_baseline(x: np.ndarray, half: int) -> np.ndarray:
    """Local median of a row's NEIGHBOURS, with the row itself left out.

    Leaving the row out is the whole point: a one-row anomaly must not be
    allowed to enter its own baseline and defend itself.  The two sides are
    median-filtered separately and averaged, so a level shift -- left and
    right sitting at different levels, which is what matter leaving the grid
    looks like -- is detected as strongly as an isolated spike.  At the two
    ends only one side exists and the baseline is that side alone, which is
    weaker evidence; see the guard's ``limitations`` field.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    out = np.empty_like(x)
    for i in range(n):
        parts = []
        if i > 0:
            parts.append(np.median(x[max(0, i - half):i], axis=0))
        if i + 1 < n:
            parts.append(np.median(x[i + 1:i + 1 + half], axis=0))
        out[i] = parts[0] if len(parts) == 1 else 0.5 * (parts[0] + parts[1])
    return out


def _step_statistic(t: np.ndarray, series: np.ndarray,
                    half: int) -> tuple[np.ndarray, float]:
    """Detrended per-increment jump amplitude and the scale to judge it by.

    A scalar series is treated directly; a six-column tensor series is
    reduced with ONE physical tensor norm.  Never per component: in a planar
    binary Qxz/Qyz are pure roundoff, and normalising each component by its
    own scale would let that roundoff dominate -- the same trap
    :func:`_fit_derivatives` avoids for its fit residual.
    """
    d = np.diff(series, axis=0)
    dt = np.diff(t)
    shape = dt if d.ndim == 1 else dt[:, None]
    rate = d / shape
    excess = (rate - _hole_baseline(rate, half)) * shape
    if d.ndim == 1:
        return np.abs(excess), float(np.median(np.abs(d)))
    return _q_norm(excess), float(np.median(_q_norm(d)))


def _detect_source_discontinuities(
        t: np.ndarray, mass: np.ndarray, q: np.ndarray, half: int,
        factor_mass: float, factor_quad: float,
        ) -> tuple[list[dict[str, object]], dict[str, object]]:
    """Find step-like source jumps inconsistent with the local smooth trend.

    Returns the merged event list (consecutive tripped increments are one
    physical event) and the per-channel evidence that produced it, including
    the scale, the threshold and the largest statistic seen -- so a run with
    NO events still publishes how close it came.
    """
    channels: dict[str, object] = {}
    tripped = np.zeros(max(len(t) - 1, 0), dtype=bool)
    per_channel: dict[str, np.ndarray] = {}
    for name, series, factor in (("M_q", mass, factor_mass),
                                 ("quadrupole_tensor", q, factor_quad)):
        amp, scale = _step_statistic(t, series, half)
        threshold = factor * scale
        # A degenerate scale (an exactly constant series) cannot be thresholded
        # against itself.  Refuse to detect on that channel and say so, rather
        # than dividing by zero or inventing an absolute constant.
        degenerate = not (scale > 0.0)
        hit = (amp > threshold) if not degenerate else np.zeros_like(amp, bool)
        imax = int(np.argmax(amp)) if len(amp) else -1
        channels[name] = {
            "scale_median_abs_increment": scale,
            "factor": factor,
            "threshold": (threshold if not degenerate else None),
            "degenerate_zero_scale": degenerate,
            "max_statistic": (float(amp[imax]) if imax >= 0 else None),
            "max_statistic_over_scale": (
                float(amp[imax] / scale) if (imax >= 0 and not degenerate)
                else None),
            "t_of_max_statistic": (float(t[imax + 1]) if imax >= 0 else None),
            "tripped_increments": int(np.count_nonzero(hit)),
        }
        per_channel[name] = amp
        tripped |= hit
    events: list[dict[str, object]] = []
    idx = np.flatnonzero(tripped)
    dM = np.diff(mass)
    dq = np.diff(q, axis=0)
    qn = _q_norm(dq)
    k = 0
    while k < len(idx):
        j0 = int(idx[k])
        j1 = j0
        while k + 1 < len(idx) and int(idx[k + 1]) == j1 + 1:
            k += 1
            j1 = int(idx[k])
        k += 1
        names = [n for n in ("M_q", "quadrupole_tensor")
                 if float(np.max(per_channel[n][j0:j1 + 1])) >
                 float(channels[n]["threshold"] or math.inf)]
        events.append({
            "first_increment_index": j0,
            "last_increment_index": j1,
            "t_before": float(t[j0]),
            "t_after": float(t[j1 + 1]),
            "channels": names,
            "M_q_signed_step": float(np.sum(dM[j0:j1 + 1])),
            "M_q_statistic_over_threshold": (
                float(np.max(per_channel["M_q"][j0:j1 + 1]) /
                      channels["M_q"]["threshold"])
                if channels["M_q"]["threshold"] else None),
            "quadrupole_step_frobenius": float(np.max(qn[j0:j1 + 1])),
            "quadrupole_statistic_over_threshold": (
                float(np.max(per_channel["quadrupole_tensor"][j0:j1 + 1]) /
                      channels["quadrupole_tensor"]["threshold"])
                if channels["quadrupole_tensor"]["threshold"] else None),
        })
    return events, channels


def _window_choices(n: int, window: int, degree: int) -> set[tuple[int, int]]:
    """The window/degree family :func:`_controls` differentiates with.

    Extracted so the contamination footprint and the control family can never
    disagree about the widest stencil in play.
    """
    choices: set[tuple[int, int]] = {(window, degree)}
    for dw in (-4, 4):
        w = window + dw
        if 7 <= w <= n and w % 2 == 1:
            choices.add((w, min(degree, w - 1)))
    for dd in (-2, 2):
        d = degree + dd
        if 3 <= d < window:
            choices.add((window, d))
    return choices


def _contaminated_rows(n: int, events: list[dict[str, object]],
                       window: int) -> np.ndarray:
    """Rows whose differentiation stencil OVERLAPS a detected event.

    ``window`` is the WIDEST stencil in the control family, so the mask is a
    superset of every individual differentiator's contamination: fail-closed.
    A stencil [lo, lo+window) sees increment j only if it holds both row j
    and row j+1, i.e. lo <= j <= lo+window-2.
    """
    bad = np.zeros(n, dtype=bool)
    half = window // 2
    for ev in events:
        j0 = int(ev["first_increment_index"])
        j1 = int(ev["last_increment_index"])
        for i in range(n):
            lo = max(0, min(i - half, n - window))
            if lo <= j1 and lo + window - 2 >= j0:
                bad[i] = True
    return bad


def _valid_segments(lo: int, hi: int, bad: np.ndarray, min_samples: int
                    ) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """Split [lo,hi] on contaminated rows; drop sub-stencil-length pieces."""
    runs: list[tuple[int, int]] = []
    start = -1
    for i in range(lo, hi + 1):
        if bad[i]:
            if start >= 0:
                runs.append((start, i - 1))
                start = -1
        elif start < 0:
            start = i
    if start >= 0:
        runs.append((start, hi))
    kept = [s for s in runs if s[1] - s[0] + 1 >= min_samples]
    dropped = [s for s in runs if s[1] - s[0] + 1 < min_samples]
    return kept, dropped


def _sum_trap(y: np.ndarray, t: np.ndarray,
              segments: list[tuple[int, int]]) -> np.ndarray | float | None:
    """Integrate over disjoint index segments.  Never bridges a gap.

    ``None`` means there is nothing left to integrate, which is a refusal,
    not a zero.
    """
    total: np.ndarray | float | None = None
    for a, b in segments:
        part = _trap(y[a:b + 1], t[a:b + 1])
        total = part if total is None else total + part
    return total


def _one_analysis(t: np.ndarray, q: np.ndarray, window: int,
                  degree: int) -> dict[str, object]:
    q2, q3, resid = _fit_derivatives(t, q, window, degree)
    fe, fj = _fluxes(q2, q3)
    edge = window // 2
    sl = slice(edge, len(t) - edge)
    if len(t) - 2 * edge < 2:
        raise ValueError("window leaves fewer than two primary samples")
    return {
        "q2": q2, "q3": q3, "fe": fe, "fj": fj, "fit_resid": resid,
        "edge": edge,
        "E_rad_primary": float(_trap(fe[sl], t[sl])),
        "J_rad_primary": np.asarray(_trap(fj[sl], t[sl]), dtype=float),
        "E_rad_one_sided_control": float(_trap(fe, t)),
        "J_rad_one_sided_control": np.asarray(_trap(fj, t), dtype=float),
        "t_primary_start": float(t[edge]),
        "t_primary_end": float(t[-edge - 1]),
        "fit_resid_max": float(np.max(resid[sl])),
    }


def _controls(t: np.ndarray, q: np.ndarray, window: int, degree: int,
              segments: list[tuple[int, int]] | None = None,
              ) -> tuple[list[dict[str, object]], int,
                         list[dict[str, object]]]:
    choices = _window_choices(len(t), window, degree)
    analyses = []
    for w, d in sorted(choices):
        r = _one_analysis(t, q, w, d)
        analyses.append((w,d,r))
    # Every differentiator must be integrated over the SAME physical interval.
    # Otherwise a burst entering one wider window but not another masquerades
    # as differentiation uncertainty.
    common_edge=max(int(r["edge"]) for _,_,r in analyses)
    sl=slice(common_edge,len(t)-common_edge)
    if len(t)-2*common_edge<2:
        raise ValueError("control windows have no common integration interval")
    out=[]
    for w,d,r in analyses:
        if segments is None:
            e_rad=float(_trap(r["fe"][sl],t[sl]))
            j_rad=np.asarray(_trap(r["fj"][sl],t[sl])).tolist()
        else:
            # The SAME disjoint valid segments for every differentiator, for
            # the same reason the common edge exists: a burst that enters one
            # integration interval and not another masquerades as
            # differentiation uncertainty.
            e_seg=_sum_trap(r["fe"],t,segments)
            j_seg=_sum_trap(r["fj"],t,segments)
            e_rad=None if e_seg is None else float(e_seg)
            j_rad=None if j_seg is None else np.asarray(j_seg).tolist()
        out.append({
            "window": w, "degree": d,
            "E_rad_primary": e_rad,
            "J_rad_primary": j_rad,
            "fit_resid_max": r["fit_resid_max"],
            "t_primary_start": float(t[common_edge]),
            "t_primary_end": float(t[-common_edge-1]),
        })
    return out,common_edge,[r for _,_,r in analyses]


def _spread(vals: Iterable[float]) -> dict[str, float | None]:
    raw = list(vals)
    # A control the guard refused to integrate is unavailable, not zero: the
    # spread of a family with a missing member is not a number.
    if any(v is None for v in raw) or not raw:
        return {"min": None, "median": None, "max": None,
                "full_span_over_abs_median": None}
    a = np.asarray(raw, dtype=float)
    med = float(np.median(a))
    span = float(np.max(a) - np.min(a))
    return {"min": float(np.min(a)), "median": med, "max": float(np.max(a)),
            "full_span_over_abs_median": span / max(abs(med), 1e-300)}


def _tier(relative_residual: float, precision_fraction: float,
          pass_fraction: float, warn_fraction: float) -> str:
    """Single-run screen; campaign certification needs independent ladders."""
    if not math.isfinite(relative_residual):
        return "NOT_EVALUABLE"
    if relative_residual <= precision_fraction:
        return "SCREEN_PRECISION_PASS"
    if relative_residual <= pass_fraction:
        return "SCREEN_PASS"
    if relative_residual <= warn_fraction:
        return "SCREEN_WARN"
    return "SCREEN_FAIL"


def _signal_above_control_floor(signal: float | None, controls: list[float],
                                multiplier: float) -> tuple[bool, float | None]:
    # An unavailable signal or control is never "above the floor", and its
    # floor is unavailable too -- None, never an infinity that would then have
    # to be serialised as a number.
    if signal is None or any(c is None for c in controls):
        return False, None
    a=np.asarray(controls,dtype=float)
    span=float(np.max(a)-np.min(a)) if len(a) else math.inf
    roundoff=1024.0*np.finfo(float).eps*max(
        1.0,abs(signal),float(np.max(np.abs(a))) if len(a) else 1.0)
    floor=max(span,roundoff)
    return abs(signal)>=multiplier*floor,floor


def _close(a: object, b: float) -> bool:
    if not isinstance(a, (int, float)) or not math.isfinite(float(a)):
        return False
    scale=max(1.0,abs(float(a)),abs(float(b)))
    return bool(abs(float(a)-float(b)) <= 64.0*np.finfo(float).eps*scale)


def _receipt_consistency(
        receipt: Path | None, path: Path, data: dict[str, np.ndarray],
        phases: list[str]) -> tuple[dict[str, object], dict[str, object] | None]:
    """Cross-check the run receipt against the exact CSV being analysed."""
    result: dict[str, object] = {
        "required_for_balance_screen": True,
        "supplied": receipt is not None,
        "pass": False,
        "failures": [],
    }
    if receipt is None:
        result["failures"] = [
            "no receipt supplied: flux extraction is allowed, balance status is not"]
        return result,None
    try:
        with receipt.open(encoding="utf-8") as f:
            rec=json.load(f)
    except (OSError,json.JSONDecodeError) as exc:
        result["failures"]=[f"receipt unreadable: {exc}"]
        return result,None
    if not isinstance(rec,dict):
        result["failures"]=["receipt root is not an object"]
        return result,None

    failures: list[str]=[]
    n=len(data["t"])
    checks: dict[str,bool]={
        "extraction_selected": rec.get("gw_extraction_selected") is True,
        "extraction_model": rec.get("gw_extraction_model") == GW_MODEL,
        "schema_version": rec.get("gw_extraction_csv_schema_version") == 1,
        "every_step": rec.get("gw_extraction_every_accepted_steps") == 1,
        "rows": rec.get("gw_moments_rows") == n,
        "rows_expected": rec.get("gw_moments_rows_expected") == n,
        "rows_complete":
            rec.get("gw_moments_rows_complete_through_last_accepted_step") is True,
        "step_count": rec.get("hold_steps") == n-1,
        "end_time": _close(rec.get("hold_t_end_reached"),float(data["t"][-1])),
    }
    declared_columns=rec.get("gw_extraction_csv_columns")
    checks["columns"] = declared_columns == ",".join(GW_COLUMNS)
    declared_path=rec.get("gw_extraction_path")
    checks["path_basename"]=(
        isinstance(declared_path,str) and
        Path(declared_path.replace("\\","/")).name == path.name)

    if "source_age_steps" in data:
        checks["source_age"]=(
            rec.get("gw_moments_max_source_age_steps") ==
            int(np.max(data["source_age_steps"])))
    if "source_consistent" in data:
        checks["source_consistency"]=(
            rec.get("gw_moments_inconsistent_rows") ==
            int(np.count_nonzero(data["source_consistent"] != 1.0)))
    if "trace_abs" in data:
        raw_q=np.column_stack([data[k] for k in Q_NAMES])
        raw_scale=np.max(np.abs(raw_q),axis=1)
        trace_rel=float(np.max(data["trace_abs"] /
                               np.maximum(raw_scale,1e-300)))
        checks["trace_summary"]=_close(
            rec.get("gw_moments_trace_rel_max"),trace_rel)

    model=rec.get("gw_reaction_model")
    selected=rec.get("gw_reaction_selected")
    # bt25 is the full-matter Burke--Thorne 2.5PN reaction.  It books its
    # applied sink into the SAME dJ_rr_cum/dEps_rr_cum ledger columns and the
    # same hold_rr_dJ / hold_rr_dEps_canonical_work receipt keys as the legacy
    # drag, so every downstream balance below works on it unchanged.  Omitting
    # it here would fail receipt_consistency and take the whole certification
    # screen to NOT_EVALUABLE on precisely the runs this tool exists for.
    checks["reaction_model"] = model in ("off","legacy-bulk25","bt25")
    checks["reaction_selector"] = (
        (model == "off" and selected is False) or
        (model in ("legacy-bulk25","bt25") and selected is True))
    rrj=data.get("dJ_rr_cum")
    rre=data.get("dEps_rr_cum")
    if rrj is not None and rre is not None:
        if model == "off":
            checks["reaction_off_zero_ledger"]=(
                bool(np.all(rrj == 0.0)) and bool(np.all(rre == 0.0)))
        else:
            checks["reaction_J_endpoint"]=_close(
                rec.get("hold_rr_dJ"),float(rrj[-1]))
            checks["reaction_eps_endpoint"]=_close(
                rec.get("hold_rr_dEps_canonical_work"),float(rre[-1]))
    js=data.get("J_endpoint")
    if js is not None:
        checks["J_t0"]=_close(rec.get("hold_J0"),float(js[0]))
        checks["J_end"]=_close(rec.get("hold_J_end"),float(js[-1]))
    checks["M_t0"]=_close(
        rec.get("t0_M_adm_constraint_volume"),float(data["M_q"][0]))
    checks["M_end"]=_close(
        rec.get("final_M_adm_constraint_volume"),float(data["M_q"][-1]))
    live_phase=rec.get("gw_moments_live_phase")
    checks["live_phase"]=(
        isinstance(live_phase,str) and
        all(p==live_phase for p in phases[1:]))
    for key,ok in checks.items():
        if not ok: failures.append(key)
    result.update({
        "receipt":str(receipt),
        "checks":checks,
        "reaction_model":model,
        "reaction_selected":selected,
        "phase_values":sorted(set(phases)),
        "failures":failures,
        "pass":not failures,
    })
    return result,rec


def _sliding_phase_balances(
        t: np.ndarray, phase: np.ndarray, valid_lo: int, valid_hi: int,
        phase_valid: np.ndarray, fe: np.ndarray, fjz: np.ndarray,
        control_fe: list[np.ndarray], control_fjz: list[np.ndarray],
        mass: np.ndarray,
        J: np.ndarray | None, dJrr: np.ndarray | None,
        reaction_active: bool, energy_endpoint_eligible: bool,
        signal_floor_multiplier: float, min_phase_windows: int,
        precision_fraction: float, pass_fraction: float, warn_fraction: float,
        sample_valid: np.ndarray | None = None,
        ) -> dict[str, object]:
    """Balance controls over sliding Delta orbital phase = pi/2 windows.

    The phase of Qxx-Qyy+2iQxy is twice the orbital/pattern phase, hence a
    pi interval in this array represents Delta Phi=pi/2.  These windows expose
    cancellation that a single endpoint residual can hide.

    ``sample_valid`` (source-discontinuity guard) removes contaminated rows
    from the walk, so no window may start on, end on, or step across one.  A
    window that straddled a source discontinuity would compare an endpoint
    difference taken across a hole with a flux integral taken through it.
    """
    if valid_hi-valid_lo<2:
        return {"windows":0,"reason":"insufficient primary interval"}
    row_valid=phase_valid if sample_valid is None else (phase_valid & sample_valid)
    dphi=np.diff(phase[valid_lo:valid_hi+1])
    adjacent_valid=(row_valid[valid_lo:valid_hi] &
                    row_valid[valid_lo+1:valid_hi+1])
    usable=dphi[adjacent_valid]
    if len(usable)==0:
        return {"windows":0,"reason":"m=2 phase amplitude is below its floor"}
    direction=1.0 if float(np.median(usable))>=0.0 else -1.0
    ph=direction*phase
    target=PATTERN_PHASE_WINDOW
    forward=direction*usable
    typical=float(np.median(forward[forward>0.0])) if np.any(forward>0.0) else 0.0
    reverse_tol=max(1.0e-10,0.05*typical)
    jr: list[float]=[]
    er: list[float]=[]
    flux_j: list[float]=[]
    flux_e: list[float]=[]
    intervals: list[list[float]]=[]
    interval_indices: list[tuple[int,int]]=[]
    j_signal_indices: list[tuple[int,int]]=[]
    e_signal_indices: list[tuple[int,int]]=[]
    j_floors: list[float]=[]
    e_floors: list[float]=[]

    def integrate(y: np.ndarray, i: int, j: int, frac: float) -> float:
        # Integrate i..j-1 exactly on the sampled grid, then the fractional
        # final segment to the exact phase crossing inside [j-1,j].
        total=float(_trap(y[i:j],t[i:j])) if j-i>1 else 0.0
        te=t[j-1]+frac*(t[j]-t[j-1])
        ye=y[j-1]+frac*(y[j]-y[j-1])
        total += 0.5*(y[j-1]+ye)*(te-t[j-1])
        return float(total)

    def independent_count(items: list[tuple[int,int]]) -> int:
        count=0; last=-1
        for i,j in sorted(items,key=lambda x:x[1]):
            if i>=last:
                count+=1; last=j
        return count

    for i in range(valid_lo,valid_hi):
        if not row_valid[i]:
            continue
        j=-1
        for k in range(i+1,valid_hi+1):
            if (not row_valid[k] or
                    ph[k]-ph[k-1] < -reverse_tol):
                break
            if ph[k]-ph[i]>=target:
                j=k; break
        if j<0:
            continue
        if j-i<2:
            continue
        den=ph[j]-ph[j-1]
        if not (den>0.0):
            continue
        frac=(ph[i]+target-ph[j-1])/den
        if not (0.0<frac<=1.0):
            continue
        tend=float(t[j-1]+frac*(t[j]-t[j-1]))
        je=integrate(fjz,i,j,frac)
        ee=integrate(fe,i,j,frac)
        j_controls=[integrate(v,i,j,frac) for v in control_fjz]
        e_controls=[integrate(v,i,j,frac) for v in control_fe]
        jok,jfloor=_signal_above_control_floor(
            je,j_controls,signal_floor_multiplier)
        eok,efloor=_signal_above_control_floor(
            ee,e_controls,signal_floor_multiplier)
        flux_j.append(je); flux_e.append(ee); intervals.append([float(t[i]),tend])
        interval_indices.append((i,j))
        j_floors.append(jfloor); e_floors.append(efloor)
        if J is not None and dJrr is not None and jok:
            Jend=float(J[j-1]+frac*(J[j]-J[j-1]))
            Rend=float(dJrr[j-1]+frac*(dJrr[j]-dJrr[j-1]))
            resid=(Jend-J[i])-(Rend-dJrr[i])
            jr.append(abs(float(resid))/abs(je))
            j_signal_indices.append((i,j))
        if energy_endpoint_eligible and not reaction_active and eok:
            Mend=float(mass[j-1]+frac*(mass[j]-mass[j-1]))
            er.append(abs(float(Mend-mass[i]))/abs(ee))
            e_signal_indices.append((i,j))
    independent=independent_count(interval_indices)
    j_independent=independent_count(j_signal_indices)
    e_independent=independent_count(e_signal_indices)
    out: dict[str, object]={
        "definition":"sliding Delta orbital phase = pi/2 (Delta m=2 pattern phase = pi)",
        "orbital_phase_window_rad":ORBITAL_PHASE_WINDOW,
        "pattern_phase_window_rad":PATTERN_PHASE_WINDOW,
        "phase_direction":int(direction),
        "phase_reverse_tolerance_rad_per_sample":reverse_tol,
        "windows":len(intervals),
        "independent_nonoverlapping_windows":independent,
        "minimum_independent_windows_required":min_phase_windows,
        "phase_coverage_eligible":independent>=min_phase_windows,
        "time_intervals":intervals,
        "J_GW_out_min":min(flux_j) if flux_j else None,
        "E_GW_out_min":min(flux_e) if flux_e else None,
        "J_signal_eligible_independent_windows":j_independent,
        "E_signal_eligible_independent_windows":e_independent,
        "J_control_floor_max":max(j_floors) if j_floors else None,
        "E_control_floor_max":max(e_floors) if e_floors else None,
    }
    if sample_valid is not None:
        out["source_discontinuity_excluded_rows_in_primary"]=int(
            np.count_nonzero(~sample_valid[valid_lo:valid_hi+1]))
        out["windows_restricted_to_source_continuous_intervals"]=True
    if jr and j_independent>=min_phase_windows:
        out.update({"J_balance_relative_worst":max(jr),
                    "J_balance_relative_median":float(np.median(jr)),
                    "J_status_worst":_tier(
                        max(jr),precision_fraction,pass_fraction,warn_fraction)})
    else:
        out["J_status_worst"]="NOT_EVALUABLE"
    if er and e_independent>=min_phase_windows:
        out.update({"ADM_drift_relative_worst":max(er),
                    "ADM_drift_relative_median":float(np.median(er)),
                    "ADM_status_worst":_tier(
                        max(er),precision_fraction,pass_fraction,warn_fraction)})
    else:
        out["ADM_status_worst"]="NOT_EVALUABLE"
    return out


def analyse(path: Path, window: int, degree: int,
            receipt: Path | None = None, frame: str = "inertial-com",
            frame_fit_samples: int | None = None,
            precision_fraction: float = 0.03,
            pass_fraction: float = 0.10,
            warn_fraction: float = 0.25,
            signal_floor_multiplier: float = 10.0,
            min_phase_windows: int = 1,
            source_discontinuity_exclusion: bool = True,
            ) -> tuple[dict[str, object], dict[str, np.ndarray]]:
    if not (0.0 <= precision_fraction <= pass_fraction <= warn_fraction):
        raise ValueError("require 0 <= precision <= pass <= warn")
    if not (math.isfinite(signal_floor_multiplier) and
            signal_floor_multiplier > 0.0):
        raise ValueError("signal-floor multiplier must be finite and positive")
    if min_phase_windows < 1:
        raise ValueError("min-phase-windows must be >= 1")
    data, phases = _read_csv(path)
    t = data["t"]
    q = np.column_stack([data[k] for k in Q_NAMES])
    if frame == "inertial-com":
        q,frame_info=_inertial_frame_quadrupole(
            t,q,data["M_q"],
            np.column_stack((data["D_x"],data["D_y"],data["D_z"])),
            frame_fit_samples or window)
    elif frame == "box":
        frame_info={"name":"fixed_box_coordinates"}
    else:
        raise ValueError("frame must be 'inertial-com' or 'box'")
    trace = q[:, 0] + q[:, 1] + q[:, 2]
    scale = np.max(np.abs(q), axis=1)
    trace_rel = np.abs(trace) / np.maximum(scale, 1e-300)

    # --- source-discontinuity guard.  Runs on the RAW source mass and on the
    # quadrupole series that is actually differentiated (so the frame
    # transform's own dependence on M_q and D_i is inside the test).
    n = len(t)
    widest = max(w for w, _ in _window_choices(n, window, degree))
    guard_edge = widest // 2
    events, guard_channels = _detect_source_discontinuities(
        t, data["M_q"], q, STEP_GUARD_BASELINE_HALF,
        STEP_GUARD_FACTOR_MASS, STEP_GUARD_FACTOR_QUADRUPOLE)
    bad = _contaminated_rows(n, events, widest)
    excluding = bool(events) and source_discontinuity_exclusion
    lo_p, hi_p = guard_edge, n - guard_edge - 1
    # ``measured`` is what the data says survives, and is reported as such
    # even when the analysis is then refused.  ``seg_primary`` is what is
    # actually integrated: None = no event, nothing changes; [] = refusal.
    measured: list[tuple[int, int]] = []
    seg_primary: list[tuple[int, int]] | None = None
    seg_full: list[tuple[int, int]] | None = None
    dropped: list[tuple[int, int]] = []
    guard_not_evaluable: str | None = None
    excluded_rows = 0
    excluded_fraction = 0.0
    if excluding:
        measured, dropped = _valid_segments(lo_p, hi_p, bad, widest)
        seg_primary = measured
        seg_full, _ = _valid_segments(0, n - 1, bad, widest)
        excluded_rows = (hi_p - lo_p + 1) - sum(b - a + 1 for a, b in measured)
        excluded_fraction = excluded_rows / max(hi_p - lo_p + 1, 1)
        if not measured:
            guard_not_evaluable = (
                "every surviving source-continuous interval is shorter than "
                "one %d-sample differentiation stencil" % widest)
        elif excluded_fraction > STEP_GUARD_MAX_EXCLUDED_FRACTION:
            guard_not_evaluable = (
                "%.4f of the primary interval is contaminated by %d detected "
                "source discontinuit%s, above the %.2f policy limit; what is "
                "left is not one run with a hole in it"
                % (excluded_fraction, len(events),
                   "y" if len(events) == 1 else "ies",
                   STEP_GUARD_MAX_EXCLUDED_FRACTION))
        if guard_not_evaluable is not None:
            seg_primary = []
            seg_full = []

    primary = _one_analysis(t, q, window, degree)
    controls,common_edge,control_series = _controls(
        t, q, window, degree, seg_primary)
    if common_edge != guard_edge:
        raise ValueError("guard and control families disagree on the stencil")
    for name in ("q2","q3","fe","fj","fit_resid"):
        if not np.all(np.isfinite(primary[name])):
            raise ValueError(f"non-finite derived {name}; differentiation refused")
    common=slice(common_edge,len(t)-common_edge)
    if seg_primary is None:
        primary_E=float(_trap(primary["fe"][common],t[common]))
        primary_J=np.asarray(_trap(primary["fj"][common],t[common]),dtype=float)
        interval_E: list[float] | None = None
        interval_J: list[list[float]] | None = None
    else:
        interval_E=[float(_trap(primary["fe"][a:b+1],t[a:b+1]))
                    for a,b in seg_primary]
        interval_J=[np.asarray(_trap(primary["fj"][a:b+1],t[a:b+1]),
                               dtype=float).tolist() for a,b in seg_primary]
        e_seg=_sum_trap(primary["fe"],t,seg_primary)
        j_seg=_sum_trap(primary["fj"],t,seg_primary)
        primary_E=None if e_seg is None else float(e_seg)
        primary_J=None if j_seg is None else np.asarray(j_seg,dtype=float)
        # The one-sided edge control is a flux integral too, and inherits the
        # same exclusion; it is computed over ALL rows, not the primary ones.
        e_one=_sum_trap(primary["fe"],t,seg_full or [])
        j_one=_sum_trap(primary["fj"],t,seg_full or [])
        primary["E_rad_one_sided_control"]=(
            None if e_one is None else float(e_one))
        primary["J_rad_one_sided_control"]=(
            None if j_one is None else np.asarray(j_one,dtype=float))
    q22=(q[:,0]-q[:,1])+2j*q[:,3]
    phase=np.unwrap(np.angle(q22))
    phase_amp=np.abs(q22)
    phase_valid=phase_amp >= PHASE_AMPLITUDE_REL_MIN*np.maximum(_q_norm(q),1e-300)
    good=phase_valid
    omega_gw=0.0
    if np.count_nonzero(good)>=3:
        omega_gw=abs(float(np.polyfit(t[good],phase[good],1)[0]))
    local_duration=float(np.median(t[window-1:]-t[:-(window-1)]))
    gw_period=(2.0*math.pi/omega_gw) if omega_gw>0.0 else None
    control_E=[None if c["E_rad_primary"] is None else float(c["E_rad_primary"])
               for c in controls]
    control_Jz=[None if c["J_rad_primary"] is None else float(c["J_rad_primary"][2])
                for c in controls]
    E_signal_ok,E_control_floor=_signal_above_control_floor(
        primary_E,control_E,signal_floor_multiplier)
    J_signal_ok,J_control_floor=_signal_above_control_floor(
        None if primary_J is None else float(primary_J[2]),
        control_Jz,signal_floor_multiplier)
    receipt_check,rec=_receipt_consistency(receipt,path,data,phases)
    receipt_ok=receipt_check["pass"] is True
    source_ok=("source_age_steps" in data and
               "source_consistent" in data and
               bool(np.all(data["source_age_steps"]==0.0)) and
               bool(np.all(data["source_consistent"]==1.0)))
    endpoint_phases={"accepted_t0_constraint",
                     "accepted_fullstep_endpoint_constraint"}
    endpoint_energy_operator=all(p in endpoint_phases for p in phases)
    endpoint_base_eligible=receipt_ok and source_ok and endpoint_energy_operator
    J_series=data.get("J_endpoint")
    rrJ=data.get("dJ_rr_cum")
    rrEps=data.get("dEps_rr_cum")
    i0=common_edge; i1=len(t)-common_edge-1
    dJrr=float(rrJ[i1]-rrJ[i0]) if rrJ is not None else 0.0
    dEpsrr=float(rrEps[i1]-rrEps[i0]) if rrEps is not None else 0.0
    reaction_scale=max(1.0,
        abs(float(J_series[i0])) if J_series is not None else 1.0,
        abs(float(data["M_q"][i0])))
    reaction_active=bool(
        abs(dJrr)>1024.0*np.finfo(float).eps*reaction_scale or
        abs(dEpsrr)>1024.0*np.finfo(float).eps*reaction_scale)
    sliding=_sliding_phase_balances(
        t,phase,i0,i1,phase_valid,primary["fe"],primary["fj"][:,2],
        [np.asarray(r["fe"]) for r in control_series],
        [np.asarray(r["fj"])[:,2] for r in control_series],data["M_q"],
        J_series if endpoint_base_eligible else None,
        rrJ if endpoint_base_eligible else None,
        reaction_active,endpoint_base_eligible and not reaction_active,
        signal_floor_multiplier,min_phase_windows,
        precision_fraction,pass_fraction,warn_fraction,
        (~bad) if excluding else None)
    phase_coverage_ok=sliding.get("phase_coverage_eligible") is True
    j_phase_signal_ok=(
        int(sliding.get("J_signal_eligible_independent_windows",0)) >=
        min_phase_windows)
    e_phase_signal_ok=(
        int(sliding.get("E_signal_eligible_independent_windows",0)) >=
        min_phase_windows)
    # An endpoint difference taken from i0 to i1 across a detected source
    # discontinuity is exactly the silent stitching this guard exists to stop:
    # part of the "system change" is matter that left the grid, not radiation.
    balance_phase_eligible=(endpoint_base_eligible and phase_coverage_ok and
                            not excluding)
    certification: dict[str, object]={
        "kind":"single_run_screen_not_campaign_certification",
        "campaign_certified":False,
        "campaign_evidence_required":(
            "matched timestep, particle/grid, finite-box, orientation, thread, "
            "reaction and differentiation ladders must be combined externally"),
        "policy":{
            "precision_fraction":precision_fraction,
            "pass_fraction":pass_fraction,
            "warn_fraction":warn_fraction,
            "signal_floor_multiplier":signal_floor_multiplier,
            "minimum_independent_phase_windows":min_phase_windows,
            "orbital_phase_window_rad":ORBITAL_PHASE_WINDOW,
            "pattern_phase_window_rad":PATTERN_PHASE_WINDOW,
        },
        "receipt_consistency_eligible":receipt_ok,
        "source_age_consistency_eligible":source_ok,
        "endpoint_adm_operator_eligible":endpoint_energy_operator,
        "phase_coverage_eligible":phase_coverage_ok,
        "simultaneous_endpoint_balance_eligible":balance_phase_eligible,
        "reaction_active_on_primary_interval":reaction_active,
        "E_control_floor":E_control_floor,
        "Jz_control_floor":J_control_floor,
    }
    if excluding:
        certification["source_continuity_eligible"]=False
        certification["source_continuity_reason"]=(
            "%d source discontinuit%s detected: an endpoint difference over "
            "the primary interval would straddle it and count matter that "
            "left the metric grid as radiation"
            % (len(events),"y" if len(events)==1 else "ies"))
    if (J_series is not None and rrJ is not None and
            balance_phase_eligible and J_signal_ok and j_phase_signal_ok):
        dJ=float(J_series[i1]-J_series[i0])
        jres=dJ-dJrr
        jrel=abs(jres)/max(abs(float(primary_J[2])),1e-300)
        certification.update({
            "J_system_change":dJ,
            "J_applied_reaction_change":dJrr,
            "J_numerical_balance_residual":jres,
            "J_numerical_residual_over_extracted_GW":jrel,
            "J_status":_tier(jrel,precision_fraction,pass_fraction,warn_fraction),
        })
        if reaction_active:
            model_rel=abs(-dJrr-float(primary_J[2]))/max(
                abs(float(primary_J[2])),1e-300)
            certification.update({
                "reaction_vs_flux_relative_control":model_rel,
                "reaction_vs_flux_note":(
                    "model control only: instantaneous/windowed equality can "
                    "contain a gauge-dependent Schott angular momentum"),
            })
    else:
        certification["J_status"]="NOT_EVALUABLE"
        certification["J_not_evaluable_reason"]=(
            "requires a matching receipt, finite contiguous endpoint rows, "
            "simultaneous fresh constraints, enough m=2 phase coverage, at "
            "least the requested number of signal-eligible independent pi/2 "
            "orbital-phase windows, and cumulative J above the control floor")

    energy_eligible=(balance_phase_eligible and not reaction_active and
                     E_signal_ok and e_phase_signal_ok)
    if energy_eligible:
        dM=float(data["M_q"][i1]-data["M_q"][i0])
        erel=abs(dM)/max(abs(primary_E),1e-300)
        certification.update({
            "ADM_constraint_volume_change":dM,
            "ADM_numerical_drift_over_extracted_GW_energy":erel,
            "ADM_status":_tier(erel,precision_fraction,pass_fraction,warn_fraction),
        })
    else:
        certification["ADM_status"]="NOT_EVALUABLE"
        certification["ADM_not_evaluable_reason"]=(
            "requires a matching receipt, reaction off, accepted full-step "
            "fresh constraints, adequate m=2 phase coverage, signal-eligible "
            "independent pi/2 orbital-phase windows, and cumulative E above "
            "the control floor; reaction-on also needs an ADM/Schott mapping")
    certification["sliding_phase_windows"]=sliding
    derivative_evidence_schema=(
        rec.get("gw_reaction_bt25_derivative_evidence_schema")
        if rec is not None else None)
    schema4_bt25=(
        rec is not None and rec.get("gw_reaction_model")=="bt25" and
        isinstance(derivative_evidence_schema,(int,float)) and
        not isinstance(derivative_evidence_schema,bool) and
        derivative_evidence_schema>=4)
    if schema4_bt25:
        # Schema 4 is the pointwise Q3 operator.  Its old Ledger facade keeps
        # the Schott-named receipt/CSV fields at zero for compatibility; the
        # projection residuals are explicit unmatched flux, not Schott terms.
        physical_adm_balance_reason=(
            "quadrupole flux is an independent far-zone estimate; canonical "
            "dEps RR work is not an algebraic ADM/Bondi ledger. This bt25 "
            "derivative-evidence-schema>=4 run uses a causal band-limited Q3 "
            "pointwise operator, not exact Q5, and supplies no analytic Schott "
            "mapping; the Schott-named receipt/CSV fields are zero-valued "
            "legacy compatibility fields, while projection residuals are "
            "explicit unmatched flux rather than Schott terms")
    elif (rec is not None and rec.get("gw_reaction_model")=="bt25" and
          rec.get("hold_rr_bt")):
        # Retain the tool's historical interpretation for old bt25 receipts;
        # they do not declare the schema-4 compatibility-field contract.
        physical_adm_balance_reason=(
            "quadrupole flux is an independent far-zone estimate; canonical "
            "dEps RR work is not an algebraic ADM/Bondi ledger. A reaction "
            "Schott mapping EXISTS on this legacy run (hold_rr_bt_* and "
            "gw_rr_bt.csv) but is not ingested by this tool")
    else:
        physical_adm_balance_reason=(
            "quadrupole flux is an independent far-zone estimate; canonical "
            "dEps RR work is not an algebraic ADM/Bondi ledger, and the "
            "reaction-model Schott term is not implemented")
    def _times(segs: list[tuple[int, int]]) -> list[list[float]]:
        return [[float(t[a]), float(t[b])] for a, b in segs]

    excluded_runs: list[tuple[int, int]] = []
    if excluding:
        start = -1
        for i in range(lo_p, hi_p + 1):
            covered = any(a <= i <= b for a, b in measured)
            if not covered and start < 0:
                start = i
            elif covered and start >= 0:
                excluded_runs.append((start, i - 1)); start = -1
        if start >= 0:
            excluded_runs.append((start, hi_p))
    guard_report: dict[str, object] = {
        "criterion": (
            "per channel c: increments D_i=c[i+1]-c[i], rates R_i=D_i/dt_i, "
            "baseline B_i=mean(median(R[i-H:i]),median(R[i+1:i+1+H])) with the "
            "row itself EXCLUDED, statistic A_i=|R_i-B_i|*dt_i, scale "
            "S=median_i|D_i|; event when A_i > FACTOR*S. The threshold is the "
            "data's own median absolute increment times a fixed factor, never "
            "an absolute constant."),
        "baseline_half_increments": STEP_GUARD_BASELINE_HALF,
        "quadrupole_series": frame_info["name"],
        "quadrupole_norm": "single Frobenius tensor scale, never per component",
        "channels": guard_channels,
        "event_count": len(events),
        "events": events,
        "exclusion_applied": excluding,
        "stencil_window_samples": widest,
        "stencil_rule": (
            "a row is contaminated when its widest-control stencil holds both "
            "sides of a detected increment; the widest stencil is used for "
            "every differentiator, so the mask is a superset of each one's"),
        "policy": {
            "factor_M_q": STEP_GUARD_FACTOR_MASS,
            "factor_quadrupole": STEP_GUARD_FACTOR_QUADRUPOLE,
            "max_excluded_fraction_of_primary":
                STEP_GUARD_MAX_EXCLUDED_FRACTION,
            "minimum_valid_interval_samples": widest,
        },
        "excluded_samples_in_primary": int(excluded_rows),
        "excluded_fraction_of_primary": float(excluded_fraction),
        "excluded_time_intervals": _times(excluded_runs),
        "valid_time_intervals": None if not excluding else _times(measured),
        "integrated_time_intervals": (
            None if seg_primary is None else _times(seg_primary)),
        "valid_intervals_are_disjoint_and_not_stitched": bool(excluding),
        "intervals_dropped_below_one_stencil": _times(dropped),
        "limitations": (
            "catches STEP-LIKE source discontinuities only. A slow continuous "
            "grid-mass leak is not a step, is not detected, and still biases "
            "the integral; so does any smooth-but-unresolved source feature. "
            "The baseline is one-sided at the first and last rows, which is "
            "weaker evidence there. Detection cannot say whether a step is "
            "physical mass loss or a bookkeeping artefact -- only that "
            "differentiating across it is not defined."),
    }
    if guard_not_evaluable is not None:
        guard_report["not_evaluable_reason"] = guard_not_evaluable
    if events and not source_discontinuity_exclusion:
        # Detection can never be switched off; only the exclusion can, and
        # only by an explicit operator flag that is stamped into the report.
        guard_report["operator_override_exclusion_disabled"] = True
        guard_report["operator_override_warning"] = (
            "--no-source-discontinuity-exclusion was given: the flux "
            "integrals below INCLUDE the differentiation burst of every "
            "detected event and are known to be contaminated. This is an "
            "audit mode for reproducing the pre-guard number, not a result.")
    report: dict[str, object] = {
        "schema": "xcfc-full-matter-quadrupole-flux-v1",
        "source_csv": str(path),
        "samples": len(t),
        "t_start": float(t[0]), "t_end": float(t[-1]),
        "phase_values": sorted(set(phases)),
        "constraint_source_age_steps_max": (
            int(np.max(data["source_age_steps"]))
            if "source_age_steps" in data else None),
        "constraint_source_consistent_all": (
            bool(np.all(data["source_consistent"] == 1.0))
            if "source_consistent" in data else None),
        "coordinate_frame":frame_info,
        "receipt_consistency":receipt_check,
        "quadrupole_trace_rel_max": float(np.max(trace_rel)),
        "window": window, "degree": degree,
        "primary_excludes_edge_samples_each_side": common_edge,
        "t_primary_start": float(t[common_edge]),
        "t_primary_end": float(t[-common_edge-1]),
        # This qualifies derivative support only.  It is not a physics or
        # campaign certification timestamp.
        "centered_derivative_valid_t_end": float(t[-common_edge-1]),
        "trailing_interval_without_centered_derivatives":
            float(t[-1]-t[-common_edge-1]),
        "E_GW_out_primary": primary_E,
        "J_GW_out_primary_xyz":
            None if primary_J is None else primary_J.tolist(),
        "E_GW_out_one_sided_edge_control": primary["E_rad_one_sided_control"],
        "J_GW_out_one_sided_edge_control_xyz": (
            None if primary["J_rad_one_sided_control"] is None
            else primary["J_rad_one_sided_control"].tolist()),
        "fit_residual_relative_max": primary["fit_resid_max"],
        "estimated_gw_angular_frequency":omega_gw,
        "estimated_gw_period":gw_period,
        "m2_phase_amplitude_relative_floor":PHASE_AMPLITUDE_REL_MIN,
        "m2_phase_valid_fraction":float(np.mean(phase_valid)),
        "fit_window_duration_median":local_duration,
        "fit_window_duration_over_gw_period":
            (local_duration/gw_period) if gw_period is not None else None,
        "differentiator_controls": controls,
        "E_control_spread": _spread(c["E_rad_primary"] for c in controls),
        "Jz_control_spread": _spread(
            None if c["J_rad_primary"] is None else c["J_rad_primary"][2]
            for c in controls),
        "campaign_certified":False,
        "campaign_certification_reason":(
            "this report screens one run only and does not ingest the required "
            "matched convergence/control family"),
        "physical_adm_balance_evaluable": False,
        "physical_adm_balance_reason":physical_adm_balance_reason,
        "source_discontinuity_guard":guard_report,
        "flux_integral_status":(
            "NOT_EVALUABLE" if primary_E is None else "EVALUABLE"),
        "certification":certification,
        "interpretation": (
            "Positive E_GW/J_GW is outward flux. This is an independent "
            "slow-motion quadrupole estimate; do not add it to an applied RR "
            "ledger in the same balance equation. Compare the two instead."
        ),
    }
    if excluding:
        # Name the intervals.  The headline number is a SUM over disjoint
        # source-continuous intervals, and must never be read as the integral
        # of one continuous run.
        report["E_GW_out_primary_note"] = (
            "sum over the disjoint source-continuous intervals listed in "
            "source_discontinuity_guard.valid_time_intervals; the excluded "
            "intervals are NOT interpolated across and their radiated energy "
            "is unmeasured, not zero")
        report["E_GW_out_primary_by_valid_interval"] = interval_E
        report["J_GW_out_primary_xyz_by_valid_interval"] = interval_J
        report["valid_time_intervals"] = _times(seg_primary or [])
    if guard_not_evaluable is not None:
        report["flux_integral_not_evaluable_reason"] = guard_not_evaluable
    if rec is not None:
        dj = rec.get("hold_rr_dJ")
        de = rec.get("hold_rr_dEps_canonical_work")
        comparison: dict[str, object] = {"receipt": str(receipt),
                                         "receipt_consistency_pass":receipt_ok}
        if isinstance(dj, (int, float)):
            comparison["receipt_full_run_canonical_J_source_change"] = float(dj)
        if isinstance(de, (int, float)):
            comparison["receipt_full_run_canonical_eps_work"] = float(de)
        if rrJ is not None:
            applied_j_out=-float(rrJ[i1]-rrJ[i0])
            comparison["primary_interval_applied_canonical_J_source_out"] = \
                applied_j_out
            comparison["flux_over_primary_interval_applied_canonical_Jz_source"] = (
                float(primary_J[2]) / applied_j_out
                if (applied_j_out>0.0 and primary_J is not None) else None)
        if rrEps is not None:
            applied_eps_out=-float(rrEps[i1]-rrEps[i0])
            comparison["primary_interval_applied_canonical_eps_work_out_control"] = \
                applied_eps_out
            comparison["flux_over_applied_canonical_eps_work_control"] = (
                primary_E / applied_eps_out
                if (applied_eps_out>0.0 and primary_E is not None) else None)
            comparison["canonical_eps_work_is_adm_flux"] = False
        # --gw-reaction-fade (2026-08-18).  With fade enabled an
        # evidence-class refusal after activation cuts the force to exact
        # zero and the run continues: rows keep flowing while the applied
        # dJ_rr_cum/dEps_rr_cum ledger FREEZES (fade-row flux is
        # unavailable-not-zero, not zero).  The ratios above integrate
        # extraction over the WHOLE primary interval against that frozen
        # denominator, so on a faded run they are not a pure
        # applied-interval comparison.  Annotation only: no computed number
        # or status logic changes, and a receipt without the fade keys
        # emits no fade fields (legacy output is byte-identical).
        fade_enabled = bool(rec.get("hold_rr_bt_fade_enabled"))
        faded_rows = rec.get("hold_rr_bt_faded_rows")
        if fade_enabled and isinstance(faded_rows, (int, float)) and \
                not isinstance(faded_rows, bool) and faded_rows > 0:
            comparison["fade_faded_rows"] = int(faded_rows)
            fade_intervals = rec.get("hold_rr_bt_fade_intervals")
            if isinstance(fade_intervals, (int, float)) and \
                    not isinstance(fade_intervals, bool):
                comparison["fade_intervals"] = int(fade_intervals)
            comparison["fade_note"] = (
                "receipted --gw-reaction-fade rows are present: the "
                "extraction/applied ratios in this block integrate "
                "quadrupole extraction over the WHOLE primary interval "
                "while the applied dJ_rr_cum/dEps_rr_cum ledger was FROZEN "
                "during the receipted fade intervals (fade-row flux is "
                "unavailable-not-zero, not zero), so they are not a pure "
                "applied-interval comparison")
        report["applied_reaction_comparison"] = comparison

    arrays = {
        "t": t, "q2": primary["q2"], "q3": primary["q3"],
        "F_E": primary["fe"], "F_J": primary["fj"],
        "fit_resid": primary["fit_resid"],
    }
    if events:
        # Only when there is something to flag: a run with no detected event
        # keeps the historical CSV schema byte for byte.
        arrays["source_discontinuity_contaminated"] = bad.astype(float)
    return report, arrays


def strain_tt(q2: np.ndarray, los: str = "z") -> tuple[np.ndarray, np.ndarray]:
    """Leading-order strain h_plus, h_cross times distance r, from Qddot.

    h_ij^TT = (2/r) Qddot_ij^TT, so what is returned is r*h (distance-scaled),
    in code units: divide by the observer distance in the same units to get a
    dimensionless strain. Returning r*h avoids inventing a distance the run
    does not have.

    For a line of sight n, with (e1, e2) an orthonormal pair transverse to it,

        r*h_plus  =      Qddot(e1,e1) - Qddot(e2,e2)
        r*h_cross = 2 *  Qddot(e1,e2)

    (the factor 2/r and the 1/2 of the TT combination cancel).

    SCOPE, and it is narrow: this is the leading slow-motion MASS QUADRUPOLE
    of the CFC constraint source. l=2 only -- no odd-m content, no higher
    harmonics, no ringdown, since a conformally flat spacetime carries no
    propagating radiative degrees of freedom. The amplitude has no PN
    corrections and the phase inherits the leading-order inspiral rate, which
    at merger separations this repo puts at a factor ~2 uncertainty. It is a
    waveform MODEL evaluated on the simulated source, not a wave-zone
    extraction. Do not confuse it with the NEWTONIAN engine's A_plus/A_cross
    (src/main.cpp), which analysis/plot_gw.py plots.
    """
    idx = {"x": 0, "y": 1, "z": 2}
    if los not in idx:
        raise ValueError(f"line of sight must be x, y or z, got {los!r}")
    # Q2 rows are stored xx,yy,zz,xy,xz,yz -> full symmetric matrix.
    xx, yy, zz, xy, xz, yz = (q2[:, k] for k in range(6))
    full = np.empty((q2.shape[0], 3, 3))
    full[:, 0, 0], full[:, 1, 1], full[:, 2, 2] = xx, yy, zz
    full[:, 0, 1] = full[:, 1, 0] = xy
    full[:, 0, 2] = full[:, 2, 0] = xz
    full[:, 1, 2] = full[:, 2, 1] = yz
    a, b = [k for k in (0, 1, 2) if k != idx[los]]
    rh_plus = full[:, a, a] - full[:, b, b]
    rh_cross = 2.0 * full[:, a, b]
    return rh_plus, rh_cross


def _write_flux_csv(path: Path, arrays: dict[str, np.ndarray]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    flag = arrays.get("source_discontinuity_contaminated")
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        rhp, rhc = strain_tt(arrays["q2"], "z")
        header = ["t", "F_E_out", "F_Jx_out", "F_Jy_out", "F_Jz_out",
                  "rh_plus_z", "rh_cross_z",
                  "Q2xx", "Q2yy", "Q2zz", "Q2xy", "Q2xz", "Q2yz",
                  "Q3xx", "Q3yy", "Q3zz", "Q3xy", "Q3xz", "Q3yz",
                  "fit_resid_rel"]
        # The rate series stays complete -- the burst is data, and hiding it
        # would hide the evidence.  The extra column says which rows the flux
        # integrals refused, and only appears when a run has such rows.
        if flag is not None:
            header.append("source_discontinuity_contaminated")
        w.writerow(header)
        for i, t in enumerate(arrays["t"]):
            row = [float(t), float(arrays["F_E"][i]),
                   *map(float, arrays["F_J"][i]),
                   float(rhp[i]), float(rhc[i]),
                   *map(float, arrays["q2"][i]),
                   *map(float, arrays["q3"][i]),
                   float(arrays["fit_resid"][i])]
            if flag is not None:
                row.append(float(flag[i]))
            w.writerow(row)


def selftest() -> dict[str, float | bool]:
    # Equal circular point masses: Q_ij = STF(mu r_i r_j).
    mu, radius, omega = 0.61, 4.2, 0.073
    period = 2.0 * math.pi / omega
    t = np.linspace(0.0, 6.0 * period, 1201)
    x, y = radius * np.cos(omega * t), radius * np.sin(omega * t)
    r2 = radius * radius
    q = np.column_stack((
        mu * (x * x - r2 / 3.0),
        mu * (y * y - r2 / 3.0),
        np.full_like(t, -mu * r2 / 3.0),
        mu * x * y,
        np.zeros_like(t), np.zeros_like(t),
    ))
    got = _one_analysis(t, q, 31, 9)
    fe_exact = (32.0 / 5.0) * mu * mu * radius**4 * omega**6
    fj_exact = fe_exact / omega
    edge = int(got["edge"])
    fe_rel = float(np.max(np.abs(got["fe"][edge:-edge] / fe_exact - 1.0)))
    fj_rel = float(np.max(np.abs(got["fj"][edge:-edge, 2] / fj_exact - 1.0)))
    transverse = float(np.max(np.abs(got["fj"][edge:-edge, :2])))
    static = np.repeat(q[:1], len(t), axis=0)
    zero = _one_analysis(t, static, 31, 9)
    zero_flux = float(max(np.max(np.abs(zero["fe"])),
                          np.max(np.abs(zero["fj"]))))
    # A translated and uniformly boosted source must give the same radiation
    # after one inertial-frame translation.  This specifically rejects the
    # tempting but wrong instantaneous-COM recentering.
    avec=np.column_stack((0.7+0.003*t,-0.4+0.001*t,0.2-0.002*t))
    mass=np.full_like(t,2.3)
    dip=mass[:,None]*avec
    qmat=_matrix(q)+0.5*mass[:,None,None]*_stf_outer(avec,avec)
    qraw=np.column_stack((qmat[:,0,0],qmat[:,1,1],qmat[:,2,2],qmat[:,0,1],
                          qmat[:,0,2],qmat[:,1,2]))
    qback,_=_inertial_frame_quadrupole(t,qraw,mass,dip,31)
    boost_rel=float(np.max(np.abs(qback-q))/max(float(np.max(np.abs(q))),1e-300))

    # Irregular accepted timesteps are normal on the KDK route.  The fit must
    # use those times directly and retain the analytic flux.
    dt=np.diff(t)
    ti=np.concatenate(([0.0],np.cumsum(dt*(1.0+0.08*np.sin(np.arange(len(dt)))))))
    xi,yi=radius*np.cos(omega*ti),radius*np.sin(omega*ti)
    qi=np.column_stack((mu*(xi*xi-r2/3.0),mu*(yi*yi-r2/3.0),
                        np.full_like(ti,-mu*r2/3.0),mu*xi*yi,
                        np.zeros_like(ti),np.zeros_like(ti)))
    ir=_one_analysis(ti,qi,31,9); ie=int(ir["edge"])
    irregular_rel=float(np.max(np.abs(ir["fe"][ie:-ie]/fe_exact-1.0)))

    rng=np.random.default_rng(20260810)
    noisy=q + rng.normal(scale=1e-11*float(np.max(np.abs(q))),size=q.shape)
    nr=_one_analysis(t,noisy,31,9); ne=int(nr["edge"])
    noisy_rel=float(np.median(np.abs(nr["fe"][ne:-ne]/fe_exact-1.0)))

    # --- SOURCE-DISCONTINUITY GUARD ARMS (2026-08-19).
    # (a) a clean synthetic signal must be untouched by the guard,
    # (b) the SAME signal with an injected step must be detected, the
    #     contaminated window excluded, and the energy recovered,
    # (c) a step too central/large for the surviving data must yield
    #     NOT_EVALUABLE and not a number.
    # Arm (b) is the one that proves the guard works, and it carries its own
    # control: the unguarded integral of the same stepped data, which must be
    # enormous.  If the injection did not break the naive integral, the arm
    # would be vacuous decoration.
    guard_clean_unaffected=False; guard_step_recovered=False
    guard_overload_not_evaluable=False
    guard_clean_events=-1; guard_step_events=-1
    guard_recovery_rel=float("inf"); guard_recovery_rel_full=float("inf")
    windows_clean=False
    guard_unguarded_over_clean=0.0; guard_excluded_fraction=float("nan")
    guard_clean_margin_M=float("inf"); guard_clean_margin_Q=float("inf")
    with tempfile.TemporaryDirectory(prefix="xcfc_gw_step_") as td:

        def _fixture(path: Path, tt: np.ndarray, qq: np.ndarray,
                     mm: np.ndarray) -> Path:
            rows=[]
            for i in range(len(tt)):
                tr=abs(float(np.sum(qq[i,:3])))
                rows.append([i,float(tt[i]),
                    "accepted_t0_constraint" if i==0 else
                    "accepted_fullstep_endpoint_constraint",0,1,
                    float(mm[i]),0.0,0.0,0.0,*map(float,qq[i]),tr,5.0,0.0,0.0])
            with path.open("w",newline="",encoding="utf-8") as f:
                w=csv.writer(f); w.writerow(GW_COLUMNS); w.writerows(rows)
            return path

        def _orbit(n: int, periods: float) -> tuple[np.ndarray,np.ndarray,
                                                    np.ndarray]:
            tt=np.linspace(0.0,periods*period,n)
            xx,yy=radius*np.cos(omega*tt),radius*np.sin(omega*tt)
            qq=np.column_stack((mu*(xx*xx-r2/3.0),mu*(yy*yy-r2/3.0),
                                np.full_like(tt,-mu*r2/3.0),mu*xx*yy,
                                np.zeros_like(tt),np.zeros_like(tt)))
            # A slow smooth leak, so the mass channel has a real scale to be
            # thresholded against -- an exactly constant mass is degenerate
            # and the guard says so instead of dividing by zero.
            mm=2.0-1.0e-5*tt
            return tt,qq,mm

        def _inject(tt,qq,mm,row,dm):
            """Remove a parcel dm at the orbit position of ``row``, once.

            Both the source mass and the quadrupole step, which is what
            matter leaving the metric grid does.  Everything after the row
            sits at the new level: a LEVEL SHIFT, not a spike.
            """
            q2_=qq.copy(); m2_=mm.copy()
            xr,yr=radius*np.cos(omega*tt[row]),radius*np.sin(omega*tt[row])
            dq=np.array([dm*(xr*xr-r2/3.0),dm*(yr*yr-r2/3.0),
                         -dm*r2/3.0,dm*xr*yr,0.0,0.0])
            q2_[row:]-=dq[None,:]
            m2_[row:]-=dm
            return q2_,m2_

        gt,gq,gm=_orbit(401,4.0)
        clean_csv=_fixture(Path(td)/"clean.csv",gt,gq,gm)
        clean_rep,clean_arr=analyse(clean_csv,11,5,None,frame="box")
        cg=clean_rep["source_discontinuity_guard"]
        guard_clean_events=int(cg["event_count"])
        guard_clean_margin_M=float(
            cg["channels"]["M_q"]["max_statistic_over_scale"])
        guard_clean_margin_Q=float(
            cg["channels"]["quadrupole_tensor"]["max_statistic_over_scale"])
        cedge=int(clean_rep["primary_excludes_edge_samples_each_side"])
        csl=slice(cedge,len(gt)-cedge)
        # Recomputed OUTSIDE the tool: with no event the reported integral
        # must be the plain unsegmented trapezoid, to the last bit.
        clean_direct=float(_trap(clean_arr["F_E"][csl],gt[csl]))
        clean_E=clean_rep["E_GW_out_primary"]
        guard_clean_unaffected=bool(
            guard_clean_events==0 and
            clean_rep["flux_integral_status"]=="EVALUABLE" and
            isinstance(clean_E,float) and clean_E==clean_direct and
            "E_GW_out_primary_by_valid_interval" not in clean_rep and
            "source_discontinuity_contaminated" not in clean_arr and
            abs(clean_E/(fe_exact*(gt[csl][-1]-gt[csl][0]))-1.0)<1e-3)

        inj=200
        sq,sm=_inject(gt,gq,gm,inj,0.5)
        step_csv=_fixture(Path(td)/"step.csv",gt,sq,sm)
        step_rep,step_arr=analyse(step_csv,11,5,None,frame="box")
        sg=step_rep["source_discontinuity_guard"]
        guard_step_events=int(sg["event_count"])
        guard_excluded_fraction=float(sg["excluded_fraction_of_primary"])
        step_E=step_rep["E_GW_out_primary"]
        # The clean reference over exactly the intervals the guard kept,
        # rebuilt from the reported TIMES rather than from tool internals.
        ref=0.0
        for ta,tb in (sg["valid_time_intervals"] or []):
            m=(gt>=ta)&(gt<=tb)
            ref+=float(_trap(clean_arr["F_E"][m],gt[m]))
        if isinstance(step_E,float) and ref>0.0:
            guard_recovery_rel=abs(step_E/ref-1.0)
            guard_recovery_rel_full=abs(step_E/float(clean_E)-1.0)
        unguarded_rep,_=analyse(step_csv,11,5,None,frame="box",
                                source_discontinuity_exclusion=False)
        if isinstance(clean_E,float) and clean_E>0.0:
            guard_unguarded_over_clean=float(
                unguarded_rep["E_GW_out_primary"])/clean_E
        ev=sg["events"][0] if sg["events"] else {}
        # The sliding-phase screens must be restricted too, and behaviourally:
        # NO reported pi/2 window may overlap the excluded stretch.  Checking
        # the windows themselves, not just the flag, is what makes removing
        # the mask a test failure instead of a silent regression.
        sw=step_rep["certification"]["sliding_phase_windows"]
        ex=(sg["excluded_time_intervals"] or [[math.inf,-math.inf]])[0]
        windows_clean=(
            sw.get("windows_restricted_to_source_continuous_intervals") is True
            and int(sw.get("windows",0))>0 and
            not any(wa<=ex[1] and wb>=ex[0]
                    for wa,wb in sw.get("time_intervals",())))
        guard_step_recovered=bool(
            guard_step_events==1 and
            ev.get("t_after")==float(gt[inj]) and
            set(ev.get("channels",()))=={"M_q","quadrupole_tensor"} and
            step_rep["flux_integral_status"]=="EVALUABLE" and
            len(sg["valid_time_intervals"] or ())==2 and
            len(sg["excluded_time_intervals"] or ())==1 and
            (sg["excluded_time_intervals"] or [[math.inf,-math.inf]])[0][0]
            <=float(gt[inj])<=
            (sg["excluded_time_intervals"] or [[math.inf,-math.inf]])[0][1] and
            guard_excluded_fraction<STEP_GUARD_MAX_EXCLUDED_FRACTION and
            len(step_rep.get("E_GW_out_primary_by_valid_interval") or ())==2 and
            "source_discontinuity_contaminated" in step_arr and
            step_rep["certification"].get("source_continuity_eligible") is False
            and windows_clean and
            guard_recovery_rel<1e-9 and guard_recovery_rel_full<0.06 and
            guard_unguarded_over_clean>50.0 and
            unguarded_rep["source_discontinuity_guard"]
            .get("operator_override_exclusion_disabled") is True)

        # (c) the same injection at the centre of a run only a few stencils
        # long: what is left cannot support the analysis, so the answer is a
        # refusal, not a smaller number.
        ot,oq,om=_orbit(101,1.0)
        oq,om=_inject(ot,oq,om,50,0.5)
        over_csv=_fixture(Path(td)/"overload.csv",ot,oq,om)
        over_rep,_=analyse(over_csv,11,5,None,frame="box")
        og=over_rep["source_discontinuity_guard"]
        guard_overload_not_evaluable=bool(
            int(og["event_count"])>=1 and
            over_rep["flux_integral_status"]=="NOT_EVALUABLE" and
            over_rep["E_GW_out_primary"] is None and
            over_rep["J_GW_out_primary_xyz"] is None and
            over_rep["E_control_spread"]["full_span_over_abs_median"] is None and
            isinstance(over_rep.get("flux_integral_not_evaluable_reason"),str) and
            over_rep["certification"]["J_status"]=="NOT_EVALUABLE" and
            over_rep["certification"]["ADM_status"]=="NOT_EVALUABLE" and
            float(og["excluded_fraction_of_primary"])>
            STEP_GUARD_MAX_EXCLUDED_FRACTION)

    # End-to-end schema/receipt/phase gate.  This catches API refactors that a
    # derivative-only test cannot, plus fail-closed missing-row/nonfinite data.
    pipeline_ok=False; receipt_mismatch_withheld=False
    bt25_receipt_accepted=False; legacy_bt25_schott_interpretation=False
    fade_receipt_annotated=False; fade_free_receipt_unannotated=False
    bad_step_rejected=False; nonfinite_rejected=False; schema_rejected=False
    with tempfile.TemporaryDirectory(prefix="xcfc_gw_flux_") as td:
        csv_path=Path(td)/"gw.csv"; rec_path=Path(td)/"run.json"
        tt=np.linspace(0.0,2.0*period,101)
        xx,yy=radius*np.cos(omega*tt),radius*np.sin(omega*tt)
        qq=np.column_stack((mu*(xx*xx-r2/3.0),mu*(yy*yy-r2/3.0),
                            np.full_like(tt,-mu*r2/3.0),mu*xx*yy,
                            np.zeros_like(tt),np.zeros_like(tt)))
        rows=[]
        for i in range(len(tt)):
            tr=abs(float(np.sum(qq[i,:3])))
            rows.append([i,float(tt[i]),
                "accepted_t0_constraint" if i==0 else
                "accepted_fullstep_endpoint_constraint",0,1,2.0,0.0,0.0,0.0,
                *map(float,qq[i]),tr,5.0,0.0,0.0])
        with csv_path.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(GW_COLUMNS); w.writerows(rows)
        raw_scale=np.max(np.abs(qq),axis=1)
        trace_max=float(np.max(np.abs(np.sum(qq[:,:3],axis=1)) /
                               np.maximum(raw_scale,1e-300)))
        rec={
            "gw_extraction_selected":True,"gw_extraction_model":GW_MODEL,
            "gw_extraction_csv_schema_version":1,
            "gw_extraction_every_accepted_steps":1,
            "gw_extraction_csv_columns":",".join(GW_COLUMNS),
            "gw_extraction_path":str(csv_path),"gw_moments_rows":len(tt),
            "gw_moments_rows_expected":len(tt),
            "gw_moments_rows_complete_through_last_accepted_step":True,
            "gw_moments_max_source_age_steps":0,
            "gw_moments_inconsistent_rows":0,
            "gw_moments_trace_rel_max":trace_max,
            "gw_reaction_model":"off","gw_reaction_selected":False,
            "hold_steps":len(tt)-1,"hold_t_end_reached":float(tt[-1]),
            "hold_J0":5.0,"hold_J_end":5.0,
            "t0_M_adm_constraint_volume":2.0,
            "final_M_adm_constraint_volume":2.0,
            "gw_moments_live_phase":"accepted_fullstep_endpoint_constraint",
        }
        rec_path.write_text(json.dumps(rec),encoding="utf-8")
        pr,_=analyse(csv_path,11,5,rec_path,frame="box")
        pc=pr["certification"]; ps=pc["sliding_phase_windows"]
        pipeline_ok=(pr["receipt_consistency"]["pass"] is True and
                     pr["campaign_certified"] is False and
                     int(ps.get("independent_nonoverlapping_windows",0))>=1)
        # bt25 arm: a full-matter Burke--Thorne run must pass receipt
        # consistency exactly like legacy-bulk25.  Without this arm the
        # allowed-model list above can silently drop bt25 again and take the
        # whole certification screen to NOT_EVALUABLE on every real bt25 run.
        bt_rows=[list(r) for r in rows]
        bt_dJ,bt_dEps=-0.25,-0.125
        for i,r in enumerate(bt_rows):
            frac=i/max(len(bt_rows)-1,1)
            r[-2]=bt_dJ*frac          # dJ_rr_cum
            r[-1]=bt_dEps*frac        # dEps_rr_cum
        bt_csv=Path(td)/"gw_bt25.csv"
        with bt_csv.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(GW_COLUMNS); w.writerows(bt_rows)
        bt_rec=dict(rec)
        bt_rec.update({
            "gw_extraction_model":GW_MODEL,
            "gw_extraction_path":str(bt_csv),
            "gw_reaction_model":"bt25","gw_reaction_selected":True,
            "hold_rr":False,"hold_rr_bt":True,
            "hold_rr_dJ":bt_dJ,"hold_rr_dEps_canonical_work":bt_dEps,
            "gw_reaction_bt25_derivative_evidence_schema":4,
            "gw_reaction_bt25_exact_Q5_used":False,
        })
        bt_rec_path=Path(td)/"bt25.json"
        bt_rec_path.write_text(json.dumps(bt_rec),encoding="utf-8")
        bt_report,_=analyse(bt_csv,11,5,bt_rec_path,frame="box")
        # What must hold: the receipt screen ACCEPTS bt25 (this is the check
        # that silently disabled the whole certification path), the ledger
        # columns are seen as a live reaction, and the ADM reason does not
        # reinterpret schema-4 compatibility zeros as Q5/Schott data.
        # J_status stays
        # NOT_EVALUABLE here for the same reason as the baseline arm -- the
        # synthetic J series is constant, so it is below the signal floor --
        # and that is a property of the fixture, not of bt25 support.
        bt_cert=bt_report["certification"]
        bt_reason=str(bt_report["physical_adm_balance_reason"])
        bt25_receipt_accepted=(
            bt_report["receipt_consistency"]["pass"] is True and
            bt_cert.get("reaction_active_on_primary_interval") is True and
            "not exact Q5" in bt_reason and
            "no analytic Schott mapping" in bt_reason and
            "Schott mapping EXISTS" not in bt_reason)
        legacy_bt_rec=dict(bt_rec)
        legacy_bt_rec["gw_reaction_bt25_derivative_evidence_schema"]=3
        legacy_bt_rec_path=Path(td)/"bt25_legacy.json"
        legacy_bt_rec_path.write_text(json.dumps(legacy_bt_rec),encoding="utf-8")
        legacy_bt_report,_=analyse(bt_csv,11,5,legacy_bt_rec_path,frame="box")
        legacy_bt25_schott_interpretation=(
            "Schott mapping EXISTS on this legacy run" in
            str(legacy_bt_report["physical_adm_balance_reason"]))
        # fade arm: --gw-reaction-fade (2026-08-18) lets an evidence-class
        # refusal after activation cut the force to exact zero while the run
        # and the CSV continue with the applied ledger FROZEN.  Two
        # regressions this arm pins down: (a) a coasted (plateaued-ledger)
        # tail must NOT be misread as reaction-off — reaction_active and the
        # receipt endpoint checks must still hold against the frozen ledger;
        # (b) applied_reaction_comparison must carry the fade_note
        # annotation, because its ratios integrate extraction over the whole
        # primary interval against that frozen denominator.  The paired
        # no-fade-key run on the SAME plateaued CSV must stay
        # annotation-free (legacy receipts keep byte-identical output).
        fd_rows=[list(r) for r in rows]
        fd_dJ,fd_dEps=-0.25,-0.125
        fd_plateau=(2*len(fd_rows))//3   # ramp, then freeze the last third
        for i,r in enumerate(fd_rows):
            frac=min(i,fd_plateau)/max(fd_plateau,1)
            r[-2]=fd_dJ*frac          # dJ_rr_cum
            r[-1]=fd_dEps*frac        # dEps_rr_cum
        fd_csv=Path(td)/"gw_fade.csv"
        with fd_csv.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(GW_COLUMNS); w.writerows(fd_rows)
        fd_faded=len(fd_rows)-1-fd_plateau
        fd_rec=dict(bt_rec)
        fd_rec.update({
            "gw_extraction_path":str(fd_csv),
            "hold_rr_dJ":fd_dJ,"hold_rr_dEps_canonical_work":fd_dEps,
            "gw_reaction_bt25_availability_schema":3,
            "gw_reaction_bt25_fade_enabled":True,
            "hold_rr_bt_fade_enabled":True,
            "hold_rr_bt_faded_rows":fd_faded,
            "hold_rr_bt_fade_intervals":1,
            "hold_rr_bt_reactivations":0,
            "hold_rr_bt_fade_first_time":float(tt[fd_plateau+1]),
            "hold_rr_bt_last_applied_step":fd_plateau,
            "hold_rr_bt_last_applied_time":float(tt[fd_plateau]),
            "hold_rr_bt_fade_flux_semantics":(
                "unavailable_not_zero_and_not_included_in_activation_"
                "ready_command_or_bypass_integrals"),
        })
        fd_rec_path=Path(td)/"bt25_fade.json"
        fd_rec_path.write_text(json.dumps(fd_rec),encoding="utf-8")
        fd_report,_=analyse(fd_csv,11,5,fd_rec_path,frame="box")
        fd_checks=fd_report["receipt_consistency"]["checks"]
        fd_comp=fd_report.get("applied_reaction_comparison",{})
        fade_receipt_annotated=(
            fd_report["receipt_consistency"]["pass"] is True and
            fd_report["certification"]
            .get("reaction_active_on_primary_interval") is True and
            fd_checks.get("reaction_J_endpoint") is True and
            fd_checks.get("reaction_eps_endpoint") is True and
            isinstance(fd_comp.get("fade_note"),str) and
            fd_comp.get("fade_faded_rows")==fd_faded and
            fd_comp.get("fade_intervals")==1)
        fd_nofade_rec=dict(fd_rec)
        for k in ("hold_rr_bt_fade_enabled","hold_rr_bt_faded_rows",
                  "hold_rr_bt_fade_intervals","hold_rr_bt_reactivations",
                  "hold_rr_bt_fade_first_time",
                  "hold_rr_bt_last_applied_step",
                  "hold_rr_bt_last_applied_time",
                  "hold_rr_bt_fade_flux_semantics",
                  "gw_reaction_bt25_fade_enabled"):
            fd_nofade_rec.pop(k,None)
        fd_nofade_rec["gw_reaction_bt25_availability_schema"]=2
        fd_nofade_path=Path(td)/"bt25_fade_free.json"
        fd_nofade_path.write_text(json.dumps(fd_nofade_rec),encoding="utf-8")
        fd_nofade_report,_=analyse(fd_csv,11,5,fd_nofade_path,frame="box")
        fd_nofade_comp=fd_nofade_report.get("applied_reaction_comparison",{})
        fade_free_receipt_unannotated=(
            fd_nofade_report["receipt_consistency"]["pass"] is True and
            "fade_note" not in fd_nofade_comp and
            "fade_note" not in bt_report["applied_reaction_comparison"])

        rec["gw_extraction_model"]="wrong-model"
        rec_path.write_text(json.dumps(rec),encoding="utf-8")
        bad_report,_=analyse(csv_path,11,5,rec_path,frame="box")
        receipt_mismatch_withheld=(
            bad_report["receipt_consistency"]["pass"] is False and
            bad_report["certification"]["J_status"]=="NOT_EVALUABLE" and
            bad_report["certification"]["ADM_status"]=="NOT_EVALUABLE")
        rows[20][0]=21
        bad=Path(td)/"bad_step.csv"
        with bad.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(GW_COLUMNS); w.writerows(rows)
        try: _read_csv(bad)
        except ValueError: bad_step_rejected=True
        rows[20][0]=20; rows[20][-3]=float("nan")
        bad=Path(td)/"bad_finite.csv"
        with bad.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(GW_COLUMNS); w.writerows(rows)
        try: _read_csv(bad)
        except ValueError: nonfinite_rejected=True
        bad=Path(td)/"bad_schema.csv"
        with bad.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(GW_COLUMNS[:-1])
            w.writerows([row[:-1] for row in rows])
        try: _read_csv(bad)
        except ValueError: schema_rejected=True
    # STRAIN ARM (tolerance 2e-7, matching the flux arms: this fixture
    # is 200 samples/period, so ~3e-8 truncation is its floor -- a finer
    # fixture reaches 4e-12, verified separately).
    # For equal circular point masses Qxx-Qyy = mu a^2 cos(2wt),
    # so |r*h_plus| = |Qddot_xx - Qddot_yy| has amplitude 4 w^2 mu a^2 exactly,
    # and r*h_cross must match it (same amplitude, rotated 45 deg). Interior
    # rows only: the window is one-sided at the ends by construction.
    _q2, _, _ = _fit_derivatives(t, q, 31, 9)
    _rhp, _rhc = strain_tt(_q2, "z")
    _in = slice(len(t) // 10, -(len(t) // 10))
    _amp_theory = 4.0 * omega * omega * mu * radius * radius
    strain_plus_rel = abs(float(np.abs(_rhp[_in]).max()) - _amp_theory) / _amp_theory
    strain_cross_rel = abs(float(np.abs(_rhc[_in]).max()) - _amp_theory) / _amp_theory

    result = {
        "circular_strain_plus_rel": strain_plus_rel,
        "circular_strain_cross_rel": strain_cross_rel,
        "circular_energy_flux_rel_max": fe_rel,
        "circular_Jz_flux_rel_max": fj_rel,
        "circular_transverse_J_abs_max": transverse,
        "stationary_flux_abs_max": zero_flux,
        "inertial_translation_quadrupole_rel_max":boost_rel,
        "irregular_dt_energy_flux_rel_max":irregular_rel,
        "small_noise_energy_flux_rel_median":noisy_rel,
        "analysis_pipeline_gate_pass":pipeline_ok,
        "receipt_mismatch_withholds_balance":receipt_mismatch_withheld,
        "bt25_receipt_accepted":bt25_receipt_accepted,
        "legacy_bt25_schott_interpretation":legacy_bt25_schott_interpretation,
        "fade_receipt_fade_note_annotated":fade_receipt_annotated,
        "fade_free_receipt_no_fade_note":fade_free_receipt_unannotated,
        "missing_step_rejected":bad_step_rejected,
        "nonfinite_ledger_rejected":nonfinite_rejected,
        "missing_schema_column_rejected":schema_rejected,
        "source_step_clean_events":guard_clean_events,
        "source_step_clean_margin_M_q_over_scale":guard_clean_margin_M,
        "source_step_clean_margin_quadrupole_over_scale":guard_clean_margin_Q,
        "source_step_clean_unaffected":guard_clean_unaffected,
        "source_step_detected_events":guard_step_events,
        "source_step_excluded_fraction":guard_excluded_fraction,
        "source_step_recovered_rel_vs_same_intervals":guard_recovery_rel,
        "source_step_recovered_rel_vs_full_clean":guard_recovery_rel_full,
        "source_step_unguarded_over_clean":guard_unguarded_over_clean,
        "source_step_phase_windows_avoid_excluded_stretch":windows_clean,
        "source_step_guard_recovers":guard_step_recovered,
        "source_step_overload_not_evaluable":guard_overload_not_evaluable,
        "pass": strain_plus_rel < 2e-7 and strain_cross_rel < 2e-7
                and fe_rel < 2e-7 and fj_rel < 2e-7 and transverse < 1e-12
                and zero_flux < 1e-20 and boost_rel<1e-12
                and irregular_rel<2e-6 and noisy_rel<2e-3 and pipeline_ok
                and receipt_mismatch_withheld and bt25_receipt_accepted
                and legacy_bt25_schott_interpretation
                and fade_receipt_annotated and fade_free_receipt_unannotated
                and bad_step_rejected and nonfinite_rejected and schema_rejected
                and guard_clean_unaffected and guard_step_recovered
                and guard_overload_not_evaluable,
    }
    if not result["pass"]:
        raise RuntimeError(f"quadrupole selftest failed: {result}")
    return result


def _announce_source_discontinuities(report: dict[str, object]) -> None:
    """Say it out loud on stderr as well as inside the JSON.

    stdout stays a single JSON document -- callers parse it -- so the banner
    goes to stderr, where a human running the tool cannot miss it.
    """
    g = report.get("source_discontinuity_guard") or {}
    events = g.get("events") or []
    if not events:
        return
    say = lambda s: print(s, file=sys.stderr)
    say("!! SOURCE DISCONTINUITY GUARD: %d event(s) detected" % len(events))
    for name, ch in (g.get("channels") or {}).items():
        say("   channel %-18s scale(median|increment|)=%.6g  threshold=%s "
            "(factor %g)  max statistic=%.6g at t=%s"
            % (name, ch.get("scale_median_abs_increment", float("nan")),
               ("%.6g" % ch["threshold"]) if ch.get("threshold") else "DEGENERATE",
               ch.get("factor", float("nan")),
               ch.get("max_statistic", float("nan")),
               ch.get("t_of_max_statistic")))
    for ev in events:
        say("   event t=%.6f..%.6f  channels=%s  M_q step=%.6g  "
            "|dQ|=%.6g  over threshold: M_q x%s quad x%s"
            % (ev["t_before"], ev["t_after"], ",".join(ev["channels"]),
               ev["M_q_signed_step"], ev["quadrupole_step_frobenius"],
               ("%.3g" % ev["M_q_statistic_over_threshold"])
               if ev.get("M_q_statistic_over_threshold") else "n/a",
               ("%.3g" % ev["quadrupole_statistic_over_threshold"])
               if ev.get("quadrupole_statistic_over_threshold") else "n/a"))
    say("   excluded %d of the primary rows (%.4f) over %s"
        % (g.get("excluded_samples_in_primary", 0),
           g.get("excluded_fraction_of_primary", 0.0),
           g.get("excluded_time_intervals")))
    say("   source-continuous intervals that survive: %s"
        % (g.get("valid_time_intervals"),))
    say("   flux integrated over disjoint intervals: %s"
        % (g.get("integrated_time_intervals"),))
    if report.get("flux_integral_status") == "NOT_EVALUABLE":
        say("   FLUX INTEGRAL NOT_EVALUABLE: %s"
            % report.get("flux_integral_not_evaluable_reason"))
    if g.get("operator_override_exclusion_disabled"):
        say("   %s" % g.get("operator_override_warning"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("gw_csv", nargs="?", type=Path)
    ap.add_argument("--window", type=int, default=21,
                    help="odd local-fit sample count (default: 21)")
    ap.add_argument("--degree", type=int, default=7,
                    help="local Chebyshev polynomial degree (default: 7)")
    ap.add_argument("--receipt", type=Path,
                    help="optional run JSON for applied-RR comparison")
    ap.add_argument("--frame", choices=("inertial-com", "box"),
                    default="inertial-com",
                    help="fixed frame for differentiation (default: launch-COM inertial tangent)")
    ap.add_argument("--frame-fit-samples", type=int,
                    help="launch samples used for the inertial COM tangent (default: window)")
    ap.add_argument("--precision-fraction", type=float, default=0.03,
                    help="single-run precision-screen fraction (default: 0.03)")
    ap.add_argument("--pass-fraction", type=float, default=0.10,
                    help="single-run pass-screen fraction (default: 0.10)")
    ap.add_argument("--warn-fraction", type=float, default=0.25,
                    help="single-run warning-screen fraction (default: 0.25)")
    ap.add_argument("--signal-floor-multiplier", type=float, default=10.0,
                    help="minimum signal/control-floor ratio (default: 10)")
    ap.add_argument("--min-phase-windows", type=int, default=1,
                    help="minimum independent orbital pi/2 windows (default: 1)")
    ap.add_argument("--no-source-discontinuity-exclusion", action="store_true",
                    help="AUDIT ONLY: keep detecting and reporting source "
                         "discontinuities but do NOT exclude the contaminated "
                         "samples, reproducing the pre-2026-08-19 "
                         "differentiation-burst-contaminated integral")
    ap.add_argument("--report", type=Path,
                    help="JSON output (default: <gw.csv>.flux.json)")
    ap.add_argument("--flux-csv", type=Path,
                    help="derived rate series (default: <gw.csv>.flux.csv)")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        print(json.dumps(selftest(), indent=2, sort_keys=True))
        if args.gw_csv is None:
            return 0
    if args.gw_csv is None:
        ap.error("gw_csv is required unless --selftest is used alone")

    report, arrays = analyse(args.gw_csv, args.window, args.degree, args.receipt,
                             args.frame,args.frame_fit_samples,
                             args.precision_fraction,args.pass_fraction,
                             args.warn_fraction,args.signal_floor_multiplier,
                             args.min_phase_windows,
                             not args.no_source_discontinuity_exclusion)
    _announce_source_discontinuities(report)
    report_path = args.report or args.gw_csv.with_suffix(".flux.json")
    flux_path = args.flux_csv or args.gw_csv.with_suffix(".flux.csv")
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True,
                                      allow_nan=False) + "\n",
                           encoding="utf-8")
    _write_flux_csv(flux_path, arrays)
    print(json.dumps(report, indent=2, sort_keys=True,allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
