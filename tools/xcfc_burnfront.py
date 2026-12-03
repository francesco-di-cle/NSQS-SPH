#!/usr/bin/env python3
"""Delivered-front-speed measurement for XCFC combustion runs.

Reads burn_ignitions.csv (written by the production driver next to the run
receipt: one row per conversion event with the exact event coordinate time,
position, fuel state, metric factors and the locally prescribed front speed)
and estimates the DELIVERED front speed, the XCFC analogue of the Newtonian
burnprobe/burn_calibrate certification.

Method: chain speeds.  Events are sorted by ignition time; each event is
paired with the nearest EARLIER event in coordinate space (bounded backward
window, so the tool stays O(n*K) on production event counts), and the pair
speed is distance / time-lag.  The median of that distribution is the
delivered-speed estimate; the per-event prescribed speed column gives the
delivered/prescribed ratio directly, which is the number the Newtonian
labelling protocol (SPEC 24.6c) asks for.

Two summaries are reported:
  * coordinate: raw coordinate distance / coordinate time;
  * proper: pair-mean psi^2 * distance / (pair-mean alpha * time) when the
    CSV carries psi/alpha columns — the local proper-length / Eulerian
    proper-time estimate.  The residual W factor (prescribed speeds live in
    the fluid rest frame) is not corrected; at the validation tier W-1 < 4%.

Pairs with superluminal speed (v >= 1) are excluded from the summaries and
counted separately: they are same-front-shell artifacts (several particles of
one shell igniting within one step), not front propagation.
"""

import argparse
import csv
import json
import math
import os
import statistics
import sys

CHAIN_WINDOW = 512  # backward search window; front neighbors ignite recently


def load_events(csv_path):
    events = []
    bad_rows = 0
    with open(csv_path, newline="") as f:
        for lineno, row in enumerate(csv.DictReader(f), start=2):
            try:
                e = {
                    "t": float(row["t"]),
                    "index": int(row["index"]),
                    "x": float(row["x"]),
                    "y": float(row["y"]),
                    "z": float(row["z"]),
                    "rho_fuel": float(row["rho_fuel"]),
                    "u_fuel": float(row["u_fuel"]),
                    "v_front_local": float(row["v_front_local"]),
                }
                # Metric columns are present in CSVs written after the frame
                # correction landed; older CSVs degrade to coordinate-only.
                e["psi"] = float(row["psi"]) if row.get("psi") else None
                e["alpha"] = float(row["alpha"]) if row.get("alpha") else None
                e["W"] = float(row["W"]) if row.get("W") else None
            except (TypeError, ValueError, KeyError):
                # A truncated final line (crash mid-write) must not kill the
                # verdict for the analyzable prefix; it is counted instead.
                bad_rows += 1
                print(f"warning: skipping malformed CSV row at line "
                      f"{lineno}", file=sys.stderr)
                continue
            events.append(e)
    events.sort(key=lambda e: e["t"])
    return events, bad_rows


def chain_pairs(events, min_dt=0.0, window=CHAIN_WINDOW):
    """Pair each event with the nearest earlier event within the window."""
    pairs = []
    for i, e in enumerate(events):
        best = None
        best_d = None
        for j in range(max(0, i - window), i):
            p = events[j]
            dt = e["t"] - p["t"]
            if dt <= min_dt:
                continue
            d = math.dist((e["x"], e["y"], e["z"]),
                          (p["x"], p["y"], p["z"]))
            if best_d is None or d < best_d:
                best_d = d
                best = p
        if best is None:
            continue
        dt = e["t"] - best["t"]
        v = best_d / dt
        pair = {
            "t": e["t"], "dist": best_d, "dt": dt, "v": v,
            "v_prescribed": e["v_front_local"],
        }
        if e["psi"] is not None and best["psi"] is not None:
            psi2 = (0.5 * (e["psi"] + best["psi"])) ** 2
            al = 0.5 * (e["alpha"] + best["alpha"])
            pair["v_proper"] = psi2 * best_d / (al * dt) if al > 0 else None
        pairs.append(pair)
    return pairs


def summarize(vals):
    s = sorted(v for v in vals if v is not None and math.isfinite(v))
    if not s:
        return {"n": 0}
    q = statistics.quantiles(s, n=100, method="inclusive") \
        if len(s) > 1 else [s[0]] * 99
    return {
        "n": len(s),
        "median": statistics.median(s),
        "p16": q[15],
        "p84": q[83],
        "mean": statistics.fmean(s),
        "min": s[0],
        "max": s[-1],
    }


def find_receipt(rdir, explicit=None):
    """Resolve the science receipt like tools/explain_run.py: through the
    run_info.json 'science_receipt' pointer first, then by glob fallback."""
    if explicit:
        with open(explicit) as f:
            return json.load(f)
    info_path = os.path.join(rdir, "run_info.json")
    if os.path.exists(info_path):
        try:
            with open(info_path) as f:
                info = json.load(f)
            ptr = info.get("science_receipt")
            if ptr:
                cand = ptr if os.path.isabs(ptr) else os.path.join(rdir, os.path.basename(ptr))
                if os.path.exists(cand):
                    with open(cand) as f:
                        return json.load(f)
        except (OSError, json.JSONDecodeError):
            pass
    for name in sorted(os.listdir(rdir or ".")):
        if not name.endswith(".json") or name == "run_info.json":
            continue
        try:
            with open(os.path.join(rdir, name)) as f:
                j = json.load(f)
        except (OSError, json.JSONDecodeError):
            continue
        if isinstance(j, dict) and "combustion_selected" in j:
            return j
    return {}


def analyze(csv_path, receipt=None, min_dt=0.0):
    """The whole verdict as a dict. Shared by main() and tools/explain_run.py
    (which computes and stores the verdict automatically when a burning run
    is reported without one)."""
    receipt = receipt or {}
    events, bad_rows = load_events(csv_path)
    pairs = chain_pairs(events, min_dt=min_dt)
    physical = [p for p in pairs if p["v"] < 1.0]
    artifacts = len(pairs) - len(physical)
    prescribed_failures = sum(
        1 for e in events if not math.isfinite(e["v_front_local"]))
    return {
        "events": len(events),
        "malformed_csv_rows_skipped": bad_rows,
        "prescribed_speed_eval_failures": prescribed_failures,
        "chain_pairs": len(pairs),
        "superluminal_pairs_excluded": artifacts,
        "t_first": events[0]["t"] if events else None,
        "t_last": events[-1]["t"] if events else None,
        "delivered_coordinate_speed": summarize(
            [p["v"] for p in physical]),
        "delivered_proper_speed": summarize(
            [p.get("v_proper") for p in physical]),
        "prescribed_local_speed": summarize(
            [e["v_front_local"] for e in events]),
        "delivered_over_prescribed_coordinate": summarize(
            [p["v"] / p["v_prescribed"] for p in physical
             if p["v_prescribed"] > 0.0]),
        "delivered_over_prescribed_proper": summarize(
            [p["v_proper"] / p["v_prescribed"] for p in physical
             if p.get("v_proper") and p["v_prescribed"] > 0.0]),
        "speed_law": receipt.get("combustion_speed_law"),
        "prescribed_constant_v": receipt.get(
            "combustion_constant_local_speed"),
        "caveats": [
            "proper-speed correction uses pair-mean psi^2/alpha; the "
            "residual W factor (prescribed lives in the fluid rest frame) "
            "is uncorrected",
            "chain estimator includes numerical advection/re-anchoring "
            "bias by design; quote the prescribed speed only with the "
            "measured ratio, per the Newtonian labelling protocol",
            "superluminal pairs are same-shell ignition artifacts and are "
            "excluded from every summary; a large excluded count means "
            "the chain estimator is shell-limited, not front-limited",
        ],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run_dir",
                    help="run output directory containing burn_ignitions.csv "
                         "(or a direct path to the CSV)")
    ap.add_argument("--receipt", default=None,
                    help="run receipt JSON (default: resolved through "
                         "run_info.json's science_receipt pointer)")
    ap.add_argument("--min-dt", type=float, default=0.0,
                    help="ignore chain pairs closer in time than this "
                         "(default 0: only simultaneous events skipped)")
    ap.add_argument("--json-out", default=None,
                    help="write the verdict JSON here as well as stdout")
    args = ap.parse_args()

    if os.path.isdir(args.run_dir):
        csv_path = os.path.join(args.run_dir, "burn_ignitions.csv")
    else:
        csv_path = args.run_dir
    if not os.path.exists(csv_path):
        print(f"no ignition CSV at {csv_path}", file=sys.stderr)
        return 2

    rdir = os.path.dirname(csv_path)
    receipt = find_receipt(rdir, args.receipt)
    verdict = analyze(csv_path, receipt, min_dt=args.min_dt)
    body = json.dumps(verdict, indent=2)
    print(body)
    if args.json_out:
        with open(args.json_out, "w") as f:
            f.write(body + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
