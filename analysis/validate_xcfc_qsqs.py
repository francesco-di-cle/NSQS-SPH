#!/usr/bin/env python3
"""Fail-closed, read-only qualitative validator for XCFC QS-QS runs.

This tool validates recorded evidence.  It does not reconstruct canonical
momenta, interpolate a contact time, estimate ejecta, or certify collapse or a
remnant class.  Snapshot connectivity uses the evolver's symmetric M4 support
condition, r_ab < 2 hbar = h_a + h_b.

Exit codes: 0 = qualitative PASS, 1 = FAIL, 2 = NOT_EVALUABLE.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import reader  # noqa: E402


PASS = "PASS"
FAIL = "FAIL"
NE = "NOT_EVALUABLE"


def result(status, reason, **evidence):
    out = {"status": status, "reason": reason}
    if evidence:
        out["evidence"] = evidence
    return out


def _clean(obj):
    """Make strict JSON: numpy scalars -> Python, nonfinite floats -> null."""
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, np.ndarray)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    return obj


def _load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    if not isinstance(obj, dict):
        raise ValueError(f"{path}: top-level JSON value is not an object")
    return obj


def _receipt_paths(rundir, info):
    """Resolve only explicit/default receipt names; never choose ambiguously."""
    science_name = info.get("science_receipt")
    if science_name:
        science = rundir / str(science_name)
    else:
        candidates = [p for p in rundir.glob("*.json")
                      if p.name not in ("run_info.json", "thermodynamics.json")]
        science = candidates[0] if len(candidates) == 1 else None

    thermo_name = info.get("thermodynamics_receipt")
    thermo = rundir / str(thermo_name) if thermo_name else None
    if thermo is None and science is not None and science.exists():
        try:
            sj = _load_json(science)
        except (OSError, ValueError, json.JSONDecodeError):
            sj = {}
        if sj.get("thermodynamics_file"):
            thermo = rundir / str(sj["thermodynamics_file"])
    default_thermo = rundir / "thermodynamics.json"
    if thermo is None and default_thermo.exists():
        thermo = default_thermo
    return science, thermo


def _mass_centroid(pos, mass, mask):
    mt = float(np.sum(mass[mask], dtype=np.float64))
    if not (mt > 0.0):
        raise ValueError("an origin tag has no positive total M0")
    return np.sum(pos[mask] * mass[mask, None], axis=0,
                  dtype=np.float64) / mt


def _support_pairs(pos, h):
    """Exact unordered pairs satisfying r_ab < h_a+h_b, memory bounded.

    Querying every pair inside ``2*max(h)`` is correct but has a pathological
    memory cost when one diffuse outlier reaches the h ceiling: it makes every
    dense-core pair a candidate.  A count-only tree pass first selects the fast
    global query when its candidate array is modest.  Otherwise each particle
    queries ``2*h_i`` and the endpoint with the larger h owns the pair (equal h
    uses index order).  Every true pair is present because h_i>=h_j implies
    h_i+h_j <= 2*h_i.  The final strict support test is identical on both paths.
    """
    tree = cKDTree(pos)
    n = len(h)
    radius = 2.0 * float(np.max(h))
    ordered = int(tree.count_neighbors(tree, radius))
    global_candidates = max(0, (ordered - n) // 2)
    # Approximate live arrays cost several dozen bytes/candidate.  96*N keeps
    # the normal ~50-neighbour SPH graph on the faster path while bounding a
    # 9k-particle candidate working set to O(100 MB), not the O(N^2) gigabyte
    # spike caused by a lone h-ceiling outlier.
    if global_candidates <= 96 * n:
        pairs = tree.query_pairs(radius, output_type="ndarray")
        if not pairs.size:
            return (np.empty((0, 2), dtype=np.intp), np.empty(0), np.empty(0))
        delta = pos[pairs[:, 0]] - pos[pairs[:, 1]]
        distance = np.sqrt(np.einsum("ij,ij->i", delta, delta))
        support = h[pairs[:, 0]] + h[pairs[:, 1]]
        keep = distance < support
        return pairs[keep], distance[keep], support[keep]

    neighborhoods = tree.query_ball_point(pos, 2.0 * h, return_sorted=False)
    rows = []
    cols = []
    for i, neighbors in enumerate(neighborhoods):
        js = np.asarray(neighbors, dtype=np.intp)
        if js.size == 0:
            continue
        owned = (h[i] > h[js]) | ((h[i] == h[js]) & (i < js))
        js = js[owned]
        if js.size:
            rows.append(np.full(js.size, i, dtype=np.intp))
            cols.append(js)
    if not rows:
        return (np.empty((0, 2), dtype=np.intp), np.empty(0), np.empty(0))
    row = np.concatenate(rows)
    col = np.concatenate(cols)
    delta = pos[row] - pos[col]
    distance = np.sqrt(np.einsum("ij,ij->i", delta, delta))
    support = h[row] + h[col]
    keep = distance < support
    pairs = np.column_stack((row[keep], col[keep]))
    return pairs, distance[keep], support[keep]


def _snapshot_geometry(snap, box_L=None):
    """Direct geometry/connectivity observables for one v4 snapshot."""
    if snap.version != 4:
        raise ValueError(f"{snap.path}: snapshot version {snap.version}, need v4")
    if snap.star is None:
        raise ValueError(f"{snap.path}: no immutable origin-star tags")
    if int(getattr(snap, "nstar", 2)) != 2:
        raise ValueError(f"{snap.path}: nstar={getattr(snap, 'nstar', None)}, need 2")
    if snap.N <= 0:
        raise ValueError(f"{snap.path}: empty snapshot")

    pos = np.column_stack((snap.x, snap.y, snap.z)).astype(float, copy=False)
    mass = np.asarray(snap.m, dtype=float)
    h = np.asarray(snap.h, dtype=float)
    tag = np.asarray(snap.star)
    if not (np.all(np.isfinite(pos)) and np.all(np.isfinite(mass)) and
            np.all(np.isfinite(h)) and np.all(mass > 0.0) and
            np.all(h > 0.0)):
        raise ValueError(f"{snap.path}: nonfinite/nonpositive geometry, M0, or h")
    unique = np.unique(tag)
    if not np.array_equal(unique, np.array([0, 1], dtype=unique.dtype)):
        raise ValueError(f"{snap.path}: origin tags are {unique.tolist()}, need [0, 1]")

    a = tag == 0
    b = tag == 1
    ca = _mass_centroid(pos, mass, a)
    cb = _mass_centroid(pos, mass, b)
    com = np.sum(pos * mass[:, None], axis=0, dtype=np.float64) / mass.sum()
    separation = float(np.linalg.norm(cb - ca))

    # Exact symmetric M4 support graph.  The variable-radius implementation
    # avoids a global-hmax candidate explosion from a single diffuse outlier.
    pairs, distance, support = _support_pairs(pos, h)

    cross = ((tag[pairs[:, 0]] != tag[pairs[:, 1]])
             if pairs.size else np.zeros(0, dtype=bool))
    cross_pairs = pairs[cross]
    cross_distance = distance[cross]
    cross_support = support[cross]
    participants = np.unique(cross_pairs) if cross_pairs.size else np.empty(0,
                                                                           int)

    # Every particle is a graph vertex, including isolates.  The largest
    # component carrying positive M0 from BOTH immutable origin tags is the
    # requested mixed-origin remnant-connectivity observable.
    n = snap.N
    if pairs.size:
        row = np.concatenate((pairs[:, 0], pairs[:, 1]))
        col = np.concatenate((pairs[:, 1], pairs[:, 0]))
        graph = coo_matrix((np.ones(row.size, dtype=np.uint8), (row, col)),
                           shape=(n, n))
        ncomp, labels = connected_components(graph, directed=False)
    else:
        ncomp, labels = n, np.arange(n, dtype=np.intp)
    cmass = np.bincount(labels, weights=mass, minlength=ncomp)
    cA = np.bincount(labels, weights=mass * a, minlength=ncomp)
    cB = np.bincount(labels, weights=mass * b, minlength=ncomp)
    mixed = (cA > 0.0) & (cB > 0.0)
    mixed_mass = float(np.max(cmass[mixed])) if np.any(mixed) else 0.0
    mtot = float(mass.sum(dtype=np.float64))

    outside_fraction = None
    if box_L is not None and np.isfinite(box_L) and box_L > 0.0:
        outside = np.any(np.abs(pos) >= 0.5 * box_L, axis=1)
        outside_fraction = float(mass[outside].sum(dtype=np.float64) / mtot)

    return {
        "t": float(snap.t),
        "N": int(n),
        "M0": mtot,
        "centroid_A": ca,
        "centroid_B": cb,
        "centroid_separation": separation,
        "com": com,
        "kernel_edge_count": int(pairs.shape[0]),
        "cross_origin_kernel_edge_count": int(cross_pairs.shape[0]),
        "cross_origin_kernel_overlap": bool(cross_pairs.shape[0]),
        "cross_origin_participant_M0_fraction":
            float(mass[participants].sum(dtype=np.float64) / mtot)
            if participants.size else 0.0,
        "cross_origin_min_r_over_hsum":
            float(np.min(cross_distance / cross_support))
            if cross_pairs.size else None,
        "largest_mixed_origin_component_M0": mixed_mass,
        "largest_mixed_origin_component_M0_fraction": mixed_mass / mtot,
        "component_count": int(ncomp),
        "snapshot_M0_outside_coordinate_box_fraction": outside_fraction,
    }


def _first_true(values):
    return next((i for i, v in enumerate(values) if bool(v)), None)


def _first_consecutive(values, count):
    run = 0
    for i, value in enumerate(values):
        run = run + 1 if bool(value) else 0
        if run >= count:
            return i - count + 1, i
    return None


def _event(frames, index):
    if index is None:
        return None
    q = frames[index]
    return {"frame_index": index, "snapshot": q["snapshot"], "t": q["t"],
            "centroid_separation": q["centroid_separation"]}


def _bool_check(mapping, key, desired=True):
    if key not in mapping:
        return result(NE, f"receipt key {key!r} is absent")
    got = mapping[key]
    ok = got is desired if isinstance(desired, bool) else got == desired
    return result(PASS if ok else FAIL,
                  f"{key} is {got!r}; required {desired!r}", value=got)


def _zero_check(mapping, key):
    if key not in mapping:
        return result(NE, f"receipt key {key!r} is absent")
    try:
        got = float(mapping[key])
    except (TypeError, ValueError):
        return result(FAIL, f"{key} is not numeric", value=mapping[key])
    return result(PASS if got == 0.0 else FAIL,
                  f"{key} is {got:.17g}; required exactly zero", value=got)


def _group(checks, label):
    statuses = [q["status"] for q in checks.values()]
    if FAIL in statuses:
        status = FAIL
    elif NE in statuses:
        status = NE
    else:
        status = PASS
    return result(status, f"{label}: fail-closed aggregation", checks=checks)


def _receipt_alignment(info, science, thermo, frames):
    checks = {}
    tags = {
        "run_info": info.get("tag"),
        "science": science.get("tag"),
        "thermodynamics": thermo.get("thermodynamics_source_tag"),
    }
    present_tags = [v for v in tags.values() if isinstance(v, str) and v]
    checks["source_tags"] = result(
        PASS if len(present_tags) == 3 and len(set(present_tags)) == 1 else
        (FAIL if len(present_tags) >= 2 and len(set(present_tags)) != 1 else NE),
        "run_info, science, and thermodynamics source tags must all be explicit and equal",
        tags=tags)

    snap_info = info.get("snapshots") if isinstance(info.get("snapshots"), dict) else {}
    count_values = {
        "files": len(frames),
        "run_info": snap_info.get("count"),
        "science": science.get("hold_snapshots_written"),
    }
    explicit_counts = [v for v in count_values.values()
                       if isinstance(v, (int, float)) and not isinstance(v, bool)]
    checks["snapshot_counts"] = result(
        PASS if len(explicit_counts) == 3 and
        all(int(v) == len(frames) for v in explicit_counts) else
        (FAIL if len(explicit_counts) >= 2 and
         any(int(v) != len(frames) for v in explicit_counts) else NE),
        "snapshot file count must equal both receipt counts", values=count_values)

    time_values = {
        "files_first": frames[0]["t"], "files_last": frames[-1]["t"],
        "run_info_first": snap_info.get("t_first"),
        "run_info_last": snap_info.get("t_last"),
        "science_first": science.get("hold_snapshot_t_first"),
        "science_last": science.get("hold_snapshot_t_last"),
    }
    expected = (time_values["files_first"], time_values["files_last"])
    supplied = (time_values["run_info_first"], time_values["run_info_last"],
                time_values["science_first"], time_values["science_last"])
    numeric = all(isinstance(v, (int, float)) and not isinstance(v, bool)
                  for v in supplied)
    time_ok = numeric and all(float(v) == expected[i % 2]
                              for i, v in enumerate(supplied))
    checks["snapshot_times"] = result(
        PASS if time_ok else (FAIL if numeric else NE),
        "first/last stored snapshot times must exactly match both receipts",
        values=time_values)
    return _group(checks, "receipt/frame alignment")


def _diag_thermal(diag, contact_t):
    if diag is None or diag.nrows == 0 or not diag.has("t") or \
            not diag.has("u_th_tot"):
        return result(NE, "diag.csv has no nonempty t,u_th_tot series")
    t = diag.col("t")
    u = diag.col("u_th_tot")
    valid = np.isfinite(t) & np.isfinite(u)
    if not np.all(valid) or np.any(np.diff(t) < 0.0):
        return result(FAIL, "diag t/u_th_tot is nonfinite or time is nonmonotone")
    evidence = {"t0": float(t[0]), "u_th_t0": float(u[0]),
                "t_final": float(t[-1]), "u_th_final": float(u[-1])}
    if contact_t is None:
        return result(NE, "thermal series exists but joint contact was not observed",
                      **evidence)
    before = np.nonzero(t < contact_t)[0]
    after = np.nonzero(t >= contact_t)[0]
    if before.size:
        i = int(before[-1])
        evidence.update(t_pre_contact=float(t[i]), u_th_pre_contact=float(u[i]))
    if after.size:
        i = int(after[0])
        evidence.update(t_post_contact=float(t[i]), u_th_post_contact=float(u[i]))
    if not before.size or not after.size:
        return result(NE, "diag does not bracket recorded contact without interpolation",
                      **evidence)
    return result(PASS, "direct diagnostic samples bracket contact; no interpolation",
                  **evidence)


def _read_diag_numeric(rundir):
    """Use reader.read_diag, with a narrow fallback for current mixed CSV.

    The current XCFC schema includes textual status columns among the numeric
    columns, while the repository reader's Table loader still uses np.loadtxt.
    The fallback reads only explicitly named numeric observables used here and
    returns the same reader.Table API.  It does not coerce status text or infer
    a value from another column.
    """
    try:
        return reader.read_diag(str(rundir))
    except ValueError as primary:
        path = Path(rundir) / "diag.csv"
        wanted = ("step", "t", "sample_step", "sample_age_steps", "J", "J0",
                  "u_th_tot")
        # dJ_rr_cum / dJ_balance ride along when present because this fallback
        # is the LIVE path for XCFC diag.csv (the textual *_status columns
        # defeat reader.read_diag).  Without them a radiating run's headline
        # delta_J cannot be separated from the deliberate radiation-reaction
        # sink.  OPTIONAL, not required: archived receipts predate the columns
        # and must stay readable.
        optional = ("dJ_rr_cum", "dJ_balance")
        with open(path, "r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        if not rows:
            return reader.Table(list(wanted), np.zeros((0, len(wanted))))
        missing = [k for k in wanted if k not in rows[0]]
        if missing:
            raise ValueError(f"{path}: numeric fallback lacks {missing}; "
                             f"original reader error: {primary}")
        cols = list(wanted) + [k for k in optional if k in rows[0]]
        try:
            data = np.asarray([[float(row[k]) for k in cols] for row in rows],
                              dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{path}: nonnumeric required diagnostic cell "
                             f"({exc}); original reader error: {primary}")
        return reader.Table(cols, data)


def validate(rundir, component_fraction=0.90, consecutive=3):
    rundir = Path(rundir).resolve()
    if not rundir.is_dir():
        raise ValueError(f"not a run directory: {rundir}")
    info_path = rundir / "run_info.json"
    info = _load_json(info_path) if info_path.exists() else {}
    science_path, thermo_path = _receipt_paths(rundir, info)
    science = (_load_json(science_path) if science_path is not None and
               science_path.exists() else {})
    thermo = (_load_json(thermo_path) if thermo_path is not None and
              thermo_path.exists() else {})

    snapshots = reader.find_snapshots(str(rundir))
    if not snapshots:
        raise ValueError(f"{rundir}: no snap_*.bin files")
    box_L = science.get("grid_L")
    box_L = float(box_L) if isinstance(box_L, (int, float)) else None
    frames = []
    eps_ok = True
    eps_errors = []
    geometry_errors = []
    reference_ids = reference_origins = reference_masses = None
    identity_constant = True
    for path in snapshots:
        try:
            snap = reader.read_snapshot(path)
            if reference_ids is None:
                reference_ids = snap.id.copy()
                reference_origins = snap.star.copy() if snap.star is not None else None
                reference_masses = snap.m.copy()
            elif (not np.array_equal(snap.id, reference_ids) or
                  snap.star is None or
                  not np.array_equal(snap.star, reference_origins) or
                  not np.array_equal(snap.m, reference_masses)):
                identity_constant = False
            q = _snapshot_geometry(snap, box_L)
            q["snapshot"] = os.path.basename(path)
            eps = reader.read_eps_sidecar(path, n=snap.N, t=snap.t)
            if eps is None:
                eps_ok = False
                eps_errors.append(f"{os.path.basename(path)}: missing .eps sidecar")
            frames.append(q)
        except (OSError, ValueError) as exc:
            geometry_errors.append(str(exc))

    if geometry_errors or len(frames) != len(snapshots):
        snapshot_gate = result(FAIL, "one or more snapshots could not be validated",
                               errors=geometry_errors,
                               discovered=len(snapshots), validated=len(frames))
    else:
        times = np.array([q["t"] for q in frames])
        monotone = bool(np.all(np.diff(times) > 0.0)) if len(times) > 1 else True
        same_n = len({q["N"] for q in frames}) == 1
        snapshot_gate = result(PASS if monotone and same_n and identity_constant else FAIL,
                               "all snapshots are v4 with two origin tags; "
                               "times, ids, origin tags, and per-particle M0 must remain fixed",
                               count=len(frames), times_strictly_increasing=monotone,
                               N_constant=same_n,
                               particle_identity_origin_and_M0_constant=
                                   identity_constant)
    sidecar_gate = result(PASS if eps_ok and not geometry_errors else FAIL,
                          "every validated v4 frame must have a matching finite .eps sidecar",
                          errors=eps_errors)

    if not frames:
        raise ValueError("no snapshot geometry remained evaluable")

    rbar_A = science.get("star_A_Rbar")
    rbar_B = science.get("star_B_Rbar")
    support_A = science.get("star_A_particle_support_radius")
    support_B = science.get("star_B_particle_support_radius")
    rbar_sum = (float(rbar_A) + float(rbar_B)
                if isinstance(rbar_A, (int, float)) and
                isinstance(rbar_B, (int, float)) else None)
    support_sum = (float(support_A) + float(support_B)
                   if isinstance(support_A, (int, float)) and
                   isinstance(support_B, (int, float)) else None)

    for q in frames:
        q["rbar_centroid_crossing"] = (q["centroid_separation"] <= rbar_sum
                                         if rbar_sum is not None else None)
        q["particle_support_centroid_crossing"] = (
            q["centroid_separation"] <= support_sum
            if support_sum is not None else None)
        q["joint_contact"] = bool(q["cross_origin_kernel_overlap"] and
                                   q["rbar_centroid_crossing"] is True)
        q["strong_joint_contact"] = bool(q["cross_origin_kernel_overlap"] and
                                          q["particle_support_centroid_crossing"]
                                          is True)
        q["mixed_component_threshold"] = bool(
            q["largest_mixed_origin_component_M0_fraction"] >=
            component_fraction)

    kernel_i = _first_true([q["cross_origin_kernel_overlap"] for q in frames])
    rbar_i = (_first_true([q["rbar_centroid_crossing"] for q in frames])
              if rbar_sum is not None else None)
    joint_i = _first_true([q["joint_contact"] for q in frames])
    support_i = (_first_true([q["particle_support_centroid_crossing"]
                              for q in frames])
                 if support_sum is not None else None)
    strong_i = _first_true([q["strong_joint_contact"] for q in frames])
    component_run = _first_consecutive(
        [q["mixed_component_threshold"] for q in frames], consecutive)

    contact_checks = {
        "cross_origin_kernel_overlap": result(
            PASS if kernel_i is not None else FAIL,
            "at least one r_ab < h_a+h_b edge joins immutable origin tags",
            first_event=_event(frames, kernel_i)),
        "rbar_centroid_crossing": (result(
            PASS if rbar_i is not None else FAIL,
            "centroid separation crosses explicit Rbar_A+Rbar_B",
            threshold=rbar_sum, first_event=_event(frames, rbar_i))
            if rbar_sum is not None else
            result(NE, "science receipt lacks star_A_Rbar/star_B_Rbar")),
        "joint_contact": (result(
            PASS if joint_i is not None else FAIL,
            "same recorded frame has Rbar crossing and cross-origin kernel overlap",
            first_event=_event(frames, joint_i))
            if rbar_sum is not None else
            result(NE, "Rbar threshold is unavailable")),
        "particle_support_centroid_crossing": (result(
            PASS if support_i is not None else FAIL,
            "deeper centroid crossing of explicit realized particle-support radii",
            threshold=support_sum, first_event=_event(frames, support_i))
            if support_sum is not None else result(
                NE, "science receipt lacks star particle-support radii")),
        "strong_joint_contact": (result(
            PASS if strong_i is not None else FAIL,
            "same frame has realized-support crossing and cross-origin kernel overlap",
            first_event=_event(frames, strong_i))
            if support_sum is not None else
            result(NE, "particle-support threshold is unavailable")),
        "persistent_mixed_origin_component": (result(
            PASS if component_run is not None else FAIL,
            f"mixed-origin component carries >= {component_fraction:.3f} M0 "
            f"for >= {consecutive} consecutive recorded frames",
            first_run=({"start": _event(frames, component_run[0]),
                        "end": _event(frames, component_run[1])}
                       if component_run is not None else None),
            max_fraction=max(q["largest_mixed_origin_component_M0_fraction"]
                             for q in frames))),
    }
    contact_group = _group(contact_checks, "qualitative contact/connectivity")

    try:
        diag = _read_diag_numeric(rundir)
    except (OSError, ValueError):
        diag = None
    thermal = _diag_thermal(diag, frames[joint_i]["t"]
                            if joint_i is not None else None)

    if diag is not None and diag.nrows and diag.has("J"):
        jv = diag.col("J")
        jt = diag.col("t") if diag.has("t") else np.full(diag.nrows, np.nan)
        finite = bool(np.all(np.isfinite(jv)))
        j0 = float(diag.col("J0")[-1]) if diag.has("J0") else float(jv[0])
        jf = float(jv[-1])
        # A radiation-reaction run REMOVES J on purpose, so delta_J is not a
        # conservation error there.  Publish the applied sink and the
        # sink-removed residual beside it whenever diag.csv carries them.
        rrj = (float(diag.col("dJ_rr_cum")[-1])
               if diag.has("dJ_rr_cum") else None)
        jbal = (float(diag.col("dJ_balance")[-1])
                if diag.has("dJ_balance") else None)
        J = result(PASS if finite else FAIL,
                   "raw canonical J is read from diag.csv, not reconstructed "
                   "from coordinate velocities; delta_J INCLUDES any applied "
                   "radiation-reaction sink (see dJ_rr_cum_final / "
                   "delta_J_balance, which is the numerical part)",
                   t=float(jt[-1]), J0=j0, J_final=jf,
                   delta_J=jf-j0,
                   delta_J_over_J0=(jf-j0)/j0 if j0 != 0.0 else None,
                   dJ_rr_cum_final=rrj,
                   delta_J_balance=jbal,
                   delta_J_balance_over_J0=(jbal/j0 if (jbal is not None
                                                        and j0 != 0.0)
                                            else None),
                   sample_step=(float(diag.col("sample_step")[-1])
                                if diag.has("sample_step") else None),
                   sample_age_steps=(float(diag.col("sample_age_steps")[-1])
                                     if diag.has("sample_age_steps") else None))
    else:
        J = result(NE, "diag.csv has no nonempty canonical J column")

    split_keys = ("hold_J_total_canonical_sample_end", "hold_J_orb_end",
                  "hold_J_spin_A_end", "hold_J_spin_B_end",
                  "hold_J_orbital_spin_split_residual_abs_max")
    if all(k in science for k in split_keys):
        split = result(PASS, "authoritative science-receipt orbit/spin split",
                       J_total=science[split_keys[0]], J_orbit=science[split_keys[1]],
                       J_spin_A=science[split_keys[2]],
                       J_spin_B=science[split_keys[3]],
                       identity_residual_abs_max=science[split_keys[4]])
    else:
        split = result(NE, "science receipt lacks a complete terminal orbit/spin split",
                       missing=[k for k in split_keys if k not in science])

    projection_checks = {
        key: _bool_check(science, key, False) for key in
        ("hold_conserve_J_projection",
         "hold_generalized_leapfrog_poststep_projection",
         "hold_constrained_midpoint_poststep_projection")
    }
    projection = _group(projection_checks, "no momentum projection")

    run_check = (_bool_check(science, "blew_up", False) if science else
                 result(NE, "science receipt is unavailable"))
    if science:
        run_check.setdefault("evidence", {})["stop_reason"] = science.get("stop_reason")

    recovery = _group({
        "binary_init": _bool_check(science, "binary_init_recovery_clean", True),
        "binary_union": _zero_check(science, "binary_union_recover_failures"),
        "fullstep": _bool_check(science, "hold_fullstep_diag_recovery_clean", True),
        "repairs": _zero_check(science, "hold_fullstep_diag_repairs_max"),
        "material_roots": _zero_check(science, "hold_cohesive_material_root_failures"),
        "material_AV": _zero_check(science, "hold_cohesive_material_av_failure_count"),
        "canonical_energy_repair": _zero_check(science, "dEps_repair_run"),
    }, "recovery/repair") if science else result(NE, "science receipt unavailable")

    if thermo:
        thermo_gate = _group({
            "official_validation": _bool_check(
                thermo, "thermodynamics_validation_pass", True),
            "terminal_alignment": _bool_check(
                thermo, "thermodynamics_terminal_sample_alignment_pass", True),
            "M0_conservation": _bool_check(
                thermo, "thermodynamics_baryon_mass_conservation_pass", True),
            "no_subcold": _bool_check(
                thermo, "thermodynamics_no_subcold_material_pass", True),
            "t0_domain": _bool_check(thermo, "thermo_t0_domain_valid", True),
            "final_domain": _bool_check(thermo, "thermo_final_domain_valid", True),
        }, "thermodynamics")
        causality = _group({
            "init_margin_positive": (result(
                PASS if float(science.get("binary_init_causal_margin_min", -1)) > 0
                else FAIL, "binary initial-data causal margin must be positive",
                value=science.get("binary_init_causal_margin_min"))
                if "binary_init_causal_margin_min" in science else
                result(NE, "science receipt lacks binary_init_causal_margin_min")),
            "thermo_t0": _bool_check(thermo, "thermo_t0_causal_valid", True),
            "thermo_final": _bool_check(thermo, "thermo_final_causal_valid", True),
            "t0_acausal_count": _zero_check(thermo, "thermo_t0_acausal_count"),
            "final_acausal_count": _zero_check(thermo,
                                                 "thermo_final_acausal_count"),
        }, "causality")
    else:
        thermo_gate = result(NE, "thermodynamics receipt is unavailable")
        causality = result(NE, "terminal causality receipt is unavailable")

    com0 = np.asarray(frames[0]["com"])
    comf = np.asarray(frames[-1]["com"])
    com = result(NE, "measurement only: no COM-drift acceptance threshold supplied",
                 initial=com0, final=comf, displacement=comf-com0,
                 displacement_norm=float(np.linalg.norm(comf-com0)),
                 t_initial=frames[0]["t"], t_final=frames[-1]["t"])
    outbox_vals = [q["snapshot_M0_outside_coordinate_box_fraction"] for q in frames]
    outflow = result(
        NE, "measurement only; coordinate-box occupancy is not ejecta and no "
        "ejecta/collapse inference is made",
        grid_L=box_L,
        snapshot_outside_box_fraction_final=outbox_vals[-1],
        snapshot_outside_box_fraction_max=(max(outbox_vals)
                                           if all(v is not None for v in outbox_vals)
                                           else None),
        receipt_m_out_box_max=science.get("hold_m_out_box_max"),
        receipt_M0_outflow_tot=science.get("M0_outflow_tot"))

    input_gate = _group({
        "snapshot_v4_geometry": snapshot_gate,
        "eps_sidecars": sidecar_gate,
        "run_info": result(PASS if info else NE,
                           "run_info.json loaded" if info else
                           "run_info.json missing/empty"),
        "science_receipt": result(PASS if science else NE,
                                  "science receipt loaded" if science else
                                  "science receipt unavailable",
                                  path=str(science_path) if science_path else None),
        "thermodynamics_receipt": result(PASS if thermo else NE,
                                         "thermodynamics receipt loaded" if thermo
                                         else "thermodynamics receipt unavailable",
                                         path=str(thermo_path) if thermo_path else None),
        "receipt_frame_alignment": _receipt_alignment(info, science, thermo,
                                                       frames),
    }, "input integrity")

    gates = {
        "input_integrity": input_gate,
        "run_completed_without_hard_failure": run_check,
        "no_momentum_projection": projection,
        "recovery_and_repairs": recovery,
        "thermodynamics": thermo_gate,
        "causality": causality,
        "qualitative_contact_and_connectivity": contact_group,
    }
    mandatory = [q["status"] for q in gates.values()]
    verdict = FAIL if FAIL in mandatory else (NE if NE in mandatory else PASS)

    return _clean({
        "validator": "xcfc_qsqs_qualitative",
        "schema_version": 1,
        "run_directory": str(rundir),
        "verdict": verdict,
        "verdict_scope": "qualitative recorded contact/connectivity plus run-health gates",
        "explicit_noncertifications": [
            "not an ejecta or unbound-mass certification",
            "not a collapse or black-hole certification",
            "not a supramassive/hypermassive/remnant-class certification",
            "not a GW or radiation-reaction angular-momentum balance certification",
        ],
        "method": {
            "kernel_graph_edge": "r_ab < h_a + h_b = 2*hbar (M4 compact support)",
            "contact": "same stored frame: centroid separation <= Rbar_A+Rbar_B and at least one cross-origin kernel edge",
            "strong_contact": "same stored frame: centroid separation <= realized particle-support-radius sum and cross-origin kernel edge",
            "persistent_component": {"minimum_M0_fraction": component_fraction,
                                     "minimum_consecutive_recorded_frames": consecutive},
            "event_times": "stored frame/diagnostic times only; no interpolation",
        },
        "inputs": {
            "run_info": str(info_path) if info_path.exists() else None,
            "science_receipt": str(science_path) if science_path else None,
            "thermodynamics_receipt": str(thermo_path) if thermo_path else None,
            "snapshot_count": len(snapshots),
        },
        "gates": gates,
        "contact_checks": contact_checks,
        "thermal_energy": thermal,
        "canonical_angular_momentum": J,
        "orbit_spin_split": split,
        "center_of_mass": com,
        "outflow": outflow,
        "run_metadata_only": {
            "stop_reason": science.get("stop_reason"),
            "collapse_detected": science.get("collapse_detected",
                                               info.get("collapse", {}).get("detected")
                                               if isinstance(info.get("collapse"), dict)
                                               else None),
            "gw_reaction_selected": science.get("gw_reaction_selected"),
        },
        "frame_series": frames,
    })


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, help="XCFC QS-QS run directory")
    ap.add_argument("--component-fraction", type=float, default=0.90,
                    help="mixed-origin connected-component M0 fraction (default 0.90)")
    ap.add_argument("--consecutive", type=int, default=3,
                    help="required consecutive recorded frames (default 3)")
    ap.add_argument("--indent", type=int, default=2)
    args = ap.parse_args(argv)
    if not (0.0 < args.component_fraction <= 1.0):
        ap.error("--component-fraction must be in (0,1]")
    if args.consecutive < 1:
        ap.error("--consecutive must be >= 1")
    try:
        report = validate(args.run, args.component_fraction, args.consecutive)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(json.dumps({"validator": "xcfc_qsqs_qualitative",
                          "verdict": NE, "fatal_input_error": str(exc)}, indent=2))
        return 2
    print(json.dumps(report, indent=args.indent, allow_nan=False))
    return 0 if report["verdict"] == PASS else (1 if report["verdict"] == FAIL else 2)


if __name__ == "__main__":
    sys.exit(main())
