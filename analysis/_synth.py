"""
_synth.py — fabricate a physically-plausible SYNTHETIC run directory for unit
testing the analysis tools (the C++ code may not exist yet). NOT part of the
science pipeline.

Produces, with the exact SPEC Sec.-12 v2 binary snapshot layout:
- a relaxed-star-like blob (particles sampled from the build/star_params.json
  ODE profile, rho/h fields consistent with the model) written as a star file;
- a run directory: snap_*.bin every 2.0 code units of a rigid-star inspiral
  that plunges into the BH, consistent diag.csv (every step), accretion.csv
  (one row per absorbed particle), run_info.json;
- optionally a handful of "stripped" survivor particles (some unbound) to
  exercise disc-mass / unbound-mass code paths.

CLI:
  python analysis/_synth.py --outdir <dir> [--run B30] [--n 17256]
                            [--survivors 20] [--seed 42]
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

RUNS = {  # SPEC Sec. 9: M_SS, M_BH, r_i, t_rad, t_f, star preset
    "A50": (1.5, 3.0, 21.3324, 46.208, 82.204, "A"),
    "A30": (1.5, 5.0, 30.4749, 70.186, 107.826, "A"),
    "B50": (2.0, 4.0, 28.4432, 61.679, 109.776, "B"),
    "B30": (2.0, 6.6667, 40.6332, 93.655, 143.905, "B"),
    "C50": (2.5, 5.0, 35.5540, 77.150, 137.143, "C"),
    "C30": (2.5, 8.3333, 50.7915, 117.146, 179.941, "C"),
}
N_TARGET_NGB = 50.0

DIAG_COLS = ("t,dt,N_alive,M_BH,M_fluid,x_BH,y_BH,x_Sc,y_Sc,sep,v_rel,"
             "E_kin,E_selfgrav,E_BHpot,J_z,S_z,P_x,P_y,A_plus,A_cross,rad_on")


def load_star_params():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(root, "build", "star_params.json")) as f:
        return json.load(f)


def make_star(preset, n, rng):
    """Sample a relaxed-star-like blob from the ODE profile.

    Returns dict with offsets (about star COM), m, rho, h, ids.
    """
    star = load_star_params()["stars"][preset]
    rho0 = star["rho0_code"]
    R = star["R_code_computed"]
    xi = np.array(star["profile"]["xi"])
    th = np.array(star["profile"]["rho_over_rho0"])
    r_prof = xi * R
    rho_prof = th * rho0
    # enclosed mass by trapezoid of 4 pi r^2 rho
    integrand = 4.0 * np.pi * r_prof**2 * rho_prof
    m_enc = np.concatenate([[0.0], np.cumsum(
        0.5 * (integrand[1:] + integrand[:-1]) * np.diff(r_prof))])
    m_tot_prof = m_enc[-1]
    m_frac = m_enc / m_tot_prof

    # HCP-like lattice trimmed to the sphere, then radial stretch so the
    # enclosed particle count matches m(r) from the ODE (SPEC Sec. 10.2) —
    # deterministic and smooth, like a relaxed star.
    # fcc = even-parity sites of a cubic grid of spacing s: 2 sites per
    # cube (2s)^3/4 = 2 s^3 -> volume per site 2 s^3 = (4 pi/3) R^3 / n
    s_lat = (2.0 * np.pi / 3.0 * R**3 / n) ** (1.0 / 3.0)
    k = int(np.ceil(R / s_lat)) + 2
    g = np.arange(-k, k + 1)
    gx, gy, gz = np.meshgrid(g, g, g, indexing="ij")
    keep = (gx + gy + gz) % 2 == 0
    pts = np.stack([gx[keep], gy[keep], gz[keep]], axis=1).astype(float) * s_lat
    r_lat = np.linalg.norm(pts, axis=1)
    inside = r_lat <= R
    pts, r_lat = pts[inside], r_lat[inside]
    # trim/pad to exactly n by radius rank (deterministic)
    order = np.argsort(r_lat)
    pts, r_lat = pts[order[:n]], r_lat[order[:n]]
    n = pts.shape[0]
    # stretch map by mass rank: the j-th innermost equal-mass particle sits
    # at the radius enclosing (j + 0.5)/n of the ODE mass (exact equal-mass
    # stratification; outermost particle lands at ~R, not truncated)
    rank = np.empty(n)
    rank[np.argsort(r_lat, kind="stable")] = np.arange(n)
    f = (rank + 0.5) / n
    r = np.interp(f, m_frac, r_prof)
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.where(r_lat > 0, r / np.maximum(r_lat, 1e-30), 0.0)
    off = pts * scale[:, None]
    m_part = star["M_msun"] / n
    rho = np.interp(r, r_prof, rho_prof)
    n_num = rho / m_part                                   # number density
    h = 0.5 * (N_TARGET_NGB / ((4.0 * np.pi / 3.0) * n_num)) ** (1.0 / 3.0)
    h = np.clip(h, 0.02, 3.0)
    return {
        "off": off, "m": np.full(n, m_part), "rho": rho, "h": h,
        "ids": np.arange(n, dtype=np.int32), "R": R, "rho0": rho0,
        "M": star["M_msun"],
    }


def write_star_file(path, blob):
    n = blob["ids"].size
    z = np.zeros(n)
    reader.write_snapshot(
        path, t=0.0, m_bh=0.0, bh_pos=np.zeros(3), bh_vel=np.zeros(3),
        s_z=0.0, ids=blob["ids"],
        arrs={"x": blob["off"][:, 0], "y": blob["off"][:, 1],
              "z": blob["off"][:, 2], "vx": z, "vy": z, "vz": z,
              "m": blob["m"], "rho": blob["rho"], "h": blob["h"]})


def make_run(outdir, run="B30", n=17256, survivors=20, seed=42,
             t_end=120.0, dt=0.2, snap_every=2.0):
    rng = np.random.default_rng(seed)
    m_ss, m_bh0, r_i, t_rad, t_f, preset = RUNS[run]
    blob = make_star(preset, n, rng)
    n = blob["ids"].size          # lattice trim may deliver slightly fewer
    os.makedirs(outdir, exist_ok=True)

    m_tot0 = m_ss + m_bh0
    t_pl = 102.0                       # plunge timescale of the toy inspiral
    racc_mult = 1.5

    def sep_model(t):
        return max(float(r_i) * np.sqrt(max(1.0 - (t / t_pl) ** 2, 0.0)), 1.0)

    nsteps = int(round(t_end / dt))
    ts = np.arange(nsteps + 1) * dt

    # orbit phase from Omega(r) with the initial masses (toy model)
    rg0 = 2.0 * m_bh0
    phase = np.zeros(nsteps + 1)
    for k in range(nsteps):
        rr = sep_model(ts[k])
        om = np.sqrt(m_tot0 / rr) / max(rr - rg0, 0.5)
        phase[k + 1] = phase[k] + om * dt

    # binary geometry (fixed mass fractions; toy)
    f_s, f_b = m_bh0 / m_tot0, m_ss / m_tot0
    rr = np.array([sep_model(t) for t in ts])
    ux = np.cos(phase)
    uy = np.sin(phase)
    c_s = np.stack([f_s * rr * ux, f_s * rr * uy], axis=1)
    c_b = np.stack([-f_b * rr * ux, -f_b * rr * uy], axis=1)
    v_s = np.gradient(c_s, dt, axis=0)
    v_b = np.gradient(c_b, dt, axis=0)

    # survivors: outermost particles detach at t_esc with radial velocities
    order = np.argsort(np.linalg.norm(blob["off"], axis=1))
    surv_ids = order[-survivors:] if survivors > 0 else np.array([], int)
    is_surv = np.zeros(n, bool)
    is_surv[surv_ids] = True
    t_esc = 70.0   # detach just before accretion begins so all survivors live
    n_unb = max(int(round(0.6 * survivors)), 0)

    off = blob["off"]
    m = blob["m"]
    alive = np.ones(n, bool)
    detached = np.zeros(n, bool)
    pos = np.zeros((n, 3))
    vel = np.zeros((n, 3))
    m_bh = m_bh0
    s_z = 0.0

    diag_rows = []
    acc_rows = []
    snap_idx = 0
    next_snap = 0.0
    t_complete = None

    for k, t in enumerate(ts):
        r_g = 2.0 * m_bh
        r_acc = racc_mult * r_g
        att = alive & ~detached
        pos[att, 0] = c_s[k, 0] + off[att, 0]
        pos[att, 1] = c_s[k, 1] + off[att, 1]
        pos[att, 2] = off[att, 2]
        vel[att, 0] = v_s[k, 0]
        vel[att, 1] = v_s[k, 1]
        vel[att, 2] = 0.0
        if detached.any():
            det = alive & detached
            pos[det] += vel[det] * dt

        # detach survivors once
        if survivors > 0 and t >= t_esc and not detached.any():
            det = is_surv & alive
            sd = pos[det] - np.array([c_b[k, 0], c_b[k, 1], 0.0])
            dist = np.linalg.norm(sd, axis=1)
            v_escape = np.sqrt(2.0 * m_bh / np.maximum(dist - r_g, 1.0))
            nn = int(det.sum())
            speed = np.where(np.arange(nn) < n_unb, 1.3, 0.3) * v_escape
            vel[det] = sd / dist[:, None] * speed[:, None]
            # stripped-particle look: low rho, inflated h
            blob["rho"][det] = blob["rho0"] * 0.02
            blob["h"][det] = 3.0
            detached[det] = True

        # accretion check
        d = pos[alive] - np.array([c_b[k, 0], c_b[k, 1], 0.0])
        s = np.linalg.norm(d, axis=1)
        idx_alive = np.nonzero(alive)[0]
        cross = s <= r_acc
        for ii, si in zip(idx_alive[cross], s[cross]):
            djz = m[ii] * ((pos[ii, 0] - c_b[k, 0]) * vel[ii, 1]
                           - (pos[ii, 1] - c_b[k, 1]) * vel[ii, 0])
            s_z += djz
            m_bh += m[ii]
            acc_rows.append((t, int(blob["ids"][ii]), m[ii], si, djz))
            alive[ii] = False
        if t_complete is None and not (alive & ~is_surv).any():
            t_complete = t

        # diagnostics
        na = int(alive.sum())
        m_fluid = float(m[alive].sum())
        if na:
            com = np.average(pos[alive], axis=0, weights=m[alive])
            vcom = np.average(vel[alive], axis=0, weights=m[alive])
        else:
            com = np.zeros(3)
            vcom = np.zeros(3)
        sepv = com[:2] - c_b[k]
        sep = float(np.hypot(*sepv))
        v_rel = float(np.hypot(*(vcom[:2] - v_b[k])))
        mu = m_fluid * m_bh / (m_fluid + m_bh) if m_fluid > 0 else 0.0
        om = (np.sqrt((m_fluid + m_bh) / sep) / max(sep - 2 * m_bh, 0.5)
              if sep > 0 and m_fluid > 0 else 0.0)
        ang = np.arctan2(sepv[1], sepv[0]) if sep > 0 else 0.0
        a_amp = 2.0 * mu * om * om * sep * sep
        a_plus = a_amp * np.cos(2.0 * ang)
        a_cross = a_amp * np.sin(2.0 * ang)
        e_kin = 0.5 * (m_fluid * v_rel**2 + m_bh * np.hypot(*v_b[k]) ** 2)
        e_self = -0.6 * m_fluid**2 / blob["R"]
        e_bh = (-m_fluid * m_bh / max(sep - 2 * m_bh, 0.5)
                if m_fluid > 0 else 0.0)
        j_z = (m_fluid * (com[0] * vcom[1] - com[1] * vcom[0])
               + m_bh * (c_b[k, 0] * v_b[k, 1] - c_b[k, 1] * v_b[k, 0]))
        diag_rows.append((t, dt, na, m_bh, m_fluid, c_b[k, 0], c_b[k, 1],
                          com[0], com[1], sep, v_rel, e_kin, e_self, e_bh,
                          j_z, s_z, 0.0, 0.0, a_plus, a_cross,
                          1 if t < t_rad else 0))

        # snapshots every snap_every, plus final state
        if t >= next_snap - 1e-9 or k == nsteps:
            ia = np.nonzero(alive)[0]
            reader.write_snapshot(
                os.path.join(outdir, f"snap_{snap_idx:04d}.bin"),
                t=t, m_bh=m_bh,
                bh_pos=np.array([c_b[k, 0], c_b[k, 1], 0.0]),
                bh_vel=np.array([v_b[k, 0], v_b[k, 1], 0.0]),
                s_z=s_z, ids=blob["ids"][ia],
                arrs={"x": pos[ia, 0], "y": pos[ia, 1], "z": pos[ia, 2],
                      "vx": vel[ia, 0], "vy": vel[ia, 1], "vz": vel[ia, 2],
                      "m": m[ia], "rho": blob["rho"][ia],
                      "h": blob["h"][ia]})
            snap_idx += 1
            next_snap += snap_every

    with open(os.path.join(outdir, "diag.csv"), "w") as f:
        f.write(DIAG_COLS + "\n")
        for row in diag_rows:
            f.write(",".join(f"{v:.10g}" for v in row) + "\n")
    with open(os.path.join(outdir, "accretion.csv"), "w") as f:
        f.write("t,id,m,s,dJz\n")
        for row in acc_rows:
            f.write(",".join(f"{v:.10g}" for v in row) + "\n")
    info = {
        "run": run,
        "synthetic": True,
        "parameters": {
            "pot": "pw", "racc": racc_mult, "alpha": 1.0, "beta": 2.0,
            "rho0_code": blob["rho0"], "t_rad": t_rad, "t_f": t_f,
            "r_i": r_i, "M_BH0": m_bh0, "M_fluid0": float(m.sum()),
            "N0": n, "sep_mult": 1.0,
        },
        "N_particles": n,
        "wall_time_s": 0.0,
        "accretion_complete_t": t_complete,
        "final_M_BH": m_bh,
        "final_N": int(alive.sum()),
    }
    with open(os.path.join(outdir, "run_info.json"), "w") as f:
        json.dump(info, f, indent=1)
    return info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--run", default="B30", choices=sorted(RUNS))
    ap.add_argument("--n", type=int, default=17256)
    ap.add_argument("--survivors", type=int, default=20)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--star-out", default=None,
                    help="also write the sampled star blob as a star file")
    args = ap.parse_args(argv)

    if args.star_out:
        rng = np.random.default_rng(args.seed)
        blob = make_star(RUNS[args.run][5], args.n, rng)
        os.makedirs(os.path.dirname(os.path.abspath(args.star_out)),
                    exist_ok=True)
        write_star_file(args.star_out, blob)
        print(f"wrote {args.star_out}")

    info = make_run(args.outdir, args.run, args.n, args.survivors, args.seed)
    print(json.dumps({k: v for k, v in info.items() if k != "parameters"},
                     indent=1))
    print(f"wrote {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
