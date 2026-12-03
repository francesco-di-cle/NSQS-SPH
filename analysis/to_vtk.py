"""
to_vtk.py — export a run to VTK XML for interactive 3D in ParaView / VisIt.

Writes, into <run>/vtk/ by default:

    particles.pvd        time-series index  -> OPEN THIS ONE
    particles/*.vtp      one PolyData per snapshot: the SPH particles, with
                         rho, log10_rho, h, m, |v|, velocity vector, s_bh, id
                         (+ u, T_eff on thermal runs; + unbound flag with
                         --unbound; + star/species tags on v4 binary snapshots)
    bh.pvd, bh/*.vtp     the black hole as a single point carrying M_BH, r_g and
                         r_acc, so a Sphere glyph scaled by r_acc draws the
                         absorbing boundary to scale
    grid.pvd, grid/*.vti optional (--grid N): kernel-interpolated density on a
                         regular 3D grid, for a rho0 isosurface (the 3D analogue
                         of the paper's bold Fig.-1 contour) or volume rendering
    README.txt           the ParaView recipe for this particular run

No new dependencies: the VTK XML "appended raw" containers are written directly
with numpy, so the project stays on numpy + matplotlib.

CLI:
    python analysis/to_vtk.py --run runs/MYRUN
    python analysis/to_vtk.py --run runs/MYRUN --every 4 --unbound
    python analysis/to_vtk.py --run runs/B30 --grid 128 --every 20
    python analysis/to_vtk.py --run runs/NS30 --units code --out /tmp/ns30vtk
"""

from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

# ---------------------------------------------------------------------------
# VTK XML writers (appended raw, little-endian, UInt64 block headers)
# ---------------------------------------------------------------------------
_NPTYPE = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "Int64": "<i8",
           "UInt8": "<u1"}


class _Appended:
    """Collects arrays, hands out byte offsets, then emits the raw payload."""

    def __init__(self):
        self.blocks = []
        self.offset = 0

    def add(self, arr, vtype):
        a = np.ascontiguousarray(arr, dtype=_NPTYPE[vtype])
        off = self.offset
        self.blocks.append(a)
        self.offset += 8 + a.nbytes          # UInt64 header + payload
        return off

    def payload(self):
        out = [b"_"]
        for a in self.blocks:
            out.append(np.uint64(a.nbytes).tobytes())
            out.append(a.tobytes())
        return b"".join(out)


def _darray(name, vtype, ncomp, offset, ntuples=None):
    n = f' NumberOfTuples="{ntuples}"' if ntuples is not None else ""
    return (f'<DataArray type="{vtype}" Name="{name}" '
            f'NumberOfComponents="{ncomp}"{n} format="appended" '
            f'offset="{offset}"/>')


def write_vtp(path, pts, point_data, time_value=None):
    """PolyData point cloud. point_data: list of (name, array, vtype, ncomp)."""
    n = pts.shape[0]
    app = _Appended()
    o_pts = app.add(pts.ravel(), "Float32")
    o_con = app.add(np.arange(n), "Int32")
    o_off = app.add(np.arange(1, n + 1), "Int32")
    o_time = app.add(np.array([time_value if time_value is not None else 0.0]),
                     "Float64")
    pd = [(nm, app.add(a, vt), vt, nc) for nm, a, vt, nc in point_data]

    scal = next((nm for nm, *_ in point_data if nm == "rho"), None)
    vec = next((nm for nm, _, _, nc in point_data if nc == 3), None)
    attrs = (f' Scalars="{scal}"' if scal else "") + (f' Vectors="{vec}"' if vec else "")

    x = ['<?xml version="1.0"?>',
         '<VTKFile type="PolyData" version="1.0" byte_order="LittleEndian" '
         'header_type="UInt64">', '<PolyData>',
         '<FieldData>',
         _darray("TimeValue", "Float64", 1, o_time, ntuples=1),
         '</FieldData>',
         f'<Piece NumberOfPoints="{n}" NumberOfVerts="{n}" NumberOfLines="0" '
         f'NumberOfStrips="0" NumberOfPolys="0">',
         '<Points>', _darray("Points", "Float32", 3, o_pts), '</Points>',
         '<Verts>', _darray("connectivity", "Int32", 1, o_con),
         _darray("offsets", "Int32", 1, o_off), '</Verts>',
         f'<PointData{attrs}>']
    x += [_darray(nm, vt, nc, off) for nm, off, vt, nc in pd]
    x += ['</PointData>', '</Piece>', '</PolyData>',
          '<AppendedData encoding="raw">']
    head = ("\n".join(x) + "\n").encode("ascii")
    tail = b"\n</AppendedData>\n</VTKFile>\n"
    with open(path, "wb") as f:
        f.write(head)
        f.write(app.payload())
        f.write(tail)


def write_vti(path, origin, spacing, fields, time_value=None):
    """ImageData on a regular grid. fields: list of (name, arr3d[nz,ny,nx])."""
    nz, ny, nx = fields[0][1].shape
    app = _Appended()
    o_time = app.add(np.array([time_value if time_value is not None else 0.0]),
                     "Float64")
    # C order with i fastest is exactly VTK's expected ordering for [nz,ny,nx]
    fd = [(nm, app.add(a.ravel(), "Float32")) for nm, a in fields]
    ext = f"0 {nx - 1} 0 {ny - 1} 0 {nz - 1}"
    x = ['<?xml version="1.0"?>',
         '<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" '
         'header_type="UInt64">',
         f'<ImageData WholeExtent="{ext}" '
         f'Origin="{origin[0]:.10g} {origin[1]:.10g} {origin[2]:.10g}" '
         f'Spacing="{spacing[0]:.10g} {spacing[1]:.10g} {spacing[2]:.10g}">',
         '<FieldData>',
         _darray("TimeValue", "Float64", 1, o_time, ntuples=1),
         '</FieldData>',
         f'<Piece Extent="{ext}">', f'<PointData Scalars="{fields[0][0]}">']
    x += [_darray(nm, "Float32", 1, off) for nm, off in fd]
    x += ['</PointData>', '</Piece>', '</ImageData>',
          '<AppendedData encoding="raw">']
    head = ("\n".join(x) + "\n").encode("ascii")
    with open(path, "wb") as f:
        f.write(head)
        f.write(app.payload())
        f.write(b"\n</AppendedData>\n</VTKFile>\n")


def write_pvd(path, entries):
    """entries: list of (time, relative_file)."""
    x = ['<?xml version="1.0"?>',
         '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">',
         '<Collection>']
    x += [f'<DataSet timestep="{t:.10g}" group="" part="0" file="{f}"/>'
          for t, f in entries]
    x += ['</Collection>', '</VTKFile>', '']
    with open(path, "w", encoding="ascii") as f:
        f.write("\n".join(x))


# ---------------------------------------------------------------------------
# 3D SPH interpolation (the z=0 midplane_density of plot_frames.py, one axis up)
# ---------------------------------------------------------------------------
def grid_density(snap, xg, yg, zg, weight=None):
    """rho(x,y,z) = sum_j w_j W(|r - r_j|, h_j) on the tensor grid, code units.

    weight defaults to particle mass (-> density); pass m*q for the numerator of
    a Shepard-normalised interpolation of a per-particle quantity q.
    """
    out = np.zeros((zg.size, yg.size, xg.size))
    if snap.N == 0:
        return out
    x, y, z, h = snap.x, snap.y, snap.z, snap.h
    w = snap.m if weight is None else weight
    r = 2.0 * h
    i0 = np.searchsorted(xg, x - r, "left"); i1 = np.searchsorted(xg, x + r, "right")
    j0 = np.searchsorted(yg, y - r, "left"); j1 = np.searchsorted(yg, y + r, "right")
    k0 = np.searchsorted(zg, z - r, "left"); k1 = np.searchsorted(zg, z + r, "right")
    pref = w / (math.pi * h ** 3)
    for p in range(x.size):
        a, b, c, d, e, g = i0[p], i1[p], j0[p], j1[p], k0[p], k1[p]
        if a >= b or c >= d or e >= g:
            continue
        du2 = (xg[a:b] - x[p]) ** 2
        dv2 = (yg[c:d] - y[p]) ** 2
        dw2 = (zg[e:g] - z[p]) ** 2
        u = np.sqrt(dw2[:, None, None] + dv2[None, :, None] + du2[None, None, :]) / h[p]
        ker = np.where(u <= 1.0, 1.0 - 1.5 * u * u + 0.75 * u * u * u,
                       np.where(u < 2.0, 0.25 * (2.0 - u) ** 3, 0.0))
        out[e:g, c:d, a:b] += pref[p] * ker
    return out


# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="run directory")
    ap.add_argument("--out", default=None, help="output dir (default <run>/vtk)")
    ap.add_argument("--every", type=int, default=1, help="export every K-th snapshot")
    ap.add_argument("--units", choices=("km", "code"), default="km",
                    help="km: lengths in km, rho in g/cm^3, t in ms, v in c "
                         "(default). code: G=c=Msun=1 throughout")
    ap.add_argument("--unbound", action="store_true",
                    help="add E_bind and an unbound flag (same criterion as "
                         "ejecta.py). COSTS O(N^2) per snapshot -- pair with "
                         "--every, or use it on the late phase where N is small")
    ap.add_argument("--no-temp", action="store_true",
                    help="skip T_eff even on thermal runs")
    ap.add_argument("--grid", type=int, default=0, metavar="N",
                    help="also write an NxNxN kernel-interpolated density grid "
                         "per exported snapshot (for a rho0 isosurface). 128 is "
                         "a good start; cost and disk grow as N^3")
    ap.add_argument("--span", type=float, default=None,
                    help="half-width of the --grid box, in output units. "
                         "Default: auto from the FIRST exported snapshot, i.e. "
                         "sized to the initial binary -- right for the "
                         "disruption phase, too small for late ejecta (which "
                         "reaches several hundred km). Set it explicitly when "
                         "gridding the late phase, and keep the cell size "
                         "(2*span/N) comparable to h or the isosurface smooths "
                         "the surface away")
    args = ap.parse_args(argv)

    rundir = args.run
    info = reader.read_run_info(rundir)
    name = reader.run_name(rundir, info)
    pot = str(reader.get_param(info, "pot", "potential", default="pw"))
    racc_mult = reader.run_racc_mult(rundir, info)
    snaps = reader.find_snapshots(rundir)
    if not snaps:
        raise SystemExit(f"no snapshots in {rundir}")
    snaps = snaps[::max(1, args.every)]

    # Binary mode (`sph_newtonian binary`) has no black hole: v4 flags bit0 is hasBH, and
    # older snapshots simply carry M_BH = 0. Without it there is no bh.pvd to
    # write, the radial coordinate is measured from the fluid COM instead of the
    # hole, and the unbound criterion loses its Phi_pseudo term (correctly: what
    # is left, 0.5 v^2 + Phi_self, IS the criterion for a binary remnant).
    s_probe = reader.read_snapshot(snaps[0])
    has_bh = bool(s_probe.flags & 1) if s_probe.version >= 4 else s_probe.M_BH > 0
    rname = "s_bh" if has_bh else "r_com"
    if not has_bh:
        print("[to_vtk] no black hole in this run (binary mode): skipping bh.pvd, "
              f"radial field is '{rname}' about the fluid centre of mass")

    outdir = args.out or os.path.join(rundir, "vtk")
    pdir, bdir, gdir = (os.path.join(outdir, s) for s in ("particles", "bh", "grid"))
    for d in (outdir, pdir) + ((bdir,) if has_bh else ()) + ((gdir,) if args.grid else ()):
        os.makedirs(d, exist_ok=True)

    # --- unit system --------------------------------------------------------
    km = args.units == "km"
    L = reader.L0_KM if km else 1.0                 # code length -> output length
    T = reader.T0_MS if km else 1.0                 # code time   -> output time
    RHO = reader.RHO_U_CGS if km else 1.0           # code density-> output density
    ulab = ("km", "ms", "g/cm^3") if km else ("code", "code", "code")

    # --- optional temperature ----------------------------------------------
    eoslist = gthlist = None
    if not args.no_temp:
        try:
            import temperature
            eoslist, gthlist = temperature.load_run_eos_pair(rundir)
        except Exception as exc:                     # no sidecar / cold run
            print(f"[to_vtk] T_eff unavailable ({exc}); continuing without it")
            eoslist = None

    self_potential = None
    if args.unbound:
        from verify_run import self_potential   # same criterion as ejecta.py

    # --- span for the grid --------------------------------------------------
    span = args.span
    if args.grid and span is None:
        s0 = reader.read_snapshot(snaps[0])
        span = 1.2 * float(np.max(np.abs(np.concatenate(
            [s0.x, s0.y, s0.z, [s0.bh_pos[0], s0.bh_pos[1], 1e-9]])))) * L
        print(f"[to_vtk] grid span auto = {span:.1f} {ulab[0]}")

    pent, bent, gent = [], [], []
    rho0_code = reader.run_rho0(rundir, info)
    nmax = 0
    for i, p in enumerate(snaps):
        s = reader.read_snapshot(p)
        tag = os.path.splitext(os.path.basename(p))[0]
        tv = float(s.t) * T
        nmax = max(nmax, s.N)

        # ---- particles ----
        # Arrays are built unconditionally: a fully-accreted snapshot (N = 0,
        # every quark run's last frame) must still declare the SAME field set,
        # with zero length, or ParaView sees the series change schema mid-run.
        pts = np.stack([s.x, s.y, s.z], axis=1).reshape(-1, 3) * L
        rho = s.rho * RHO
        v = np.stack([s.vx, s.vy, s.vz], axis=1).reshape(-1, 3)
        if has_bh:
            rad = s.s_bh()
        else:
            com = ((np.stack([s.x, s.y, s.z], 1) * s.m[:, None]).sum(0) / s.m.sum()
                   if s.N else np.zeros(3))
            rad = np.sqrt(((np.stack([s.x, s.y, s.z], 1) - com) ** 2).sum(1)) \
                if s.N else np.zeros(0)
        pd = [("rho", rho, "Float32", 1),
              ("log10_rho", np.log10(np.maximum(rho, 1e-300)), "Float32", 1),
              ("h", s.h * L, "Float32", 1),
              ("m", s.m, "Float32", 1),
              ("v", v.ravel(), "Float32", 3),
              ("speed", np.sqrt((v * v).sum(1)), "Float32", 1),
              (rname, rad * L, "Float32", 1),
              ("id", s.id, "Int32", 1)]
        if s.u is not None:
            pd.append(("u", s.u, "Float32", 1))
            if eoslist is not None and s.N:
                try:
                    import temperature
                    pd.append(("T_eff_MeV",
                               temperature.snapshot_Teff_multi(s, eoslist, gthlist),
                               "Float32", 1))
                except Exception:
                    pass
            elif eoslist is not None:
                pd.append(("T_eff_MeV", np.zeros(0), "Float32", 1))
        if s.spec is not None:
            pd.append(("species", s.spec, "Int32", 1))
        if s.star is not None:
            pd.append(("star", s.star, "Int32", 1))
        if args.unbound:
            e = 0.5 * (s.vx ** 2 + s.vy ** 2 + s.vz ** 2) \
                + self_potential(s.x, s.y, s.z, s.m)
            if has_bh:
                e = e + reader.pseudo_potential(pot)(s.s_bh(), s.M_BH)
            pd.append(("E_bind", e, "Float32", 1))
            pd.append(("unbound", (e > 0).astype(np.int32), "Int32", 1))
        f = f"particles/{tag}.vtp"
        write_vtp(os.path.join(outdir, f), pts, pd, tv)
        pent.append((tv, f))

        # ---- black hole (absent in binary mode) ----
        if has_bh:
            rg = 2.0 * s.M_BH
            bpd = [("M_BH", np.array([s.M_BH]), "Float32", 1),
                   ("r_g", np.array([rg * L]), "Float32", 1),
                   ("r_acc", np.array([racc_mult * rg * L]), "Float32", 1),
                   ("d_acc", np.array([2.0 * racc_mult * rg * L]), "Float32", 1)]
            fb = f"bh/{tag}.vtp"
            write_vtp(os.path.join(outdir, fb),
                      (np.asarray(s.bh_pos, dtype=float) * L).reshape(1, 3), bpd, tv)
            bent.append((tv, fb))

        # ---- optional interpolated grid ----
        if args.grid:
            n = args.grid
            g = np.linspace(-span, span, n)
            gc = g / L                      # grid in code units for the kernel sum
            dens = grid_density(s, gc, gc, gc) * RHO
            fg = f"grid/{tag}.vti"
            write_vti(os.path.join(outdir, fg), (-span, -span, -span),
                      ((2 * span) / (n - 1),) * 3, [("rho", dens)], tv)
            gent.append((tv, fg))

        if i % 25 == 0 or i == len(snaps) - 1:
            print(f"[to_vtk] {i + 1}/{len(snaps)}  {tag}  t={tv:.4g} {ulab[1]}  "
                  f"N={s.N}")

    write_pvd(os.path.join(outdir, "particles.pvd"), pent)
    if bent:
        write_pvd(os.path.join(outdir, "bh.pvd"), bent)
    if gent:
        write_pvd(os.path.join(outdir, "grid.pvd"), gent)

    rho0_out = (rho0_code * RHO) if rho0_code else None
    _write_readme(outdir, name, ulab, rho0_out, nmax, bool(gent), args.unbound,
                  has_bh, int(s_probe.nstar))

    tot = sum(os.path.getsize(os.path.join(dp, fn))
              for dp, _, fns in os.walk(outdir) for fn in fns)
    print(f"\n[to_vtk] wrote {len(pent)} timesteps to {os.path.abspath(outdir)} "
          f"({tot / 1e6:.1f} MB)")
    print(f"[to_vtk] open in ParaView:  {os.path.join(outdir, 'particles.pvd')}")
    print(f"[to_vtk] recipe:            {os.path.join(outdir, 'README.txt')}")
    return 0


def _write_readme(outdir, name, ulab, rho0, nmax, has_grid, has_unbound,
                  has_bh=True, nstar=1):
    L, Tu, D = ulab
    iso = (f"   Contour -> Contour By rho, value {rho0:.6g} {D}  (the paper's bold\n"
           f"   Fig.-1 contour, as a surface)\n" if rho0 else
           "   Contour -> Contour By rho at whatever level bounds the star\n")
    if has_bh:
        step2 = """2. THE BLACK HOLE, TO SCALE
   Select bh.pvd -> Filters > Common > Glyph.
     Glyph Type = Sphere, Scale Array = d_acc, Scale Factor = 1,
     Glyph Mode = All Points.
   Colour it solid black. That sphere is the absorbing boundary (r_acc), so
   anything entering it is gone on the next step."""
    else:
        step2 = f"""2. WHICH STAR DID THE MATTER COME FROM
   This run has no black hole (binary mode), so there is no bh.pvd. Instead
   colour particles.pvd by "star" ({nstar} values, one per progenitor) with a
   two-colour categorical map: that is how you see tidal-arm asymmetry and how
   much the two stars actually mix in the remnant, which no scalar field shows.
   "species" carries the EOS tag on mixed-EOS runs (identical everywhere on a
   same-species pair). Radial distance is "r_com", measured from the fluid
   centre of mass, not from a hole."""
    txt = f"""ParaView recipe for run {name}
{'=' * (25 + len(str(name)))}

Lengths are in {L}, time in {Tu}, density in {D}, velocity in c.
Peak particle count in this export: {nmax}.
{'' if has_bh else 'Binary run: no black hole, no bh.pvd.'}

OPEN
  File > Open > particles.pvd     (NOT the individual .vtp files -- the .pvd
                                   carries the time series)
  Also open {'bh.pvd, and ' if has_bh else ''}grid.pvd if present. Hit Apply on each.

1. PARTICLES THAT LOOK LIKE SPH, NOT DOTS
   Select particles.pvd. Representation -> "Point Gaussian".
   Coloring -> log10_rho (or rho with "Use log scale when mapping data to
   colors"). In the Properties panel, Point Gaussian section:
     Shader Preset  = Gaussian Blur   (or Sphere for a solid look)
     Gaussian Radius: tick "Scale By Array" and choose h.
   A raw dot cloud under-reads the structure; scaling by h is what makes the
   density gradient legible.

{step2}

3. THE STELLAR SURFACE AS A 3D ISOSURFACE{' (needs --grid)' if not has_grid else ''}
   Select grid.pvd -> Filters > Common > Contour.
{iso}   This is the 3D analogue of the mid-plane contour maps and is the view that
   shows tidal-tail structure the z=0 slice cannot.
   The grid box was sized to the initial binary unless --span was given, so it
   does NOT contain the late ejecta; grid the late phase with an explicit
   --span, and keep the cell size near h or the surface smooths away.
{'' if has_grid else '   Re-export with --grid 128 to enable this.'}

4. SEE THE EJECTA SEPARATE{' ' if has_unbound else ' (needs --unbound)'}
   Select particles.pvd -> Filters > Common > Threshold.
     Scalars = unbound, range 1 to 1.
   Show it alongside the full cloud in a contrasting colour: the unbound set
   leaves while the bound remainder stays.
   E_bind = 0.5 v^2 + Phi_self{' + Phi_pseudo(BH)' if has_bh else ''}; {'same criterion as analysis/ejecta.py' if has_bh else 'with no hole there is no pseudo-potential term, and what is left is the'}
   {'so the masses agree with what that tool reports.' if has_bh else 'standard criterion for a binary remnant.'}
{'' if has_unbound else '   Re-export with --unbound to enable this.'}

5. VELOCITY FIELD
   particles.pvd -> Filters > Common > Glyph, Glyph Type = Arrow,
   Orientation Array = v, Scale Array = v, Masking -> Every Nth Point.

6. TIME
   The VCR controls play the series. View > Animation View to set the frame
   rate; File > Save Animation writes PNG frames or an AVI/OGV.

CAMERA NOTE
  These remnants are thin (H/R of order 0.05 with shock heating, ~0.003 in a
  cold run), so the default -Z view looks almost identical to the mid-plane
  movies. Tilt to ~20-30 degrees off the orbital plane to see the vertical
  structure at all, and use the Point Gaussian radius rather than the camera
  to convey depth.
"""
    with open(os.path.join(outdir, "README.txt"), "w", encoding="utf-8") as f:
        f.write(txt)


if __name__ == "__main__":
    sys.exit(main())
