"""
reader.py — I/O for SPH run outputs, per SPEC.md Sec. 12 (snapshot v2/v3,
diag.csv, accretion.csv, run_info.json).

Snapshot v2 binary layout (little-endian), transcribed from SPEC Sec. 12:
    magic   "SPHQ"          4 bytes
    int32   version = 2
    float64 t
    float64 M_BH
    float64 bh_pos[3]
    float64 bh_vel[3]
    float64 S_z
    int32   N
    int32   id[N]            (persistent particle ids)
    then N float64 each:  x, y, z, vx, vy, vz, m, rho, h
(fields stored as consecutive N-arrays, i.e. struct-of-arrays; a defensive
array-of-structs fallback is attempted if the SoA read looks implausible).

Snapshot v3 (SPEC Sec. 17, thermal track) = v2 + float64 u[N] appended after
h[N] (u = specific internal energy in c^2 units). Readers accept both; for v2
snapshots Snapshot.u is None.

Snapshot v4 (SPEC Sec. 23, binary mode) = v3 + an 8-byte header extension
(int32 nstar, int32 flags) + two uint8 per-particle tag arrays (spec, star).

Snapshot v5 (SPEC Sec. 25, the baryon ledger), transcribed from src/main.cpp's
writer = v4 + float64 m_n IN THE HEADER EXTENSION + float64 mB[N] at the very
end, after the tag arrays:

    ... v4 header (84) + int32 nstar + int32 flags        = 92
    float64 m_n                                            -> header is 100
    int32 id[N]
    float64 x,y,z,vx,vy,vz,m,rho,h,u   (v5 always carries u)
    uint8  spec[N], star[N]
    float64 mB[N]                                          -- the invariant

i.e. exactly 100 + 94*N bytes. mB_i = N_B,i * m_n is the frozen per-particle
baryon invariant expressed as a baryon MASS in code units, and `flags` bit 3
(value 8) also says the ledger is live, so a reader can branch on capability
rather than on the version number. mB is CONSTANT in time, so the t = 0 file
plus the `id` column describes it for a whole run.

Snapshot.mB is None when no invariant is stored (every v2/v3/v4 file, i.e. every
run made before the ledger or without --baryons); analysis/baryons.py then
derives one from the first snapshot and FREEZES it, with a graded warning. Every
older version is read exactly as before, byte for byte.

Fixed constants — SPEC Sec. 1 (every tool must use exactly these):
    GM_sun = 1.32712440018e26 cm^3 s^-2, c = 2.99792458e10 cm/s,
    G = 6.6743e-8 cgs, M_sun = GM_sun/G.
"""

from __future__ import annotations

import glob
import json
import os
import re
from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------------------
# Units (SPEC Sec. 1)
# ---------------------------------------------------------------------------
GMSUN_CGS = 1.32712440018e26          # cm^3 s^-2
C_CGS = 2.99792458e10                 # cm/s
G_CGS = 6.6743e-8                     # cgs
MSUN_G = GMSUN_CGS / G_CGS            # 1.9884099e33 g (= GM_sun/G; an earlier comment here had a rounding slip)

L0_CM = GMSUN_CGS / C_CGS**2          # 1.4766250e5 cm
L0_KM = L0_CM / 1.0e5                 # 1.4766250 km
T0_S = L0_CM / C_CGS                  # 4.9254909e-6 s
T0_MS = T0_S * 1.0e3                  # code time -> ms multiplier
RHO_U_CGS = MSUN_G / L0_CM**3         # 6.17585e17 g/cc

# ---------------------------------------------------------------------------
# Units, continued — the rest of the ledger (2026-08).
#
# PURELY ADDITIVE. Every symbol above keeps its value bit-for-bit; nothing here
# redefines one. Everything below is DERIVED from the four SPEC Sec. 1 base
# constants plus the three definitional/mirrored constants declared right here,
# so there are no magic numbers to drift. The trailing comments are the value a
# reader should see, not the source of the value.
#
# This block is the machine-readable authority for the conversion table printed
# in docs/method_xcfc.tex ("Code units and their physical values").
#
# Three extra inputs, each with its provenance:
#   MEV_ERG  exact by the SI definition of the electronvolt (CODATA e =
#            1.602176634e-19 C exactly), the same literal src/main.cpp:89 uses.
#   FM_CM    the definition of the fermi.
#   MN_MEV   a CONVENTION of this code, not a measurement of anything: it is
#            main.cpp's MN_MEV_DEFAULT (src/main.cpp:107, the neutron), the
#            mass-per-baryon assumed by the rest-mass-density EOS kinds, and it
#            is overridable at run time with --burn-mN. analysis/baryons.py
#            mirrors it as MN_MEV_DEFAULT and prefers the value stored in the
#            v5 snapshot header when there is one. Anything computed from it
#            (number density, MeV-per-code-mass) inherits that convention.
# ---------------------------------------------------------------------------
MEV_ERG = 1.602176634e-6              # erg per MeV (exact, SI definition of eV)
FM_CM = 1.0e-13                       # cm per fermi (definition)
MN_MEV = 939.56542052                 # src/main.cpp:107 MN_MEV_DEFAULT (neutron)

# --- time ------------------------------------------------------------------
# T0_S and T0_MS are defined above (T0_S = L0_CM/C_CGS, algebraically the same
# as GM_sun/c^3 and equal to it to the last bit or two of a double).
T0_US = T0_S * 1.0e6                  # 4.9254909 us per code time unit

# --- frequency -------------------------------------------------------------
# CONVENTION: F0_HZ converts a code frequency to CYCLES per second (Hz). A code
# ANGULAR frequency omega is a rad/code-time; omega_to_hz() divides by 2 pi
# first, f_to_hz() does not. Mixing the two is a factor of 6.283 and is the
# single most common unit error in this repo's spectra — pick the helper that
# matches the quantity you hold, and say which one you used in the caption.
F0_HZ = 1.0 / T0_S                    # 2.030254e5 Hz per unit code frequency
F0_KHZ = F0_HZ / 1.0e3                # 203.0246 kHz per unit code frequency

# --- velocity --------------------------------------------------------------
V0_KMS = C_CGS / 1.0e5                # 299792.458 km/s per unit code velocity (= c)

# --- energy, specific energy, pressure -------------------------------------
C2_ERG_PER_G = C_CGS**2               # 8.987552e20 erg/g; code u (in c^2) -> erg/g
E0_ERG = MSUN_G * C_CGS**2            # 1.787094e54 erg = M_sun c^2
P0_CGS = RHO_U_CGS * C_CGS**2         # 5.550558e38 dyn/cm^2 (= erg/cm^3)
# Pressure / energy density in MeV/fm^3. Identical factor for both because the
# code carries rho as a MASS density and rho c^2 as the matching energy density;
# this is bit-for-bit main.cpp's AL_RHO_TO_MEV (src/main.cpp:88) and the value
# analysis/baryons.py:157 re-derives as RHO_TO_MEV.
P0_MEVFM3 = P0_CGS / (MEV_ERG * 1.0e39)   # 3.464386e5 MeV/fm^3 per code pressure
E0_MEV = E0_ERG / MEV_ERG             # 1.1154161e60 MeV per code mass (Msun c^2)

# --- angular momentum ------------------------------------------------------
J0_CGS = GMSUN_CGS * MSUN_G / C_CGS   # 8.802314e48 g cm^2/s = M_sun^2 G/c

# --- number density --------------------------------------------------------
# Baryons per fm^3 per unit code density, in the REST-MASS convention
# rho = m_B n_B with m_B = MN_MEV (see the provenance note above). For the
# quark/qm EOS kinds rho is an ENERGY density and n_B is NOT rho/m_B — use
# analysis/baryons.py's Material.nB_fm3(), which dispatches on the EOS kind.
NB0_FM3 = P0_MEVFM3 / MN_MEV          # 368.7221 fm^-3 per unit code density

# --- reference densities ---------------------------------------------------
# A CONVENTION FOR READABILITY, NOT A PHYSICAL CONSTANT. Nuclear saturation is
# quoted anywhere between 2.3e14 and 2.8e14 g/cm^3 depending on whether one
# means m_u n_0, m_n n_0, or a fitted energy density, and n_0 itself is only
# known to a few percent. 2.7e14 is the round number this repo uses so that
# "3.7 rho_nuc" means the same thing in every figure caption. NEVER use it in a
# calculation whose result is quoted to better than ~10%.
RHO_NUC_CGS = 2.7e14                  # g/cm^3, BY CONVENTION (see above)

# --- astronomical distances (for strain only) ------------------------------
PC_CM = 1.495978707e13 * 648000.0 / np.pi   # 3.085678e18 cm (au exact, pc = au/arcsec)
KPC_CM = PC_CM * 1.0e3
MPC_CM = PC_CM * 1.0e6


# ---------------------------------------------------------------------------
# Conversion helpers. Every one takes/returns plain floats or numpy arrays and
# does nothing but multiply, so they are safe on whole columns.
#   *_to_*    : code units -> physical
#   *_from_*  : physical  -> code units
# ---------------------------------------------------------------------------
def _arr(x):
    return np.asarray(x, dtype=float)


# time
def t_to_ms(t):
    """Code time -> milliseconds."""
    return _arr(t) * T0_MS


def t_to_us(t):
    """Code time -> microseconds."""
    return _arr(t) * T0_US


def t_to_s(t):
    """Code time -> seconds."""
    return _arr(t) * T0_S


def t_from_ms(t_ms):
    """Milliseconds -> code time."""
    return _arr(t_ms) / T0_MS


# length
def len_to_km(x):
    """Code length -> km."""
    return _arr(x) * L0_KM


def len_to_cm(x):
    """Code length -> cm."""
    return _arr(x) * L0_CM


def len_from_km(x_km):
    """km -> code length."""
    return _arr(x_km) / L0_KM


# mass
def mass_to_g(m):
    """Code mass -> grams. (Code mass IS M_sun; this is the cgs face of it.)"""
    return _arr(m) * MSUN_G


def mass_from_g(m_g):
    """Grams -> code mass."""
    return _arr(m_g) / MSUN_G


# density
def rho_to_cgs(rho):
    """Code density -> g/cm^3."""
    return _arr(rho) * RHO_U_CGS


def rho_from_cgs(rho_cgs):
    """g/cm^3 -> code density."""
    return _arr(rho_cgs) / RHO_U_CGS


def rho_to_nuc(rho):
    """Code density -> multiples of RHO_NUC_CGS (a readability convention)."""
    return _arr(rho) * (RHO_U_CGS / RHO_NUC_CGS)


def rho_to_mev_fm3(rho):
    """Code density -> MeV/fm^3, read as the ENERGY density rho c^2."""
    return _arr(rho) * P0_MEVFM3


# pressure
def p_to_cgs(p):
    """Code pressure -> dyn/cm^2 (= erg/cm^3)."""
    return _arr(p) * P0_CGS


def p_to_mev_fm3(p):
    """Code pressure -> MeV/fm^3."""
    return _arr(p) * P0_MEVFM3


def p_from_mev_fm3(p_mev):
    """MeV/fm^3 -> code pressure (also: code energy density)."""
    return _arr(p_mev) / P0_MEVFM3


# energy
def e_to_erg(e):
    """Code energy (M_sun c^2) -> erg."""
    return _arr(e) * E0_ERG


def e_from_erg(e_erg):
    """erg -> code energy."""
    return _arr(e_erg) / E0_ERG


def e_to_mev(e):
    """Code energy (M_sun c^2) -> MeV."""
    return _arr(e) * E0_MEV


def u_to_erg_per_g(u):
    """Code specific internal energy (units of c^2) -> erg/g."""
    return _arr(u) * C2_ERG_PER_G


def u_from_erg_per_g(u_cgs):
    """erg/g -> code specific internal energy."""
    return _arr(u_cgs) / C2_ERG_PER_G


# angular momentum
def j_to_cgs(j):
    """Code angular momentum (M_sun^2 G/c) -> g cm^2/s."""
    return _arr(j) * J0_CGS


# velocity
def v_to_kms(v):
    """Code velocity (units of c) -> km/s."""
    return _arr(v) * V0_KMS


def v_from_kms(v_kms):
    """km/s -> code velocity (units of c)."""
    return _arr(v_kms) / V0_KMS


# frequency — see the rad/s vs cycles/s note on F0_HZ above
def f_to_hz(f):
    """Code CYCLE frequency -> Hz. Do NOT feed an angular frequency here."""
    return _arr(f) * F0_HZ


def f_to_khz(f):
    """Code CYCLE frequency -> kHz."""
    return _arr(f) * F0_KHZ


def omega_to_hz(omega):
    """Code ANGULAR frequency (rad per code time) -> Hz (cycles/s)."""
    return _arr(omega) * (F0_HZ / (2.0 * np.pi))


def omega_to_khz(omega):
    """Code ANGULAR frequency (rad per code time) -> kHz."""
    return _arr(omega) * (F0_KHZ / (2.0 * np.pi))


# number density
def nb_to_fm3(rho):
    """Code density -> baryons/fm^3, REST-MASS convention rho = MN_MEV * n_B.

    Wrong for the quark/qm EOS kinds, where rho is an energy density; use
    analysis/baryons.py Material.nB_fm3() there.
    """
    return _arr(rho) * NB0_FM3


# strain
def strain_at(rh_code, distance_cm=None, kpc=None, mpc=None):
    """Distance-scaled waveform r*h [code length, i.e. M_sun] -> dimensionless h.

    The GW columns this repo writes (diag.csv A_plus/A_cross, and the XCFC
    waveform) are r*h in CODE LENGTH, deliberately NOT detector strain
    (tools/xcfc_gw_plot.py labels it "distance_scaled_r_times_h_not_detector_
    strain"). Dividing by a distance is the caller's choice of source, so the
    distance is a REQUIRED argument -- exactly one of distance_cm / kpc / mpc.

        h = (r h)[code] * L0_CM / D[cm]

    e.g. strain_at(1.0, mpc=1.0) = 4.7854e-20.
    """
    given = [x for x in (distance_cm, kpc, mpc) if x is not None]
    if len(given) != 1:
        raise ValueError("strain_at: give exactly one of distance_cm, kpc, mpc")
    if distance_cm is not None:
        d_cm = float(distance_cm)
    elif kpc is not None:
        d_cm = float(kpc) * KPC_CM
    else:
        d_cm = float(mpc) * MPC_CM
    if not (d_cm > 0.0):
        raise ValueError(f"strain_at: distance must be > 0, got {d_cm} cm")
    return _arr(rh_code) * (L0_CM / d_cm)


# ---------------------------------------------------------------------------
# ONE formatting helper, so tools stop rolling their own "(~%.3g g/cc)".
# ---------------------------------------------------------------------------
# kind -> {unit label: converter}, with the first entry the default unit.
_UNIT_TABLE = {
    "time":            (("ms", t_to_ms), ("us", t_to_us), ("s", t_to_s)),
    "length":          (("km", len_to_km), ("cm", len_to_cm)),
    "mass":            (("g", mass_to_g),),
    "density":         (("g/cm^3", rho_to_cgs), ("rho_nuc", rho_to_nuc),
                        ("MeV/fm^3", rho_to_mev_fm3)),
    "pressure":        (("dyn/cm^2", p_to_cgs), ("MeV/fm^3", p_to_mev_fm3)),
    "energy":          (("erg", e_to_erg), ("MeV", e_to_mev)),
    "specific_energy": (("erg/g", u_to_erg_per_g),),
    "velocity":        (("km/s", v_to_kms),),
    "frequency":       (("kHz", f_to_khz), ("Hz", f_to_hz)),
    "ang_frequency":   (("kHz", omega_to_khz), ("Hz", omega_to_hz)),
    "angular_momentum": (("g cm^2/s", j_to_cgs),),
    "number_density":  (("fm^-3", nb_to_fm3),),
}

UNIT_KINDS = tuple(_UNIT_TABLE)


def fmt_code_phys(value, kind, unit=None, prec=4, code_prec=None):
    """Render one scalar as "<code> code = <physical> <unit>".

    kind is one of UNIT_KINDS; unit picks a non-default target for that kind
    (e.g. fmt_code_phys(x, "density", unit="rho_nuc")). Raises on an unknown
    kind or unit rather than guessing -- a silently wrong unit label is worse
    than a traceback.

    >>> fmt_code_phys(1.61e-3, "density")
    '0.00161 code = 9.943e+14 g/cm^3'
    """
    try:
        opts = _UNIT_TABLE[kind]
    except KeyError:
        raise ValueError(
            f"fmt_code_phys: unknown kind {kind!r}; known: {', '.join(UNIT_KINDS)}"
        ) from None
    if unit is None:
        label, conv = opts[0]
    else:
        match = [o for o in opts if o[0] == unit]
        if not match:
            raise ValueError(
                f"fmt_code_phys: kind {kind!r} has no unit {unit!r}; "
                f"available: {', '.join(o[0] for o in opts)}")
        label, conv = match[0]
    cp = prec if code_prec is None else code_prec
    v = float(value)
    return f"{v:.{cp}g} code = {float(conv(v)):.{prec}g} {label}"


# rho0 (code units) per star family, SPEC Sec. 1 / Sec. 9
RHO0_CODE = {"A": 1.18494e-3, "B": 6.66467e-4, "C": 4.26500e-4}

# t_rad / t_f (code units) per run, SPEC Sec. 9 (+ NS30 extension)
RUN_TIMES = {
    "A50": (46.208, 82.204), "A30": (70.186, 107.826),
    "B50": (61.679, 109.776), "B30": (93.655, 143.905),
    "C50": (77.150, 137.143), "C30": (117.146, 179.941),
    "NS30": (120.0, 400.0),
}


def t_code_to_ms(t):
    return np.asarray(t, dtype=float) * T0_MS


# ---------------------------------------------------------------------------
# Cubic-spline (M4) kernel, 3D, support 2h  (SPEC Sec. 4)
# ---------------------------------------------------------------------------
def w_spline(u):
    """Dimensionless part f(u); W(u,h) = f(u) / (pi h^3)."""
    u = np.asarray(u, dtype=float)
    return np.where(
        u <= 1.0, 1.0 - 1.5 * u * u + 0.75 * u * u * u,
        np.where(u < 2.0, 0.25 * (2.0 - u) ** 3, 0.0),
    )


def kernel_W(r, h):
    """W(r, h) with self term W(0,h) = 1/(pi h^3)."""
    return w_spline(np.asarray(r, dtype=float) / h) / (np.pi * h**3)


# ---------------------------------------------------------------------------
# Pseudo-potentials (SPEC Sec. 6; KL sign is the CORRECTED form)
# ---------------------------------------------------------------------------
def phi_pw(s, m_bh):
    """Paczynski-Wiita: Phi = -M/(s - r_g), r_g = 2M. -inf inside r_g."""
    s = np.asarray(s, dtype=float)
    rg = 2.0 * m_bh
    with np.errstate(divide="ignore"):
        return np.where(s > rg, -m_bh / (s - rg), -np.inf)


def phi_kl(s, m_bh):
    """Kluzniak-Lee (corrected sign): Phi = -(M/(3 r_g)) (e^{3 r_g/s} - 1)."""
    s = np.asarray(s, dtype=float)
    rg = 2.0 * m_bh
    with np.errstate(over="ignore", divide="ignore"):
        return -(m_bh / (3.0 * rg)) * (np.exp(3.0 * rg / s) - 1.0)


def pseudo_potential(name):
    name = (name or "pw").strip().lower()
    if name in ("pw", "paczynski-wiita", "paczynski_wiita"):
        return phi_pw
    if name in ("kl", "kluzniak-lee", "kluzniak_lee"):
        return phi_kl
    raise ValueError(f"unknown pseudo-potential '{name}'")


# ---------------------------------------------------------------------------
# Snapshot reader
# ---------------------------------------------------------------------------
MAGIC = b"SPHQ"
FIELDS = ("x", "y", "z", "vx", "vy", "vz", "m", "rho", "h")
HEADER_BYTES = 4 + 4 + 8 + 8 + 24 + 24 + 8 + 4  # = 84


@dataclass
class Snapshot:
    path: str
    version: int
    t: float
    M_BH: float
    bh_pos: np.ndarray          # (3,)
    bh_vel: np.ndarray          # (3,)
    S_z: float
    N: int
    id: np.ndarray              # int32 (N,)
    x: np.ndarray = field(default=None)
    y: np.ndarray = field(default=None)
    z: np.ndarray = field(default=None)
    vx: np.ndarray = field(default=None)
    vy: np.ndarray = field(default=None)
    vz: np.ndarray = field(default=None)
    m: np.ndarray = field(default=None)
    rho: np.ndarray = field(default=None)
    h: np.ndarray = field(default=None)
    u: np.ndarray = field(default=None)   # v3/v4 only (SPEC Sec. 17); None for v2
    spec: np.ndarray = field(default=None)   # v4: material tag 0/1; None otherwise
    star: np.ndarray = field(default=None)   # v4: which star it started in; None otherwise
    nstar: int = 1                           # v4 header; 1 for v2/v3
    flags: int = 0                           # v4 header: bit0 hasBH, bit1 thermal, bit2 mixeos
    # v5 (SPEC Sec. 25): the FROZEN per-particle baryon invariant, as a baryon
    # mass in code units (mB_i = N_B,i * m_n). None when the run stores none, in
    # which case analysis/baryons.py derives one and says so.
    mB: np.ndarray = field(default=None)
    mB_mn: float = None      # v5 header: the m_n mB is expressed in [MeV]

    @property
    def has_baryon_ledger(self):
        """flags bit 3, the capability bit (v5 writes it beside the array)."""
        return bool(self.flags & 8) or self.mB is not None

    @property
    def r_g(self):
        return 2.0 * self.M_BH

    def s_bh(self):
        """Distance of each particle from the BH."""
        return np.sqrt((self.x - self.bh_pos[0]) ** 2
                       + (self.y - self.bh_pos[1]) ** 2
                       + (self.z - self.bh_pos[2]) ** 2)

    @property
    def t_ms(self):
        return self.t * T0_MS


def _fields_plausible(arrs):
    for k in FIELDS:
        a = arrs[k]
        if a.size and not np.all(np.isfinite(a)):
            return False
    if arrs["h"].size:
        if np.any(arrs["h"] <= 0.0) or np.any(arrs["h"] > 1.0e3):
            return False
        if np.any(arrs["m"] <= 0.0) or np.any(arrs["rho"] < 0.0):
            return False
    return True


def read_snapshot(path, layout="auto"):
    """Read a v2..v5 snapshot. layout: 'soa' (SPEC), 'aos', or 'auto'.

    v3 (SPEC Sec. 17) appends float64 u[N] after h[N]; Snapshot.u is None
    for v2 files. v4 adds the tag arrays; v5 adds the baryon invariant mB (see
    the module docstring for how its placement is resolved).
    """
    with open(path, "rb") as f:
        raw = f.read()
    if raw[:4] != MAGIC:
        raise ValueError(f"{path}: bad magic {raw[:4]!r} (expected {MAGIC!r})")
    version = int(np.frombuffer(raw, "<i4", 1, 4)[0])
    if version not in (2, 3, 4, 5):
        raise ValueError(f"{path}: unsupported snapshot version {version}")
    # v4 (binary mode, ROADMAP #7) = v3 + an 8-byte header extension + two uint8
    # per-particle tag arrays. It ALWAYS carries u, so there is one v4 layout.
    has_tags = version >= 4
    has_mB = version >= 5
    fields = FIELDS + ("u",) if version >= 3 else FIELDS
    # 84 + 8 (nstar, flags) for v4, + 8 more (m_n) for v5 — src/main.cpp's writer
    hdr = HEADER_BYTES + (8 if has_tags else 0) + (8 if has_mB else 0)
    head = np.frombuffer(raw, "<f8", 9, 8)  # t, M_BH, pos[3], vel[3], S_z
    t, m_bh = float(head[0]), float(head[1])
    bh_pos = np.array(head[2:5])
    bh_vel = np.array(head[5:8])
    s_z = float(head[8])
    n = int(np.frombuffer(raw, "<i4", 1, 80)[0])
    if n < 0:
        raise ValueError(f"{path}: negative N")
    nstar, flags, mB_mn = 1, 0, None
    if has_tags:
        nstar = int(np.frombuffer(raw, "<i4", 1, HEADER_BYTES)[0])
        flags = int(np.frombuffer(raw, "<i4", 1, HEADER_BYTES + 4)[0])
    if has_mB:
        mB_mn = float(np.frombuffer(raw, "<f8", 1, HEADER_BYTES + 8)[0])
        if not (mB_mn > 0.0) or not np.isfinite(mB_mn):
            raise ValueError(f"{path}: v5 header m_n = {mB_mn!r} is not a "
                             f"positive finite mass per baryon")
    expect = (hdr + 4 * n + 8 * n * len(fields) + (2 * n if has_tags else 0)
              + (8 * n if has_mB else 0))
    if len(raw) < expect:
        raise ValueError(f"{path}: truncated ({len(raw)} bytes, need {expect})")
    ids = np.frombuffer(raw, "<i4", n, hdr).copy()
    off = hdr + 4 * n
    flat = np.frombuffer(raw, "<f8", n * len(fields), off)

    def unpack(kind):
        if kind == "soa":
            return {k: flat[i * n:(i + 1) * n].copy()
                    for i, k in enumerate(fields)}
        mat = flat.reshape(n, len(fields))
        return {k: mat[:, i].copy() for i, k in enumerate(fields)}

    if layout == "auto":
        arrs = unpack("soa")
        if n > 1 and not _fields_plausible(arrs):
            alt = unpack("aos")
            if _fields_plausible(alt):
                arrs = alt
    else:
        arrs = unpack(layout)

    spec = star = None
    toff = off + 8 * n * len(fields)
    if has_tags:
        spec = np.frombuffer(raw, "<u1", n, toff).copy()
        star = np.frombuffer(raw, "<u1", n, toff + n).copy()
    if has_mB:
        mB = np.frombuffer(raw, "<f8", n, toff + 2 * n).copy()
        # Mirror the C++ reader's validity check (src/main.cpp, read_snapshot).
        # A negative or non-finite invariant would poison every sum downstream
        # and, being a CONSTANT array, would never be caught by a conservation
        # test -- the sum of a constant array of wrong values is still constant.
        # Rejecting here is the only place it can be caught, and it must be the
        # same rule both readers apply or "the two readers agree" is untrue.
        if n and not np.all(np.isfinite(mB) & (mB >= 0.0)):
            bad = int((~(np.isfinite(mB) & (mB >= 0.0))).sum())
            raise ValueError(
                f"{path}: v5 baryon invariant is invalid in {bad} of {n} "
                f"entries (must be finite and >= 0). The C++ reader rejects "
                f"this file too; it is corrupt, not merely old.")
        arrs["mB"] = mB
    return Snapshot(path=os.path.abspath(path), version=version, t=t,
                    M_BH=m_bh, bh_pos=bh_pos, bh_vel=bh_vel, S_z=s_z,
                    N=n, id=ids, spec=spec, star=star, nstar=nstar, flags=flags,
                    mB_mn=mB_mn, **arrs)


def read_snapshot_header(path):
    """Header only (fast): returns dict with t, M_BH, bh_pos, bh_vel, S_z, N."""
    with open(path, "rb") as f:
        raw = f.read(HEADER_BYTES)
    if raw[:4] != MAGIC:
        raise ValueError(f"{path}: bad magic")
    head = np.frombuffer(raw, "<f8", 9, 8)
    return {
        "version": int(np.frombuffer(raw, "<i4", 1, 4)[0]),
        "t": float(head[0]), "M_BH": float(head[1]),
        "bh_pos": np.array(head[2:5]), "bh_vel": np.array(head[5:8]),
        "S_z": float(head[8]),
        "N": int(np.frombuffer(raw, "<i4", 1, 80)[0]),
    }


def write_snapshot(path, t, m_bh, bh_pos, bh_vel, s_z, ids, arrs):
    """Write a byte-exact v2 snapshot (SoA field order per SPEC Sec. 12), or v3
    if arrs contains a non-None 'u' entry (SPEC Sec. 17)."""
    ids = np.ascontiguousarray(ids, dtype="<i4")
    n = ids.size
    fields = FIELDS + ("u",) if arrs.get("u") is not None else FIELDS
    version = 3 if len(fields) == 10 else 2
    with open(path, "wb") as f:
        f.write(MAGIC)
        f.write(np.array([version], dtype="<i4").tobytes())
        f.write(np.array([t, m_bh], dtype="<f8").tobytes())
        f.write(np.asarray(bh_pos, dtype="<f8").tobytes())
        f.write(np.asarray(bh_vel, dtype="<f8").tobytes())
        f.write(np.array([s_z], dtype="<f8").tobytes())
        f.write(np.array([n], dtype="<i4").tobytes())
        f.write(ids.tobytes())
        for k in fields:
            a = np.ascontiguousarray(arrs[k], dtype="<f8")
            if a.size != n:
                raise ValueError(f"field {k}: size {a.size} != N {n}")
            f.write(a.tobytes())


# ---------------------------------------------------------------------------
# eps SIDECAR — the relativistic boundness variable (XCFC runs only)
# ---------------------------------------------------------------------------
# Written by src/xcfc_evolve.cpp beside every snapshot it emits, same stem:
#
#     snap_0007.bin   ->   snap_0007.eps
#     {"format":"xcfc_eps_sidecar","version":1,"N":...,"t":...,...}\n
#     float64 eps[N]                     (little-endian, snapshot id order)
#
# WHY IT IS NOT A COLUMN. eps is the KILLING ENERGY PER UNIT REST MASS,
#     eps = alpha (h W - P/(rho W)) - beta^i s_i ,
# and eps > 1 is the certified-unbound test the evolver's own escaper machinery
# uses (src/xcfc_evolve.cpp, ESC_MARGIN = 1e-3 hysteresis). The v4 format has no
# slot for it. The one tempting slot, v5's mB, is defined by BOTH readers as a
# frozen TIME-CONSTANT baryon invariant — a time-varying energy there would
# never be caught by any conservation test, because the sum of a constant array
# of wrong values is still constant. A v6 would break "the movie pipeline runs
# unchanged", which is the entire point of writing v4 in the first place.
#
# WHY IT MATTERS. The Newtonian ejecta criterion E = v^2/2 + Phi_self is wrong
# on this data in four independent ways at once (no psi^4 in v^2, no lapse, a
# flat-space potential that does not exist here, and m is REST mass) — and it
# does not fail, it prints a confident number. eps is the correct variable and
# it is already evolved per particle, so no reconstruction is involved.
#
# CAVEAT CARRIED IN THE FILE ITSELF: eps is conserved only on the (nearly)
# stationary EXTERIOR. Inside the remnant it is not a boundness statement.
EPS_SIDECAR_FORMAT = "xcfc_eps_sidecar"
EPS_UNBOUND = 1.0 + 1.0e-3      # ESC_MARGIN, src/xcfc_evolve.cpp


def eps_sidecar_path(snap_path):
    """Sidecar path for a snapshot path (same stem, `.eps`). Existence is not
    checked — a Newtonian run has none, and that is not an error.

    THE EXTENSION IS `.eps` AND NOT `.eps.bin`. Every frame consumer in this
    repo discovers snapshots with glob("snap_*.bin") — find_snapshots below,
    make_movie_views2.py, plot_frames.py, to_vtk.py,
    verify_run.py, ejecta.py, tools/qs_pairing.py. `snap_0007.eps.bin` matches
    that pattern, so the sidecars would be picked up as snapshots by all of
    them. MEASURED on the first build of the writer: find_snapshots returned
    ten "snapshots" for a five-frame run and read_snapshot died on the JSON
    header's magic. The extension is load-bearing."""
    stem = snap_path[:-4] if snap_path.endswith(".bin") else snap_path
    return stem + ".eps"


def read_eps_sidecar(snap_path, n=None, t=None):
    """float64 eps[N] for `snap_path`, or None when the run wrote no sidecar.

    REFUSES (ValueError) rather than guesses on a sidecar that is present but
    does not match: wrong magic/version, a header N that disagrees with the
    payload length, a header `snapshot` naming a DIFFERENT file, or — when `n`
    / `t` are given — a length or a time that disagrees with the snapshot it is
    supposed to describe. Silently zipping mismatched arrays would attribute one
    particle's energy to another particle's mass, which no downstream check
    could ever detect.

    N IS A NULL DISCRIMINATOR FOR WRONG-FRAME PAIRING ON EXACTLY THE RUNS THIS
    FEATURE EXISTS FOR, which is why the other two checks are not optional
    extras. The evolver refuses escaper removal whenever snapshots are armed
    (src/xcfc_evolve.cpp: snapshots_conflict_with_escaper_removal, because
    removal compacts the arrays and the writer uses the array index as the
    particle id), so N is IDENTICAL in every frame of such a run and an N test
    can never fire on a frame swap. MEASURED before this check existed:
    exchanging snap_0000.eps and snap_0004.eps in a 5-frame run was accepted
    silently by read_eps_sidecar(path, s.N), and the t = 3 Killing energies were
    rendered against the t = 0 masses as physics.

    `snapshot` and `t` are the two pairing fields the writer puts in the header
    (src/xcfc_evolve.cpp: rel_snapshot_write_eps) and are checked here because
    of that. The time compares EXACTLY, no tolerance: the writer emits %.17g,
    which round-trips an IEEE-754 double through JSON without loss, and both
    numbers descend from the same C++ variable in the same call — while any
    tolerance loose enough to be worth having would readmit the adjacent-frame
    swap, which is the likeliest one.
    """
    path = eps_sidecar_path(snap_path)
    if not os.path.exists(path):
        return None
    with open(path, "rb") as f:
        raw = f.read()
    nl = raw.find(b"\n")
    if nl < 0:
        raise ValueError(f"{path}: no newline-terminated JSON header")
    try:
        hdr = json.loads(raw[:nl].decode("ascii"))
    except (UnicodeDecodeError, ValueError) as exc:
        raise ValueError(f"{path}: unreadable header ({exc})")
    if hdr.get("format") != EPS_SIDECAR_FORMAT:
        raise ValueError(f"{path}: not an {EPS_SIDECAR_FORMAT} "
                         f"(format={hdr.get('format')!r})")
    if int(hdr.get("version", -1)) != 1:
        raise ValueError(f"{path}: unsupported sidecar version "
                         f"{hdr.get('version')!r}")
    # The name the WRITER recorded, against the name on disk. Independent of
    # `n`/`t` and free: it needs no snapshot read, so it also protects the
    # callers that pass neither. Missing -> refuse, not skip; a v1 sidecar
    # always carries it, so its absence means the file is not what it claims.
    hsnap = hdr.get("snapshot")
    if not isinstance(hsnap, str) or not hsnap:
        raise ValueError(f"{path}: header has no `snapshot` field — cannot "
                         f"confirm which frame these eps belong to")
    want = os.path.basename(snap_path)
    if hsnap != want:
        raise ValueError(f"{path}: sidecar was written for {hsnap!r} but is "
                         f"paired with {want!r} — refusing to pair them")
    hn = int(hdr.get("N", -1))
    if hn < 0:
        raise ValueError(f"{path}: header has no valid N")
    body = len(raw) - (nl + 1)
    if body != 8 * hn:
        raise ValueError(f"{path}: header says N = {hn} ({8 * hn} payload "
                         f"bytes) but the file carries {body}")
    if n is not None and hn != int(n):
        raise ValueError(f"{path}: sidecar N = {hn} but the snapshot has "
                         f"N = {int(n)} — refusing to pair them")
    # The one field that actually discriminates frames within a run (see the
    # docstring: N cannot). Exact compare, %.17g both sides.
    ht = hdr.get("t")
    if not isinstance(ht, (int, float)) or isinstance(ht, bool) or \
            not np.isfinite(float(ht)):
        raise ValueError(f"{path}: header has no finite `t` "
                         f"({hdr.get('t')!r}) — cannot confirm the frame")
    if t is not None and float(ht) != float(t):
        raise ValueError(f"{path}: sidecar is at t = {float(ht):.17g} but the "
                         f"snapshot is at t = {float(t):.17g} — refusing to "
                         f"pair them")
    eps = np.frombuffer(raw, "<f8", hn, nl + 1).copy()
    if hn and not np.all(np.isfinite(eps)):
        bad = int((~np.isfinite(eps)).sum())
        raise ValueError(f"{path}: {bad} of {hn} eps entries are not finite")
    return eps


def find_snapshots(rundir):
    """Sorted snapshot paths snap_*.bin in a run directory."""
    paths = glob.glob(os.path.join(rundir, "snap_*.bin"))

    def key(p):
        mobj = re.search(r"snap_(\d+)", os.path.basename(p))
        return (int(mobj.group(1)) if mobj else 1 << 30, p)

    return sorted(paths, key=key)


def snapshot_times(rundir):
    """[(path, t_code)] for every snapshot in the run directory."""
    return [(p, read_snapshot_header(p)["t"]) for p in find_snapshots(rundir)]


# ---------------------------------------------------------------------------
# diag.csv / accretion.csv  (tolerant, header-name-normalizing CSV reader)
# ---------------------------------------------------------------------------
def _norm(name):
    return re.sub(r"[^a-z0-9]", "", name.lower())


class Table:
    """CSV table with normalized column lookup: tab.col('A_plus', 'aplus')."""

    def __init__(self, names, data):
        self.names = list(names)
        self._by_norm = {}
        for i, nm in enumerate(self.names):
            self._by_norm.setdefault(_norm(nm), i)
        self.data = data  # (nrows, ncols) float64

    @property
    def nrows(self):
        return self.data.shape[0]

    def has(self, *cands):
        return self._find(cands) is not None

    def _find(self, cands):
        keys = [_norm(c) for c in cands]
        for k in keys:
            if k in self._by_norm:
                return self._by_norm[k]
        for k in keys:  # prefix / substring fallback
            for nk, i in self._by_norm.items():
                if nk.startswith(k) or k in nk:
                    return i
        return None

    def col(self, *cands, default=None):
        i = self._find(cands)
        if i is None:
            if default is not None:
                return np.full(self.nrows, default, dtype=float)
            raise KeyError(f"no column matching {cands} in {self.names}")
        return self.data[:, i]


def _read_csv(path):
    with open(path, "r") as f:
        header = f.readline().strip()
    names = [s.strip() for s in header.split(",")]
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*no data.*")
        data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if data.size == 0:
        data = np.zeros((0, len(names)))
    if data.shape[1] != len(names):
        raise ValueError(f"{path}: {data.shape[1]} data columns vs "
                         f"{len(names)} header names")
    return Table(names, data)


def read_diag(run_or_path):
    path = run_or_path
    if os.path.isdir(path):
        path = os.path.join(path, "diag.csv")
    return _read_csv(path)


def read_accretion(run_or_path):
    """Table with columns t, id, m, s, dJz; nrows may be 0."""
    path = run_or_path
    if os.path.isdir(path):
        path = os.path.join(path, "accretion.csv")
    if not os.path.exists(path):
        return Table(["t", "id", "m", "s", "dJz"], np.zeros((0, 5)))
    return _read_csv(path)


# ---------------------------------------------------------------------------
# run_info.json
# ---------------------------------------------------------------------------
def read_run_info(run_or_path):
    path = run_or_path
    if os.path.isdir(path):
        path = os.path.join(path, "run_info.json")
    if not os.path.exists(path):
        return {}
    with open(path, "r") as f:
        return json.load(f)


def get_param(info, *cands, default=None):
    """Fuzzy lookup in run_info: top level and any nested dicts (one level)."""
    keys = [_norm(c) for c in cands]
    scopes = [info] + [v for v in info.values() if isinstance(v, dict)]
    for scope in scopes:
        nm = {_norm(k): v for k, v in scope.items()
              if not isinstance(v, (dict, list))}
        for k in keys:
            if k in nm:
                return nm[k]
    for scope in scopes:
        for k in keys:
            for kk, v in scope.items():
                if isinstance(v, (dict, list)):
                    continue
                if _norm(kk).startswith(k):
                    return v
    return default


def run_name(rundir, info=None):
    info = info if info is not None else read_run_info(rundir)
    nm = get_param(info, "run", "run_name", "name", default=None)
    if isinstance(nm, str) and nm:
        return nm
    return os.path.basename(os.path.normpath(rundir))


def run_rho0(rundir, info=None):
    """rho0 in code units for a run (run_info first, then preset letter)."""
    info = info if info is not None else read_run_info(rundir)
    v = get_param(info, "rho0_code", "rho0code", "rho0", default=None)
    if v is not None:
        v = float(v)
        if v > 0.1:                      # looks like cgs, convert
            v /= RHO_U_CGS
        return v
    nm = run_name(rundir, info)
    if nm and nm[0].upper() in RHO0_CODE:
        return RHO0_CODE[nm[0].upper()]
    return None


def run_racc_mult(rundir, info=None):
    """Absorbing-boundary radius in multiples of r_g (default 1.5)."""
    info = info if info is not None else read_run_info(rundir)
    return float(get_param(info, "racc", "r_acc_mult", "raccmult",
                           default=1.5))


def run_trad(rundir, info=None):
    info = info if info is not None else read_run_info(rundir)
    v = get_param(info, "t_rad", "trad", default=None)
    if v is not None:
        return float(v)
    nm = run_name(rundir, info)
    return RUN_TIMES.get(nm, (None, None))[0]


def run_tf(rundir, info=None):
    info = info if info is not None else read_run_info(rundir)
    v = get_param(info, "t_f", "tf", "tmax", default=None)
    if v is not None:
        return float(v)
    nm = run_name(rundir, info)
    return RUN_TIMES.get(nm, (None, None))[1]


# ---------------------------------------------------------------------------
# Self-check for the unit ledger:  python analysis/reader.py --selftest
#
# This is an instrument, so it must be able to FAIL. It checks four separable
# things: (1) round trips to machine precision, (2) dimensional consistency
# between independently written constants, (3) agreement with INDEPENDENT
# literature/mirrored values that are not derived from the block, and (4) a
# CONTROL group of deliberately wrong conversions that must be REJECTED -- if
# the control ever passes, the tolerances are too loose to catch anything.
# Exit status 0 = all pass, 1 = at least one failure.
# ---------------------------------------------------------------------------
def _selftest_units(verbose=True):
    fails = []
    passes = []

    def chk(name, got, want, rtol, note=""):
        got, want = float(got), float(want)
        denom = abs(want) if want != 0.0 else 1.0
        rel = abs(got - want) / denom
        ok = rel <= rtol
        rec = (f"{'PASS' if ok else 'FAIL'}  {name}\n"
               f"        got  {got!r}\n        want {want!r}\n"
               f"        rel  {rel:.3e}  (tol {rtol:.0e}){'  ' + note if note else ''}")
        (passes if ok else fails).append(rec)
        if verbose:
            print(rec)
        return ok

    def chk_differs(name, got, want, rtol, note=""):
        """CONTROL: got must NOT equal want to within rtol."""
        got, want = float(got), float(want)
        denom = abs(want) if want != 0.0 else 1.0
        rel = abs(got - want) / denom
        ok = rel > rtol
        rec = (f"{'PASS' if ok else 'FAIL'}  [control] {name}\n"
               f"        rel  {rel:.3e}  (must exceed {rtol:.0e})"
               f"{'  ' + note if note else ''}")
        (passes if ok else fails).append(rec)
        if verbose:
            print(rec)
        return ok

    EPS = 1e-14   # "machine precision" allowing a few ulp of round-off

    if verbose:
        print("=" * 72)
        print("(1) ROUND TRIPS  -- code -> physical -> code, machine precision")
        print("=" * 72)
    x = 1.234567890123456
    chk("rho:  rho_from_cgs(rho_to_cgs(x))", rho_from_cgs(rho_to_cgs(x)), x, EPS)
    chk("t:    t_from_ms(t_to_ms(x))", t_from_ms(t_to_ms(x)), x, EPS)
    chk("len:  len_from_km(len_to_km(x))", len_from_km(len_to_km(x)), x, EPS)
    chk("mass: mass_from_g(mass_to_g(x))", mass_from_g(mass_to_g(x)), x, EPS)
    chk("P:    p_from_mev_fm3(p_to_mev_fm3(x))",
        p_from_mev_fm3(p_to_mev_fm3(x)), x, EPS)
    chk("E:    e_from_erg(e_to_erg(x))", e_from_erg(e_to_erg(x)), x, EPS)
    chk("u:    u_from_erg_per_g(u_to_erg_per_g(x))",
        u_from_erg_per_g(u_to_erg_per_g(x)), x, EPS)
    chk("v:    v_from_kms(v_to_kms(x))", v_from_kms(v_to_kms(x)), x, EPS)

    if verbose:
        print()
        print("=" * 72)
        print("(2) DIMENSIONAL CONSISTENCY -- independently written constants")
        print("=" * 72)
    chk("density * length^3 == mass          RHO_U_CGS*L0_CM^3 = MSUN_G",
        RHO_U_CGS * L0_CM**3, MSUN_G, EPS)
    chk("pressure / density == specific energy   P0_CGS/RHO_U_CGS = c^2",
        P0_CGS / RHO_U_CGS, C2_ERG_PER_G, EPS)
    chk("energy / mass == c^2                E0_ERG/MSUN_G = c^2",
        E0_ERG / MSUN_G, C2_ERG_PER_G, EPS)
    chk("frequency * time == 1               F0_HZ*T0_S = 1", F0_HZ * T0_S, 1.0, EPS)
    chk("kHz vs Hz                           F0_KHZ*1e3 = F0_HZ",
        F0_KHZ * 1.0e3, F0_HZ, EPS)
    chk("angular momentum = M L c            J0_CGS = MSUN_G*L0_CM*C_CGS",
        J0_CGS, MSUN_G * L0_CM * C_CGS, EPS)
    chk("velocity unit is c                  V0_KMS*1e5 = C_CGS",
        V0_KMS * 1.0e5, C_CGS, EPS)
    chk("length/time == c                    L0_CM/T0_S = C_CGS",
        L0_CM / T0_S, C_CGS, EPS)
    chk("T0 two ways     L0_CM/C_CGS == GMSUN_CGS/C_CGS^3",
        T0_S, GMSUN_CGS / C_CGS**3, 1e-15,
        "(existing T0_S kept as-is; the two forms agree to <1 ulp)")
    chk("us / ms / s ladder                  T0_US = T0_MS*1e3",
        T0_US, T0_MS * 1.0e3, EPS)
    chk("MeV energy face                     E0_MEV*MEV_ERG = E0_ERG",
        E0_MEV * MEV_ERG, E0_ERG, EPS)
    chk("MeV/fm^3 face of pressure    P0_MEVFM3*MEV_ERG/FM_CM^3 = P0_CGS",
        P0_MEVFM3 * MEV_ERG / FM_CM**3, P0_CGS, EPS)
    chk("n_B * m_n == rho c^2 (rest-mass conv.)  NB0_FM3*MN_MEV = P0_MEVFM3",
        NB0_FM3 * MN_MEV, P0_MEVFM3, EPS)
    chk("strain scales as 1/D          strain_at(1,mpc=1)*1e3 = strain_at(1,kpc=1)",
        strain_at(1.0, mpc=1.0) * 1.0e3, strain_at(1.0, kpc=1.0), EPS)

    if verbose:
        print()
        print("=" * 72)
        print("(3) INDEPENDENT ANCHORS -- values NOT derived from this block")
        print("=" * 72)
    # Standard textbook geometrised-unit conversions (e.g. MTW/Wald tables).
    chk("literature: 1 Msun = 1.4766250 km", L0_KM, 1.4766250, 1e-7)
    chk("literature: 1 Msun = 4.9254909 us", T0_US, 4.9254909, 1e-7)
    chk("literature: c = 299792.458 km/s", V0_KMS, 299792.458, 0.0)
    chk("literature: 1 Msun c^2 = 1.7871e54 erg", E0_ERG, 1.7871e54, 1e-4)
    chk("literature: 1 Msun = 1.98841e33 g", MSUN_G, 1.98841e33, 1e-5)
    chk("literature: f_kHz = 203.025 * f_code (radial_modes.py:112)",
        F0_KHZ, 203.025, 1e-5)
    # Mirrored from the C++ that produced the data, not re-derived here.
    chk("src/main.cpp:114 MEV_PER_CODE_MASS = 1.1154161351872925e60",
        E0_MEV, 1.1154161351872925e60, 1e-12,
        "(matches analysis/baryons.py:159)")
    chk("analysis/baryons.py:157 RHO_TO_MEV form", P0_MEVFM3,
        RHO_U_CGS * C_CGS**2 / (1.602176634e-6 * 1.0e39), 0.0,
        "(bit-identical, so baryons.py is unaffected)")
    # Physics anchor: nuclear saturation n0 ~ 0.16 fm^-3 must land near the
    # RHO_NUC_CGS readability convention (which is only good to ~10%).
    chk("n_B(RHO_NUC_CGS) ~ 0.16 fm^-3 (saturation)",
        nb_to_fm3(rho_from_cgs(RHO_NUC_CGS)), 0.16, 0.05,
        "(RHO_NUC_CGS is a CONVENTION, hence the loose 5% tolerance)")
    # 1.4 Msun of neutrons, quoted in main.cpp:113.
    chk("1.4 Msun of nucleons = 1.66203e57 baryons",
        1.4 * E0_MEV / MN_MEV, 1.66203e57, 1e-5)

    if verbose:
        print()
        print("=" * 72)
        print("(4) CONTROLS -- deliberately wrong conversions MUST be rejected")
        print("=" * 72)
    chk_differs("time multiplier is not the length multiplier (T0_MS vs L0_KM)",
                T0_MS, L0_KM, 1e-3)
    chk_differs("cycles/s is not rad/s (f_to_hz vs omega_to_hz)",
                f_to_hz(1.0), omega_to_hz(1.0), 1e-3,
                "expected ratio 2*pi = 6.2832")
    chk("...and the ratio IS exactly 2 pi",
        f_to_hz(1.0) / omega_to_hz(1.0), 2.0 * np.pi, EPS)
    chk_differs("truncated 6.1758e17 (tools/explain_run.py:444) != RHO_U_CGS",
                6.1758e17, RHO_U_CGS, 1e-6,
                "-> explain_run.py's g/cc numbers are low by this fraction")
    chk_differs("rho_nuc is not rho_cgs (rho_to_nuc vs rho_to_cgs)",
                rho_to_nuc(1.0), rho_to_cgs(1.0), 1e-3)
    chk_differs("MeV/fm^3 is not dyn/cm^2 (p_to_mev_fm3 vs p_to_cgs)",
                p_to_mev_fm3(1.0), p_to_cgs(1.0), 1e-3)
    # The formatter must refuse rather than guess.
    for bad_kind, bad_unit in (("mass_density", None), ("density", "furlongs")):
        try:
            fmt_code_phys(1.0, bad_kind, unit=bad_unit)
        except ValueError as exc:
            rec = f"PASS  [control] fmt_code_phys refuses ({bad_kind}, {bad_unit}): {exc}"
            passes.append(rec)
        else:
            rec = (f"FAIL  [control] fmt_code_phys ACCEPTED a bad "
                   f"({bad_kind}, {bad_unit}) instead of raising")
            fails.append(rec)
        if verbose:
            print(rec)
    try:
        strain_at(1.0)                    # no distance given
    except ValueError as exc:
        rec = f"PASS  [control] strain_at refuses a missing distance: {exc}"
        passes.append(rec)
    else:
        rec = "FAIL  [control] strain_at ACCEPTED a missing distance"
        fails.append(rec)
    if verbose:
        print(rec)

    if verbose:
        print()
        print("=" * 72)
        print("WORKED EXAMPLES (docs/method_xcfc.tex quotes these)")
        print("=" * 72)
        print("  rho_c   " + fmt_code_phys(1.61e-3, "density")
              + "  = " + f"{float(rho_to_nuc(1.61e-3)):.3g} rho_nuc")
        print("  t       " + fmt_code_phys(407.6, "time"))
        print("  R       " + fmt_code_phys(8.13, "length"))
        print("  f       " + fmt_code_phys(1.0e-2, "frequency"))
        print("  P       " + fmt_code_phys(1.0e-4, "pressure", unit="MeV/fm^3"))
        print("  n_B     " + fmt_code_phys(1.61e-3, "number_density"))
        print("  h(1Mpc) r*h = 1 code -> h = "
              f"{float(strain_at(1.0, mpc=1.0)):.5g}")
        print()
        print(f"SUMMARY: {len(passes)} passed, {len(fails)} FAILED")
        if fails:
            print("FAILURES:")
            for f_ in fails:
                print("  " + f_.splitlines()[0])
    return fails


if __name__ == "__main__":
    import sys as _sys
    _fails = _selftest_units(verbose=True)
    _sys.exit(1 if _fails else 0)
