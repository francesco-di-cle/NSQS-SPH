#!/usr/bin/env python3
"""explain_run.py -- turn an XCFC run directory into a human-readable report.

    python tools/explain_run.py runs/MYRUN
    python tools/explain_run.py runs/MYRUN --out report.md

Reads the science receipt (<TAG>.json), run_info.json, thermodynamics.json
and diag.csv, and writes plain-language bullets: what physics was on, what
happened, and how well the conserved quantities closed. Every sentence is
backed by a named receipt key; a missing key prints "not recorded", never a
guess. Newtonian runs are out of scope (their receipts are a different
schema); the tool says so rather than misreading them.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import re
import sys

T0_MS = 4.9254909e-3   # ms per code time unit (G = c = Msun = 1)


def _load(path):
    try:
        with open(path, "r", encoding="utf-8") as f:
            s = f.read()
    except OSError:
        return None
    try:
        return json.loads(s)
    except ValueError:
        # Receipts written 2026-08-12 embed the raw Windows path in
        # combustion_ignition_csv (invalid \ escapes); fixed in the driver
        # since, but those two validation receipts remain readable this way.
        def _fix(m):
            return m.group(1) + m.group(2).replace("\\", "/") + m.group(3)
        s = re.sub(r'("combustion_ignition_csv"\s*:\s*")([^"]*)(")', _fix, s)
        try:
            return json.loads(s)
        except ValueError:
            return None


def _cap(s):
    return s[0].upper() + s[1:] if s else s


def _fmt_pct(x, digits=2):
    return f"{100.0 * abs(x):.{digits}g}%"


def _tier(x, good=0.01, ok=0.03):
    """Qualify a relative drift against the project's ~1% science tier."""
    a = abs(x)
    if a <= good:
        return "within the 1% science tier"
    if a <= ok:
        return "ABOVE the 1% science tier (quote this beside any claim)"
    return "WELL ABOVE the 1% science tier (treat dependent claims as unreliable)"


def find_receipt(rundir):
    info = _load(os.path.join(rundir, "run_info.json")) or {}
    name = info.get("science_receipt")
    if isinstance(name, str) and os.path.exists(os.path.join(rundir, name)):
        return _load(os.path.join(rundir, name)), info
    # fall back: the one JSON whose stem matches the directory tag
    cands = [p for p in glob.glob(os.path.join(rundir, "*.json"))
             if os.path.basename(p) not in ("run_info.json",
                                            "thermodynamics.json")]
    if len(cands) == 1:
        return _load(cands[0]), info
    for p in cands:
        if os.path.splitext(os.path.basename(p))[0].lower() == \
                os.path.basename(os.path.normpath(rundir)).lower():
            return _load(p), info
    return None, info


def diag_series(rundir, cols):
    p = os.path.join(rundir, "diag.csv")
    out = {c: [] for c in cols}
    try:
        with open(p, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                for c in cols:
                    v = row.get(c)
                    if v not in (None, "", "nan"):
                        try:
                            out[c].append(float(v))
                        except ValueError:
                            pass
    except OSError:
        return None
    return out


def _diagnose_stop(stop, g, blew_up):
    """Plain-language diagnosis + concrete next steps for a stopped run.

    Returns a list of markdown lines, or [] when the stop needs no section
    (normal completion). Every diagnosis states what the guard/instrument
    MEANS and what to change; an unknown token degrades to naming itself
    rather than guessing. Data-rich cases compute their numbers from the
    receipt instead of restating generalities."""
    L = []
    if stop in (None, "t_end") and not blew_up:
        return L
    add = L.append
    add("## Why this run stopped")
    if stop == "collapse_imminent":
        add("- The COLLAPSE DETECTOR tripped (minimum lapse below the "
            "trigger). This is an instrument reading, not a failure: the run "
            "reached runaway contraction, the expected physical endpoint "
            "when the remnant's baryon mass exceeds what its EOS can hold. "
            "Nothing to fix; frames/steps past the trip are non-physics.")
        return L
    if stop == "binary_raw_fixed_point_target_invalid":
        sep = g("binary_sep")
        vfac = g("binary_vfac")
        mA, mB = g("star_A_M"), g("star_B_M")
        add("- The BINARY INITIAL-DATA fixed point diverged: iterating "
            "metric <-> matter sources at the prescribed orbit, some "
            "particle's velocity target crossed the causality/W cap or its "
            "density fell under the atmosphere floor before the iteration "
            "converged. No evolution ever started.")
        if None not in (sep, vfac, mA, mB) and sep:
            vc = math.sqrt((mA + mB) / sep)
            add(f"    - this orbit: sep = {sep:.4g} (code)"
                + (" [AUTO-DERIVED from 1.3x the stellar radii]"
                   if g("binary_sep_derived") else "")
                + f", vfac = {vfac}, Newtonian circular speed ~ {vc:.3f} c, "
                  f"launch target ~ {vfac * vc:.3f} c.")
        # Mixed pairs carry star_A_eos/star_B_eos; a same-EOS pair carries
        # one cold_eos for both stars.
        a_eos, b_eos = str(g("star_A_eos", "")), str(g("star_B_eos", ""))
        if not a_eos and not b_eos:
            a_eos = b_eos = str(g("cold_eos", ""))
        if a_eos.startswith("pp") and b_eos.startswith("pp"):
            conv = str(g("binary_launch_velocity_convention", ""))
            if "Eulerian" not in conv:
                add("    - CAUSE (and fix): this run used the LEGACY "
                    "constant-w launch convention, whose fixed point "
                    "diverges for a pure piecewise-polytrope pair on any "
                    "sep/vfac. Binaries built on/after 2026-08-12 use the "
                    "causal Eulerian launch for every pair and this "
                    "configuration converges — rebuild "
                    "(build_xcfc.ps1) and relaunch the same command. "
                    "OPEN_PROBLEMS.md 'NS-NS binary ID' has the forensics.")
            else:
                add("    - this run already used the Eulerian launch, so "
                    "the known pp-pp legacy-convention divergence is NOT "
                    "the cause: treat as a genuine launch-window violation "
                    "(see the solutions below) and report if the numbers "
                    "look sane.")
        else:
            add("    - SOLUTIONS, in order: launch wider (explicit `--sep`, "
                "the validated arms use 18.5 for ~7-code-radius stars); "
                "lower `--bin-vfac` (validated 0.6; 'circular fraction' "
                "guidance was measured at sep 18.5); check the stars with "
                "`--inspect-star` and an id-only `--tmax 0` run "
                "(configs/id_check.cfg).")
        return L
    if stop == "binary_rho_core_20pct":
        add("- An EQUILIBRIUM-HOLD GUARD stopped the run: a star's central "
            "density left the +/-20% band. Two usual causes: (a) the "
            "imported stars 'breathe' because the equilibrium import is off "
            "-- launch with `--bin-eq-rescale` (in configs/merger.cfg); "
            "(b) the stars reached contact with the hold guards still armed "
            "-- a run MEANT to merge needs `--bin-merger`, which swaps in "
            "the merger guard policy. The full production envelope is "
            "`configs/merger.cfg` (or merger_legacy_av.cfg for pairs the "
            "enhanced AV refuses).")
        return L
    if stop == "binary_rho_core_catastrophe":
        add("- The MERGER-GUARD density band (0.01x .. 10x) was violated -- "
            "with merger guards armed this is a genuine numerical blowup, "
            "not a policy stop. Check the receipt's recovery counters, and "
            "try a smaller `--courant`; if it persists at small dt, the "
            "configuration is outside certified territory: report it.")
        return L
    if stop == "combustion_front_step_failed":
        add(f"- The BURNING FRONT could not fit its events into the substep "
            f"budget (needed ~{g('combustion_recommended_substeps_max')} "
            f"pieces/step, budget "
            f"{g('combustion_event_substep_budget', 256)}). Pieces already "
            f"committed ARE consistently in the ledger, snapshot and "
            f"ignition CSV. Raise `--burn-max-substeps` or lower "
            f"`--courant`.")
        return L
    if stop == "combustion_radiation_ledger_mismatch":
        add("- The radiating burn's applied canonical decrements disagreed "
            "with the module's own ledger booking. This is an internal "
            "booking bug by definition -- do not trust the run; report it "
            "with the receipt.")
        return L
    if isinstance(stop, str) and stop.startswith("combustion_"):
        add(f"- Combustion admission/consistency stop `{stop}`: the burning "
            f"envelope is strict (synchronized KDK, AV off, mandatory "
            f"ignition floor and pressure-jump cap...). The full "
            f"refusal-to-fix table is docs/EXAMPLES_XCFC.md Example 3f.")
        return L
    if isinstance(stop, str) and "open_failed" in stop:
        add(f"- An OUTPUT file could not be opened (`{stop}`): usually the "
            f"--outdir does not exist (the driver does not create it) or a "
            f"previous run's outputs are still there (outputs refuse to "
            f"overwrite). Create/empty the directory and relaunch.")
        return L
    add(f"- The run stopped with `{stop}`"
        + (" and blew_up=true." if blew_up else ".")
        + " Every stop in this code is fail-closed and named at its source: "
          "`grep -rn \"" + str(stop) + "\" src/` shows the guard and its "
          "comment, and docs/EXAMPLES_XCFC.md / docs/MANUAL_MERGER.md list "
          "the envelopes that avoid it. If it looks like an instrument "
          "misfire rather than physics, report it with the receipt.")
    return L


def explain(rundir):
    r, info = find_receipt(rundir)
    L = []
    add = L.append
    tag = os.path.basename(os.path.normpath(rundir))

    if not info and r is None:
        return [f"# {tag}", "",
                "No run_info.json or science receipt found here. If this is "
                "a Newtonian run (sph_newtonian.exe), its receipts use a different "
                "schema this tool does not translate."]
    if info.get("route") != "xcfc" and not info.get("relativistic"):
        return [f"# {tag}", "",
                "This does not look like a relativistic XCFC run "
                "(run_info.route != 'xcfc'); Newtonian receipts are out of "
                "scope for this tool."]

    g = (lambda k, d=None: r.get(k, d)) if r else (lambda k, d=None: d)
    add(f"# {tag} — human-readable run report")
    add("")
    diag = _diagnose_stop(g("stop_reason"), g, bool(g("blew_up")))
    if diag:
        L.extend(diag)
        add("")

    # ---------------- identity ----------------
    add("## What was run")
    mode = g("mode") or info.get("mode")
    if mode:
        add(f"- Run class: **{mode}** on the relativistic XCFC route "
            f"(conformally flat metric, G = c = Msun = 1).")
    a_eos, b_eos = g("star_A_eos"), g("star_B_eos")

    def star_short(which, eos):
        """Human name: 'the quark star (1.35 Msun)' — never 'star A'."""
        fam = eos.split(":", 1)[0] if isinstance(eos, str) else None
        base = {"strange": "quark star", "pp": "neutron star",
                "poly": "polytropic star"}.get(fam, "star")
        m = g(f"star_{which}_M")
        if fam and a_eos and b_eos and \
                a_eos.split(":")[0] == b_eos.split(":")[0]:
            base += " 1" if which == "A" else " 2"    # same material twice
        return (f"the {base} ({m:.3g} Msun)"
                if isinstance(m, (int, float)) else f"the {base}")

    if a_eos or b_eos:
        def eosname(s):
            if not isinstance(s, str):
                return "not recorded"
            fam = s.split(":", 1)[0]
            det = s.split(":", 1)[1] if ":" in s else ""
            if fam == "strange":
                return f"self-bound strange quark matter ({det})"
            if fam == "pp":
                return f"nuclear matter, piecewise polytrope preset {det}"
            if fam == "poly":
                return "polytrope"
            return s
        add(f"- {_cap(star_short('A', a_eos))}: "
            f"{eosname(a_eos)} — built first, spec tag 0.")
        if g("star_A_strange_B14_MeV") is not None:
            add(f"    - quark EOS parameters: B^(1/4) = "
                f"{g('star_A_strange_B14_MeV')} MeV, a4 = "
                f"{g('star_A_strange_a4')}, m_s = "
                f"{g('star_A_strange_ms_MeV')} MeV, pairing gap = "
                f"{g('star_A_strange_gap_MeV')} MeV.")
        add(f"- {_cap(star_short('B', b_eos))}: "
            f"{eosname(b_eos)} — built second, spec tag 1.")
        if g("binary_mixed_eos"):
            add("- This is a MIXED pair (two different equations of state; "
                "per-particle species dispatch, one shared metric solve).")
    if g("binary_sep") is not None:
        vfac = g("binary_vfac")
        add(f"- Orbit: launched at separation {g('binary_sep'):.4g} "
            f"(code units) with tangential speed {vfac} x the Newtonian "
            f"circular value.")
        if isinstance(vfac, (int, float)) and vfac < 0.95:
            add(f"    - that is a deliberately SUB-circular (eccentric "
                f"capture) launch: with gravitational-radiation reaction "
                f"off, a circular binary would never merge. Do not describe "
                f"this run as a quasi-circular inspiral.")
    if g("grid_n") is not None:
        add(f"- Metric grid: {g('grid_n')}^3 cells, box half-width "
            f"{g('grid_L')} code units.")
    if g("N_total") is not None:
        add(f"- Particles: {g('N_realized_A')} + {g('N_realized_B')} = "
            f"{g('N_total')}.")
    cf = g("config_file")
    if cf:
        add(f"- Physics defaults came from config `{cf}` "
            f"(content hash {g('config_file_fnv1a64')}).")
    add("")

    # ---------------- physics switches ----------------
    add("## Physics that was ON (and how)")
    if g("binary_eq_rescale_selected"):
        f0 = g("binary_eq_rescale_negative_pressure_M0_frac_A_initial")
        f1 = g("binary_eq_rescale_negative_pressure_M0_frac_A_final")
        it = g("binary_eq_rescale_iterations")
        add(f"- Equilibrium import (quasi-equilibrium conformal rescale) was "
            f"ON: each star was contracted to its own isolated equilibrium "
            f"density in the common metric ({it} iterations)."
            + (f" {_cap(star_short('A', a_eos))}'s mass fraction "
               f"on the negative-pressure "
               f"(cohesive self-bound) branch — the under-density/"
               f"breathing diagnostic — went from {_fmt_pct(f0)} to "
               f"{_fmt_pct(f1)}."
               if None not in (f0, f1) else ""))
    elif g("binary_eq_rescale_selected") is False:
        add("- Equilibrium import was OFF: the stars start ~15% under-dense "
            "and 'breathe' (legacy behavior, control arms only).")
    if g("hold_bin_av"):
        bal = g("hold_av_balsara")
        td = g("hold_av_time_dependent_alpha")
        if td:
            lo, hi = g("hold_av_alpha_min"), g("hold_av_alpha_max")
            rng = (f" in [{lo}, {hi}]" if None not in (lo, hi) else "")
            add(f"- Artificial viscosity: Morris-Monaghan TIME-DEPENDENT "
                f"per-particle alpha{rng} — viscosity rises only "
                f"where compression is detected and decays afterwards.")
        else:
            add(f"- Artificial viscosity: constant Monaghan coefficients "
                f"alpha = {g('hold_av_alpha')}, beta = {g('hold_av_beta')}.")
        add(f"- Balsara shear limiter (suppresses viscosity in pure shear, "
            f"e.g. orbital motion, keeps it in shocks): "
            f"{'ON' if bal else 'OFF'}.")
        # hold_av_scheme (2026-08-15) names the operator in one token, which
        # is what makes two A/B arms diffable; older receipts lack it and are
        # already described by the two lines above.
        scheme = g("hold_av_scheme")
        if scheme is not None:
            add(f"    - operator actually applied: `{scheme}` "
                f"(`hold_av_scheme`).")
        # This route_class value is no longer emitted; it identifies an
        # ARCHIVED receipt from the window when the two enhanced-AV switches
        # were admitted separately. Describe that run's vintage rather than
        # implying the restriction still exists -- current binaries admit both
        # switches on every pair class.
        route_class = g("hold_av_balsara_route_class")
        if route_class == \
                "non_cohesive_pair_balsara_admissible_td_alpha_refused":
            add("    - ARCHIVED receipt: on the binary that produced it, the "
                "Morris-Monaghan time-dependent alpha was UNAVAILABLE for a "
                "pair with no self-bound star, so its absence was not a "
                "choice the run declined (`hold_av_balsara_route_class`). "
                "Current binaries admit both enhanced-AV switches on every "
                "pair class; for a deliberate constant-AV control arm use "
                "`configs/merger_legacy_av.cfg`.")
    elif g("hold_bin_av") is False:
        add("- Artificial viscosity was OFF (no shock capture).")
    gth = g("star_A_Gamma_th")
    if gth is not None:
        add(f"- Temperature: the run is NOT isothermal — shocks deposit heat "
            f"through a Gamma-law thermal component on top of the cold EOS "
            f"(Gamma_th = {gth} for star A"
            + (f", {g('star_B_Gamma_th')} for star B" if
               g("star_B_Gamma_th") is not None else "") + "). "
            "This is a heating model, not a calibrated physical temperature.")
    cond = g("hold_cond_alpha")
    if cond is not None:
        add(f"- Artificial (numerical) thermal conductivity: "
            f"{'OFF' if cond == 0 else f'ON (alpha_u = {cond})'}.")
    gwe = g("gw_extraction_model", "not recorded")
    gwr = g("gw_reaction_model", "not recorded")
    bt25_applied_here = g("hold_rr_bt_applied_steps")
    if bt25_applied_here is None and \
            g("hold_rr_bt_no_impulse_rows") is not None:
        bt25_applied_here = 0
    bt25_rest_here = (g("gw_reaction_bt25_rest_source_schema") is not None or
                      "fixed_baryon_rest_masses" in str(
                          g("gw_reaction_bt25_source", "")))
    # --gw-reaction-fade receipts (2026-08-18).  Everything keyed on these is
    # strictly key-gated: a receipt without the hold_rr_bt_fade_* keys must
    # produce byte-identical output to the pre-fade tool.
    fade_enabled_here = bool(g("hold_rr_bt_fade_enabled"))
    fade_intervals_here = g("hold_rr_bt_fade_intervals")
    # Fade intervals exist only after activation, so "zero committed impulses
    # + fade intervals" is a faded reaction, NOT a never-qualified warm-up.
    fade_no_impulse_here = (
        fade_enabled_here and bt25_applied_here == 0 and
        isinstance(fade_intervals_here, (int, float)) and
        fade_intervals_here > 0)
    add(f"- Gravitational-wave extraction / reaction: {gwe} / {gwr}."
        + (" No orbital decay by radiation is modelled."
           if gwr == "off" else "")
        + (" The reaction operator was SELECTED but committed no impulse; "
           "it supplied no J/E sink in this run."
           if gwr == "bt25" and bt25_rest_here and bt25_applied_here == 0
           and not fade_no_impulse_here
           else "")
        + (" The reaction reached activation but FADED (evidence-class "
           "refusal: force cut to exact zero, applied ledger frozen) "
           "without committing an impulse; the run continued by design — "
           "see the fade details under Conservation."
           if fade_no_impulse_here else "")
        + (" A reaction model is APPLYING a deliberate J/E sink."
           if gwr not in ("off", "not recorded") and not fade_no_impulse_here
           and not
           (gwr == "bt25" and bt25_rest_here and bt25_applied_here == 0)
           else ""))
    if g("combustion_selected"):
        # The missing certificate travels WITH the burning statement, so a
        # reader cannot quote this run's ADM drift as an endpoint verdict.
        if not g("M_adm_endpoint_replay_selected"):
            add("- BURNING RUN: there is NO source-closed endpoint ADM pair — "
                "combustion refuses `--endpoint-adm-replay` (the conversion "
                "event was never taught to the replay). Every ADM number "
                "below is a falloff/stage diagnostic on a KDK half-state, not "
                "an accepted-endpoint constraint replay; quote it as such.")
        if g("combustion_av_event_time_split"):
            add(f"- Artificial viscosity is COMPOSED with burning through the "
                f"event-time entropy split (`--combustion-av-split`, "
                f"experimental 2026-08-20): "
                f"{g('combustion_av_split_rebased_particles', 'not recorded')} "
                f"particle(s) re-based across "
                f"{g('combustion_av_split_events', 'not recorded')} event(s), "
                f"largest product/reactant thermal-coordinate ratio "
                f"{g('combustion_av_split_sigma_ratio_max', 'not recorded')} "
                f"(> 1 is the binding release appearing as heat, by design).")
        law = g("combustion_speed_law", "not recorded")
        v = g("combustion_constant_local_speed")
        add("- BURNING (species conversion) was ON: "
            f"{g('combustion_reaction', 'reaction not recorded')}, product "
            f"EOS {g('combustion_product_eos', 'not recorded')}.")
        if law == "sound_speed_fraction_proxy":
            add(f"    - front speed law: sound-speed-fraction PROXY, "
                f"v = {g('combustion_sound_speed_fraction')} x c_s x "
                f"(rho/{g('combustion_sound_speed_rho_reference_code')})^"
                f"{g('combustion_sound_speed_rho_power')}, capped at "
                f"{g('combustion_sound_speed_cap')} (a reproducible state "
                f"law, NOT a weak-interaction calculation).")
        else:
            add(f"    - front speed law: {law}"
                + (f", v = {v} c (in the unburned local fluid rest frame)"
                   if v is not None else "") + ".")
        rmin = g("combustion_rho_ignition_min")
        if rmin is not None:
            add(f"    - ignition floor: rho >= {rmin:.4g} code units "
                f"(~{rmin * 6.1758e17:.3g} g/cc) — the neutron-drip "
                f"stand-in; below it the crust Coulomb barrier is assumed "
                f"to block strangelet absorption.")
        sub_max = g("combustion_event_substeps_taken_max")
        add(f"    - front CFL cap {g('combustion_front_cfl', '?')}; the "
            f"front auto-substeps in time when the CFL or the one-event-"
            f"per-edge rule demands it"
            + (f" (max {sub_max} sub-piece(s)/step this run, budget "
               f"{g('combustion_event_substep_budget', '?')})."
               if sub_max is not None else "."))
        add(f"    - admissibility: cold-isobar exothermic required = "
            f"{g('combustion_require_cold_isobar_exothermic')}; a "
            f"conversion never changes a particle's baryon weight "
            f"(bit-checked).")
        att = g("combustion_events_attempted")
        acc = g("combustion_events_hydro_committed",
                g("combustion_events_accepted"))
        if att is not None:
            if acc:
                cm = g("combustion_converted_baryon_mass", 0.0)
                t0b = g("combustion_first_ignition_t")
                t1b = g("combustion_last_ignition_t")
                add(f"    - outcome: {acc} conversion event(s) committed "
                    f"of {att} attempted ({g('combustion_events_rejected', 0)}"
                    f" rejected — rejections are fail-closed per-particle "
                    f"refusals, mostly sub-surface-density fuel at the "
                    f"interface, retried each step); converted baryon mass "
                    f"{cm:.4g} Msun.")
                if None not in (t0b, t1b):
                    add(f"    - ignition window: t = {t0b:.4g} to {t1b:.4g} "
                        f"code units ({t0b * T0_MS:.3f} to "
                        f"{t1b * T0_MS:.3f} ms).")
                th = g("combustion_actual_hybrid_thermal_gain")
                aff = g("combustion_cold_affinity_available")
                if None not in (th, aff):
                    add(f"    - energy release: {aff:.4g} Msun c^2 of cold-"
                        f"isobar binding became available; {th:.4g} was "
                        f"realized as retained product heat.")
            else:
                add(f"    - outcome: NO conversion events ({att} attempted, "
                    f"{g('combustion_events_rejected', 0)} rejected) — the "
                    f"front never ignited in this run.")
        elif att == 0 or att is None:
            add("    - outcome: no conversion events recorded (stars may "
                "never have reached contact in this window).")
        # -- conservation of the burning transaction itself
        ec = g("combustion_event_energy_closure")
        if ec is not None:
            worst = max(abs(g(k, 0.0)) for k in (
                "combustion_event_energy_closure",
                "combustion_event_px_closure",
                "combustion_event_py_closure",
                "combustion_event_pz_closure",
                "combustion_event_jx_closure",
                "combustion_event_jy_closure",
                "combustion_event_jz_closure"))
            add(f"    - event ledger closure (matter + radiation, E/P/J): "
                f"worst component {worst:.3g}"
                + (" — EXACT." if worst == 0.0 else
                   " (should be identically 0: investigate)."))
        m0c = g("combustion_total_M0_change")
        if m0c is not None:
            add(f"    - total baryon mass change across all events: {m0c:.3g}"
                + (" — bit-exact zero." if m0c == 0.0 else
                   " (MUST be 0: baryon violation)."))
        ubi = g("combustion_unconverted_canonical_bit_identity")
        abi = g("combustion_adiabatic_event_canonical_bit_identity")
        if ubi is not None or abi is not None:
            guards = []
            if abi is not None:
                guards.append(f"adiabatic whole-state bit identity "
                              f"{'PASS' if abi else 'FAIL'}")
            if ubi is not None:
                guards.append(f"unconverted-particle bit identity "
                              f"{'PASS' if ubi else 'FAIL'}")
            add("    - canonical-state guards: " + "; ".join(guards) + ".")
        # -- prompt radiation = the gravitational-mass-loss leg
        if g("combustion_prompt_radiation_enabled") or \
                g("combustion_prompt_radiation_active"):
            frac = g("combustion_radiated_binding_fraction")
            com = g("combustion_prompt_radiated_comoving")
            dm = g("combustion_matter_delta_canonical_energy")
            add(f"    - prompt radiation: ON, fraction {frac} of the cold-"
                f"isobar affinity emitted isotropically in the product "
                f"frame (a t=0 stand-in for neutrino transport).")
            if None not in (com, dm) and com:
                add(f"    - gravitational-mass loss: comoving emission "
                    f"{com:.4g} Msun c^2 became a canonical (at-infinity) "
                    f"matter-energy decrease of {abs(dm):.4g} — the ratio "
                    f"{abs(dm) / com:.2f} is the lapse redshift of the "
                    f"emission region; the exact opposite is booked as "
                    f"radiation, so matter + radiation still closes.")
        else:
            add("    - released binding energy is fully RETAINED as product "
                "heat (adiabatic map, no radiation leg): conversion alone "
                "does NOT reduce the gravitational mass.")
        # -- delivered front speed: the per-run certification instrument.
        # Computed AUTOMATICALLY (and stored as burnfront_verdict.json) when
        # the run has ignition events but no verdict yet, so reading a
        # burning run is one command; a failure degrades to the manual hint.
        csv_ok = g("combustion_ignition_csv_ok")
        vpath = os.path.join(rundir, "burnfront_verdict.json")
        verdict = _load(vpath)
        if verdict is None and acc and csv_ok:
            csv_path = os.path.join(rundir, "burn_ignitions.csv")
            if os.path.exists(csv_path):
                try:
                    sys.path.insert(0, os.path.dirname(
                        os.path.abspath(__file__)))
                    import xcfc_burnfront
                    verdict = xcfc_burnfront.analyze(csv_path, r)
                    with open(vpath, "w", encoding="utf-8") as f:
                        json.dump(verdict, f, indent=2)
                    print(f"[explain_run] computed and stored {vpath}",
                          file=sys.stderr)
                except Exception as exc:  # degrade, never block the report
                    print(f"[explain_run] burnfront verdict failed: {exc}",
                          file=sys.stderr)
                    verdict = None
        if isinstance(verdict, dict) and \
                verdict.get("delivered_coordinate_speed", {}).get("n"):
            dv = verdict["delivered_coordinate_speed"]["median"]
            rr = verdict.get("delivered_over_prescribed_coordinate", {})
            add(f"    - DELIVERED front speed (chain estimator over "
                f"{verdict.get('events')} ignition events): median "
                f"{dv:.3g} c coordinate"
                + (f", delivered/prescribed ratio {rr.get('median'):.3g}"
                   if rr.get("median") is not None else "")
                + ". Quote the prescribed speed ONLY together with this "
                  "ratio; a ratio >> 1 means interface advection, not the "
                  "prescribed flame speed, set the burned mass.")
        elif acc and csv_ok:
            add("    - delivered front speed: not yet measured — run "
                "`python tools/xcfc_burnfront.py <rundir>` on this "
                "directory's burn_ignitions.csv before quoting any front "
                "speed.")
        elif acc and csv_ok is False:
            add("    - WARNING: the per-event ignition CSV failed to write; "
                "the delivered front speed of this run cannot be certified.")
    elif g("binary_mixed_eos"):
        add("- Burning (species conversion) was OFF: particles keep their "
            "birth material. A mixed NS-QS contact without burning is the "
            "frozen-composition approximation.")
    add("")

    # ---------------- outcome ----------------
    add("## What happened")
    t_end = None
    d = diag_series(rundir, ["t", "alpha_min", "u_th_tot",
                             "rho_core_A", "rho_core_B"])
    if d and d["t"]:
        t_end = d["t"][-1]
        add(f"- Evolved to t = {t_end:.1f} code units = "
            f"{t_end * T0_MS:.3f} ms ({g('hold_steps', '?')} accepted "
            f"steps). Stop reason: `{g('stop_reason', 'not recorded')}`.")
    s0, s1 = g("binary_sep_t0"), g("binary_sep_end")
    if None not in (s0, s1):
        ra, rb = g("star_A_Rbar"), g("star_B_Rbar")
        contact = (ra + rb) if None not in (ra, rb) else None
        add(f"- Separation went {s0:.3g} -> {s1:.3g} code units: "
            + ("the stars MERGED (final separation well inside contact)."
               if contact is not None and s1 < 0.8 * contact else
               ("separation shrank substantially but the window may end "
                "before contact — check the movie." if s1 < 0.5 * s0 else
                "the stars did NOT merge in this window.")))
        vfac = g("binary_vfac")
        if s1 > 1.05 * s0 and isinstance(vfac, (int, float)) and vfac > 0:
            # An outward-bound launch is ordinary orbital mechanics, not a
            # numerical anomaly: tangential speed above circular makes the
            # launch point the PERIHELION. Invert Kepler on the excursion to
            # estimate how super-circular the launch was and what vfac this
            # pair actually wants. (Exact at apoapsis; a lower bound if the
            # window ended while still climbing.)
            q = s1 / s0
            vr = math.sqrt(2.0 * q / (1.0 + q))   # v/v_circ at launch
            add(f"    - the separation GREW: the launch was SUPER-CIRCULAR "
                f"(tangential speed >= circular for this pair), so t=0 was "
                f"the perihelion and the pair climbed toward apoapsis. From "
                f"the excursion, launch speed >= {vr:.3f} x circular, i.e. "
                f"this pair's circular fraction is <= "
                f"{vfac / vr:.3f} (pair-dependent; do not reuse another "
                f"pair's value). To merge, relaunch with --bin-vfac below "
                f"~{0.92 * vfac / vr:.2f}; the validated eccentric capture "
                f"is 0.6.")
    coll = info.get("collapse") if isinstance(info.get("collapse"), dict) \
        else {}
    if coll.get("detected"):
        add(f"- COLLAPSE detector TRIPPED at t = {coll.get('t'):.4g} "
            f"({coll.get('t_ms', 0):.3f} ms): {coll.get('criterion')}. "
            f"This certifies RUNAWAY CONTRACTION — not, by itself, black-"
            f"hole formation (no apparent-horizon finder exists here). "
            f"Nothing after that time is physics.")
    elif coll.get("detector_armed"):
        thr = g("hold_collapse_alpha_threshold", "?")
        if d and d["alpha_min"]:
            amin = min(d["alpha_min"])
            tmin = d["t"][d["alpha_min"].index(amin)]
            add(f"- No collapse: the detector (minimum lapse < {thr}) was "
                f"armed and never tripped. Closest approach: lapse "
                f"{amin:.3f} at t = {tmin:.0f}"
                + (" — a NEAR MISS; a longer window may still collapse."
                   if isinstance(thr, (int, float)) and amin < thr + 0.06
                   else "."))
        else:
            add(f"- No collapse: detector (lapse < {thr}) armed, not "
                f"tripped.")
    rmax0, rmax1 = g("thermo_t0_rho_max"), g("thermo_final_rho_max")
    if None not in (rmax0, rmax1):
        add(f"- Peak density: {rmax1 / rmax0:.2f}x its initial value at the "
            f"end ({rmax1:.3e} vs {rmax0:.3e} code units).")
    if d and d["u_th_tot"]:
        add(f"- Shock heating: total thermal energy reached "
            f"{d['u_th_tot'][-1]:.2e} Msun c^2 by the end.")
    add("")

    # ---------------- conservation ----------------
    add("## Conservation (how well the run's books close)")
    dj = g("hold_dJ_rel_end")
    djm = g("hold_dJ_rel_max_abs")
    # Selection and application are different facts.  In particular, bt25 can
    # spend a whole run warming/qualifying and commit no impulse at all.  Such
    # a run has no physical sink to subtract from the measured J/ADM drift.
    reaction_model = g("gw_reaction_model", "off")
    bt_selected = reaction_model == "bt25" or bool(g("hold_rr_bt"))
    bt_schema = g("gw_reaction_bt25_derivative_evidence_schema")
    bt_rest_schema = g("gw_reaction_bt25_rest_source_schema")
    bt_has_rest_source = bt_rest_schema is not None or \
        "fixed_baryon_rest_masses" in str(g("gw_reaction_bt25_source", ""))

    def first_recorded(*keys):
        for key in keys:
            value = g(key)
            if value is not None:
                return value
        return None

    no_impulse_rows = g("hold_rr_bt_no_impulse_rows")
    bt_applied_steps = g("hold_rr_bt_applied_steps")
    if bt_applied_steps is None and no_impulse_rows is not None:
        bt_applied_steps = 0
    bt_applied = isinstance(bt_applied_steps, (int, float)) and \
        bt_applied_steps > 0
    rr_selected = (reaction_model not in ("off", "not recorded")
                   or bool(g("hold_rr")) or bt_selected)
    # A rest-source bt25 receipt has an unambiguous applied-step witness.
    # Keep the old selection-based behavior for legacy receipts that predate
    # it, because their activity vocabulary is less complete.
    rr_active = rr_selected
    if bt_selected and bt_has_rest_source and \
            bt_applied_steps is not None:
        rr_active = bt_applied
    if dj is not None:
        line = (f"- Angular momentum J: changed {_fmt_pct(dj)} by the end "
                f"(whole-run worst "
                f"{_fmt_pct(djm) if djm is not None else '?'}).")
        if not rr_active:
            if bt_selected and bt_applied_steps == 0:
                if fade_no_impulse_here:
                    # Key-gated fade wording: this run's reaction activated
                    # and then FADED; "never applied due to warm-up" would
                    # misdescribe it.
                    line += (" `bt25` activated and then FADED (evidence-"
                             "class refusal: zero force, applied ledger "
                             "frozen) without committing an impulse, so "
                             "this run had no physical J sink and all of "
                             f"the change is numerical — {_tier(dj)}.")
                else:
                    line += (" `bt25` was selected but committed ZERO "
                             "reaction impulses, so this run had no "
                             "physical J sink and all of the change is "
                             f"numerical — {_tier(dj)}.")
            else:
                line += (" With GW reaction off there is NO physical J sink, "
                         f"so all of this is numerical — {_tier(dj)}.")
        else:
            rrj = g("hold_rr_dJ_over_J0")
            bal = g("hold_dJ_balance_residual_over_J0")
            line += (f" `{reaction_model}` applied a deliberate sink"
                     + (f" of {_fmt_pct(rrj)} of J0" if rrj is not None
                        else "")
                     + ", so the total change is NOT by itself a numerical "
                       "conservation error.")
            if bal is not None:
                line += (f" The NUMERICAL residual after removing the sink "
                         f"is {_fmt_pct(bal)} — {_tier(bal)}.")
            else:
                line += (" `hold_dJ_balance_residual_over_J0` not recorded, "
                         "so the numerical part is not separable here.")
        add(line)
    # -- full-matter reaction provenance and gates.  The current rest-source
    # schema and the retired rho_Q -> Q5 implementation share some compatibility
    # columns, so branch before interpreting any of them.
    if g("hold_rr_bt"):
        is_schema4 = isinstance(bt_schema, (int, float)) and bt_schema >= 4
        is_rest_source = bt_has_rest_source

        if is_schema4:
            add("- Gravitational radiation reaction: full-matter `bt25` with "
                "bounded joint work/torque closure "
                f"(derivative-evidence schema {int(bt_schema)}):")
            rows = first_recorded("hold_rr_bt_rows",
                                  "hold_rr_bt_no_impulse_rows")
            warm = first_recorded("hold_rr_bt_warmup_rows",
                                  "hold_rr_bt_no_impulse_warmup_rows")
            wait = first_recorded("hold_rr_bt_derivative_wait_rows",
                                  "hold_rr_bt_no_impulse_derivative_wait_rows")
            if rows is not None:
                row_line = f"    - telemetry recorded {rows} rows"
                if warm is not None:
                    row_line += (f"; {warm} were insufficient-history "
                                 "warm-up rows")
                if wait is not None:
                    row_line += (f" and {wait} were evaluable but derivative-"
                                 "unavailable startup rows")
                row_line += "."
                add(row_line)
            telemetry_path = g("hold_rr_bt_telemetry_path")
            if telemetry_path:
                rest_schema_label = (bt_rest_schema if bt_rest_schema is not None
                                     else "not recorded")
                add(f"    - per-row telemetry `{telemetry_path}` identifies "
                    f"`rest_source_schema={rest_schema_label}` and "
                    f"`derivative_evidence_schema={int(bt_schema)}`. Its "
                    "`rest_*`, raw-evidence, qualification and "
                    "`rr_to_pattern_accel_unactivated` columns carry the "
                    "current semantics; the older Q5/Schott-shaped prefix "
                    "columns are compatibility fields, not certificates.")
            if bt_applied_steps is not None:
                applied_witness = ("`hold_rr_bt_applied_steps`" if
                                   g("hold_rr_bt_applied_steps") is not None
                                   else "the `hold_rr_bt_no_impulse_*` branch")
                add(f"    - committed reaction impulses: "
                    f"{int(bt_applied_steps)} ({applied_witness})."
                    + (" No impulse reached the committed matter state; "
                       "passive extraction may still be nonzero, but it is "
                       "not a reaction sink."
                       if not bt_applied else ""))

            add("    - source moments: fixed baryon rest masses about the "
                "instantaneous baryon COM give algebraic Q and Qdot at each "
                "endpoint (`gw_reaction_bt25_source`, "
                "`gw_reaction_bt25_rest_source_schema`). Higher derivatives "
                "are not algebraically exact.")
            q2_degree = g("gw_reaction_bt25_q2_primary_degree")
            q3_degree = g("gw_reaction_bt25_q3_degree")
            passband = g("gw_reaction_bt25_q3_calibrated_passband_omega_times_H")
            envelope = g(
                "gw_reaction_bt25_q3_tested_safety_envelope_omega_times_H")
            add(f"    - derivative closure: a long causal degree-"
                f"{q2_degree if q2_degree is not None else '?'} fit to exact "
                f"Qdot supplies Q2 (= Qdd); a separate short causal degree-"
                f"{q3_degree if q3_degree is not None else '?'} fit supplies "
                "Q3. This is an empirically gated, band-limited "
                "quasi-monochromatic closure"
                + (f" (calibrated omega*H <= {passband:g}"
                   + (f", tested envelope <= {envelope:g}" if envelope is not None
                      else "") + ")" if passband is not None else "")
                + ", not a fifth-derivative construction or a universal Q3 "
                  "error bound (`gw_reaction_bt25_derivative_scope`).")
            if bt_schema >= 5:
                add("    - short-window sampling: the period-only H3 estimate "
                    "is kept separate from a newest-nine-row cadence floor. "
                    "The H3/.8H3/.6H3 and older holdout supports use the "
                    "effective nominal H3; both delivered-span and pre-floor "
                    "gap limits must pass, so widening cannot hide a cadence "
                    "hole (`gw_reaction_bt25_q3_window_selection`, "
                    "`gw_reaction_bt25_q3_gap_policy`).")
            if g("gw_reaction_bt25_exact_Q5_used") is False:
                add("    - no exact Q5 is used or claimed "
                    "(`gw_reaction_bt25_exact_Q5_used=false`).")

            long_points = first_recorded("hold_rr_bt_long_fit_points_last",
                                         "hold_rr_bt_no_impulse_long_fit_points_last")
            long_span = first_recorded("hold_rr_bt_long_span_last",
                                       "hold_rr_bt_no_impulse_long_span_last")
            short_points = first_recorded("hold_rr_bt_q3_fit_points_last",
                                          "hold_rr_bt_no_impulse_q3_fit_points_last")
            short_span = first_recorded("hold_rr_bt_q3_span_last",
                                        "hold_rr_bt_no_impulse_q3_span_last")
            if any(v is not None for v in
                   (long_points, long_span, short_points, short_span)):
                def fit_desc(name, points, span):
                    bits = []
                    if points is not None:
                        bits.append(f"{points} points")
                    if isinstance(span, (int, float)) and math.isfinite(span):
                        bits.append(f"span {span:.4g}")
                    return f"{name} " + (", ".join(bits) if bits else "not recorded")
                add("    - last recorded supports: "
                    + fit_desc("long Q2", long_points, long_span) + "; "
                    + fit_desc("short Q3", short_points, short_span) + ".")

            op_code = first_recorded("hold_rr_bt_operator_code_last",
                                     "hold_rr_bt_no_impulse_operator_code_last")
            if op_code is not None:
                add(f"    - last bounded-operator state: `{op_code}`.")
            qual_rows = first_recorded(
                "hold_rr_bt_startup_qualification_rows",
                "hold_rr_bt_no_impulse_startup_qualification_rows")
            qual_complete = first_recorded(
                "hold_rr_bt_startup_qualification_complete",
                "hold_rr_bt_no_impulse_startup_qualification_complete")
            ever_ready = g("hold_rr_bt_ever_ready")
            evidence_reached = (op_code in {
                "derivative_error_exceeded", "derivative_signal_unresolved",
                "startup_qualifying", "startup_qualification_exceeded",
                "torque_incompatible", "energy_incompatible",
                "joint_budget_incompatible", "force_cap_exceeded", "ready",
                "ready_zero_flux", "action_mismatch", "nonfinite_action"}
                or bool(qual_rows) or bool(qual_complete) or bool(ever_ready)
                or bt_applied)
            raw_q2 = first_recorded("hold_rr_bt_raw_Qdd_disagreement_max",
                                    "hold_rr_bt_no_impulse_raw_Qdd_disagreement_max")
            raw_q3 = first_recorded("hold_rr_bt_raw_Q3_disagreement_max",
                                    "hold_rr_bt_no_impulse_raw_Q3_span_spread_max")
            raw_q3_snr = first_recorded(
                "hold_rr_bt_raw_Q3_snr_last",
                "hold_rr_bt_no_impulse_raw_Q3_span_signal_to_error_last")
            holdout = first_recorded("hold_rr_bt_raw_Q3_holdout_relerr_max",
                                     "hold_rr_bt_no_impulse_raw_Q3_holdout_relerr_max")
            holdout_snr = first_recorded(
                "hold_rr_bt_raw_Q3_holdout_signal_to_error_last",
                "hold_rr_bt_no_impulse_raw_Q3_holdout_signal_to_error_last")
            q2_limit = g("gw_reaction_bt25_max_Qdd_bias_evidence")
            q3_limit = g("gw_reaction_bt25_q3_max_cross_span_spread")
            holdout_limit = g("gw_reaction_bt25_q3_max_holdout_fraction")
            snr_limit = g("gw_reaction_bt25_derivative_min_signal_to_error")
            holdout_snr_limit = g(
                "gw_reaction_bt25_q3_min_holdout_signal_to_error")

            def value_limit(value, limit, direction="max"):
                if not isinstance(value, (int, float)) or not math.isfinite(value):
                    return "not recorded"
                if not isinstance(limit, (int, float)) or not math.isfinite(limit):
                    return f"{value:.3g}"
                sign = "<=" if direction == "max" else ">="
                return f"{value:.3g} (gate {sign} {limit:.3g})"

            if evidence_reached:
                add("    - RAW pre-conditioning evidence (receipt-wide, all-"
                    "row maxima for error measures; last recorded signal "
                    "ratios; NOT a ready-row pass/fail summary): long-Q2 "
                    "leading-"
                    "bias estimate " + value_limit(raw_q2, q2_limit)
                    + "; short-Q3 cross-span spread "
                    + value_limit(raw_q3, q3_limit)
                    + "; Q3 signal/spread "
                    + value_limit(raw_q3_snr, snr_limit, "min") + ".")
                add("    - independent held-out newest-sample prediction: "
                    "Q3 curvature residual "
                    + value_limit(holdout, holdout_limit)
                    + "; signal/error "
                    + value_limit(holdout_snr, holdout_snr_limit, "min")
                    + ". These are empirical rejection screens, not generic "
                      "Q3 error bars (`hold_rr_bt_derivative_error_semantics`).")
                # The refusal contract depends on the fade flag: without it
                # any post-readiness refusal is fatal; with it an EVIDENCE-
                # class refusal coasts at exactly zero force instead (hard
                # failures — transaction, material reconstruction, force cap
                # on a certified signal — still stop the run).  Key-gated so
                # pre-fade receipts keep the original sentence byte-for-byte.
                if fade_enabled_here:
                    refusal_contract = (
                        "with `--gw-reaction-fade` enabled, an evidence-"
                        "class refusal after readiness no longer stops the "
                        "run — the force cuts to exact zero and the rows "
                        "coast as `faded` (hard failures still stop). ")
                else:
                    refusal_contract = ("any refusal after readiness stops "
                                        "the run. ")
                add("    - IMPORTANT: those receipt maxima include refused "
                    "pre-qualification candidates, so an all-row maximum can "
                    "exceed its gate without any ready/applied row being "
                    "accepted out of bounds. Readiness is decided per row and "
                    "fail-closed; " + refusal_contract +
                    "The receipt does not store ready-only extrema. To quote "
                    "them, filter `gw_rr_bt.csv` to `physical_flux_valid=1` "
                    "and compute the extrema from those rows.")
            else:
                add("    - derivative evidence never reached a complete "
                    "decision before the last operator state; zero-initialized "
                    "maxima are NOT evidence of a pass.")

            qual_resets = first_recorded(
                "hold_rr_bt_startup_qualification_resets",
                "hold_rr_bt_no_impulse_startup_qualification_resets")
            qual_consecutive = first_recorded(
                "hold_rr_bt_startup_qualification_consecutive_rows_last",
                "hold_rr_bt_no_impulse_startup_qualification_consecutive_rows_last")
            qual_duration = first_recorded(
                "hold_rr_bt_startup_qualification_duration",
                "hold_rr_bt_no_impulse_startup_qualification_duration")
            qual_required = first_recorded(
                "hold_rr_bt_startup_qualification_required",
                "hold_rr_bt_no_impulse_startup_qualification_required")
            qual_limit = first_recorded(
                "hold_rr_bt_startup_qualification_limit",
                "hold_rr_bt_no_impulse_startup_qualification_limit")

            def recorded_num(value):
                return (f"{value:.4g}" if isinstance(value, (int, float)) and
                        math.isfinite(value) else "not recorded")

            if qual_complete is True:
                add("    - startup qualification: COMPLETE after continuously "
                    f"eligible unactivated candidates for "
                    f"{recorded_num(qual_duration)} time units (required "
                    f"{recorded_num(qual_required)}); resets recorded: "
                    f"{qual_resets if qual_resets is not None else 'not recorded'}. "
                    "Only then could activation and "
                    "the physical ledger begin.")
            elif qual_rows is not None:
                detail = (f"{qual_rows} qualifying rows, last continuous "
                          f"streak {qual_consecutive if qual_consecutive is not None else 'not recorded'}, "
                          f"resets {qual_resets if qual_resets is not None else 'not recorded'}")
                if isinstance(qual_duration, (int, float)) and \
                        isinstance(qual_required, (int, float)):
                    detail += (f", duration {qual_duration:.4g}/"
                               f"{qual_required:.4g} required")
                if isinstance(qual_limit, (int, float)):
                    detail += f", non-resetting deadline {qual_limit:.4g}"
                add("    - startup qualification: INCOMPLETE (" + detail
                    + "). The applied force/ledger stayed disarmed; a derivative "
                      "refusal resets the streak, not the deadline.")
            else:
                add("    - startup qualification state: not recorded.")

            force_ratio = g(
                "hold_rr_bt_unactivated_reaction_to_pattern_accel_max")
            force_cap = g(
                "gw_reaction_bt25_max_unactivated_RMS_canonical_rate_ratio")
            force_evaluated = (op_code == "force_cap_exceeded" or
                               bool(qual_rows) or bool(qual_complete) or
                               bool(ever_ready) or bt_applied or
                               (isinstance(force_ratio, (int, float)) and
                                math.isfinite(force_ratio) and force_ratio > 0))
            if force_evaluated and isinstance(force_ratio, (int, float)) and \
                    math.isfinite(force_ratio):
                if isinstance(force_cap, (int, float)):
                    cap_status = ("EXCEEDED — candidate rejected"
                                  if force_ratio > force_cap or
                                  op_code == "force_cap_exceeded"
                                  else "within the hard cap")
                    cap_text = f"{force_cap:.3g} ({cap_status})"
                else:
                    cap_text = "not recorded"
                add("    - unactivated force safety: the full-command "
                    "rest-mass RMS canonical-rate / pattern-acceleration "
                    f"ratio reached {force_ratio:.3g}; cap {cap_text}. The "
                    "check is made before startup-homotopy scaling, so "
                    "activation near zero cannot hide an over-force tensor.")
            else:
                add("    - unactivated force safety is not certifiable from "
                    "this receipt before the stop; a missing or zero-"
                    "initialized maximum is not a cap pass.")

            torque_resid = g("hold_rr_bt_torque_projection_residual_max")
            energy_resid = g("hold_rr_bt_energy_projection_residual_max")
            closure_reached = (op_code in {
                "startup_qualifying",
                "torque_incompatible", "energy_incompatible",
                "joint_budget_incompatible", "force_cap_exceeded", "ready",
                "ready_zero_flux", "action_mismatch", "nonfinite_action"}
                or bool(qual_rows) or bool(qual_complete) or bool(ever_ready)
                or bt_applied)
            if closure_reached and None not in (torque_resid, energy_resid):
                torque_budget = g(
                    "gw_reaction_bt25_max_torque_projection_fraction")
                energy_budget = g(
                    "gw_reaction_bt25_max_energy_unmatched_fraction")
                add(f"    - bounded joint work/torque closure recorded maximum "
                    f"residuals {torque_resid:.3g} (torque; "
                    f"{recorded_num(torque_budget)} budget) and "
                    f"{energy_resid:.3g} (energy; "
                    f"{recorded_num(energy_budget)} budget). These are "
                    "bounded unmatched fluxes, not exact pointwise matching.")

            djz = first_recorded("hold_rr_bt_dJz",
                                 "hold_rr_bt_committed_dJz")
            djzr = g("hold_rr_bt_dJz_over_J0")
            deps = first_recorded("hold_rr_bt_dEps_canonical_work",
                                  "hold_rr_bt_committed_dEps")
            if djz is not None:
                add(f"    - committed matter change: delta Jz = {djz:.4g}"
                    + (f" ({_fmt_pct(djzr)} of J0)" if djzr is not None else "")
                    + (f"; delta sum(m*eps) = {deps:.4g}"
                       if deps is not None else "")
                    + ". The eps change is the actual post-reconstruction "
                      "particle-energy transaction, not ADM/Bondi loss.")

            if g("hold_rr_bt_projection_residual_is_Schott") is False or \
                    g("hold_rr_bt_activation_bypass_is_Schott") is False:
                add("    - there is NO analytic Schott closure on this "
                    "pointwise operator. Projection residual and activation "
                    "bypass are explicitly not Schott; legacy `*_schott_*` "
                    "and `*_balance_*` compatibility fields must not be used "
                    "as such a certificate.")
        elif is_rest_source:
            # Transitional rest-source receipts used a different multiscale
            # estimator.  Report only invariant facts instead of silently
            # applying schema-4 thresholds or the retired Q5/Schott reading.
            add(f"- Gravitational radiation reaction: full-matter, "
                f"rest-source `bt25` (older derivative-evidence schema "
                f"{bt_schema if bt_schema is not None else 'not recorded'}):")
            rows = first_recorded("hold_rr_bt_rows",
                                  "hold_rr_bt_no_impulse_rows")
            warm = first_recorded("hold_rr_bt_warmup_rows",
                                  "hold_rr_bt_no_impulse_warmup_rows")
            if rows is not None:
                add(f"    - telemetry rows {rows}; warm-up rows {warm if warm is not None else 'not recorded'}; "
                    f"committed impulse steps "
                    f"{bt_applied_steps if bt_applied_steps is not None else 'not recorded'}.")
            add("    - fixed rest masses provide algebraic instantaneous-COM "
                "Q and Qdot. This receipt predates the schema-4 long-Q2/short-"
                "Q3 qualification contract, so its derivative fields are "
                "reported under their own receipt semantics and are not "
                "relabelled as exact Q5 or analytic Schott closure.")
        else:
            # Genuine legacy rho_Q -> Q5 implementation.  Its analytic Schott
            # ledger is meaningful for that retired operator only.
            add("- Gravitational radiation (legacy full-matter Burke--Thorne "
                "2.5PN, `bt25`) — what left the matter:")
            rows, warm = g("hold_rr_bt_rows"), g("hold_rr_bt_warmup_rows")
            ap_steps = g("hold_rr_bt_applied_steps")
            if None not in (rows, warm, ap_steps):
                add(f"    - fed {rows} accepted endpoints ({warm} consumed by "
                    f"frame warm-up) and applied an impulse on {ap_steps}.")
            djz = g("hold_rr_bt_dJz")
            djzr = g("hold_rr_bt_dJz_over_J0")
            deps = g("hold_rr_bt_dEps_canonical_work")
            if djz is not None:
                add(f"    - removed Jz = {djz:.4g}"
                    + (f" ({_fmt_pct(djzr)} of J0)" if djzr is not None else "")
                    + (f"; canonical-eps work = {deps:.4g}"
                       if deps is not None else "")
                    + " (`hold_rr_bt_dJz`, "
                      "`hold_rr_bt_dEps_canonical_work`). The eps work is "
                      "applied work in the particle energy variable, NOT an "
                      "ADM or Bondi energy loss.")
            eout = g("hold_rr_bt_energy_out")
            jout = g("hold_rr_bt_angular_out_z")
            eb = g("hold_rr_bt_energy_balance_frame")
            jb = g("hold_rr_bt_angular_balance_frame_z")
            if None not in (eout, eb) and eout:
                frag = (f"    - the legacy module's own analytic books "
                        f"closed to {abs(eb / eout):.2e} of its radiated "
                        f"energy")
                if None not in (jout, jb) and jout:
                    frag += f" and {abs(jb / jout):.2e} of its radiated Jz"
                add(frag + ". This is internal consistency of the retired "
                           "model, not a validated physical GW budget.")
            wd = g("hold_rr_bt_worst_disagreement_max")
            if wd is not None:
                add(f"    - legacy causal Q5 stencil disagreement: "
                    f"{wd:.2e} (refusal threshold 5e-2).")

        # --gw-reaction-fade narrative (2026-08-18): graceful deactivation.
        # Strictly key-gated on hold_rr_bt_fade_enabled — a receipt written
        # before the flag existed reaches this point unchanged.
        if fade_enabled_here:
            fade_faded_rows = g("hold_rr_bt_faded_rows")
            fade_reactivations = g("hold_rr_bt_reactivations")
            fade_first_t = g("hold_rr_bt_fade_first_time")
            fade_last_step = g("hold_rr_bt_last_applied_step")
            fade_last_time = g("hold_rr_bt_last_applied_time")

            def fade_count(v):
                return (int(v) if isinstance(v, (int, float)) and
                        not isinstance(v, bool) and math.isfinite(v)
                        else "not recorded")

            if isinstance(fade_first_t, (int, float)) and \
                    math.isfinite(fade_first_t):
                fade_first_txt = f"first fade at t = {fade_first_t:.4g}"
            else:
                fade_first_txt = "no fade ever occurred"
            if isinstance(fade_last_step, (int, float)) and \
                    not isinstance(fade_last_step, bool) and \
                    fade_last_step >= 0:
                fade_last_txt = (f"last applied reaction step "
                                 f"{int(fade_last_step)}")
                if isinstance(fade_last_time, (int, float)) and \
                        math.isfinite(fade_last_time):
                    fade_last_txt += f" (t = {fade_last_time:.4g})"
            else:
                fade_last_txt = "no reaction step was ever applied"
            add(f"    - graceful fade (`--gw-reaction-fade`) was ENABLED "
                f"(`hold_rr_bt_fade_enabled`): "
                f"{fade_count(fade_faded_rows)} faded row(s) across "
                f"{fade_count(fade_intervals_here)} fade interval(s), "
                f"{fade_count(fade_reactivations)} reactivation(s); "
                f"{fade_first_txt}; {fade_last_txt}.")
            add("    - fade rows carry exactly ZERO reaction force. Their "
                "flux is UNAVAILABLE-not-zero (the authoritative refusal "
                "stays in `flux_code`; `energy_route` reads `faded`) and "
                "the applied dJ_rr_cum/dEps_rr_cum ledgers are FROZEN over "
                "the fade — no partial-force taper exists. A returning "
                "signal re-earns qualification and re-ramps C2 activation "
                "(counted as a reactivation).")
            if isinstance(fade_faded_rows, (int, float)) and \
                    not isinstance(fade_faded_rows, bool) and \
                    fade_faded_rows > 0 and g("stop_reason") == "t_end":
                add("    - the reaction FADED during signal decay and the "
                    "run CONTINUED to t_end BY DESIGN: with fade enabled, "
                    "an evidence-class refusal after activation is a "
                    "graceful deactivation, not a stop.")

        # removal + reaction composition v2 narrative (2026-08-20).  Strictly
        # key-gated on hold_rr_bt_requal_on_removal_enabled: receipts written
        # without the flag (or before it existed) reach this point unchanged.
        if g("hold_rr_bt_requal_on_removal_enabled"):
            def rq_count(v):
                return (int(v) if isinstance(v, (int, float)) and
                        not isinstance(v, bool) and math.isfinite(v)
                        else "not recorded")
            rq_zf = g("hold_rr_bt_requal_zero_force_time")
            rq_zf_txt = (f"{rq_zf:.4g} code-time units at zero force"
                         if isinstance(rq_zf, (int, float)) and
                         not isinstance(rq_zf, bool) and math.isfinite(rq_zf)
                         else "zero-force time not recorded")
            add(f"    - removal + reaction composition v2 "
                f"(`--gw-reaction-requal-on-removal`) was ENABLED: "
                f"{rq_count(g('hold_rr_bt_requal_removed_particles'))} "
                f"particle(s) removed under the live reaction across "
                f"{rq_count(g('hold_rr_bt_requal_episodes'))} "
                f"re-qualification episode(s) "
                f"({rq_count(g('hold_rr_bt_requal_restarts'))} restart(s)), "
                f"{rq_count(g('hold_rr_bt_requal_rows'))} zero-force requal "
                f"row(s), {rq_count(g('hold_rr_bt_requal_reactivations'))} "
                f"re-qualification(s) completed; {rq_zf_txt}.")
            if g("hold_rr_bt_requal_active_at_end"):
                add("    - the reaction was STILL re-qualifying when the run "
                    "ended: since the last removal it applied no impulse "
                    "(zero force, by design) because the survivor set had "
                    "not re-earned the startup interval.")
            add("    - removed-J (`hold_escaper_Jz_removed`, `dJ_removed_cum`) "
                "and applied-sink (`hold_rr_bt_committed_dJz`) are SEPARATE "
                "ledgers; never sum them.")
        add("    - passive `gw.csv` extraction and the applied-reaction "
            "ledger are independent (`gw_extraction_and_reaction_ledgers_"
            "independent`); compare them, but never add them as two losses.")
        ge = g("gw_extraction_balance_eligible")
        if ge is False:
            add(f"    - extraction balance is NOT eligible for a certificate: "
                f"{g('gw_extraction_balance_eligibility_reason', 'reason not recorded')}.")
    dm = g("M_adm_falloff_rel_drift")
    dms = g("M_adm_falloff_sphavg_rel_drift")
    if dm is not None:
        tier_src = dms if dms is not None else dm
        add(f"- Total (ADM) mass-energy: drifted {_fmt_pct(dm)} "
            f"(six-axis falloff estimate"
            + (f"; sphere-averaged {_fmt_pct(dms)}, the axis-free number "
               f"the verdict uses" if dms is not None else "")
            + f") — {_tier(tier_src)}"
            + (", but see the next line: with an applied reaction sink this "
               "tier is NOT a pure numerical verdict." if rr_active else "."))
        if rr_active:
            ev = g("hold_diag_adm_rr_physical_balance_evaluable")
            add("    - part of that drift is PHYSICAL (energy really left "
                "with the radiation) and part is numerical, and this run "
                "cannot separate them: "
                f"`hold_diag_adm_rr_physical_balance_evaluable` = "
                f"{'true' if ev else 'false'}"
                + (f" ({g('hold_diag_adm_rr_physical_balance_reason')})"
                   if not ev and g("hold_diag_adm_rr_physical_balance_reason")
                   else "")
                + ". Do NOT subtract `hold_rr_dEps_canonical_work` from this "
                  "drift to 'correct' it: canonical-eps work is not an "
                  "ADM/Bondi energy flux.")
    ebs = g("eps_budget_status", "")
    if "NOT_EVALUABLE" in str(ebs) or g("eps_budget_applicable") is False:
        route = ("cohesive/strange" if "COHESIVE" in str(ebs) else
                 ("constrained-midpoint (fixed material)"
                  if "FIXED" in str(ebs) else str(ebs) or "this"))
        cl = g("thermodynamics_material_sigma_tail_energy_closure_pass")
        add(f"- Canonical energy booking: on the {route} route "
            "the legacy per-step energy budget is NOT EVALUABLE BY DESIGN "
            "(energy is derived from the entropy coordinate). The honest "
            "instrument is the compensated entropy-tail closure: "
            + ("**PASS** — no heat increment was lost to rounding in the "
               "compensated entropy representation (a representation "
               "closure, not an independent viscous work-energy balance)."
               if cl else
               ("**FAIL**." if cl is not None else "not recorded.")))
    else:
        # The budget IS evaluable (the ordinary KDK route, which is also the
        # only route bt25 runs on).  Silence here would hide the one number
        # that says whether the canonical energy books closed.
        clo = g("eps_budget_identity_closure_over_M0")
        rrw = g("eps_budget_rr_canonical_work_applied")
        if clo is not None:
            line = (f"- Canonical energy booking: the per-step eps budget "
                    f"closed to {abs(clo):.2e} of M0 "
                    f"(`eps_budget_identity_closure_over_M0`).")
            if rrw:
                line += (f" The applied reaction work "
                         f"({rrw:.4g}, `eps_budget_rr_canonical_work_"
                         f"applied`) is a deliberate source and is already "
                         f"removed before this comparison, so a radiating "
                         f"run does not inflate the residual.")
            add(line)
    p0 = g("binary_init_P_total_norm")
    if p0 is not None:
        add(f"- Linear momentum: the realized launch carries a residual "
            f"|P| = {p0:.2e} (extended relativistic stars need not cancel "
            f"exactly; reported, never projected away).")
    m0a, m0b = g("binary_M0_A"), g("binary_M0_B")
    if None not in (m0a, m0b):
        thermo = _load(os.path.join(rundir, "thermodynamics.json")) or {}
        tg = lambda k, d=None: g(k, thermo.get(k, d))  # noqa: E731
        t0m = tg("thermo_t0_M0_total")
        t1m = tg("thermo_final_M0_total")
        bp = tg("thermodynamics_baryon_mass_conservation_pass")
        status = tg("thermodynamics_validation_status", "")
        line = (f"- Baryon mass: per-star rest masses {m0a:.6f} + {m0b:.6f} "
                f"Msun.")
        if None not in (t0m, t1m):
            d0 = t1m - t0m
            line += (" Total rest mass end - start = "
                     + ("0 — **conserved exactly**."
                        if d0 == 0.0 else f"{d0:.3e} — **NOT conserved**."))
        elif bp is not None:
            line += f" Conservation check: {'**PASS**' if bp else '**FAIL**'}."
        add(line)
        if bp is False and None not in (t0m, t1m) and t1m == t0m:
            add(f"    - (the `thermodynamics_baryon_mass_conservation_pass` "
                f"flag reads false only because the whole-run validation "
                f"gate is `{status}` — e.g. the run ended on a detector "
                f"stop — not because the totals moved; the totals above "
                f"are the measurement.)")
        if g("combustion_selected") and \
                g("combustion_converted_baryon_mass"):
            add(f"    - burning moved "
                f"{g('combustion_converted_baryon_mass'):.4g} Msun between "
                f"species at fixed total; the per-event bit-check and the "
                f"end-of-run species-vs-ledger closure both enforce this "
                f"(`combustion_total_M0_change` = "
                f"{g('combustion_total_M0_change', '?')}).")
    add("")

    # ---------------- caveats ----------------
    add("## Read-me-before-quoting caveats")
    add("- The lapse trigger certifies runaway contraction; calling it a "
        "black hole needs a horizon finder this code does not have.")
    if isinstance(g("binary_vfac"), (int, float)) and g("binary_vfac") < 0.95:
        add("- The orbit is an eccentric capture, not an inspiral endpoint: "
            "remnant spin and disk masses are biased relative to a real "
            "GW-driven merger.")
    if g("binary_eq_rescale_selected"):
        rms = g("binary_eq_rescale_rms_ln_defect_A_final")
        if rms is not None:
            add(f"- Initial data carries the receipted companion-dipole "
                f"residual (~{_fmt_pct(rms, 2)} RMS density) that a per-star "
                f"rescale cannot remove; it is quantified, not hidden.")
    if g("combustion_selected") and g("combustion_events_accepted"):
        add("- Burned mass and release totals inherit the delivered-front-"
            "speed systematic: the countdown rule's re-anchoring makes the "
            "front advance at prescribed + advection speed (the measured "
            "Newtonian v_adv bias, structurally shared by this rule). The "
            "delivered/prescribed ratio from tools/xcfc_burnfront.py is "
            "part of the result, not an optional extra.")
        add("- Prompt radiation (if on) is a t=0 isotropic stand-in for "
            "neutrino transport: correct ledger, no spectra, no transport "
            "delay.")
    # AV provenance caveats. Keyed on whether the shear limiter was armed --
    # the "constant AV has no shear limiter" warning must NOT fire for a run
    # that has one.
    if g("hold_bin_av"):
        _bal = g("hold_av_balsara")
        if not _bal:
            add("- Artificial viscosity ran with NO shear limiter, so it "
                "dissipates in pure orbital shear where there is no shock to "
                "capture. That is the documented tidal spin-up suspect "
                "(MANUAL_MERGER.md Sec. 5) -- quote it with any result from "
                "this run.")
    add("- Snapshot w^i is a coordinate velocity, not the conserved "
        "momentum; snapshots are analysis products, not restart points.")
    return L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rundir")
    ap.add_argument("--out", default=None,
                    help="write the report to this file instead of stdout")
    a = ap.parse_args()
    lines = explain(a.rundir)
    text = "\n".join(lines) + "\n"
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            f.write(text)
        print(f"wrote {a.out}")
    else:
        try:
            sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        except AttributeError:
            pass
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
