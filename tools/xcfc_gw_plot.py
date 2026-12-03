#!/usr/bin/env python3
"""Plot XCFC quadrupole waveforms, fluxes, and a log-power spectrogram.

The input is the numeric ``gw_flux.csv`` written by ``xcfc_gw_flux.py``.
Accepted XCFC timesteps are irregular, so the spectrogram uses an actual-time
direct Fourier transform with trapezoidal integration weights; it does not
invent uniformly sampled data.  It adds the two polarization powers and plots
power relative to the global maximum in dB.  This is a descriptive
time-frequency view, not a replacement for the differentiator/control
analysis in the flux report.

Example:

  python tools/xcfc_gw_plot.py --run runs/MYRUN \
      --marker 105.086:contact --marker 180:post-merger-window
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import warnings
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


T0_S = 4.9254909e-6
T0_MS = 1.0e3 * T0_S
L0_KM = 1.4766250

REQUIRED_COLUMNS = (
    "t",
    "F_E_out",
    "F_Jz_out",
    "rh_plus_z",
    "rh_cross_z",
)

COL_PLUS = "#4269d0"
COL_CROSS = "#efb118"
COL_ENERGY = "#d73027"
COL_ANGULAR = "#1b9e77"


def _finite_vector(values: Sequence[float], name: str) -> np.ndarray:
    out = np.asarray(values, dtype=float)
    if out.ndim != 1 or out.size < 2:
        raise ValueError(f"{name} must contain at least two samples")
    if not np.all(np.isfinite(out)):
        bad = int(np.flatnonzero(~np.isfinite(out))[0])
        raise ValueError(f"{name} is non-finite at row {bad}")
    return out


def read_flux_csv(path: Path) -> dict[str, np.ndarray]:
    with path.open("r", newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        names = tuple(reader.fieldnames or ())
        missing = [name for name in REQUIRED_COLUMNS if name not in names]
        if missing:
            raise ValueError(
                f"{path} is missing required columns: {', '.join(missing)}"
            )
        columns: dict[str, list[float]] = {name: [] for name in names}
        for row_number, row in enumerate(reader, start=2):
            try:
                for name in names:
                    columns[name].append(float(row[name]))
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"{path}:{row_number}: non-numeric GW flux value"
                ) from exc

    result = {name: _finite_vector(values, name) for name, values in columns.items()}
    t = result["t"]
    if not np.all(np.diff(t) > 0.0):
        row = int(np.flatnonzero(np.diff(t) <= 0.0)[0]) + 2
        raise ValueError(f"{path}: time is not strictly increasing near row {row}")
    return result


def read_report(path: Path) -> dict:
    if not path.exists():
        raise ValueError(
            f"missing {path}; the GW report is required to exclude one-sided "
            "derivative edges"
        )
    with path.open("r", encoding="utf-8") as stream:
        value = json.load(stream)
    if not isinstance(value, dict):
        raise ValueError(f"{path} is not a JSON object")
    return value


def validate_report_against_flux(
    report: dict, t: np.ndarray, report_path: Path
) -> tuple[float, float]:
    required = ("samples", "t_start", "t_end", "t_primary_start", "t_primary_end")
    missing = [name for name in required if name not in report]
    if missing:
        raise ValueError(
            f"{report_path} is missing required provenance: {', '.join(missing)}"
        )
    try:
        samples = int(report["samples"])
        t_start = float(report["t_start"])
        t_end = float(report["t_end"])
        primary_start = float(report["t_primary_start"])
        primary_end = float(report["t_primary_end"])
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{report_path} has invalid time/sample provenance") from exc
    if samples != t.size:
        raise ValueError(
            f"{report_path} reports {samples} samples, but the flux CSV has {t.size}"
        )
    tolerance = 1.0e-10 * max(1.0, abs(float(t[-1] - t[0])))
    if abs(t_start - float(t[0])) > tolerance or abs(t_end - float(t[-1])) > tolerance:
        raise ValueError(
            f"{report_path} time bounds do not match the flux CSV; regenerate the "
            "report and CSV together"
        )
    if not (
        math.isfinite(primary_start)
        and math.isfinite(primary_end)
        and t_start <= primary_start < primary_end <= t_end
    ):
        raise ValueError(f"{report_path} has invalid centered-derivative bounds")
    start_index = int(np.argmin(np.abs(t - primary_start)))
    end_index = int(np.argmin(np.abs(t - primary_end)))
    if (
        abs(float(t[start_index]) - primary_start) > tolerance
        or abs(float(t[end_index]) - primary_end) > tolerance
    ):
        raise ValueError(
            f"{report_path} centered bounds are not rows in the flux CSV; "
            "the inputs may be stale or mismatched"
        )
    excluded = report.get("primary_excludes_edge_samples_each_side")
    if excluded is not None:
        try:
            excluded_count = int(excluded)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"{report_path} has invalid primary edge-sample provenance"
            ) from exc
        if start_index != excluded_count or t.size - 1 - end_index != excluded_count:
            raise ValueError(
                f"{report_path} centered edge counts do not match the flux CSV"
            )
    return primary_start, primary_end


def cumulative_trapezoid(t: np.ndarray, y: np.ndarray) -> np.ndarray:
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5 * np.diff(t) * (y[:-1] + y[1:]))
    return out


def validate_primary_integrals(
    report: dict,
    data: dict[str, np.ndarray],
    primary_start: float,
    primary_end: float,
    report_path: Path,
) -> tuple[float, float]:
    mask = (data["t"] >= primary_start) & (data["t"] <= primary_end)
    energy = float(cumulative_trapezoid(
        data["t"][mask], data["F_E_out"][mask]
    )[-1])
    angular = float(cumulative_trapezoid(
        data["t"][mask], data["F_Jz_out"][mask]
    )[-1])
    try:
        report_energy = float(report["E_GW_out_primary"])
        report_angular = float(report["J_GW_out_primary_xyz"][2])
    except (KeyError, IndexError, TypeError, ValueError) as exc:
        raise ValueError(
            f"{report_path} lacks primary E/J flux-integral provenance"
        ) from exc
    for name, measured, expected in (
        ("energy", energy, report_energy),
        ("Jz", angular, report_angular),
    ):
        if not math.isclose(measured, expected, rel_tol=1.0e-9, abs_tol=1.0e-13):
            raise ValueError(
                f"{report_path} primary {name} integral does not match the flux "
                "CSV; regenerate the report and CSV together"
            )
    return energy, angular


def bounded_cell_edges(
    centers: np.ndarray, *, lower: float, upper: float
) -> np.ndarray:
    if centers.ndim != 1 or centers.size < 2 or not np.all(np.diff(centers) > 0.0):
        raise ValueError("cell centers must be a strictly increasing vector")
    edges = np.empty(centers.size + 1, dtype=float)
    edges[1:-1] = 0.5 * (centers[:-1] + centers[1:])
    edges[0] = max(lower, centers[0] - 0.5 * (centers[1] - centers[0]))
    edges[-1] = min(upper, centers[-1] + 0.5 * (centers[-1] - centers[-2]))
    if not np.all(np.diff(edges) > 0.0):
        raise ValueError("bounded plot-cell edges are degenerate")
    return edges


def polarization_spectrogram(
    t: np.ndarray,
    plus: np.ndarray,
    cross: np.ndarray,
    *,
    window_code: float,
    overlap: float,
    fmin_khz: float,
    fmax_khz: float,
    frequency_bins: int,
    db_floor: float,
) -> dict[str, np.ndarray | float | int]:
    if not (math.isfinite(window_code) and window_code > 0.0):
        raise ValueError("--window-code must be finite and positive")
    if not (math.isfinite(overlap) and 0.0 <= overlap < 1.0):
        raise ValueError("--overlap must be in [0, 1)")
    if not (
        math.isfinite(fmin_khz)
        and math.isfinite(fmax_khz)
        and 0.0 < fmin_khz < fmax_khz
    ):
        raise ValueError("spectrogram frequencies must satisfy 0 < fmin < fmax")
    if frequency_bins < 16:
        raise ValueError("--frequency-bins must be at least 16")
    if not (math.isfinite(db_floor) and db_floor < 0.0):
        raise ValueError("--db-floor must be finite and negative")

    span = float(t[-1] - t[0])
    if window_code > span:
        raise ValueError(
            f"spectrogram window ({window_code:g} code units) exceeds the "
            f"selected interval ({span:g}); reduce --window-code"
        )
    hop_code = window_code * (1.0 - overlap)
    first_end = float(t[0] + window_code)
    last_end = float(t[-1])
    end_times = list(np.arange(first_end, last_end + 0.5 * hop_code, hop_code))
    end_times = [value for value in end_times if value <= last_end]
    if not end_times or last_end - end_times[-1] > 1.0e-12 * max(1.0, span):
        end_times.append(last_end)

    frequencies_khz = np.linspace(fmin_khz, fmax_khz, frequency_bins)
    frequencies_code = frequencies_khz * (T0_S * 1.0e3)

    powers = []
    actual_starts = []
    actual_ends = []
    actual_centers = []
    actual_spans = []
    enbw_khz = []
    point_counts = []
    for requested_end in end_times:
        begin = requested_end - window_code
        selected = (t >= begin) & (t <= requested_end)
        tw = t[selected]
        if tw.size < 16:
            raise ValueError(
                f"spectrogram window ending at t={requested_end:g} has only "
                f"{tw.size} points"
            )
        pseg = plus[selected].copy()
        cseg = cross[selected].copy()
        local = tw - tw[0]
        actual_span = float(tw[-1] - tw[0])
        if actual_span < 0.98 * window_code:
            raise ValueError(
                f"spectrogram window ending at t={requested_end:g} covers only "
                f"{actual_span:g} of requested {window_code:g} code time"
            )
        phase_coordinate = (tw - tw[0]) / actual_span
        hann = 0.5 * (1.0 - np.cos(2.0 * np.pi * phase_coordinate))
        dt_weight = np.empty(tw.size, dtype=float)
        dt_weight[0] = 0.5 * (tw[1] - tw[0])
        dt_weight[-1] = 0.5 * (tw[-1] - tw[-2])
        dt_weight[1:-1] = 0.5 * (tw[2:] - tw[:-2])

        design = np.column_stack((np.ones(tw.size), local))
        sqrt_weight = np.sqrt(dt_weight)
        weighted_design = design * sqrt_weight[:, np.newaxis]
        pcoef, *_ = np.linalg.lstsq(weighted_design, pseg * sqrt_weight, rcond=None)
        ccoef, *_ = np.linalg.lstsq(weighted_design, cseg * sqrt_weight, rcond=None)
        pseg -= design @ pcoef
        cseg -= design @ ccoef

        weight = dt_weight * hann
        normalization = float(np.sum(dt_weight * hann * hann))
        if not math.isfinite(normalization) or normalization <= 0.0:
            raise ValueError("degenerate actual-time Hann integration weights")
        phase = -2.0j * np.pi * np.outer(frequencies_code, tw - tw[0])
        kernel = np.exp(phase)
        pf = kernel @ (weight * pseg)
        cf = kernel @ (weight * cseg)
        power = 2.0 * (np.abs(pf) ** 2 + np.abs(cf) ** 2) / normalization
        powers.append(power)
        actual_starts.append(float(tw[0]))
        actual_ends.append(float(tw[-1]))
        actual_centers.append(float(0.5 * (tw[0] + tw[-1])))
        actual_spans.append(actual_span)
        coherent_weight = float(np.sum(weight))
        enbw_code = normalization / (coherent_weight * coherent_weight)
        enbw_khz.append(enbw_code / (T0_S * 1.0e3))
        point_counts.append(int(tw.size))

    matrix = np.asarray(powers, dtype=float).T
    peak = float(np.max(matrix))
    if not math.isfinite(peak) or peak <= 0.0:
        raise ValueError("spectrogram has no positive finite signal power")
    relative = np.maximum(matrix / peak, 10.0 ** (db_floor / 10.0))
    power_db = 10.0 * np.log10(relative)
    return {
        "time_code": np.asarray(actual_ends),
        "frequency_khz": frequencies_khz,
        "power_db": power_db,
        "point_counts": np.asarray(point_counts, dtype=int),
        "window_start_code": np.asarray(actual_starts),
        "window_end_code": np.asarray(actual_ends),
        "window_center_code": np.asarray(actual_centers),
        "window_span_code": np.asarray(actual_spans),
        "hann_enbw_khz": np.asarray(enbw_khz),
        "frequency_bins": frequency_bins,
        "hop_code": hop_code,
        "actual_window_code": window_code,
        "true_resolution_khz": 1.0 / (
            min(actual_spans) * T0_S * 1.0e3
        ),
        "nominal_resolution_khz": 1.0 / (window_code * T0_S * 1.0e3),
        "input_start_code": float(t[0]),
        "input_end_code": float(t[-1]),
    }


def parse_marker(text: str) -> tuple[float, str]:
    raw_time, separator, raw_label = text.partition(":")
    try:
        value = float(raw_time)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"marker must be TIME[:LABEL], got {text!r}"
        ) from exc
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError("marker time must be finite")
    label = raw_label.strip() if separator else f"t={value:g}"
    return value, label or f"t={value:g}"


def _add_time_context(
    ax,
    markers: Iterable[tuple[float, str]],
    primary_start: float | None,
    primary_end: float | None,
    view_start: float,
    view_end: float,
    *,
    label_edges: bool,
) -> None:
    edge_label_used = False
    for boundary, left, right in (
        (primary_start, view_start, primary_start),
        (primary_end, primary_end, view_end),
    ):
        if boundary is None or not math.isfinite(boundary):
            continue
        lo = max(view_start, float(left))
        hi = min(view_end, float(right))
        if hi > lo:
            label = "one-sided derivative edge" if label_edges and not edge_label_used else None
            ax.axvspan(lo * T0_MS, hi * T0_MS, color="0.88", alpha=0.65,
                       linewidth=0.0, label=label)
            edge_label_used = True
    for time_code, label in markers:
        if view_start <= time_code <= view_end:
            ax.axvline(time_code * T0_MS, color="0.25", lw=0.9, ls="--",
                       label=label if label_edges else None)


def _signed_log_threshold(values: np.ndarray) -> float:
    magnitudes = np.abs(values[np.isfinite(values) & (values != 0.0)])
    if magnitudes.size == 0:
        return 1.0
    return max(float(np.min(magnitudes)), 1.0e-4 * float(np.max(magnitudes)))


def plot_profile(
    data: dict[str, np.ndarray],
    *,
    output: Path,
    title: str,
    markers: Sequence[tuple[float, str]],
    primary_start: float | None,
    primary_end: float | None,
    certification_note: str,
    dpi: int,
) -> None:
    t = data["t"]
    t_ms = t * T0_MS
    plus = data["rh_plus_z"]
    cross = data["rh_cross_z"]
    energy_flux = data["F_E_out"]
    angular_flux = data["F_Jz_out"]
    centered = np.ones(t.size, dtype=bool)
    if primary_start is not None and math.isfinite(primary_start):
        centered &= t >= primary_start
    if primary_end is not None and math.isfinite(primary_end):
        centered &= t <= primary_end
    if np.count_nonzero(centered) < 2:
        raise ValueError("profile has fewer than two centered-derivative samples")
    energy_out = np.full_like(energy_flux, np.nan)
    angular_out = np.full_like(angular_flux, np.nan)
    energy_out[centered] = cumulative_trapezoid(t[centered], energy_flux[centered])
    angular_out[centered] = cumulative_trapezoid(
        t[centered], angular_flux[centered]
    )

    fig, axes = plt.subplots(3, 1, figsize=(10.0, 9.0), sharex=True)
    wave = axes[0]
    wave.plot(t_ms, np.where(centered, plus, np.nan), color=COL_PLUS, lw=1.1,
              label=r"$r h_+$")
    wave.plot(t_ms, np.where(centered, cross, np.nan), color=COL_CROSS, lw=1.1,
              label=r"$r h_\times$")
    wave.axhline(0.0, color="0.82", lw=0.7, zorder=0)
    wave.set_ylabel(r"$r h$  [code length]")
    wave_km = wave.secondary_yaxis(
        "right", functions=(lambda value: value * L0_KM,
                            lambda value: value / L0_KM)
    )
    wave_km.set_ylabel(r"$r h$  [km]")

    flux = axes[1]
    plotted_energy = np.where(centered, energy_flux, np.nan)
    plotted_angular = np.where(centered, angular_flux, np.nan)
    flux.plot(t_ms, plotted_energy, color=COL_ENERGY, lw=1.0,
              label=r"$F_E^{\rm out}$")
    flux.set_yscale(
        "symlog", linthresh=_signed_log_threshold(energy_flux[centered])
    )
    flux.set_ylabel(r"$F_E^{\rm out}$  [code]")
    flux_j = flux.twinx()
    flux_j.plot(t_ms, plotted_angular, color=COL_ANGULAR, lw=1.0,
                label=r"$F_{J_z}^{\rm out}$")
    flux_j.set_yscale(
        "symlog", linthresh=_signed_log_threshold(angular_flux[centered])
    )
    flux_j.set_ylabel(r"$F_{J_z}^{\rm out}$  [code]")
    handles = flux.lines + flux_j.lines
    flux.legend(handles, [line.get_label() for line in handles],
                loc="upper left", frameon=False, ncol=2)

    cumulative = axes[2]
    cumulative.plot(t_ms, energy_out, color=COL_ENERGY, lw=1.2,
                    label=r"$E_{\rm GW}^{\rm out}$")
    cumulative.set_ylabel(r"$E_{\rm GW}^{\rm out}$  [code]")
    cumulative_j = cumulative.twinx()
    cumulative_j.plot(t_ms, angular_out, color=COL_ANGULAR, lw=1.2,
                      label=r"$J_{z,\rm GW}^{\rm out}$")
    cumulative_j.set_ylabel(r"$J_{z,\rm GW}^{\rm out}$  [code]")
    handles = cumulative.lines + cumulative_j.lines
    cumulative.legend(handles, [line.get_label() for line in handles],
                      loc="upper left", frameon=False, ncol=2)
    cumulative.set_xlabel("time  [ms]")

    for index, ax in enumerate(axes):
        _add_time_context(
            ax, markers, primary_start, primary_end, float(t[0]), float(t[-1]),
            label_edges=index == 0,
        )
        ax.grid(True, color="0.91", lw=0.6)
        ax.set_axisbelow(True)
    wave.legend(loc="upper left", frameon=False, ncol=2, fontsize=8.5)

    wave.set_title(f"{title} — XCFC quadrupole GW profile")
    fig.text(
        0.5,
        0.006,
        "Leading slow-motion l=2 CFC mass quadrupole; r h is distance-scaled, "
        "not detector strain. Shaded edges are excluded from plotted "
        "derivatives and flux integrals.\n"
        + certification_note,
        ha="center",
        va="bottom",
        fontsize=8.2,
        color="0.30",
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(rect=(0.0, 0.048, 1.0, 1.0))
    fig.savefig(output, dpi=max(100, dpi))
    plt.close(fig)


def plot_spectrogram(
    spectrum: dict[str, np.ndarray | float | int],
    *,
    output: Path,
    title: str,
    markers: Sequence[tuple[float, str]],
    fmin_khz: float,
    fmax_khz: float,
    db_floor: float,
    frequency_scale: str,
    certification_note: str,
    dpi: int,
) -> tuple[float, float]:
    times = np.asarray(spectrum["time_code"], dtype=float)
    frequencies = np.asarray(spectrum["frequency_khz"], dtype=float)
    power_db = np.asarray(spectrum["power_db"], dtype=float)
    keep = (frequencies > 0.0) & (frequencies >= fmin_khz) & (frequencies <= fmax_khz)
    if np.count_nonzero(keep) < 2:
        raise ValueError(
            "fewer than two spectrogram frequency bins lie inside the requested range"
        )
    frequencies = frequencies[keep]
    power_db = power_db[keep, :]
    time_edges = bounded_cell_edges(
        times,
        lower=float(spectrum["input_start_code"]),
        upper=float(spectrum["input_end_code"]),
    )
    frequency_edges = bounded_cell_edges(
        frequencies, lower=float(frequencies[0]), upper=float(frequencies[-1])
    )

    fig, ax = plt.subplots(figsize=(10.0, 5.4))
    mesh = ax.pcolormesh(
        time_edges * T0_MS,
        frequency_edges,
        power_db,
        shading="flat",
        cmap="magma",
        vmin=db_floor,
        vmax=0.0,
        rasterized=True,
    )
    if frequency_scale == "log":
        ax.set_yscale("log")
    ax.set_xlim(float(time_edges[0] * T0_MS), float(time_edges[-1] * T0_MS))
    ax.set_ylim(float(frequencies[0]), float(frequencies[-1]))
    ax.set_xlabel("trailing-window end time  [ms]")
    ax.set_ylabel("GW frequency  [kHz]")
    for time_code, label in markers:
        if times[0] <= time_code <= times[-1]:
            ax.axvline(time_code * T0_MS, color="white", lw=0.9, ls="--",
                       alpha=0.8, label=label)
    if markers:
        ax.legend(loc="upper left", frameon=True, framealpha=0.55,
                  facecolor="black", labelcolor="white", fontsize=8)
    resolution = float(spectrum["true_resolution_khz"])
    enbw = float(np.max(np.asarray(spectrum["hann_enbw_khz"], dtype=float)))
    window = float(spectrum["actual_window_code"])
    ax.set_title(
        f"{title} — polarization-summed GW spectrogram\n"
        f"actual-time trailing Hann window {window:.2f} code "
        f"({window * T0_MS:.3f} ms), "
        f"Δf ≈ {resolution:.2f} kHz, ENBW ≈ {enbw:.2f} kHz"
    )
    colorbar = fig.colorbar(mesh, ax=ax, pad=0.015)
    colorbar.set_label("relative STFT power  [dB]")
    fig.text(
        0.5,
        0.006,
        "Exploratory time-frequency view: overlap and dense frequency bins do "
        "not improve the stated resolution; no narrow-peak claim.\n"
        + certification_note,
        ha="center",
        va="bottom",
        fontsize=8.2,
        color="0.30",
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(rect=(0.0, 0.055, 1.0, 1.0))
    fig.savefig(output, dpi=max(100, dpi))
    plt.close(fig)
    return float(frequencies[0]), float(frequencies[-1])


def _selftest() -> int:
    base_dt = 0.1
    count = 2400
    index = np.arange(count, dtype=float)
    gaps = base_dt * (1.0 + 0.04 * np.sin(0.071 * index[:-1]))
    t = np.concatenate(([0.0], np.cumsum(gaps)))
    f0 = 0.045
    chirp = 1.5e-4
    phase = 2.0 * np.pi * (f0 * t + 0.5 * chirp * t * t)
    plus = np.sin(phase)
    cross = np.cos(phase)
    spec = polarization_spectrogram(
        t,
        plus,
        cross,
        window_code=60.0,
        overlap=0.75,
        fmin_khz=0.01 / (T0_S * 1.0e3),
        fmax_khz=0.15 / (T0_S * 1.0e3),
        frequency_bins=512,
        db_floor=-70.0,
    )
    power = np.asarray(spec["power_db"])
    frequency_code = np.asarray(spec["frequency_khz"]) * T0_S * 1.0e3
    centers = np.asarray(spec["window_center_code"])
    peak_frequency = frequency_code[np.argmax(power[1:, :], axis=0) + 1]
    truth = f0 + chirp * centers
    resolution_code = float(spec["true_resolution_khz"]) * T0_S * 1.0e3
    error = float(np.median(np.abs(peak_frequency - truth)))
    if error > 1.25 * resolution_code:
        raise AssertionError(
            f"chirp ridge error {error} exceeds resolution {resolution_code}"
        )
    if abs(float(np.max(power))) > 1.0e-10 or float(np.min(power)) < -70.000001:
        raise AssertionError("dB normalization/floor contract failed")
    angle = 0.731
    rotated_plus = math.cos(angle) * plus + math.sin(angle) * cross
    rotated_cross = -math.sin(angle) * plus + math.cos(angle) * cross
    rotated = polarization_spectrogram(
        t,
        rotated_plus,
        rotated_cross,
        window_code=60.0,
        overlap=0.75,
        fmin_khz=0.01 / (T0_S * 1.0e3),
        fmax_khz=0.15 / (T0_S * 1.0e3),
        frequency_bins=512,
        db_floor=-70.0,
    )
    if not np.allclose(
        np.asarray(rotated["power_db"]), power, rtol=1.0e-12, atol=1.0e-11
    ):
        raise AssertionError("polarization-basis power invariance failed")
    starts = np.asarray(spec["window_start_code"])
    ends = np.asarray(spec["window_end_code"])
    if np.any(starts < t[0]) or np.any(ends > t[-1]) or np.any(ends <= starts):
        raise AssertionError("spectrogram full-support window contract failed")
    render_edges = bounded_cell_edges(ends, lower=float(t[0]), upper=float(t[-1]))
    if render_edges[-1] > t[-1] or render_edges[0] < t[0]:
        raise AssertionError("spectrogram render-cell bounds contract failed")
    report_fixture = {
        "samples": 4,
        "t_start": 0.0,
        "t_end": 3.0,
        "t_primary_start": 1.0,
        "t_primary_end": 2.0,
        "primary_excludes_edge_samples_each_side": 1,
    }
    if validate_report_against_flux(
        report_fixture, np.arange(4, dtype=float), Path("selftest-report")
    ) != (1.0, 2.0):
        raise AssertionError("GW report/flux provenance contract failed")
    constant = cumulative_trapezoid(np.array([0.0, 1.0, 2.0]), np.ones(3))
    if not np.allclose(constant, (0.0, 1.0, 2.0), rtol=0.0, atol=1.0e-15):
        raise AssertionError("cumulative trapezoid contract failed")
    print(
        "SELFTEST PASS "
        f"ridge_median_error={error:.6g} code-frequency "
        f"resolution={resolution_code:.6g}"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, help="run directory containing gw_flux.csv")
    parser.add_argument("--flux-csv", type=Path, default=None,
                        help="override numeric flux CSV path")
    parser.add_argument("--report", type=Path, default=None,
                        help="override gw_flux.json path (used for centered edges)")
    parser.add_argument("--profile-out", type=Path, default=None)
    parser.add_argument("--spectrogram-out", type=Path, default=None)
    parser.add_argument("--metadata-out", type=Path, default=None)
    parser.add_argument("--tmin-code", type=float, default=None)
    parser.add_argument("--tmax-code", type=float, default=None)
    parser.add_argument("--window-code", type=float, default=64.0,
                        help="physical Hann-window duration in code time")
    parser.add_argument("--overlap", type=float, default=0.75)
    parser.add_argument("--frequency-bins", type=int, default=600,
                        help="actual-time DFT frequencies between fmin and fmax")
    parser.add_argument("--fmin-khz", type=float, default=0.3)
    parser.add_argument("--fmax-khz", type=float, default=20.0)
    parser.add_argument("--frequency-scale", choices=("log", "linear"), default="log")
    parser.add_argument("--db-floor", type=float, default=-60.0)
    parser.add_argument("--marker", action="append", type=parse_marker, default=[],
                        metavar="TIME[:LABEL]", help="vertical marker in code time")
    parser.add_argument("--dpi", type=int, default=180)
    parser.add_argument("--selftest", action="store_true")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.selftest:
        return _selftest()
    if args.run is None:
        raise SystemExit("--run is required unless --selftest is used")
    run = args.run
    flux_path = args.flux_csv or run / "gw_flux.csv"
    report_path = args.report or run / "gw_flux.json"
    if not flux_path.exists():
        raise SystemExit(
            f"missing {flux_path}; first run tools/xcfc_gw_flux.py on the run's gw.csv"
        )
    data = read_flux_csv(flux_path)
    report = read_report(report_path)
    primary_start, primary_end = validate_report_against_flux(
        report, data["t"], report_path
    )
    report_energy, report_angular = validate_primary_integrals(
        report, data, primary_start, primary_end, report_path
    )

    t = data["t"]
    lower = float(t[0]) if args.tmin_code is None else float(args.tmin_code)
    upper = float(t[-1]) if args.tmax_code is None else float(args.tmax_code)
    if not (math.isfinite(lower) and math.isfinite(upper) and lower < upper):
        raise SystemExit("invalid --tmin-code/--tmax-code interval")
    selected = (t >= lower) & (t <= upper)
    if np.count_nonzero(selected) < 16:
        raise SystemExit("selected plotting interval has fewer than 16 samples")
    plotted = {name: values[selected] for name, values in data.items()}

    spectrogram_mask = selected.copy()
    spectrogram_mask &= t >= primary_start
    spectrogram_mask &= t <= primary_end
    if np.count_nonzero(spectrogram_mask) < 16:
        raise SystemExit("centered-derivative spectrogram interval has too few samples")

    gaps = np.diff(t[spectrogram_mask])
    median_gap = float(np.median(gaps))
    max_gap = float(np.max(gaps))
    if max_gap > 3.0 * median_gap:
        warnings.warn(
            f"maximum accepted-time gap is {max_gap / median_gap:.2f} times the "
            "median; interpret actual-time spectrogram structure cautiously"
        )
    conservative_nyquist_khz = 1.0 / (2.0 * max_gap * T0_S * 1.0e3)
    requested_fmax = float(args.fmax_khz)
    if requested_fmax > conservative_nyquist_khz:
        warnings.warn(
            f"clipping fmax from {requested_fmax:g} to conservative irregular-"
            f"cadence Nyquist {conservative_nyquist_khz:.3g} kHz"
        )
    fmax = min(requested_fmax, conservative_nyquist_khz)
    if not (math.isfinite(args.fmin_khz) and 0.0 < args.fmin_khz < fmax):
        raise SystemExit("frequency limits must satisfy 0 < fmin < fmax")

    spec = polarization_spectrogram(
        t[spectrogram_mask],
        data["rh_plus_z"][spectrogram_mask],
        data["rh_cross_z"][spectrogram_mask],
        window_code=float(args.window_code),
        overlap=float(args.overlap),
        fmin_khz=float(args.fmin_khz),
        fmax_khz=fmax,
        frequency_bins=int(args.frequency_bins),
        db_floor=float(args.db_floor),
    )

    profile_out = args.profile_out or run / "gw_profile.png"
    spectrogram_out = args.spectrogram_out or run / "gw_spectrogram.png"
    metadata_out = args.metadata_out or run / "gw_plot.json"
    title = run.name
    campaign_flag = report.get("campaign_certified")
    source_flag = report.get("constraint_source_consistent_all")

    def flag_text(value: object) -> str:
        if isinstance(value, bool):
            return str(value).lower()
        return "unknown"

    certification_note = (
        f"campaign_certified={flag_text(campaign_flag)}; "
        "constraint_source_consistent_all="
        f"{flag_text(source_flag)} (bookkeeping consistency is not physical "
        "endpoint certification)."
    )
    plot_profile(
        plotted,
        output=profile_out,
        title=title,
        markers=args.marker,
        primary_start=primary_start,
        primary_end=primary_end,
        certification_note=certification_note,
        dpi=args.dpi,
    )
    plotted_fmin, plotted_fmax = plot_spectrogram(
        spec,
        output=spectrogram_out,
        title=title,
        markers=args.marker,
        fmin_khz=float(args.fmin_khz),
        fmax_khz=fmax,
        db_floor=float(args.db_floor),
        frequency_scale=args.frequency_scale,
        certification_note=certification_note,
        dpi=args.dpi,
    )

    spec_times = t[spectrogram_mask]
    centered_duration_code = float(spec_times[-1] - spec_times[0])
    window_starts = np.asarray(spec["window_start_code"], dtype=float)
    window_ends = np.asarray(spec["window_end_code"], dtype=float)
    window_spans = np.asarray(spec["window_span_code"], dtype=float)
    hann_enbw = np.asarray(spec["hann_enbw_khz"], dtype=float)
    rendered_time_edges = bounded_cell_edges(
        window_ends,
        lower=float(spec["input_start_code"]),
        upper=float(spec["input_end_code"]),
    )
    plotted_energy_out = float(cumulative_trapezoid(
        spec_times, data["F_E_out"][spectrogram_mask]
    )[-1])
    plotted_angular_out = float(cumulative_trapezoid(
        spec_times, data["F_Jz_out"][spectrogram_mask]
    )[-1])
    metadata = {
        "schema": "xcfc-gw-plot-v1",
        "source_csv": str(flux_path),
        "source_report": str(report_path) if report_path.exists() else None,
        "profile": str(profile_out),
        "spectrogram": str(spectrogram_out),
        "samples_profile": int(np.count_nonzero(selected)),
        "samples_spectrogram": int(np.count_nonzero(spectrogram_mask)),
        "t_profile_code": [float(plotted["t"][0]), float(plotted["t"][-1])],
        "t_spectrogram_code": [
            float(t[spectrogram_mask][0]), float(t[spectrogram_mask][-1])
        ],
        "centered_derivatives_only_in_spectrogram": True,
        "profile_flux_and_cumulative_centered_only": True,
        "centered_duration_code": centered_duration_code,
        "centered_duration_ms": centered_duration_code * T0_MS,
        "source_report_centered_energy_out": report_energy,
        "source_report_centered_Jz_out": report_angular,
        "plotted_centered_energy_out": plotted_energy_out,
        "plotted_centered_Jz_out": plotted_angular_out,
        "source_report_integrals_reproduced": True,
        "input_dt_code_median": median_gap,
        "input_dt_code_max": max_gap,
        "spectrogram_method": "actual_time_trapezoidal_hann_direct_dft",
        "window_semantics": (
            "trailing actual-time windows over centered-derivative waveform "
            "samples; the overall estimator is not causal"
        ),
        "detrending": "actual-time-weighted linear least squares per polarization",
        "window_code": float(spec["actual_window_code"]),
        "overlap_fraction": float(args.overlap),
        "hop_code": float(spec["hop_code"]),
        "frequency_bins": int(spec["frequency_bins"]),
        "window_point_count_min": int(np.min(spec["point_counts"])),
        "window_point_count_max": int(np.max(spec["point_counts"])),
        "displayed_window_count": int(window_ends.size),
        "approx_independent_window_count": centered_duration_code
        / float(spec["actual_window_code"]),
        "window_start_code": window_starts.tolist(),
        "window_end_code": window_ends.tolist(),
        "rendered_time_edge_code": rendered_time_edges.tolist(),
        "window_span_code_min": float(np.min(window_spans)),
        "window_span_code_max": float(np.max(window_spans)),
        "true_frequency_resolution_khz": float(spec["true_resolution_khz"]),
        "nominal_frequency_resolution_khz": float(
            spec["nominal_resolution_khz"]
        ),
        "hann_enbw_khz_min": float(np.min(hann_enbw)),
        "hann_enbw_khz_max": float(np.max(hann_enbw)),
        "plotted_frequency_khz": [plotted_fmin, plotted_fmax],
        "conservative_irregular_cadence_nyquist_khz": conservative_nyquist_khz,
        "power_normalization": (
            "P=2*(|H_plus|^2+|H_cross|^2)/sum(dt_i*hann_i^2), "
            "with actual-time trapezoidal/Voronoi weights"
        ),
        "power_scale": "10*log10(P/global_max(P))",
        "db_floor": float(args.db_floor),
        "frequency_axis": args.frequency_scale,
        "campaign_certified": campaign_flag,
        "constraint_source_consistent_all": source_flag,
        "waveform_model": "leading_slow_motion_l2_CFC_mass_quadrupole",
        "waveform_quantity": "distance_scaled_r_times_h_not_detector_strain",
        "markers_code": [
            {"t": float(time_code), "label": label}
            for time_code, label in args.marker
        ],
        "interpretation": (
            "descriptive polarization-summed actual-time DFT; overlapping "
            "trailing windows and a dense frequency grid do not improve the "
            "receipted Rayleigh resolution; this sub-millisecond record gives "
            "an exploratory spectrogram, not a spectral certification. The "
            "model is not wave-zone extraction or a complete ringdown waveform"
        ),
    }
    metadata_out.parent.mkdir(parents=True, exist_ok=True)
    with metadata_out.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(metadata, stream, indent=2, sort_keys=True)
        stream.write("\n")

    print(f"wrote {profile_out}")
    print(f"wrote {spectrogram_out}")
    print(f"wrote {metadata_out}")
    print(
        f"spectrogram: {metadata['samples_spectrogram']} centered samples, "
        f"window={metadata['window_code']:.6g} code, "
        f"true df={metadata['true_frequency_resolution_khz']:.4g} kHz"
    )
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as exc:
        print(f"xcfc_gw_plot: {exc}", file=sys.stderr)
        sys.exit(2)
