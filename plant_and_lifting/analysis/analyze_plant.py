"""Measure MESA open- and closed-loop response from full-precision per-step track CSVs."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from harmonics import measure, project
from rational import (
    families,
    feedback_poles,
    fit,
    imaginary_axis_crossings,
    leave_one_out,
    step_history,
)
from scipy.signal import find_peaks

OUTPUTS = {
    "Lsurf_Lsun": "log_L",
    "R_Rsun": "log_R",
    "Teff_K": "log_Teff",
    "Tc_K": "log_center_T",
    "rhoc_g_cm3": "log_center_Rho",
    "Lnuc_Lsun": "log_Lnuc",
}
LABELS = [r"$L_{\rm surf}$", r"$R$", r"$T_{\rm eff}$", r"$T_c$", r"$\rho_c$", r"$L_{\rm nuc}$"]
INPUT = {"heat": "L_ext_Lsun", "lift": "mdot_lift_Msun_yr"}
UNITS = [r"$L_\odot$", r"$R_\odot$", "K", "K", r"g cm$^{-3}$", r"$L_\odot$"]


def write_table(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: format(v, ".10g") if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def track(tracks, name):
    arr = np.atleast_1d(np.genfromtxt(tracks / (name + ".csv"), delimiter=",", names=True))
    if np.any(np.diff(arr["star_age"]) <= 0):
        raise ValueError(f"{name} has duplicate or nonmonotone ages")
    return arr


def outputs(table):
    return np.column_stack([10.0 ** table[k] for k in OUTPUTS.values()])


@dataclass
class Pair:
    t: np.ndarray
    values: np.ndarray
    basis: np.ndarray
    mass_delta: np.ndarray
    control_mass: np.ndarray
    control_center_h1: np.ndarray


def pair_data(tracks, case):
    """Subtract a bias-only trajectory on the same chronology, before detrending."""
    driven = track(tracks, case["name"])
    control = track(tracks, case["control"])
    epoch = float(case["t0_yr"])
    t, tc = driven["star_age"] - epoch, control["star_age"] - epoch
    overlap = (t >= tc[0]) & (t <= tc[-1]) & (t >= 0)
    drive = INPUT[case["channel"]]
    ref = outputs(control)
    t = t[overlap]
    driven = driven[overlap]
    interp = lambda y: np.interp(t, tc, y)
    baselines = np.column_stack([interp(y) for y in ref.T])
    u = driven[drive] - interp(control[drive])
    control_mass = interp(control["star_mass"])
    return Pair(
        t,
        np.column_stack([u, outputs(driven) - baselines]),
        baselines,
        driven["star_mass"] - control_mass,
        control_mass,
        interp(control["center_h1"]),
    )


def spectrum(case, pair):
    period = float(case["period_yr"])
    # The run may miss the nominal max_age by a fraction of its last timestep;
    # always take three complete periods without extrapolating a control.
    last_cycle = int(np.floor(pair.t[-1] / period))
    if last_cycle < 4:
        raise ValueError(f"{case['name']} has fewer than three post-onset cycles")
    lo, hi = (last_cycle - 3) * period, last_cycle * period
    stats = measure(pair.t, pair.values, period, last_cycle)
    reference = project(pair.t, pair.basis, period, lo, hi)[0]
    if case["channel"] == "lift":
        mass = measure(
            pair.t, np.column_stack([pair.values[:, 0], pair.mass_delta]), period, last_cycle
        )["response"][0]
        # G_M(s) = -1/s. Normalizing by this checks units, phase and mass accounting.
        mass_check = mass * (-2j * np.pi / period)
    else:
        mass_check = np.nan + 1j * np.nan
    rows = []
    window = (pair.t >= lo) & (pair.t <= hi)
    for j, name in enumerate(OUTPUTS):
        h = stats["response"][j]
        spread = stats["cycle_spread"][j] / max(abs(h), 1e-300)
        amplitude = stats["output_amplitude"][j]
        reference_floor = max(
            abs(reference[j]), 32 * np.finfo(float).eps * np.max(pair.basis[:, j])
        )
        quality = "repeatable"
        if amplitude <= reference_floor:
            quality = "below_reference_harmonic"
        elif spread >= 1:
            quality = "below_cycle_scatter"
        elif spread > 0.25:
            quality = "changes_between_cycles"
        elif stats["second_to_fundamental"][j] > 0.25:
            quality = "large_second_harmonic"
        rows.append(
            {
                "run": case["name"],
                "period_yr": period,
                "output": name,
                "quality": quality,
                "bias": float(case["bias"]),
                "commanded_amplitude": float(case["amplitude"]),
                "measured_amplitude": stats["input_amplitude"],
                "input_phase_deg": stats["input_phase_deg"],
                "gain": abs(h),
                "phase_deg": np.angle(h, deg=True),
                "real": h.real,
                "imag": h.imag,
                "output_amplitude": stats["output_amplitude"][j],
                "max_cycle_spread_fraction": spread,
                "second_to_fundamental": stats["second_to_fundamental"][j],
                "residual_rms": stats["rms_residual"][j],
                "bias_track_harmonic": abs(reference[j]),
                "mass_integrator_gain": abs(mass_check),
                "mass_integrator_phase_deg": np.angle(mass_check, deg=True),
                "fit_start_yr": lo,
                "fit_end_yr": hi,
                "control_start": np.interp(lo, pair.t, pair.basis[:, j]),
                "control_end": np.interp(hi, pair.t, pair.basis[:, j]),
                "control_M_mid_Msun": np.interp((lo + hi) / 2, pair.t, pair.control_mass),
                "control_Xc_mid": np.interp((lo + hi) / 2, pair.t, pair.control_center_h1),
                "max_dt_over_P": np.max(np.diff(pair.t[window])) / period,
            }
        )
    return rows


def feedback(tracks, case, ref):
    tr = track(tracks, case["name"])
    t = tr["star_age"] - float(case["t0_yr"])
    intended_target = float(case["target_factor"]) * ref
    target_history = 10.0 ** tr["log_L"] * np.exp(-tr["ctrl_error"])
    target = np.median(target_history)
    e = np.expm1(tr["ctrl_error"])
    dt = np.diff(t, prepend=0)
    u = tr[INPUT["lift"]]
    # Report resolved excursions relative to the imposed step. Tiny mesh
    # wiggles can change sign many times without exciting the thermal mode.
    threshold = 0.05 * abs(1 - float(case["target_factor"]))
    p = find_peaks(e, prominence=threshold)[0]
    n = find_peaks(-e, prominence=threshold)[0]
    tail = t >= 0.75 * t[-1]
    return (
        {
            "run": case["name"],
            "tau_yr": float(case["tau_yr"]),
            "span_yr": t[-1],
            "target_Lsun": target,
            "target_minus_nominal_Lsun": target - intended_target,
            "max_fractional_target_spread": np.max(abs(target_history / target - 1)),
            "initial_error_frac": e[0],
            "min_error_frac": np.min(e),
            "max_error_frac": np.max(e),
            "final_error_frac": e[-1],
            "final_quarter_peak_to_peak": np.ptp(e[tail]),
            "floor_time_fraction": np.average(u <= 0, weights=dt),
            "final_mass_Msun": tr["star_mass"][-1],
            "max_rate_Msun_yr": max(u),
            "last_quarter_rate_Msun_yr": np.average(u[tail], weights=dt[tail]),
            "prominence_fraction": threshold,
            "maxima": len(p),
            "minima": len(n),
            "median_peak_period_yr": np.median(np.diff(t[p])) if len(p) > 1 else np.nan,
        },
        (t, e, u),
    )


def rms_weighted(t, error):
    return np.sqrt(np.trapezoid(np.abs(error) ** 2, t) / (t[-1] - t[0]))


def step_transform(pair, channel, period, end_fraction):
    """Transform the empirical step derivative, continuing its terminal slope for lifting."""
    use = pair.t <= end_fraction * pair.t[-1]
    t = pair.t[use]
    scale = np.median(pair.values[use, 0])
    if not np.isfinite(scale) or scale == 0:
        raise ValueError("independent step has zero applied increment")
    y = pair.values[use, 1:] / scale
    dt = np.diff(t)
    mid = (t[:-1] + t[1:]) / 2
    slope = np.zeros(y.shape[1])
    if channel == "lift":
        # Permanent mass loss leaves a nearly constant late d(output)/dt.
        # The Fourier transform of that causal slope is slope/(i omega).
        late = t >= 0.75 * t[-1]
        wt = np.sqrt(np.gradient(t[late]))
        slope = np.polyfit(t[late] - t[-1], y[late], 1, w=wt)[0]
    s = 2j * np.pi / period
    integral = dt * np.exp(-s * mid) * np.sinc(dt / period)
    # Treat the first measured difference as the prompt jump. A cosine taper
    # reduces truncation ripple from secular differences at the end.
    taper = 0.5 + 0.5 * np.cos(np.pi * np.clip((mid / t[-1] - 0.75) / 0.25, 0, 1))
    h = np.diff(y, axis=0) / dt[:, None] - slope
    return y[0] + slope * np.exp(-s * t[0]) / s + (taper * integral) @ h


def model_fits(rows, channel, pair, pulse):
    selects = [
        r
        for r in rows
        if r["output"] == "Lsurf_Lsun"
        and r["quality"] == "repeatable"
        and r["run"] == channel + "_" + str(int(r["period_yr"]))
    ]
    selects.sort(key=lambda r: r["period_yr"])
    if len(selects) < 3:
        return [], None
    p = np.array([r["period_yr"] for r in selects])
    h = np.array([complex(r["real"], r["imag"]) for r in selects])
    results, models = [], []
    for model in families(channel):
        if len(p) <= model.npoles + len(model.zeros) + 1:
            continue
        params, scatter = fit(model, p, h)
        cv, loo = leave_one_out(model, p, h, params)
        time_count = 1 if model.resonant else model.npoles
        pole_times = np.sort(1e6 * 10 ** loo[:, 1 : 1 + time_count], axis=1)
        zero_times = np.sort(
            1e6 * 10 ** loo[:, 1 + model.npoles :] * np.asarray(model.zeros), axis=1
        )
        predicted = step_history(model, params, pair.t, pair.values[:, 0])
        relative = rms_weighted(pair.t, predicted - pair.values[:, 1]) / rms_weighted(
            pair.t, pair.values[:, 1]
        )
        pulse_pred = step_history(model, params, pulse.t, pulse.values[:, 0])
        pulse_relative = rms_weighted(pulse.t, pulse_pred - pulse.values[:, 1]) / rms_weighted(
            pulse.t, pulse.values[:, 1]
        )
        num, den = model.polynomials(params)
        poles, zeros = np.roots(den), np.roots(num)
        separation = [abs(p - z) / max(abs(p), abs(z)) for p in poles if p != 0 for z in zeros]
        crossings = (
            imaginary_axis_crossings(model, params, pair.control_mass[0], 0.998 * pair.basis[0, 0])
            if channel == "lift"
            else []
        )
        time_parameters = np.r_[params[1 : 1 + time_count], params[1 + model.npoles :]]
        bound_hit = np.any((time_parameters < -5.999) | (time_parameters > 3.999))
        results.append(
            {
                "channel": channel,
                "family": model.label,
                "n_periods": len(p),
                "shortest_period_yr": p.min(),
                "longest_period_yr": p.max(),
                "gain_K": 10.0 ** params[0],
                "pole_times_yr": "|".join(
                    f"{x:.7g}" for x in sorted(1e6 * 10 ** params[1 : 1 + time_count])
                ),
                "pole_damping_ratio": 10.0 ** params[2] if model.resonant else "",
                "poles_per_Myr": "|".join(f"{v:.7g}" for v in poles),
                "zeros_per_Myr": "|".join(f"{v:.7g}" for v in zeros),
                "min_pole_zero_fractional_separation": min(separation) if separation else "",
                "time_search_bound_hit": bool(bound_hit),
                "axis_crossing_tau_yr": "|".join(f"{tau:.6g}" for tau, _ in crossings),
                "axis_crossing_period_yr": "|".join(f"{period:.6g}" for _, period in crossings),
                "loo_pole_damping_min": 10.0 ** loo[:, 2].min() if model.resonant else "",
                "loo_pole_damping_max": 10.0 ** loo[:, 2].max() if model.resonant else "",
                "signed_zero_times_yr": "|".join(
                    f"{z * x:.7g}"
                    for z, x in zip(model.zeros, 1e6 * 10 ** params[1 + model.npoles :])
                ),
                "complex_relative_rms": scatter,
                "held_frequency_relative_rms": cv,
                "loo_pole_range_yr": "|".join(
                    f"{v.min():.6g}..{v.max():.6g}" for v in pole_times.T
                ),
                "loo_signed_zero_range_yr": "|".join(
                    f"{v.min():.6g}..{v.max():.6g}" for v in zero_times.T
                ),
                "independent_step_relative_rms": relative,
                "independent_pulse_relative_rms": pulse_relative,
            }
        )
        models.append((model, params, predicted))
    if not results:
        return [], None
    idx = np.argmin([r["held_frequency_relative_rms"] for r in results])
    return results, (models[idx], results[idx])


def bode_figure(root, rows, channel):
    fig, ax = plt.subplots(3, 4, figsize=(12, 7.4), layout="constrained", sharex=True)
    for j, (key, label) in enumerate(zip(OUTPUTS, LABELS)):
        a, b = ax[j // 2, 2 * (j % 2) : 2 * (j % 2) + 2]
        group = sorted(
            [
                r
                for r in rows
                if r["output"] == key and r["run"] == f"{channel}_{int(r['period_yr'])}"
            ],
            key=lambda r: r["period_yr"],
        )
        if not group:
            continue
        p = np.array([r["period_yr"] for r in group])
        gain = np.array([r["gain"] for r in group])
        phase = np.array([r["phase_deg"] for r in group])
        ok = np.array([r["quality"] == "repeatable" for r in group])
        for q, y in ((a, gain), (b, phase)):
            for k in range(1, len(p)):
                if ok[k - 1] and ok[k] and (q is a or abs(y[k] - y[k - 1]) <= 180):
                    q.plot(p[k - 1 : k + 1], y[k - 1 : k + 1], color="#14635e", lw=1.35)
            q.scatter(p[ok], y[ok], s=19, color="#14635e", zorder=3)
            q.scatter(p[~ok], y[~ok], s=22, marker="o", facecolors="none", edgecolors="#b86436")
            q.set_xscale("log")
            q.grid(alpha=0.22)
        a.set_yscale("log")
        a.set_title(f"{label}   gain ({UNITS[j]} / input)", loc="left", fontsize=9.5)
        b.set_title(label + "   phase (deg)", loc="left", fontsize=10)
        b.set_ylim(-190, 190)
        b.set_yticks([-180, -90, 0, 90, 180])
    fig.supxlabel("Forcing period (yr)")
    unit = r"$L_\odot$" if channel == "heat" else r"$M_\odot\,\mathrm{yr}^{-1}$"
    fig.suptitle(
        f"Response to {'deposited heat' if channel == 'heat' else 'positive mass removal'} per {unit}",
        ha="left",
        x=0.01,
        fontsize=14,
    )
    savefig(root, fig, "bode_" + channel)


def savefig(root, fig, name):
    fig.savefig(root / "figures" / (name + ".svg"), metadata={"Date": None}, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="plant_and_lifting directory")
    args = parser.parse_args()
    root = args.root.resolve()
    tracks = root / "tracks" / "plant"
    with (root / "plant" / "cases.csv").open() as f:
        cases = list(csv.DictReader(f))
    (root / "figures").mkdir(exist_ok=True)
    mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "solar-response", "font.size": 9})
    fit_rows, step_rows, feedback_rows, sensitivity_rows, step_spectra = [], [], [], [], []
    step_fig, sax = plt.subplots(1, 2, figsize=(9.2, 3.3), layout="constrained")
    lift_model = None
    for i, channel in enumerate(INPUT):
        all_rows = []
        for c in cases:
            if (
                c["channel"] == channel
                and c["period_yr"]
                and float(c["period_yr"]) > 0
                and c["control"]
                and c["name"].startswith(channel + "_")
            ):
                all_rows.extend(spectrum(c, pair_data(tracks, c)))
        rows = [r for r in all_rows if r["run"] == f"{channel}_{int(r['period_yr'])}"]
        sensitivity_rows.extend(r for r in all_rows if r not in rows)
        write_table(root / ("bode_" + channel + ".csv"), rows)
        bode_figure(root, rows, channel)
        c = next(c for c in cases if c["name"] == "step_" + channel)
        pair = pair_data(tracks, c)
        for period in sorted({r["period_yr"] for r in rows}):
            extrap = step_transform(pair, channel, period, 1.0)
            shorter = step_transform(pair, channel, period, 0.67)
            observed = {
                r["output"]: complex(r["real"], r["imag"]) for r in rows if r["period_yr"] == period
            }
            for j, key in enumerate(OUTPUTS):
                h = extrap[j]
                step_spectra.append(
                    {
                        "channel": channel,
                        "period_yr": period,
                        "output": key,
                        "step_gain": abs(h),
                        "step_phase_deg": np.angle(h, deg=True),
                        "step_minus_sine_over_sine": abs(h / observed[key] - 1),
                        "shorten_window_fraction": abs(shorter[j] - h) / max(abs(h), 1e-300),
                        "step_max_dt_over_period": np.max(np.diff(pair.t)) / period,
                        "step_span_over_period": pair.t[-1] / period,
                    }
                )
        pc = next(c for c in cases if c["name"] == "pulse_" + channel)
        pulse = pair_data(tracks, pc)
        r, best = model_fits(rows, channel, pair, pulse)
        fit_rows.extend(r)
        for probe, data in (("step", pair), ("pulse", pulse)):
            for j, name in enumerate(OUTPUTS, start=1):
                response = data.values[:, j]
                imax = np.argmax(abs(response))
                step_rows.append(
                    {
                        "channel": channel,
                        "probe": probe,
                        "output": name,
                        "first_yr": data.t[0],
                        "first_difference": response[0],
                        "peak_yr": data.t[imax],
                        "peak_difference": response[imax],
                        "end_yr": data.t[-1],
                        "end_difference": response[-1],
                    }
                )
        a = sax[i]
        a.plot(pair.t, pair.values[:, 1], label="MESA step minus bias", color="#14635e", lw=1.6)
        if best:
            (model, params, predicted), row = best
            a.plot(pair.t, predicted, "--", label="Harmonic fit", color="#a34b26", lw=1.35)
            if channel == "lift":
                lift_model = model, params
        a.set_xscale("symlog", linthresh=max(1, min(pair.t[pair.t > 0])))
        a.set(
            xlabel="Elapsed time (yr)",
            ylabel=r"$\delta L_{\rm surf}$ ($L_\odot$)",
            title="Deposited heat" if channel == "heat" else "Mass removal",
        )
        a.grid(alpha=0.22)
        a.legend(fontsize=8)
    savefig(root, step_fig, "step_response")
    write_table(root / "probe_sensitivity.csv", sensitivity_rows)
    write_table(root / "plant_models.csv", fit_rows)
    write_table(root / "step_response.csv", step_rows)
    write_table(root / "step_frequency_check.csv", step_spectra)
    prep = track(tracks, "prep")[-1]
    ref = 10.0 ** prep["log_L"]
    fig, aa = plt.subplots(2, 1, figsize=(8, 5), layout="constrained", sharex=True)
    for case in cases:
        if case["name"].startswith("feedback_"):
            row, (t, e, u) = feedback(tracks, case, ref)
            if lift_model:
                tau = float(case["tau_yr"])
                dt = float(case["dt_max_yr"])
                poles, discrete = feedback_poles(
                    *lift_model, tau, prep["star_mass"], row["target_Lsun"], dt
                )
                dominant = poles[np.argmax(poles.real)]
                row.update(
                    linear_fit_family=lift_model[0].label,
                    fit_dominant_real_per_Myr=dominant.real,
                    fit_dominant_abs_imag_per_Myr=abs(dominant.imag),
                    fit_sampled_dt_yr=dt,
                    fit_sampled_spectral_radius=max(abs(discrete)),
                )
            feedback_rows.append(row)
            label = f"{float(case['tau_yr']) / 1e6:g} Myr"
            aa[0].plot(t / 1e6, 100 * e, label=label)
            aa[1].plot(t / 1e6, 1e9 * u, label=label)
    aa[0].set_ylabel("Setpoint error (%)")
    aa[1].set(xlabel="Elapsed time (Myr)", ylabel=r"Lift ($10^{-9}\,M_\odot$ yr$^{-1}$)")
    aa[0].legend(title=r"$\tau_c$", ncol=4)
    for a in aa:
        a.set_xscale("symlog", linthresh=0.01)
        a.grid(alpha=0.22)
    savefig(root, fig, "plant_feedback")
    write_table(root / "feedback_summary.csv", feedback_rows)


if __name__ == "__main__":
    main()
