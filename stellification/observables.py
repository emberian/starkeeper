"""Postprocess r26.04.1 matrix CSVs and the cold Jovian MESA profile.

Run python stellification/observables.py from the checkout. Use --cold-only to
regenerate the rigid-rotation sweep before matrix evolution. Moon orbits are
fixed circles at JPL mean semimajor axes (ssd.jpl.nasa.gov/sats/elem/sep.html).
For the brown dwarf the four distances are hypothetical comparison orbits.
Angular size and orbit crossings use the reported MESA radius. For a deep
atmospheric matching point (Eddington tau_factor > 1) r26.04.1 reports the
outer mesh radius, and Teff from its emergent flux. The physical photosphere
lies higher. A matching-radius crossing can occur after actual atmosphere
contact. The inverse-square radial bolometric flux depends only on luminosity.
A_BOND is a common bolometric scenario, not a measured spectral albedo.
T_eq assumes unit infrared emissivity and complete redistribution. The second
temperature adds a constant unobscured modern Sun at 5.204 au to the host;
it omits eclipses, tides, atmospheric transfer, and evolving stellar flux.
The 273.15--373.15 K band is a flux diagnostic at one atmosphere. Real moons
have different surfaces, pressures, spectra, heat transport and orbits.
For historical comparison the Fogg (1989, JBIS 42, 587, Eqs. 6-7 & Fig. 1)
column applies his inverse-square host irradiance, 50.7 W/m² of sunlight
and redistribution divisor 2. His proposed terraforming band is 216--277 K.

The equatorial rotation diagnostic fixes the rigid-body period at 9.925 hr
even for expanded models. The reference ISCO is Schwarzschild, with
r_ISCO = 6 GM/c^2 and j_ISCO = sqrt(12) GM/c (Bellinger et al. 2023,
sec. 4.4). The track table also compares the prograde ISCO at the model's
BH spin (Bardeen, Press & Teukolsky 1972, Eqs. 2.13, 2.21). j_eq is an
upper bound for rigid rotation at the Bondi surface. Turbulent angular
momentum is unspecified.

All times are relative to insertion and end with the available MESA track.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
G, C, SIGMA = 6.67430e-11, 299792458., 5.670374419e-8
L_SUN, R_SUN, R_J_MEAN, AU = 3.828e26, 6.957e8, 6.9911e7, 149597870700.
PERIOD_S = 9.925 * 3600.
OMEGA = 2 * np.pi / PERIOD_S
A_BOND = .30
F_SOLAR = L_SUN / (4 * np.pi * (5.204 * AU)**2)
MOONS = {"Io": 421800e3, "Europa": 671100e3, "Ganymede": 1070400e3, "Callisto": 1882700e3}
TEMP_BAND = (273.15, 373.15)
SEEDS = {"1e18": 1e18, "ceres": 9.38e20, "1e22": 1e22}
SEED_LABELS = {"1e18": r"$10^{18}$ kg", "ceres": "Ceres mass", "1e22": r"$10^{22}$ kg"}
CLOSURES = {"eddington": "Eddington", "bellinger": "Convective cap",
            "trapped": "Photon trapping", "spin": "Thin-disc spin"}
COLORS = {"eddington": "#2166ac", "bellinger": "#d95f02", "trapped": "#1b816e", "spin": "#6a51a3"}
STYLES = {"eddington": "-", "bellinger": "--", "trapped": "-.", "spin": ":"}
TRACK_NAME = re.compile(r"matrix_(jupiter|brown_dwarf)_(1e18|ceres|1e22)_(eddington|bellinger|trapped|spin)")


def write_rows(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            writer.writerow("" if x is None or (isinstance(x, float) and np.isnan(x))
                            else f"{x:.15g}" if isinstance(x, (float, np.floating)) else x for x in row)


def irradiation(lum_lsun, r_over_a, distance_m, extra_flux=0.):
    """Flux normal to the radius and gray, globally redistributed temperature.

    The uniform-radiance photosphere subtends a disk. A small spherical moon
    intercepts pi times its radius squared from each incident direction. Its
    illuminated cross-section therefore samples 2/(1+cos(alpha)) times the
    radial flux, where sin(alpha)=R/a. Include only exterior points.
    """
    if np.any(np.asarray(r_over_a) > 1.):
        raise ValueError("the model surface has crossed the moon")
    radial = lum_lsun * L_SUN / (4 * np.pi * distance_m**2)
    disk_factor = 2 / (1 + np.sqrt((1 - r_over_a) * (1 + r_over_a)))
    teq = ((1 - A_BOND) * (disk_factor * radial + extra_flux) / (4 * SIGMA))**.25
    return radial, teq


def exterior_samples(time, luminosity, relative_radius):
    """Clip at first contact using linear R(t) and log-linear L(t)."""
    inside = np.flatnonzero(relative_radius >= 1.)
    if not len(inside):
        return time, luminosity, relative_radius, False
    i = inside[0]
    if i == 0:
        return time[:0], luminosity[:0], relative_radius[:0], True
    w = (1 - relative_radius[i - 1]) / (relative_radius[i] - relative_radius[i - 1])
    end_t = time[i - 1] + w * (time[i] - time[i - 1])
    end_l = np.exp((1 - w) * np.log(luminosity[i - 1]) + w * np.log(luminosity[i]))
    return np.r_[time[:i], end_t], np.r_[luminosity[:i], end_l], np.r_[relative_radius[:i], 1.], True


def band_intervals(time, teq, bounds=TEMP_BAND):
    """Crossings use log-linear temperature between consecutive model samples."""
    lo, hi = np.log(bounds)
    log_t = np.log(teq)
    spans = []
    for i, (a, b) in enumerate(zip(log_t, log_t[1:])):
        if max(a, b) < lo or min(a, b) > hi:
            continue
        left, right = 0., 1.
        if a != b:
            edges = sorted(((lo - a) / (b - a), (hi - a) / (b - a)))
            left, right = max(left, edges[0]), min(right, edges[1])
        if right <= left:
            continue
        dt = time[i + 1] - time[i]
        start = time[i] if left == 0. else time[i] + left * dt
        end = time[i + 1] if right == 1. else time[i] + right * dt
        if end <= start:
            continue
        if spans and spans[-1][1] == start:
            spans[-1][1] = end
        else:
            spans.append([start, end])
    return spans


def circularization(mass, rb_m):
    """Equatorial rigid flow, Schwarzschild comparison from Bellinger Eq. 6."""
    j = OMEGA * rb_m**2
    rg = G * mass / C**2
    rcirc = j**2 / (G * mass)
    return rcirc / (6 * rg), j / (np.sqrt(12.) * rg * C)


def kerr_isco(spin):
    """Prograde r_ISCO in GM/c² and j_ISCO in GM/c, including the a*=1 limit."""
    if np.any((spin < 0) | (spin > 1)):
        raise ValueError("expected prograde dimensionless spin in [0, 1]")
    z1 = 1 + np.cbrt((1 - spin) * (1 + spin)) * (np.cbrt(1 + spin) + np.cbrt(1 - spin))
    z2 = np.sqrt(3 * spin**2 + z1**2)
    r = 3 + z2 - np.sqrt(np.maximum(0., (3 - z1) * (3 + z1 + 2*z2)))
    j = 2 * (1 + 2 * np.sqrt(3*r - 2)) / (3 * np.sqrt(3.))
    return r, j


def cold_rotation(profile_path, results):
    with profile_path.open() as stream:
        for line in stream:
            cols = line.split()
            if "zone" in cols and "csound" in cols:
                break
        else:
            raise ValueError(f"missing csound in {profile_path}")
        rows = [r.split() for r in stream if r.strip()]
    core = max(rows, key=lambda r: int(r[cols.index("zone")]))
    cs = float(core[cols.index("csound")].replace("D", "E")) * .01
    masses = np.unique(np.r_[np.geomspace(1e16, 1e26, 161), list(SEEDS.values())])
    rb = 2 * G * masses / cs**2
    rcirc, jrat = circularization(masses, rb)
    write_rows(results / "rotation_cold.csv",
               ["M_BH_kg", "central_csound_m_s", "R_B_m", "r_circ_over_r_ISCO", "j_over_j_ISCO"],
               zip(masses, np.full_like(masses, cs), rb, rcirc, jrat))
    return masses, rcirc, jrat


def load_tracks(results):
    tracks = {}
    for path in sorted(results.glob("matrix_*.csv")):
        match = TRACK_NAME.fullmatch(path.stem)
        if match is None:
            continue
        d = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
        if not len(d):
            raise ValueError(f"empty track {path}")
        if np.any(np.diff(d["elapsed_yr"]) < 0):
            raise ValueError(f"backwards time in {path}")
        for name in ("L_surface_Lsun", "R_surface_Rsun", "Teff_K"):
            if np.any(~np.isfinite(d[name]) | (d[name] <= 0)):
                raise ValueError(f"invalid {name} in {path}")
        tracks[match.groups()] = d
    return tracks


def moon_tables(tracks, results):
    # Keep one wide file, indexed by accepted model. A blank means a prior
    # crossing of the reported radius, after which survival is unmodeled.
    rows, intervals = [], []
    moon_col = ["F_radial_W_m2", "Teq_host_K", "Teq_host_sun_K", "Teq_fogg_K"]
    interval_cols = ["track", "moon", "irradiation", "band_low_K", "band_high_K", "contact_yr", "last_exterior_or_contact_yr",
                     "min_Teq_K", "max_Teq_K", "band_start_yr", "band_end_yr",
                     "band_duration_yr", "start_boundary", "end_boundary", "accepted_models_in_band",
                     "entry_bracket_yr", "exit_bracket_yr"]
    for key, d in tracks.items():
        track = "_".join(key)
        time, luminosity = d["elapsed_yr"], d["L_surface_Lsun"]
        data = []
        for moon, orbit in MOONS.items():
            radii = d["R_surface_Rsun"] * R_SUN / orbit
            ts, ls, rs, contact = exterior_samples(time, luminosity, radii)
            n = np.flatnonzero(radii >= 1.)[0] if contact else len(d)
            flux, eq = irradiation(ls, rs, orbit)
            _, sun_eq = irradiation(ls, rs, orbit, F_SOLAR)
            fogg_eq = ((1 - A_BOND) * (flux + 50.7) / (2 * SIGMA))**.25
            for values in (flux, eq, sun_eq, fogg_eq):
                data.append(np.r_[values[:n], np.full(len(d) - n, np.nan)])
            scenarios = [("host_only", eq, TEMP_BAND), ("host_plus_modern_sun", sun_eq, TEMP_BAND),
                         ("fogg_1989", fogg_eq, (216., 277.))]
            for label, temperatures, band in scenarios:
                common = [track, moon, label, *band, (ts[-1] if len(ts) else time[0]) if contact else None,
                          ts[-1] if len(ts) else None, min(temperatures, default=None), max(temperatures, default=None)]
                spans = band_intervals(ts, temperatures, band)
                if not spans:
                    intervals.append(common + [None, None, 0., "no_measured_duration", "", 0, None, None])
                for start, stop in spans:
                    end_label = ("model_surface" if contact else "track_end") if stop == ts[-1] else "threshold"
                    # A track can cross both thresholds in a single accepted step.
                    # Keep the time brackets and snapshot count alongside that estimate.
                    bracket = []
                    for edge in (start, stop):
                        k = np.searchsorted(time, edge)
                        bracket.append(time[k] - time[k-1] if 0 < k < len(time) and time[k] != edge else 0.)
                    measured = np.count_nonzero((ts[:n] >= start) & (ts[:n] <= stop)
                                                & (temperatures[:n] >= band[0]) & (temperatures[:n] <= band[1]))
                    intervals.append(common + [start, stop, stop - start,
                                               "track_start" if start == ts[0] else "threshold", end_label,
                                               measured, *bracket])
        rows.extend([track, int(number), t, *values] for number, t, *values in
                    zip(d["model_number"], time, *data))
    write_rows(results / "moon_irradiation.csv",
               ["track", "model_number", "elapsed_yr"] + [f"{m}_{c}" for m in MOONS for c in moon_col], rows)
    write_rows(results / "moon_windows.csv", interval_cols, intervals)


def save(fig, path):
    fig.savefig(path, format="svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def time_axis(ax):
    ax.set_xscale("symlog", linthresh=1.)
    ax.grid(alpha=.22, linewidth=.55)


def track_line(ax, x, y, closure):
    ax.plot(x, y, color=COLORS[closure], linestyle=STYLES[closure], linewidth=1.7)
    ax.plot(x[-1], y[-1], ".", color=COLORS[closure], ms=4)


def lightcurves(tracks, figures):
    for host, title in [("jupiter", "Jupiter"), ("brown_dwarf", r"30 $M_{\rm J}$")]:
        selected = [(k, d) for k, d in tracks.items() if k[0] == host]
        if not selected:
            continue
        fig, axs = plt.subplots(3, 3, figsize=(11, 7.5), sharex="col", sharey="row", layout="constrained")
        for (h, seed, closure), d in selected:
            col = list(SEEDS).index(seed)
            values = [d["L_surface_Lsun"], d["Teff_K"], d["R_surface_Rsun"] * R_SUN / R_J_MEAN]
            for ax, y in zip(axs[:, col], values):
                track_line(ax, d["elapsed_yr"], y, closure)
        for col, seed in enumerate(SEEDS):
            axs[0, col].set_title(SEED_LABELS[seed])
            axs[-1, col].set_xlabel("Time since insertion (yr)")
        for row, label in zip(axs, [r"$L_{\rm surf}$ ($L_\odot$)", r"$T_{\rm eff}$ (K)", r"$R_{\rm surf}$ ($R_{\rm J,mean}$)"]):
            row[0].set_ylabel(label)
            for ax in row:
                ax.set_yscale("log")
                time_axis(ax)
        present = {k[2] for k, d in selected}
        handles = [Line2D([], [], color=COLORS[c], linestyle=STYLES[c], label=label)
                   for c, label in CLOSURES.items() if c in present]
        fig.legend(handles=handles, loc="outside lower center", ncols=len(handles), frameon=False)
        fig.suptitle(f"{title}  |  Surface evolution")
        save(fig, figures / f"lightcurve_{host}.svg")


def ceres_plots(tracks, figures):
    items = [(c, tracks["jupiter", "ceres", c]) for c in CLOSURES if ("jupiter", "ceres", c) in tracks]
    if not items:
        return
    n = len(items)
    moon_fig, moon_axes = plt.subplots(1, n, figsize=(3.7*n, 3.8), sharey=True, layout="constrained", squeeze=False)
    int_fig, int_axes = plt.subplots(2, n, figsize=(3.7*n, 5.3), sharey="row", sharex="col", layout="constrained", squeeze=False)
    moon_axes[0, 0].set_ylabel(r"Host-only $T_{\rm eq}$ (K)")
    int_axes[0, 0].set_ylabel("Envelope mass coordinate, q")
    int_axes[1, 0].set_ylabel(r"$R_{\rm B}/R_{\rm surf}$")
    for i, (closure, d) in enumerate(items):
        t = d["elapsed_yr"]
        ax = moon_axes[0, i]
        ax.axhspan(*TEMP_BAND, color="#909090", alpha=.13)
        for (moon, orbit), color in zip(MOONS.items(), ["#a63603", "#0868ac", "#238b45", "#7a5195"]):
            ts, ls, rs, contact = exterior_samples(t, d["L_surface_Lsun"], d["R_surface_Rsun"] * R_SUN / orbit)
            _, eq = irradiation(ls, rs, orbit)
            ax.plot(ts, eq, color=color, label=moon, linewidth=1.8)
            if contact and len(ts):
                ax.plot(ts[-1], eq[-1], marker="x", color=color)
        ax.set(title=CLOSURES[closure], xlabel="Time since insertion (yr)", yscale="log")
        time_axis(ax)
        top, bottom = int_axes[:, i]
        for j in (1, 2):
            lo, hi = d[f"conv_mx{j}_bot"], d[f"conv_mx{j}_top"]
            top.fill_between(t, lo, hi, where=hi>lo, color="#31827a", linewidth=0)
        top.plot(t, d["conv_envelope_fraction"], color="#27373c", lw=1., ls="--")
        top.set(ylim=(-.02, 1.02), title=CLOSURES[closure])
        track_line(bottom, t, d["R_B_cm"] * .01 / (d["R_surface_Rsun"] * R_SUN), closure)
        bottom.set(xlabel="Time since insertion (yr)", yscale="log")
        time_axis(top)
        time_axis(bottom)
    int_fig.suptitle("Ceres-mass seed  |  Two largest convective zones (shaded) and total convective envelope fraction (dashed)")
    moon_fig.suptitle("Galilean orbits  |  Ceres-mass seed, gray Bond albedo 0.30")
    h, l = moon_axes[0, 0].get_legend_handles_labels()
    moon_fig.legend(h, l, loc="outside lower center", ncols=4, frameon=False)
    save(int_fig, figures / "interior_ceres.svg")
    save(moon_fig, figures / "moon_ceres.svg")


def rotation_tracks(tracks, cold, results, figures):
    masses, rcold, jcold = cold
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    ax.loglog(masses, rcold, color="#233f64", label=r"$r_{\rm circ,N}/r_{\rm ISCO}$")
    ax.loglog(masses, jcold, color="#a94f25", linestyle="--", label=r"$j_{\rm eq}/j_{\rm ISCO}$")
    for m in SEEDS.values():
        ax.plot(m, rcold[np.searchsorted(masses, m)], ".", color="#233f64", ms=7)
    ax.set(title="Cold Jupiter core", xlabel="Black hole mass (kg)", ylabel="Ratio")
    ax.legend(frameon=False)
    rows = []
    for key, d in tracks.items():
        if key[0] != "jupiter":
            continue
        mass = d["M_BH_kg"]
        rb = d["R_B_cm"] * .01
        rcirc, jrat = circularization(mass, rb)
        r_isco, j_isco = kerr_isco(d["spin"])
        rows.extend(("_".join(key), int(n), *values) for n, *values in
                    zip(d["model_number"], d["elapsed_yr"], mass, rb, rcirc, jrat, d["spin"],
                        r_isco, rcirc * 6 / r_isco, jrat * np.sqrt(12.) / j_isco))
        if key[1] == "ceres":
            bx.plot(mass, rcirc, color=COLORS[key[2]], linestyle=STYLES[key[2]], label=CLOSURES[key[2]])
    bx.set(title="Evolving Jupiter, Ceres-mass seed", xlabel="Black hole mass (kg)",
           ylabel=r"$r_{\rm circ,N}/r_{\rm ISCO}$", xscale="log", yscale="log")
    if bx.lines:
        bx.legend(frameon=False)
    for a in (ax, bx):
        a.axhline(1., color="0.45", linewidth=.8)
        a.grid(alpha=.2)
    write_rows(results / "rotation_tracks.csv", ["track", "model_number", "elapsed_yr", "M_BH_kg", "R_B_m",
               "r_circ_over_r_ISCO", "j_over_j_ISCO", "prograde_spin", "r_ISCO_spin_over_rg",
               "r_circ_over_r_ISCO_spin", "j_over_j_ISCO_spin"], rows)
    save(fig, figures / "rotation_jupiter.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--figures", type=Path, default=HERE / "figures")
    parser.add_argument("--profile", type=Path, default=HERE / "mesa_jupiter/hosts/jupiter/profile.data")
    parser.add_argument("--cold-only", action="store_true")
    args = parser.parse_args()
    args.results.mkdir(exist_ok=True, parents=True)
    args.figures.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"svg.hashsalt": "jovian-accretion", "svg.fonttype": "none", "font.size": 9})
    cold = cold_rotation(args.profile, args.results)
    if args.cold_only:
        return
    tracks = load_tracks(args.results)
    if not tracks:
        parser.error("no matrix track CSVs found")
    moon_tables(tracks, args.results)
    lightcurves(tracks, args.figures)
    ceres_plots(tracks, args.figures)
    rotation_tracks(tracks, cold, args.results, args.figures)


if __name__ == "__main__":
    main()
