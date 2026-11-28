#!/usr/bin/env python3
"""Extract accepted solar histories, event times and the Figure 2 comparison."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


LSUN = 3.828e33
MSUN = 1.3271244e26 / 6.67430e-8
RSUN = 6.957e10


def convert(history):
    data = np.atleast_1d(np.genfromtxt(history, skip_header=5, names=True))
    # A restarted history can contain records from the discarded branch.
    keep = []
    next_number = float("inf")
    for i in range(len(data) - 1, -1, -1):
        if data["model_number"][i] < next_number:
            keep.append(i)
            next_number = data["model_number"][i]
    data = data[keep[::-1]]
    return {
        "model_number": data["model_number"].astype(int),
        "age_Gyr": data["star_age"] / 1e9,
        "Mstar_Msun": data["star_mass"],
        "Mbh_Msun": data["bh_mass_g"] / MSUN,
        "Lsurf_Lsun": data["luminosity"],
        "LH_Lsun": 10**data["log_LH"],
        "Lbh_Lsun": data["bh_lum_erg_s"] / LSUN,
        "Teff_K": data["Teff"],
        "R_Rsun": data["radius"],
        "RB_over_R": data["bh_radius_cm"] / (data["radius"] * RSUN),
        "Mcav_over_Mbh": np.divide(data["bh_cavity_g"], data["bh_mass_g"],
                                  where=data["bh_mass_g"] > 0, out=np.zeros(len(data))),
        "T_inner_K": 10**data["log_center_T"],
        "rho_inner_g_cm3": 10**data["log_center_Rho"],
        "X_center": data["center_h1"],
        "Y_surface": data["surface_he4"],
        "convective_mass_fraction": data["bh_conv_mass_frac"],
        "diffusion_to_crossing_ratio": data["bh_trap_ratio"],
        "first_face_over_RB": data["bh_first_face_div_RB"],
    }


def first_cross(values, level, quantity):
    idx = np.flatnonzero((values[:-1] < level) & (values[1:] >= level))
    if not len(idx):
        return None
    i = idx[0]
    return np.interp(level, values[i:i+2], quantity[i:i+2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, help="directory containing seed10 and seed8")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    results = args.output / "results"
    figures = args.output / "figures"
    results.mkdir(exist_ok=True, parents=True)
    figures.mkdir(exist_ok=True, parents=True)
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), sharex="col", layout="constrained")
    ref = np.genfromtxt(results / "solar_bellinger_fig2.csv", names=True, dtype=None,
                        encoding=None, delimiter=",")
    colors = {"photosphere": "#253955", "hydrogen": "#d55e00", "accretion": "#007c72"}
    events = []
    for j, exp in enumerate((10, 8)):
        track = convert(args.runs / f"seed{exp}" / "LOGS/history.data")
        with (results / f"solar_seed_1e-{exp}.csv").open("w", newline="") as out:
            w = csv.writer(out, lineterminator="\n")
            w.writerow(track)
            w.writerows([f"{v:.10g}" for v in row] for row in zip(*track.values()))
        age = track["age_Gyr"]
        mass = track["Mbh_Msun"]
        bh = track["Lbh_Lsun"]
        hydrogen = track["LH_Lsun"]
        # During the PMS the hydrogen network can briefly be very faint.
        # Use the established MS after the reference notebook's composition cut.
        ms = np.flatnonzero(track["X_center"] < track["X_center"][0] * 0.995)
        base = ms[0] if len(ms) else len(bh)
        for level, ref_age in [(0.01, 1.8471671056), (1., 2.9697058340)]:
            t = first_cross(bh, level, age)
            events.append((exp, f"Lbh_{level:g}_Lsun", "Gyr", t, ref_age if exp == 10 else None))
        for level, ref_mass in [(0.01, 1.1465268492e-6), (1., 7.2031566031e-5)]:
            ratio = bh[base:] / np.maximum(hydrogen[base:], 1e-300)
            m = first_cross(ratio, level, mass[base:])
            t = first_cross(ratio, level, age[base:])
            events.append((exp, f"Lbh_over_LH_{level:g}", "Msun", m, ref_mass if exp == 10 else None))
            events.append((exp, f"Lbh_over_LH_{level:g}", "Gyr", t, None))
        ax = axes[0, j]
        for key, name in (("Lsurf_Lsun", "photosphere"), ("LH_Lsun", "hydrogen"), ("Lbh_Lsun", "accretion")):
            ax.plot(age, track[key], color=colors[name], label=name.capitalize(), lw=1.7)
            if exp == 10:
                rows = ref[ref["source_term"] == name]
                ax.plot(rows["age_Gyr"], rows["luminosity_Lsun"], color=colors[name], lw=1.1, ls="--")
        ax.set(yscale="log", ylim=(0.003, 60), title=rf"$M_{{\rm BH,0}} = 10^{{-{exp}}}\,M_\odot$")
        ax = axes[1, j]
        ax.plot(age, mass, color="#554272", lw=1.7)
        ax.set(yscale="log", xlabel="Stellar age (Gyr)")
        for panel in axes[:, j]:
            panel.grid(axis="y", color="#cccccc", lw=0.5, alpha=0.6)
            panel.set_xlim(left=0)
    axes[0, 0].set_ylabel(r"Luminosity ($L_\odot$)")
    axes[1, 0].set_ylabel(r"Black hole mass ($M_\odot$)")
    axes[0, 1].legend(fontsize=9)
    axes[0, 0].text(0.04, 0.05, "Dashed: Bellinger et al. (2023)", transform=axes[0, 0].transAxes,
                    fontsize=9)
    fig.savefig(figures / "solar_validation.svg", metadata={"Date": None})
    plt.close(fig)
    with (results / "solar_transitions.csv").open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(("negative_seed_log10_Msun", "crossing", "unit", "this_work", "published_figure_notebook"))
        w.writerows(events)


if __name__ == "__main__":
    main()
