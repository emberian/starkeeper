"""Extract cooling histories from r26.04.1 host output directories and plot them."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.lib.recfunctions import append_fields
from scipy.integrate import quad


def read_history(path):
    lines = path.read_text().splitlines()
    tracks = np.genfromtxt(lines[5:], names=True)
    # A restarted MESA history can supersede model numbers further up the file.
    accepted = []
    for row in tracks:
        while accepted and row["model_number"] <= accepted[-1]["model_number"]:
            accepted.pop()
        accepted.append(row)
    return np.array(accepted)


def write_csv(path, data):
    np.savetxt(path, np.column_stack([data[key] for key in data.dtype.names]),
               delimiter=",", header=",".join(data.dtype.names), comments="", fmt="%.12g")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hosts", type=Path, help="directory with jupiter and brown_dwarf runs")
    parser.add_argument("output", type=Path, help="directory containing results and figures")
    args = parser.parse_args()
    results = args.output / "results"
    figures = args.output / "figures"
    results.mkdir(exist_ok=True, parents=True)
    figures.mkdir(exist_ok=True, parents=True)
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7.1, 7.3), layout="constrained")
    plt.rcParams["svg.hashsalt"] = "cold-hosts"
    models = [("jupiter", "1 Jupiter mass, isolated", "#00699b", "-"),
              ("brown_dwarf", "30 Jupiter masses", "#9e4817", "-")]
    if (args.hosts / "jupiter_irradiated/jupiter_irradiated_4p57Gyr.mod").is_file():
        models.append(("jupiter_irradiated", "1 Jupiter mass, irradiated", "#348754", "--"))
    for name, label, color, linestyle in models:
        data = read_history(args.hosts / name / "LOGS" / "history.data")
        hot_history = args.hosts / name / "HOT_LOGS/history.data"
        if hot_history.is_file():
            hot = read_history(hot_history)
            data = np.concatenate([hot[hot["star_age"] < data["star_age"][0]], data])
        if not np.isclose(data["star_age"][-1], 4.57e9, atol=1.0, rtol=0):
            raise ValueError(f"{name} did not reach the requested age")
        absorbed_flux = np.zeros(len(data))
        if name == "jupiter_irradiated":
            absorbed_flux[data["star_age"] > 1e8] = 6.613
        r_fit = data["radius_cm"] / 100
        r_ph = r_fit.copy()
        if name == "jupiter":
            # Hydrostatic thickness in the same plane-parallel, fixed-opacity
            # grey atmosphere. For the cold molecular layer, dP/P = d(tau)/tau.
            mu = 1 / (0.7155 / 2 + 0.2703 / 4 + 0.0142 / 16)
            gravity = data["star_mass"] * 1.3271244e20 / r_fit**2
            integral, _ = quad(lambda tau: (.75 * (tau + 2/3))**.25 / tau, 2/3, 32)
            # The first 100 Myr were fitted at tau = 2/3.
            deep = data["star_age"] > 1e8
            r_ph[deep] += (1.380649e-23 * data["Teff"][deep] * integral
                           / (mu * 1.66053906660e-27 * gravity[deep]))
        intrinsic_w = data["luminosity_ergs_s"] / 1e7 - 4 * np.pi * r_fit**2 * absorbed_flux
        intrinsic_flux = intrinsic_w / (4 * np.pi * r_ph**2)
        intrinsic_k = (np.where(intrinsic_flux >= 0, intrinsic_flux, np.nan) / 5.670374419e-8)**0.25
        data = append_fields(data, ["estimated_photosphere_R_m", "absorbed_flux_W_m2",
                                     "intrinsic_L_W", "intrinsic_T_K"],
                             [r_ph, absorbed_flux, intrinsic_w, intrinsic_k], usemask=False)
        write_csv(results / f"host_{name}_cooling.csv", data)
        x = data["star_age"] / 1e9
        visible = x >= 1e-4
        ys = (r_ph / 6.9911e7, intrinsic_w, intrinsic_k)
        for ax, y in zip(axes, ys):
            ax.plot(x[visible], y[visible], label=label, color=color, ls=linestyle, lw=1.7)
    reference_path = args.hosts / "reference_jupiter/LOGS/history.data"
    if reference_path.is_file():
        write_csv(results / "host_jupiter_early_timestep_reference.csv", read_history(reference_path))
    # Volume-mean 1 bar radius and Cassini internal heat flux (Li et al. 2018).
    r_mean_m = 6.9911e7
    flux = 7.485
    sigma = 5.670374419e-8
    reference = (1, 4 * np.pi * r_mean_m**2 * flux, (flux / sigma)**0.25)
    for ax, y in zip(axes, reference):
        ax.scatter(4.57, y, marker="x", color="black", label="Jupiter reference", zorder=4)
        ax.grid(alpha=.2)
        ax.set_xscale("log")
    axes[0].set_ylabel("Radius / Jupiter mean radius")
    axes[0].legend(fontsize=9)
    axes[1].set_yscale("log")
    axes[1].set_ylabel("Intrinsic luminosity (W)")
    axes[2].set_yscale("log")
    axes[2].set_ylabel("Intrinsic effective temperature (K)")
    axes[2].set_xlabel("Age since model creation (Gyr)")
    fig.savefig(figures / "host_cooling.svg", metadata={"Date": None})


if __name__ == "__main__":
    main()
