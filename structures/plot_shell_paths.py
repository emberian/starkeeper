"""Plot equilibria and limit loads from the curved-shell FE solution."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def rows(path):
    with path.open(newline="") as src:
        return [row for row in csv.DictReader(src)
                if row["section"] == "solid" and row["load"] == "gravity"
                and float(row["R_over_t"]) == 100 and float(row["nu"]) == .3
                and int(row["ntheta"]) == 64 and int(row["nrad_per_layer"]) == 1]


def plot(directory):
    limits = rows(directory / "shell_fem_limits.csv")
    paths = rows(directory / "shell_fem_paths.csv")
    fig, (branch, limit) = plt.subplots(1, 2, figsize=(8.6, 3.5), constrained_layout=True)
    for delta, color in zip((.001, .1, 1.), ("#27558b", "#a64823", "#37816b")):
        curve = [r for r in paths if r["kind"] == "dimple" and float(r["delta_t"]) == delta]
        perfect = next(float(r["perfect_gcrit"]) for r in limits
                       if r["kind"] == "dimple" and float(r["delta_t"]) == delta)
        branch.plot([float(r["pole_deflection_over_t"]) for r in curve],
                    [float(r["g_rho_R_over_E"])/perfect for r in curve],
                    color=color, lw=2, label=rf"$\delta/t={delta:g}$")
    branch.set(xlabel="Additional inward pole deflection / thickness",
               ylabel="Load / perfect-shell critical load", title="Equilibrium paths for a polar dimple")
    for kind, name, color, marker in (("dimple", "Polar dimple", "#27558b", "o"),
                                      ("eigen", "Critical eigenmode", "#a64823", "s")):
        curve = sorted((r for r in limits if r["kind"] == kind), key=lambda r: float(r["delta_t"]))
        limit.semilogx([float(r["delta_t"]) for r in curve], [float(r["kappa"]) for r in curve],
                       label=name, lw=2, marker=marker, ms=4.5, color=color)
    limit.set(xlabel=r"Initial imperfection $\delta/t$", ylabel="Limit load / perfect-shell critical load",
              title="Imperfection sensitivity")
    for axis in (branch, limit):
        axis.spines[["right", "top"]].set_visible(False)
        axis.grid(axis="y", alpha=.18)
        axis.legend(frameon=False, fontsize=9)
    destination = directory / "shell_fem_paths.svg"
    fig.savefig(destination, metadata={"Date": None})
    destination.write_text("\n".join(line.rstrip() for line in destination.read_text().splitlines())+"\n")


if __name__ == "__main__":
    plt.rcParams["svg.hashsalt"] = "curved-shell"
    plt.rcParams["svg.fonttype"] = "none"
    plot(Path(__file__).resolve().parent)
