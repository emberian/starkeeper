"""Plot prescribed single-pass, recirculating and cooling-wind yields."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def plot():
    with (HERE / "yield_table.csv").open() as stream:
        table = list(csv.DictReader(stream))
    fig, axs = plt.subplots(1, 3, figsize=(13.4, 4.5), layout="constrained")
    base = [
        r
        for r in table
        if r["mode"] == "infall"
        and r["feed"] == "H"
        and float(r["alpha"]) == 0.03
        and float(r["mdot_edd"]) <= 100
    ]
    for rate, color in [(1.0e-3, "#357789"), (1.0, "#ba622c"), (100.0, "#5d509b")]:
        by_mass = {}
        for r in base:
            mass = float(r["mass_kg"])
            if float(r["mdot_edd"]) == rate and (
                mass not in by_mass or float(r["x_extract"]) < float(by_mass[mass]["x_extract"])
            ):
                by_mass[mass] = r
        xx = sorted(by_mass)
        floor = 1.0e-17
        raw = [float(by_mass[m]["X_nonH_wind"]) for m in xx]
        axs[0].loglog(xx, [max(v, floor) for v in raw], ".-", color=color, label=f"{rate:g}")
        limited = [m for m, v in zip(xx, raw) if v < floor]
        axs[0].plot(limited, [floor] * len(limited), "v", color=color, markersize=5)
    axs[0].axhline(floor, color="#737373", linewidth=0.6, linestyle=":")
    axs[0].set_ylim(0.52e-17, 2.0e-12)
    axs[0].set(
        xlabel="Black-hole mass (kg)",
        ylabel="Ejected mass fraction outside ¹H",
        title="Single pass from pure H",
    )
    axs[0].legend(title="Eddington ratio", frameon=False)
    for feed, color in [("H", "#357789"), ("He", "#ba622c"), ("Jovian", "#5d509b")]:
        points = sorted(
            [
                r
                for r in table
                if r["mode"] == "torus"
                and r["feed"] == feed
                and float(r["mass_kg"]) == 1.0e21
                and float(r["mdot_edd"]) == 1
                and float(r["alpha"]) == 0.03
            ],
            key=lambda r: float(r["boost"]),
        )
        resolved = [
            r for r in points if r["resolved_delta"] == "True" and float(r["delta_X_A12"]) > 0
        ]
        axs[1].loglog(
            [float(r["hold_s"]) for r in resolved],
            [float(r["delta_X_A12"]) for r in resolved],
            "o-",
            color=color,
            label=feed,
        )
    axs[1].set(
        xlabel="Proper hold time (s)",
        ylabel=r"New $A\geq12$ mass per kg ejected",
        title=r"Held near 0.8 GK, $10^{21}$ kg",
    )
    axs[1].legend(frameon=False)
    hot = sorted(
        [
            r
            for r in table
            if r["mode"] == "NSE_infall"
            and r["feed"] == "H"
            and float(r["mdot_edd"]) == 3.0e12
            and float(r["Ye_structure"]) == 0.5
            and r.get("entropy_advection") not in ("True",)
        ],
        key=lambda r: float(r["expansion_dyn"]),
    )
    for key, color, label in [
        ("X_A12_launch", "#444c55", "At launch"),
        ("X_A12_wind", "#ba622c", "After cooling"),
        ("Fe_group_wind", "#5d509b", "Cr through Ni after cooling"),
    ]:
        axs[2].semilogy(
            [float(r["expansion_dyn"]) for r in hot],
            [float(r[key]) for r in hot],
            "o-",
            color=color,
            label=label,
        )
    axs[2].set(
        xlabel=r"Wind expansion time / $t_{dyn}$",
        ylabel="Mass fraction",
        title="Neutrino-cooled disc, H feed",
        ylim=(1.0e-7, 2.0),
    )
    axs[2].legend(frameon=False, loc="center right", fontsize=8)
    for ax in axs:
        ax.grid(axis="y", alpha=0.22)
    (HERE / "figures").mkdir(exist_ok=True)
    plt.rcParams["svg.hashsalt"] = "starkeeper-nuclear-yields"
    fig.savefig(HERE / "figures" / "nuclear_yields.svg", metadata={"Date": None})


if __name__ == "__main__":
    plot()
