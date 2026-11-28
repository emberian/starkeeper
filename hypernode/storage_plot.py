"""Plot an accepted MESA history for the 0.08-solar-mass storage burner."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
data = np.genfromtxt(BASE / "storage_tracks.csv", delimiter=",", names=True)
ages = data["star_age"]
power = 10**data["log_L"]
h1 = data["total_mass_h1"] / data["star_mass"]
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.3, 3.9), layout="constrained")
ax.loglog(ages, power, color="#9f3b27", label="r26.04.1 continuation")
ax.scatter(4.627502212e9, 2.11538854e-4, color="#633527", marker="D", s=28,
           label="Gossage et al. start", zorder=3)
ax.scatter(5e9, 10**-3.580, color="#316c92", marker="s", s=27, label="BHAC15 at 5 Gyr")
ax.set(xlabel="Stellar age (yr)", ylabel=r"Luminosity ($L_\odot$)")
ax.legend(fontsize=8, frameon=False)
bx.semilogx(ages, h1, color="#234d73", label="H-1, whole star")
bx.semilogx(ages, data["center_h1"], color="#d1842a", ls="--", label="H-1, center")
bx.semilogx(ages, data["center_he3"], color="#67804b", ls=":", label="He-3, center")
bx.set(xlabel="Stellar age (yr)", ylabel="Isotope mass fraction", ylim=(0, 0.77))
bx.legend(fontsize=8, frameon=False)
for axis in (ax, bx):
    axis.grid(alpha=.2)
    if ages[-1] > 5.e12:
        axis.axvline(1.e13, color=".4", ls=":", lw=.8)
matplotlib.rcParams["svg.hashsalt"] = "storage-burner"
(BASE / "figures").mkdir(exist_ok=True)
fig.savefig(BASE / "figures" / "storage_tracks.svg", metadata={"Date": None})
