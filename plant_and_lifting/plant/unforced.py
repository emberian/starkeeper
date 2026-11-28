"""Measure absolute unforced secular drift and restart excursions versus the saved epoch."""

import argparse
import csv
from pathlib import Path

import numpy as np

from cases import PERIODS

OUTPUTS = {
    "log_L": "L_surf", "log_R": "R", "log_Teff": "T_eff", "log_center_T": "T_c",
    "log_center_Rho": "rho_c", "log_Lnuc": "L_nuc",
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tracks", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    prep = np.genfromtxt(args.tracks / "prep.csv", names=True, delimiter=",")
    with args.output.open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["period_yr", "observable", "duration_yr", "dt_max_yr", "steps",
                    "zones_epoch", "zones_first", "zones_min", "zones_max", "first_frac",
                    "last_frac", "max_abs_frac", "peak_residual_to_endpoint_line"])
        for p in PERIODS:
            path = args.tracks / f"flat_{p}.csv"
            if not path.exists():
                continue
            a = np.atleast_1d(np.genfromtxt(path, names=True, delimiter=","))
            a = a[a["star_age"] > prep["star_age"]]
            t = a["star_age"] - prep["star_age"]
            for col, label in OUTPUTS.items():
                f = np.expm1(np.log(10) * (a[col] - prep[col]))
                w.writerow([p, label, t[-1], a["time_step"].max(), len(t), int(prep["num_zones"]),
                            int(a["num_zones"][0]), int(a["num_zones"].min()),
                            int(a["num_zones"].max()), f[0], f[-1], abs(f).max(),
                            abs(f - f[-1] * t/t[-1]).max()])


if __name__ == "__main__":
    main()
