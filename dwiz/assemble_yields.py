"""Combine the low-temperature and NSE trajectories into one yield table."""

import argparse
import csv
from pathlib import Path

from yields import FEEDS


def assemble(paths, output):
    rows = []
    for path in paths:
        with path.open() as stream:
            rows.extend(csv.DictReader(stream))
    for r in rows:
        if r["mode"] == "NSE_infall" and "entropy_advection" not in r:
            r["entropy_advection"] = False
    names = list(dict.fromkeys(k for r in rows for k in r))
    for r in rows:
        wind, mdot = float(r["wind_fraction"]), float(r["mdot_kg_s"])
        xout = float(r["X_A12_wind"])
        xmetal = sum(v for k, v in FEEDS[r["feed"]].items() if k not in ("H1", "H2", "He3", "He4"))
        r["whole_feed_heavy_balance_kg_s"] = mdot * (wind * xout - xmetal)
        # Fully ionized ion-sphere diagnostic at the extraction state.
        rho, temp, ye = (float(r[k]) for k in ("rho_extract_cgs", "T_extract_K", "Ye_launch"))
        ge = (
            4.80320471e-10**2
            / (1.380649e-16 * temp)
            * (4 * 3.141592653589793 * rho * ye / (3 * 1.6605390666e-24)) ** (1 / 3)
        )
        r["Gamma_He_launch"] = ge * 2 ** (5 / 3)
        r["Gamma_Fe_launch"] = ge * 26 ** (5 / 3)
        r["Fe_group_wind"] = sum(
            float(v)
            for k, v in r.items()
            if k.startswith(("Cr", "Mn", "Fe", "Co", "Ni")) and k[2:].isdigit()
        )
        if r["mode"] == "NSE_infall" and float(r["Ye_launch"]) < 0.45:
            r["flags"] += "|neutron_rich_truncation"
        if r["Gamma_Fe_launch"] > 1.0 and r["Fe_group_wind"] > 1.0e-3:
            r["flags"] += "|Fe_screening"
    extras = [
        "whole_feed_heavy_balance_kg_s",
        "Gamma_He_launch",
        "Gamma_Fe_launch",
        "Fe_group_wind",
    ]
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=names + extras, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", nargs="+", type=Path)
    parser.add_argument("--output", type=Path, default=Path("yield_table.csv"))
    args = parser.parse_args()
    assemble(args.tables, args.output)
