"""Interpolate the 50 Myr approach to heat bias against its initially identical natural twin."""

import argparse
import csv
from pathlib import Path

import numpy as np

from cases import EPOCH
from extract_tracks import COLUMNS, read_history

OUTPUTS = {"L_surf_Lsun": "log_L", "R_Rsun": "log_R", "Teff_K": "log_Teff",
           "T_c_K": "log_center_T", "rho_c_g_cm3": "log_center_Rho", "L_nuc_Lsun": "log_Lnuc"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    epoch = EPOCH - 5e7
    initial = read_history(args.runs / "seed_452/LOGS/history.data")[-1]
    tracks = {}
    for channel in ("prep", "prep_heat"):
        history = read_history(args.runs / channel / "LOGS/history.data")
        history = history[history[:, COLUMNS.index("star_age")] > epoch]
        tracks[channel] = np.vstack([initial, history])
    times = [0., 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 1e7, 3e7, 4.5e7, 5e7]
    with args.output.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["elapsed_yr", "heat_applied_Lsun", "observable", "unheated", "heated", "fractional_difference"])
        for t in times:
            tt = epoch + t
            if any(tt > a[-1, COLUMNS.index("star_age")] for a in tracks.values()):
                continue
            for label, field in OUTPUTS.items():
                values = []
                for a in tracks.values():
                    age = a[:, COLUMNS.index("star_age")]
                    values.append(np.interp(tt, age, 10**a[:, COLUMNS.index(field)]))
                a = tracks["prep_heat"]
                q = np.interp(tt, a[:, COLUMNS.index("star_age")], a[:, COLUMNS.index("L_ext_Lsun")])
                w.writerow([t, q, label, *values, values[1] / values[0] - 1])


if __name__ == "__main__":
    main()
