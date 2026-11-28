"""Export only accepted physical timesteps, retaining precision in weak differential signals."""

import argparse
import csv
from pathlib import Path

import numpy as np

from cases import cases

COLUMNS = (
    "model_number", "star_age", "time_step", "num_zones", "star_mass", "star_mdot",
    "log_L", "log_R", "log_Teff", "log_center_T", "log_center_Rho", "log_Lnuc",
    "center_h1", "num_retries", "L_ext_Lsun", "mdot_lift_Msun_yr", "ctrl_error",
)


def read_history(path):
    with path.open() as fh:
        for line in fh:
            names = line.split()
            if "model_number" in names and "star_age" in names:
                break
        else:
            raise ValueError(f"No history columns in {path}")
        # A killed writer may leave a partial row before its restart appends.
        records = (line for line in fh if len(parts := line.split()) == len(names)
                   and parts[0].isdigit())
        track = np.loadtxt(records, ndmin=2, usecols=[names.index(c) for c in COLUMNS])
    # Restarted histories can append an earlier model and supersede the previous tail.
    keep = np.r_[track[:-1, 0] < np.minimum.accumulate(track[:0:-1, 0])[::-1], True]
    return track[keep]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for name in ["prep", "prep_heat", *(c.name for c in cases())]:
        d = args.runs / name
        if not (d / "finished.json").exists():
            continue
        track = read_history(d / "LOGS/history.data")
        if name in ("prep", "prep_heat"):
            track = track[-1:]
        path = args.out / f"{name}.csv"
        with path.with_suffix(".tmp").open("w", newline="") as out:
            w = csv.writer(out, lineterminator="\n")
            w.writerow(COLUMNS)
            for row in track:
                w.writerow(format(v, ".16g") for v in row)
        path.with_suffix(".tmp").replace(path)


if __name__ == "__main__":
    main()
