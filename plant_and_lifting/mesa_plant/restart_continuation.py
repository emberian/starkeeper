"""Compare a matched solar-age MESA binary photo to a saved-model continuation.

Run inside the same memory-bounded environment used for plant/run_experiments.py.
Both branches start from the same accepted stellar model. The independent secular
slope estimate uses the preparation history strictly before the perturbation.
"""
import argparse
import csv
from pathlib import Path
import re
import sys

import numpy as np
from scipy.linalg import lstsq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "plant"))
from cases import EPOCH
from extract_tracks import COLUMNS, read_history
from run_experiments import run

OBSERVABLES = ("log_L", "log_R", "log_Teff", "log_center_T", "log_center_Rho", "log_Lnuc")


def terminal_photo(prep):
    last = int(read_history(prep / "LOGS" / "history.data")[-1, COLUMNS.index("model_number")])
    return next(p for p in (prep / "photos").glob("x*") if p.name[1:].isdecimal() and int(p.name[1:]) == last)


def accepted(history):
    # MESA can append the replacement history after restarting an older photo.
    age = history[:, COLUMNS.index("star_age")]
    keep = np.r_[age[:-1] < np.minimum.accumulate(age[:0:-1])[::-1], True]
    return history[keep]


def compare(prep, branches, dest, prior, histories):
    sources = [*prior, prep]
    ref = accepted(np.concatenate([read_history(d / "LOGS" / "history.data") for d in sources]))
    age = ref[:, COLUMNS.index("star_age")]
    zone = COLUMNS.index("num_zones")
    myr_before_epoch = (age - age[-1]) / 1e6
    # Quadratic fit over the neighboring main sequence, anchored at the epoch.
    # Exclude the short timestep conditioning interval from the secular fit.
    window = (myr_before_epoch >= -300.0) & (myr_before_epoch < -1.0)
    if window.sum() < 3:
        raise ValueError("need at least three pre-epoch models in the last 300 Myr")
    t_pre = myr_before_epoch[window]
    # Time weights prevent the dense post-reload steps at 4.52 Gyr from
    # dominating the derivative at 4.57 Gyr. The measured epoch fixes the intercept.
    weights = np.sqrt(np.gradient(t_pre))
    design = weights[:, None] * np.column_stack([t_pre, t_pre**2])
    series = [("unforced_preparation", ref[myr_before_epoch >= -300.0])]
    fields = ["branch", "observable", "age_span_yr", "accepted_steps", "dt_max_yr",
              "zones_last_prep", "zones_first", "zones_min", "zones_max", "largest_mesh_change",
              "mesh_plans_logged", "max_split_cells", "max_merged_cells", "max_revised_cells",
              "first_frac", "end_frac", "peak_abs_frac", "pre_epoch_dlny_per_Myr",
              "peak_abs_resid_to_secular", "end_resid_to_secular"]
    with dest.open("w", newline="") as out:
        w = csv.DictWriter(out, fields, lineterminator="\n")
        w.writeheader()
        for branch in branches:
            a = accepted(read_history(branch / "LOGS" / "history.data"))
            a = a[a[:, COLUMNS.index("star_age")] > age[-1]]
            series.append((branch.name, a))
            t = (a[:, COLUMNS.index("star_age")] - age[-1]) / 1e6
            zones = np.r_[ref[-1, zone], a[:, zone]]
            log = (branch / "run.out").read_text(errors="replace")
            # Counts in a plan refer to cells on its resulting mesh, including
            # adjacent revised cells, so they need not equal the net zone change.
            mesh = {key: [int(n) for n in re.findall(rf"(?m)^\s*{key}\s+(\d+)\s*$", log)]
                    for key in ("split", "merged", "revised")}
            common = dict(
                branch=branch.name, age_span_yr=t[-1] * 1e6, accepted_steps=len(t),
                dt_max_yr=max(a[:, COLUMNS.index("time_step")]), zones_last_prep=int(zones[0]),
                zones_first=int(zones[1]), zones_min=int(min(zones[1:])), zones_max=int(max(zones[1:])),
                largest_mesh_change=int(max(abs(np.diff(zones)))), mesh_plans_logged=len(mesh["split"]),
                max_split_cells=max(mesh["split"], default=None),
                max_merged_cells=max(mesh["merged"], default=None),
                max_revised_cells=max(mesh["revised"], default=None),
            )
            for name in OBSERVABLES:
                k = COLUMNS.index(name)
                y0 = ref[-1, k]
                logfrac = np.log(10.0) * (a[:, k] - y0)
                secular_change = np.log(10.0) * (ref[window, k] - y0)
                rate, curvature = lstsq(design, weights * secular_change)[0]
                resid = np.expm1(logfrac - rate * t - curvature * t**2)
                frac = np.expm1(logfrac)
                w.writerow(dict(**common, observable=name, first_frac=frac[0], end_frac=frac[-1],
                                peak_abs_frac=max(abs(frac)), pre_epoch_dlny_per_Myr=rate,
                                peak_abs_resid_to_secular=max(abs(resid)), end_resid_to_secular=resid[-1]))
    if histories:
        keys = ("model_number", "star_age", "time_step", "num_zones", *OBSERVABLES)
        indices = [COLUMNS.index(k) for k in keys]
        with histories.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("branch", *keys))
            for label, rows in series:
                for row in rows[:, indices]:
                    writer.writerow([label, *(format(v, ".16g") for v in row)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    cmd = ap.add_subparsers(required=True, dest="cmd")
    photo = cmd.add_parser("photo")
    photo.add_argument("prep", type=Path)
    photo.add_argument("runs", type=Path)
    photo.add_argument("exe", type=Path)
    photo.add_argument("--duration", type=int, default=100)
    analysis = cmd.add_parser("compare")
    analysis.add_argument("prep", type=Path)
    analysis.add_argument("out", type=Path)
    analysis.add_argument("branches", type=Path, nargs="+")
    analysis.add_argument("--histories", type=Path,
                          help="export the measured preparation and continuation history samples")
    analysis.add_argument("--prior", action="append", type=Path, default=[],
                          help="prepend the coarse preparation history when the final prep is staged")
    args = ap.parse_args()
    if args.cmd == "photo":
        args.runs = args.runs.resolve()
        args.exe = args.exe.resolve()
        path = terminal_photo(args.prep.resolve())
        if args.duration <= 0:
            ap.error("duration must be positive")
        run(args, f"photo_{args.duration}", {
            "load_saved_photo": True, "saved_photo_name": str(path),
            "set_initial_dt": True, "years_for_initial_dt": args.duration / 40,
        }, {"max_age": EPOCH + args.duration, "max_years_for_timestep": args.duration / 40,
            "show_mesh_changes": True, "photo_interval": 10})
    else:
        compare(args.prep, args.branches, args.out, args.prior, args.histories)


if __name__ == "__main__":
    main()
