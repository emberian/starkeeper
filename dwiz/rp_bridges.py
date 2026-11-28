"""Repeat Ceres trajectories with proton-rich links beyond calcium-40."""

import argparse
from pathlib import Path

from yields import calculate, load, write_csv


def compare(builds, output):
    out = []
    for name, build in zip(("reference", "extended"), builds):
        net = load(str(build.resolve()))
        heavies = [n for n, a in zip(net.names, net.A) if a >= 12]
        endpoint = [n for n, a in zip(net.names, net.A) if a == 56]
        for feed in ("H", "He", "Jovian"):
            setup = (1.0e21, 1.0, 0.03, 0.0, feed)
            rows, errors = calculate((str(build.resolve()), setup, 48, "BDF", 2.0e-7, None))
            if errors:
                raise RuntimeError(str(errors))
            for row in rows:
                keep = (
                    "feed",
                    "mode",
                    "x_extract",
                    "boost",
                    "hold_s",
                    "H1",
                    "He4",
                    "C12",
                    "Si28",
                    "Ca40",
                    "Ti44",
                    "Fe52",
                    "Fe56",
                    "Ni56",
                    "X_A12_wind",
                    "delta_X_A12",
                    "net_heavy_kg_s",
                    "kg_per_J",
                    "mass_error",
                )
                info = {k: row[k] for k in keep}
                top = max(heavies, key=row.get)
                out.append(
                    dict(
                        network=name,
                        leading_heavy=top,
                        X_leading_heavy=row[top],
                        X_A56=sum(row[n] for n in endpoint),
                        **info,
                    )
                )
            write_csv(output, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "builds",
        type=Path,
        nargs=2,
        metavar="BUILD",
        help="Reference build directory followed by extended build directory",
    )
    parser.add_argument("--output", type=Path, default=Path("rp_bridges.csv"))
    args = parser.parse_args()
    compare(args.builds, args.output)
