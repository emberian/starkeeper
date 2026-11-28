#!/usr/bin/env python3
"""Evolve cooled MESA envelopes. Each invocation uses new case directories.

Example, with the MESA SDK active and the black-hole binary already built:
  python run_matrix.py --binary ../star --hosts ../hosts --output runs --jobs 3
The host directory contains jupiter/jupiter_4p57Gyr.mod and
brown_dwarf/brown_dwarf_4p57Gyr.mod. --match accepts a shell-style case glob.
"""

import argparse
import fnmatch
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from string import Template


HERE = Path(__file__).resolve().parent
SEEDS = {"ceres": "9.38d20", "1e18": "1d18", "1e22": "1d22"}
CLOSURES = {"bellinger": 2, "eddington": 1, "trapped": 3}


def cases():
    for host in ("jupiter", "brown_dwarf"):
        for seed, mass in SEEDS.items():
            for closure, number in CLOSURES.items():
                yield f"{host}_{seed}_{closure}", host, mass, number, False
    yield "jupiter_ceres_spin", "jupiter", SEEDS["ceres"], 2, True


def run_case(case, args):
    name, host, mass, number, spin = case
    model = (args.hosts / host / f"{host}_4p57Gyr.mod").resolve(strict=True)
    dest = args.output / name
    dest.mkdir()
    (dest / "host.mod").symlink_to(model)
    (dest / "history_columns.list").symlink_to(HERE / "history_columns.list")
    inputs = Template((HERE / "inlist.template").read_text()).substitute(
        closure_number=number, seed_kg=mass, spin_up=".true." if spin else ".false."
    )
    (dest / "inlist").write_text(inputs)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE", GOMP_SPINCOUNT="0")
    with (dest / "run.log").open("w") as log:
        child = subprocess.Popen([args.binary], cwd=dest, env=env, stdout=log,
                                 stderr=subprocess.STDOUT)
        (dest / "star.pid").write_text(f"{child.pid}\n")
        status = child.wait()
    (dest / "exit_code").write_text(f"{status}\n")
    print(f"{name} exited with code {status}", flush=True)
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--hosts", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--match", nargs="+", default=["*"])
    args = parser.parse_args()
    args.binary = args.binary.resolve(strict=True)
    selected = [case for case in cases() if any(fnmatch.fnmatchcase(case[0], g) for g in args.match)]
    if not selected:
        parser.error("no matching cases")
    args.output.mkdir(parents=True, exist_ok=True)
    for name, host, *_ in selected:
        if not (args.hosts / host / f"{host}_4p57Gyr.mod").is_file():
            parser.error(f"host model missing for {host}")
        if (args.output / name).exists():
            parser.error(f"{name} already exists in output; use a fresh output directory")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        outcomes = list(pool.map(lambda case: run_case(case, args), selected))
    raise SystemExit(int(any(outcomes)))


if __name__ == "__main__":
    main()
