#!/usr/bin/env python3
"""Run fusion-funded strips. Invoke under a memory-limited batch scope on the MESA host."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
from itertools import product
import json
import os
from pathlib import Path
import re
import signal
import struct
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
PERIODS = [1e5, 3e5, 1e6, 3e6, 1e7]
BACK = [0, .02, .10]


def checkpoint(attempts):
    """The r26.04.1 writer finishes with a Fortran record containing part number 8."""
    candidates = [(int(p.name[1:]), p) for attempt in attempts for p in (attempt/"photos").glob("x*")
                  if p.name[1:].isdigit() and p.stat().st_size >= 12]
    for n, path in sorted(candidates, reverse=True):
        with path.open("rb") as f:
            f.seek(-12, 2)
            if f.read() == struct.pack("=iii",4,8,4):
                return n, path
    return None, None


def run_model(paths, tau, fb, resolution):
    exe, model, root = paths
    if tau <= 0 or not 0 <= fb <= 1:
        raise ValueError("Require tau > 0 and 0 <= f_back <= 1")
    name = f"tau_{tau:g}_back_{fb:g}_{resolution}"
    job = root / name
    job.mkdir(parents=True, exist_ok=True)
    with (job/"worker.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return name, advance(exe, model, job, tau, fb, resolution, lock)


def advance(exe, model, job, tau, fb, resolution, lock):
    status_file = job / "status.json"
    if status_file.exists():
        return json.loads(status_file.read_text())["termination"]
    if not (job/"base.mod").exists():
        (job/"base.mod").symlink_to(model)
    if (job/"base.mod").resolve() != model:
        raise ValueError(f"Model changed in {job}; use a fresh run root")
    metadata = {}
    with model.open() as source:
        for line in source:
            fields = line.split()
            if fields and fields[0] in ("M/Msun", "star_age"):
                metadata[fields[0]] = float(fields[1].replace("D","E"))
            if len(metadata) == 2:
                break
    start_age, initial_mass = metadata["star_age"], metadata["M/Msun"]
    ramp = 0.002 * tau
    # Fine runs use the same mesh and a 4x smaller timestep/mass cap.
    # Mesh runs additionally refine the adaptive mesh after loading the same initial star.
    fraction = .006 if resolution == "grid" else .0015
    mesh = .55 if resolution == "mesh" else .8
    inlist = (HERE / "inlist_fast.template").read_text().format(
        rate=initial_mass / tau, fb=fb, initial_dt=min(1, ramp / 50), ramp=ramp, start_age=start_age,
        max_dt=fraction * tau, fraction=fraction, mesh=mesh, max_age=start_age + .6 * tau,
    )
    args = {"tau_yr": tau, "f_back": fb, "resolution": resolution, "start_age_yr": start_age,
            "initial_mass_Msun": initial_mass}
    env = dict(os.environ, OMP_WAIT_POLICY="PASSIVE", GOMP_SPINCOUNT="0", OMP_NUM_THREADS="1")
    command = [str(exe), "inlist"]
    if env.get("STELLAR_ADMIT"):
        command = [sys.executable, env["STELLAR_ADMIT"], *command]
    attempts = sorted(job.glob("attempt_[0-9][0-9][0-9][0-9]"))
    while True:
        # A supervisor interrupted after MESA terminated can recover its result.
        if attempts and (attempts[-1]/"run.out").exists():
            last = attempts[-1]
            match = re.search(r"termination code:\s*([^\n]+)", (last/"run.out").read_text(errors="replace")[-20000:])
            rc_path = last/"exit_code"
            rc = int(rc_path.read_text()) if rc_path.exists() else None
            if match and rc not in (-signal.SIGKILL, 128+signal.SIGKILL):
                args.update(termination=match.group(1).strip(),exit_code=rc,attempts=len(attempts))
                staged = job/"status.tmp"
                staged.write_text(json.dumps(args, indent=2) + "\n")
                staged.replace(status_file)
                return args["termination"]
        n, photo = checkpoint(attempts)
        current = job/f"attempt_{len(attempts)+1:04d}"
        current.mkdir()
        attempts.append(current)
        (current/"base.mod").symlink_to(model)
        for filename in ("history_columns.list", "profile_columns.list"):
            (current/filename).symlink_to(HERE/filename)
        (current/"inlist").write_text(inlist)
        (current/"resume_model").write_text("base\n" if n is None else f"{n}\n")
        if photo:
            (current/"restart_photo").symlink_to(photo.resolve())
        with (current/"run.out").open("wb") as log:
            proc = subprocess.Popen(command,cwd=current,env=env,stdout=log,stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL,pass_fds=(lock.fileno(),))
            (current/"run.pid").write_text(f"{proc.pid}\n")
            rc = proc.wait()
        (current/"exit_code").write_text(f"{rc}\n")
        if rc in (-signal.SIGKILL, 128+signal.SIGKILL):
            # This interruption does not measure stellar stability. Make a
            # larger reservation for the next attempt on a contended host.
            peak = float(env.get("STELLAR_PEAK_GIB", "4"))
            env["STELLAR_PEAK_GIB"] = str(min(8., max(5., peak+1)))
            print(f"{job.name} interrupted by SIGKILL; recovering from last photo",flush=True)
            time.sleep(60)
        elif not re.search(r"termination code:\s*[^\n]+", (current/"run.out").read_text(errors="replace")[-20000:]):
            raise RuntimeError(f"MESA returned {rc} without a clean termination in {current}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--model", type=Path, required=True)
    p.add_argument("--runs", type=Path, required=True)
    p.add_argument("--jobs", type=int, choices=(1, 2, 3), default=3)
    p.add_argument("--case", action="append", nargs=2, metavar=("TAU", "F_BACK"), type=float)
    p.add_argument("--resolution", choices=("grid", "fine", "mesh"), default="grid")
    a = p.parse_args()
    paths = (a.exe.resolve(strict=True), a.model.resolve(strict=True), a.runs.resolve())
    paths[-1].mkdir(parents=True, exist_ok=True)
    (paths[-1] / f"sweep_{os.getpid()}.pid").write_text(f"{os.getpid()}\n")
    cases = a.case or list(product(PERIODS, BACK))
    if len({tuple(case) for case in cases}) != len(cases):
        p.error("Cases must be distinct")
    with ThreadPoolExecutor(a.jobs) as pool:
        for name, reason in pool.map(lambda c: run_model(paths, *c, a.resolution), cases):
            print(name, reason, flush=True)


if __name__ == "__main__":
    main()
