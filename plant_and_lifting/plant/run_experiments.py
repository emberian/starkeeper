"""Prepare and drive isolated single-thread MESA plant experiments inside one bounded job.

Use the stellar executable compiled from ../mesa_plant; pass a separate runs directory.
Each case keeps its inlist, process ID, full history and terminal log.
"""

import argparse
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import asdict
import fnmatch
import fcntl
import json
import os
from pathlib import Path
import struct
import subprocess
import sys

from cases import EPOCH, cases


def namelist(value):
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, (str, Path)):
        return "'" + str(value).replace("'", "''") + "'"
    return str(value)


def setup(args, name, job, controls):
    d = args.runs / name
    d.mkdir(exist_ok=True, parents=True)
    sections = OrderedDict(star_job={
        "history_columns_file": "history_columns.list",
        "pgstar_flag": False,
        **job,
    }, eos={}, kap={"Zbase": 0.0142}, controls={
        "initial_mass": 1,
        "initial_z": 0.0142,
        "initial_y": 0.2703,
        "mixing_length_alpha": 1.9,
        "mesh_delta_coeff": 0.8,
        "varcontrol_target": 1e-4,
        "write_profiles_flag": False,
        "history_interval": 1,
        "terminal_interval": 50,
        "photo_interval": 75,
        **controls,
    }, colors={}, pgstar={})
    cols = """model_number star_age time_step num_zones star_mass star_mdot log_L log_R
    log_Teff log_center_T log_center_Rho log_Lnuc center_h1 eps_grav_integral num_retries"""
    (d / "history_columns.list").write_text("\n".join(cols.split()) + "\n")
    lines = []
    for section, fields in sections.items():
        lines.append("&" + section)
        lines.extend(f"    {key} = {namelist(value)}" for key, value in fields.items())
        lines.append("/")
    path = d / "inlist"
    rendered = "\n".join(lines) + "\n"
    if path.exists():
        # Changing photo cadence does not change the stellar equations.
        previous = [v for v in path.read_text().splitlines() if "photo_interval =" not in v]
        proposed = [v for v in lines if "photo_interval =" not in v]
        if previous != proposed:
            raise RuntimeError(f"{name}: existing physics/epoch differs; choose a fresh runs directory")
    path.write_text(rendered)
    return d


def run(args, name, job, controls):
    d = args.runs / name
    d.mkdir(parents=True, exist_ok=True)
    with (d / ".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        run_once(args, name, job, controls)


def latest_complete_photo(directory):
    """r26.04.1 gfortran sequential photos end with part number 8."""
    candidates = [p for p in (directory / "photos").glob("x*") if p.name[1:].isdigit()]
    for path in sorted(candidates, key=lambda p: int(p.name[1:]), reverse=True):
        if path.stat().st_size < 12:
            continue
        with path.open("rb") as f:
            f.seek(-12, os.SEEK_END)
            if f.read() == struct.pack("=iii", 4, 8, 4):
                return path
    return None


def local_oom_kills():
    cg = Path("/proc/self/cgroup")
    if not cg.exists():
        return 0
    scope = Path("/sys/fs/cgroup" + cg.read_text().strip().split("::")[-1])
    events = scope / "memory.events"
    if not events.exists():
        return 0
    rows = dict(line.split() for line in events.read_text().splitlines())
    return int(rows["oom_kill"])


def run_once(args, name, job, controls):
    if (args.runs / name / "finished.json").is_file():
        return
    d = setup(args, name, job, controls)
    command = [str(args.exe), "inlist"]
    if os.environ.get("STELLAR_ADMISSION_DIR"):
        command = [sys.executable, os.environ["STELLAR_ADMIT"], *command]
    log = d / "run.out"
    path = d / "attempts.jsonl"
    for _ in range(3):
        photo = latest_complete_photo(d)
        if photo is not None:
            link = d / "restart_photo"
            if link.exists() and not link.is_symlink():
                raise RuntimeError(f"{name}: unexpected existing restart_photo")
            temp = d / f".next_photo-{os.getpid()}"
            temp.symlink_to(photo.relative_to(d))
            temp.replace(link)
        before = local_oom_kills()
        with log.open("ab") as out:
            start = out.tell()
            p = subprocess.Popen(command, cwd=d, stdout=out, stderr=subprocess.STDOUT,
                                 stdin=subprocess.DEVNULL)
            (d / "star.pid").write_text(f"{p.pid}\n")
            rc = p.wait()
        with log.open("rb") as out:
            out.seek(max(start, log.stat().st_size - 20000))
            tail = out.read().decode(errors="replace")
        oom = rc == -9 and local_oom_kills() > before
        term = next((line.strip() for line in reversed(tail.splitlines())
                     if "termination code:" in line), "")
        accepted = rc == 0 and term == "termination code: max_age" and (d / "LOGS/history.data").is_file()
        with path.open("a") as f:
            f.write(json.dumps({"pid": p.pid, "returncode": rc, "scope_oom_kill": oom,
                                "from_photo": photo.name if photo else None, "termination": term}) + "\n")
        if accepted:
            break
        if not oom:
            raise RuntimeError(f"{name}: see {d}/run.out, process exit {rc}, {term}")
        print(f"{name}: interrupted by cgroup OOM; re-entering admission", flush=True)
    else:
        raise RuntimeError(f"{name}: three consecutive infrastructure kills")
    (d / "finished.json").write_text(json.dumps({"termination": "max_age"}) + "\n")
    print("completed", name, flush=True)


def prepare_seed(args):
    if not args.seed_photo:
        raise SystemExit("seed_452 requires --seed-photo (Wave 1 unheated model x250)")
    job = {"load_saved_photo": True, "saved_photo_name": str(args.seed_photo.resolve()),
           "save_model_when_terminate": True, "save_model_filename": "solar.mod"}
    run(args, "seed_452", job, {"max_age": EPOCH - 5e7, "max_years_for_timestep": 5e7})


def prep(args):
    job = {"save_model_when_terminate": True, "save_model_filename": "solar.mod"}
    if args.stage == "prep_pms":
        job.update({"create_pre_main_sequence_model": True, "change_initial_net": True,
                    "new_net_name": "pp_extras.net"})
        run(args, "prep", job, {"max_age": EPOCH, "max_years_for_timestep": 5e7})
        return
    job.update({"load_saved_model": True, "load_model_filename": "../seed_452/solar.mod",
                "set_initial_dt": True, "years_for_initial_dt": 1e3})
    # Geometric timestep reduction over the last 20 Myr, landing at solar age
    # with a 2.5 yr timestep; this also conditions the age and thermal derivatives.
    controls = {"max_age": EPOCH, "max_years_for_timestep": 5e6, "photo_interval": 10,
                "num_adjusted_dt_steps_before_max_age": 4,
                "dt_years_for_steps_before_max_age": 2.5,
                "reduction_factor_for_max_timestep": .5}
    if args.stage == "prep_heat":
        controls.update({"x_integer_ctrl(1)": 1, "x_ctrl(1)": .2, "x_ctrl(2)": 10,
                         "x_ctrl(10)": EPOCH - 5e7, "x_ctrl(11)": 1e4})
    run(args, args.stage, job, controls)


def evolve(args, case):
    model = "prep_heat" if case.channel == "heat" else "prep"
    step_start = min(case.dt_max_yr, 2.5) if case.name.startswith(("step_", "pulse_")) else case.dt_max_yr
    job = {"load_saved_model": True, "load_model_filename": f"../{model}/solar.mod",
           "set_initial_dt": True, "years_for_initial_dt": step_start}
    controls = {"max_age": case.t0_yr + case.duration_yr, "max_years_for_timestep": case.dt_max_yr,
                "x_ctrl(10)": case.t0_yr}
    if case.kind == "unforced":
        controls["show_mesh_changes"] = True
    if case.channel == "heat":
        controls.update({"x_integer_ctrl(1)": 1, "x_ctrl(1)": case.bias,
                         "x_ctrl(2)": 10, "x_ctrl(17)": case.amplitude})
    if case.channel == "lift":
        controls.update({"x_integer_ctrl(2)": 4, "x_ctrl(4)": case.bias,
                         "x_ctrl(18)": case.amplitude})
    if case.kind == "feedback":
        controls.update({"x_integer_ctrl(2)": 5, "x_ctrl(14)": case.tau_yr,
                         "x_ctrl(20)": case.target_factor})
    controls.update({"x_integer_ctrl(4)": {"sine": 1, "step": 2, "pulse": 3}.get(case.kind, 0),
                     "x_ctrl(16)": case.period_yr})
    run(args, case.name, job, controls)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["seed_452", "prep", "prep_heat", "prep_pms", "sweep", "manifest"])
    parser.add_argument("--runs", type=Path, default=Path("runs"))
    parser.add_argument("--only", nargs="+", default=["*"])
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--seed-photo", type=Path)
    parser.add_argument("--exe", type=Path)
    args = parser.parse_args()
    if args.stage == "manifest":
        rows = [asdict(c) for c in cases()]
        with Path(__file__).with_name("cases.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        return
    if args.exe is None:
        parser.error("--exe is required for MESA runs")
    args.exe = args.exe.resolve()
    args.runs = args.runs.resolve()
    os.environ.update(OMP_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE", GOMP_SPINCOUNT="0",
                      GFORTRAN_UNBUFFERED_PRECONNECTED="y")
    if args.stage == "seed_452":
        prepare_seed(args)
    elif args.stage.startswith("prep"):
        prep(args)
    else:
        selected = [c for c in cases() if any(fnmatch.fnmatchcase(c.name, pat) for pat in args.only)]
        # Start the two endpoint flatness checks and direct feedback cases early.
        priority = ["flat_100", "flat_10000000", "lift_100", "heat_100",
                    "feedback_300000", "lift_bias_100", "heat_bias_100",
                    "feedback_3000000", "lift_3000000", "lift_bias_3000000",
                    "feedback_30000000", "feedback_100000000"]
        rank = {name: i for i, name in enumerate(priority)}
        selected.sort(key=lambda c: rank.get(c.name, len(rank)))
        if not selected:
            parser.error("no matching experiment")
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(evolve, args, case) for case in selected]
            failures = []
            for future in futures:
                try:
                    future.result()
                except RuntimeError as error:
                    failures.append(str(error))
                    print(error, flush=True)
            if failures:
                raise SystemExit(1)


if __name__ == "__main__":
    main()
