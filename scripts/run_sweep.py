#!/usr/bin/env python3
"""Generate self-contained MESA inlists for starkeeper experiments and run bounded parallel sweeps.

Each experiment executes in its own isolated subdirectory (mesa/runs/<name>/) with a merged
Fortran namelist (eliminating MESA read_extra_*_inlist override clobbering and photo/restart
collisions across concurrent workers) and a per-worker PID file. Stdlib only.
"""

import argparse
import concurrent.futures
import json
import os
import pathlib
import re
import subprocess
import time
from typing import Dict, List, Any, Tuple


NAMELIST_ORDER = ["star_job", "eos", "kap", "controls", "colors", "pgstar"]


EXPERIMENTS: Dict[str, Dict[str, Any]] = {
    # --- Stage 0: Solar baseline models (2.0 Gyr and 4.57 Gyr) ---
    "prep_solar_2p0Gyr": {
        "stage": 0,
        "base": "inlists/inlist_00_solar_prep",
        "star_job": {
            "save_model_filename": "'../../models/solar_2p00Gyr.mod'",
        },
        "controls": {
            "max_age": "2.00d9",
        },
    },
    "prep_solar_4p57Gyr": {
        "stage": 0,
        "base": "inlists/inlist_00_solar_prep",
        "star_job": {
            "save_model_filename": "'../../models/solar_4p57Gyr.mod'",
        },
        "controls": {
            "max_age": "4.57d9",
        },
    },

    # --- Stage 1: START.md First Hard Problem (Steady External Heat Flux on 1 Msun) ---
    "s1_ctrl_unperturbed": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "0",
            "x_ctrl(1)": "0.0d0",
        },
    },
    "s1_flux_0p01": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "0.01d0",
            "x_ctrl(2)": "10.0d0",
        },
    },
    "s1_flux_0p10": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "0.10d0",
            "x_ctrl(2)": "10.0d0",
        },
    },
    "s1_flux_0p50": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "0.50d0",
            "x_ctrl(2)": "10.0d0",
        },
    },
    "s1_flux_1p00": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "10.0d0",
        },
    },
    "s1_flux_2p00": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "2.00d0",
            "x_ctrl(2)": "10.0d0",
        },
    },
    "s1_flux_5p00": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "5.00d0",
            "x_ctrl(2)": "10.0d0",
            "x_ctrl(11)": "1.0d4",
        },
    },
    "s1_flux_10p0": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "10.0d0",
            "x_ctrl(2)": "10.0d0",
            "x_ctrl(11)": "5.0d4",
        },
    },

    # --- Stage 1B: Boundary Condition vs Deposition Depth at F_ext = 1.0 F_sun ---
    "s1_bc_guillot_g1": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "4",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(3)": "1.00d0",
        },
    },
    "s1_bc_guillot_g0p1": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "4",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(3)": "0.10d0",
        },
    },
    "s1_depth_1e5": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "1.0d5",
        },
    },
    "s1_depth_1e9_radiative": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "1.0d9",
        },
    },

    # --- Stage 2: Passive Mirror Starboost (1 Msun & 0.25 Msun M-dwarf refutation + active contrast) ---
    "s2_solar_mirror_f0p50": {
        "stage": 2,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "3",
            "x_ctrl(1)": "0.50d0",
            "x_ctrl(11)": "1.0d4",
        },
    },
    "s2_solar_mirror_f0p85": {
        "stage": 2,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "3",
            "x_ctrl(1)": "0.85d0",
            "x_ctrl(11)": "5.0d4",
        },
    },
    "s2_solar_polar_s0p85": {
        "stage": 2,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "4",
            "x_ctrl(1)": "0.85d0",
            "x_ctrl(3)": "-1.0d0",
            "x_ctrl(11)": "5.0d4",
        },
    },
    "s2_mdwarf_ctrl": {
        "stage": 2,
        "base": "inlists/inlist_04_mdwarf_starboost_test",
        "controls": {
            "x_integer_ctrl(1)": "0",
            "x_ctrl(1)": "0.0d0",
            "max_age": "1.5d10",
        },
    },
    "s2_mdwarf_polar_s0p85": {
        "stage": 2,
        "base": "inlists/inlist_04_mdwarf_starboost_test",
        "controls": {
            "x_integer_ctrl(1)": "4",
            "x_ctrl(1)": "0.85d0",
            "x_ctrl(3)": "-1.0d0",
            "max_age": "1.5d10",
        },
    },
    "s2_mdwarf_mirror_f0p85": {
        "stage": 2,
        "base": "inlists/inlist_04_mdwarf_starboost_test",
        "controls": {
            "x_integer_ctrl(1)": "3",
            "x_ctrl(1)": "0.85d0",
            "max_age": "1.5d10",
        },
    },
    "s2_mdwarf_active_1Lsun": {
        "stage": 2,
        "base": "inlists/inlist_04_mdwarf_starboost_test",
        "controls": {
            "x_integer_ctrl(1)": "1",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "10.0d0",
            "x_ctrl(11)": "1.0d5",
            "max_age": "1.5d10",
        },
    },

    # --- Stage 3: Closed-Loop Gyr Husbandry, Fast Starlifting, and Sirius A Spin-Up ---
    "s3_husbandry_isolum_4p57": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "2",
            "x_ctrl(10)": "4.57d9",
        },
    },
    "s3_husbandry_isoirr_4p57": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "3",
            "x_ctrl(10)": "4.57d9",
        },
    },
    "s3_husbandry_isolum_2p0": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "star_job": {
            "load_model_filename": "'../../models/solar_2p00Gyr.mod'",
        },
        "controls": {
            "x_integer_ctrl(2)": "2",
            "x_ctrl(10)": "2.00d9",
        },
    },
    "s3_fast_lift_clean": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "1",
            "x_ctrl(4)": "2.0d-8",
            "x_ctrl(5)": "0.80d0",
            "x_ctrl(6)": "0.50d0",
            "x_ctrl(7)": "0.00d0",
            "x_ctrl(10)": "4.57d9",
            "x_ctrl(11)": "2.0d4",
            "max_age": "4.62d9",
            "max_years_for_timestep": "1.0d5",
        },
    },
    "s3_fast_lift_backheat": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "1",
            "x_ctrl(2)": "10.0d0",
            "x_ctrl(4)": "2.0d-8",
            "x_ctrl(5)": "0.80d0",
            "x_ctrl(6)": "0.50d0",
            "x_ctrl(7)": "0.25d0",
            "x_ctrl(10)": "4.57d9",
            "x_ctrl(11)": "2.0d4",
            "max_age": "4.62d9",
            "max_years_for_timestep": "1.0d5",
        },
    },
    "s3_ext_adiabatic_lift": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "1",
            "x_ctrl(4)": "1.5d-7",
            "x_ctrl(5)": "10.0d0",
            "x_ctrl(6)": "0.50d0",
            "x_ctrl(7)": "0.00d0",
            "x_ctrl(10)": "4.57d9",
            "x_ctrl(11)": "5.0d3",
            "max_age": "4.573d9",
            "max_years_for_timestep": "5.0d3",
        },
    },
    "s3_sirius_ctrl": {
        "stage": 3,
        "base": "inlists/inlist_03_spinup_and_lift",
        "controls": {
            "x_integer_ctrl(3)": "0",
        },
    },
    "s3_sirius_spinup": {
        "stage": 3,
        "base": "inlists/inlist_03_spinup_and_lift",
        "controls": {
            "x_integer_ctrl(3)": "1",
            "x_logical_ctrl(1)": ".false.",
        },
    },
    "s3_sirius_spin_and_lift": {
        "stage": 3,
        "base": "inlists/inlist_03_spinup_and_lift",
        "controls": {
            "x_integer_ctrl(3)": "1",
            "x_logical_ctrl(1)": ".true.",
            "x_ctrl(5)": "0.20d0",
            "x_ctrl(6)": "0.50d0",
        },
    },
}


def parse_base_inlist(path: pathlib.Path) -> Dict[str, List[Tuple[str, str]]]:
    sections: Dict[str, List[Tuple[str, str]]] = {k: [] for k in NAMELIST_ORDER}
    cur = None
    for raw in path.read_text().splitlines():
        line = raw.split("!", 1)[0].strip()
        if not line:
            continue
        if line.startswith("&"):
            cur = line[1:].strip().lower()
            sections.setdefault(cur, [])
            continue
        if line.startswith("/"):
            cur = None
            continue
        if cur is not None and "=" in line:
            k, v = line.split("=", 1)
            sections[cur].append((k.strip(), v.strip()))
    return sections


def render_merged_inlist(work_dir: pathlib.Path, name: str, spec: Dict[str, Any]) -> str:
    sections = parse_base_inlist(work_dir / spec["base"])

    # Normalize paths for execution inside work_dir / "runs" / <name>/
    sj_map = dict(sections.get("star_job", []))
    if "history_columns_file" in sj_map:
        sj_map["history_columns_file"] = "'../../history_columns.list'"
    if "profile_columns_file" in sj_map:
        sj_map["profile_columns_file"] = "'../../profile_columns.list'"
    if "load_model_filename" in sj_map and sj_map["load_model_filename"] == "'solar_4p57Gyr.mod'":
        sj_map["load_model_filename"] = "'../../models/solar_4p57Gyr.mod'"
    if "save_model_filename" in sj_map and sj_map["save_model_filename"] == "'solar_4p57Gyr.mod'":
        sj_map["save_model_filename"] = "'../../models/solar_4p57Gyr.mod'"
    for k, v in spec.get("star_job", {}).items():
        sj_map[k] = v
    sections["star_job"] = list(sj_map.items())

    ct_map = dict(sections.get("controls", []))
    ct_map["log_directory"] = "'LOGS'"
    ct_map["photo_directory"] = "'photos'"
    for k, v in spec.get("controls", {}).items():
        if k == "log_directory":
            continue
        ct_map[k] = v
    sections["controls"] = list(ct_map.items())

    out = [f"! Self-contained merged MESA r26.04.1 inlist for experiment: {name}"]
    for sec in NAMELIST_ORDER:
        out.append(f"&{sec}")
        for k, v in sections.get(sec, []):
            out.append(f"   {k} = {v}")
        out.append("/")
        out.append("")
    return "\n".join(out)


def run_one(work_dir: pathlib.Path, name: str, omp_threads: int) -> Dict[str, Any]:
    models_dir = work_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    job_dir = work_dir / "runs" / name
    job_dir.mkdir(parents=True, exist_ok=True)
    inlist_path = job_dir / "inlist"
    log_path = job_dir / "run.out"
    pid_path = job_dir / "run.pid"
    restart_marker = job_dir / "restart_photo"
    if restart_marker.exists():
        restart_marker.unlink()

    inlist_path.write_text(render_merged_inlist(work_dir, name, EXPERIMENTS[name]))

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    env["OMP_WAIT_POLICY"] = "PASSIVE"
    env["GOMP_SPINCOUNT"] = "0"

    t0 = time.time()
    with open(log_path, "wb") as logf:
        proc = subprocess.Popen(
            [str(work_dir / "starkeeper_mesa"), "inlist"],
            cwd=str(job_dir),
            stdin=subprocess.DEVNULL,
            stdout=logf,
            stderr=subprocess.STDOUT,
            env=env,
            start_new_session=True,
        )
        pid_path.write_text(f"{proc.pid}\n")
        rc = proc.wait()
    dt = round(time.time() - t0, 2)
    try:
        pid_path.unlink()
    except OSError:
        pass

    # Verify MESA actually evolved and wrote history.data + clean termination code
    hist_ok = (job_dir / "LOGS" / "history.data").exists()
    out_tail = ""
    if log_path.exists():
        raw_bytes = log_path.read_bytes()
        out_tail = raw_bytes[-8192:].decode("utf-8", errors="replace")
    term_ok = ("termination code:" in out_tail) and ("Failed while trying to read" not in out_tail)
    if rc == 0 and (not hist_ok or not term_ok):
        rc = 2

    return {"name": name, "rc": rc, "seconds": dt, "log": str(log_path)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", default="mesa", help="Path to MESA work directory")
    ap.add_argument("--stage", type=int, action="append", help="Stage(s) to run (0, 1, 2, 3)")
    ap.add_argument("--only", action="append", help="Run specific experiment name(s)")
    ap.add_argument("--jobs", type=int, default=4, help="Max concurrent MESA runs")
    ap.add_argument("--omp-threads", type=int, default=4, help="OMP_NUM_THREADS per MESA run")
    args = ap.parse_args()

    work_dir = pathlib.Path(args.work_dir).resolve()
    (work_dir / "runs").mkdir(parents=True, exist_ok=True)

    selected: List[str] = []
    for name, spec in EXPERIMENTS.items():
        if args.only and name not in args.only:
            continue
        if args.stage and spec["stage"] not in args.stage:
            continue
        selected.append(name)

    by_stage: Dict[int, List[str]] = {}
    for name in selected:
        st = EXPERIMENTS[name]["stage"]
        by_stage.setdefault(st, []).append(name)

    summary_path = work_dir / "runs" / "sweep_summary.json"
    summary: Dict[str, Dict[str, Any]] = {}
    if summary_path.exists():
        try:
            for item in json.loads(summary_path.read_text()):
                summary[item["name"]] = item
        except Exception:
            pass

    for st in sorted(by_stage):
        batch = by_stage[st]
        print(f"=== Stage {st}: running {len(batch)} experiments (jobs={args.jobs}, omp={args.omp_threads}) ===", flush=True)
        stage_failed = False
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futs = {pool.submit(run_one, work_dir, name, args.omp_threads): name for name in batch}
            for fut in concurrent.futures.as_completed(futs):
                res = fut.result()
                summary[res["name"]] = res
                print(f"  [{res['name']}] rc={res['rc']} ({res['seconds']}s)", flush=True)
                if res["rc"] != 0:
                    stage_failed = True
        summary_path.write_text(json.dumps(list(summary.values()), indent=2) + "\n")
        if stage_failed:
            raise SystemExit(f"Stage {st} had non-zero exit codes; stopping.")


if __name__ == "__main__":
    main()
