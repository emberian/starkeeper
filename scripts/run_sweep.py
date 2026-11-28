#!/usr/bin/env python3
"""Generate concrete MESA inlists for starkeeper experiments and run bounded parallel sweeps.

Stdlib only. Writes a PID file per worker and respects memory/thread limits.
"""

import argparse
import concurrent.futures
import json
import os
import pathlib
import subprocess
import time
from typing import Dict, List, Any


EXPERIMENTS: Dict[str, Dict[str, Any]] = {
    # --- Stage 0: Solar baseline models (2.0 Gyr and 4.57 Gyr) ---
    "prep_solar_2p0Gyr": {
        "stage": 0,
        "base": "inlists/inlist_00_solar_prep",
        "star_job": {
            "save_model_filename": "'solar_2p00Gyr.mod'",
        },
        "controls": {
            "max_age": "2.00d9",
            "logs_directory": "'LOGS_prep_solar_2p0Gyr'",
        },
    },
    "prep_solar_4p57Gyr": {
        "stage": 0,
        "base": "inlists/inlist_00_solar_prep",
        "star_job": {
            "save_model_filename": "'solar_4p57Gyr.mod'",
        },
        "controls": {
            "max_age": "4.57d9",
            "logs_directory": "'LOGS_prep_solar_4p57Gyr'",
        },
    },

    # --- Stage 1: START.md First Hard Problem (Steady External Heat Flux on 1 Msun) ---
    "s1_ctrl_unperturbed": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "0",
            "x_ctrl(1)": "0.0d0",
            "logs_directory": "'LOGS_s1_ctrl_unperturbed'",
        },
    },
    "s1_flux_0p01": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "0.01d0",
            "x_ctrl(2)": "10.0d0",
            "logs_directory": "'LOGS_s1_flux_0p01'",
        },
    },
    "s1_flux_0p10": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "0.10d0",
            "x_ctrl(2)": "10.0d0",
            "logs_directory": "'LOGS_s1_flux_0p10'",
        },
    },
    "s1_flux_0p50": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "0.50d0",
            "x_ctrl(2)": "10.0d0",
            "logs_directory": "'LOGS_s1_flux_0p50'",
        },
    },
    "s1_flux_1p00": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "10.0d0",
            "logs_directory": "'LOGS_s1_flux_1p00'",
        },
    },
    "s1_flux_2p00": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "2.00d0",
            "x_ctrl(2)": "10.0d0",
            "logs_directory": "'LOGS_s1_flux_2p00'",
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
            "logs_directory": "'LOGS_s1_flux_5p00'",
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
            "logs_directory": "'LOGS_s1_flux_10p0'",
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
            "logs_directory": "'LOGS_s1_bc_guillot_g1'",
        },
    },
    "s1_bc_guillot_g0p1": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "4",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(3)": "0.10d0",
            "logs_directory": "'LOGS_s1_bc_guillot_g0p1'",
        },
    },
    "s1_depth_1e5": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "1.0d5",
            "logs_directory": "'LOGS_s1_depth_1e5'",
        },
    },
    "s1_depth_1e9_radiative": {
        "stage": 1,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "2",
            "x_ctrl(1)": "1.00d0",
            "x_ctrl(2)": "1.0d9",
            "logs_directory": "'LOGS_s1_depth_1e9_radiative'",
        },
    },

    # --- Stage 2: Passive Mirror Starboost (1 Msun & 0.25 Msun M-dwarf refutation) ---
    "s2_solar_mirror_f0p50": {
        "stage": 2,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "3",
            "x_ctrl(1)": "0.50d0",
            "x_ctrl(11)": "1.0d4",
            "logs_directory": "'LOGS_s2_solar_mirror_f0p50'",
        },
    },
    "s2_solar_mirror_f0p85": {
        "stage": 2,
        "base": "inlists/inlist_01_steady_heat_flux",
        "controls": {
            "x_integer_ctrl(1)": "3",
            "x_ctrl(1)": "0.85d0",
            "x_ctrl(11)": "5.0d4",
            "logs_directory": "'LOGS_s2_solar_mirror_f0p85'",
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
            "logs_directory": "'LOGS_s2_solar_polar_s0p85'",
        },
    },
    "s2_mdwarf_ctrl": {
        "stage": 2,
        "base": "inlists/inlist_04_mdwarf_starboost_test",
        "controls": {
            "x_integer_ctrl(1)": "0",
            "x_ctrl(1)": "0.0d0",
            "max_age": "1.5d10",
            "logs_directory": "'LOGS_s2_mdwarf_ctrl'",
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
            "logs_directory": "'LOGS_s2_mdwarf_polar_s0p85'",
        },
    },
    "s2_mdwarf_mirror_f0p85": {
        "stage": 2,
        "base": "inlists/inlist_04_mdwarf_starboost_test",
        "controls": {
            "x_integer_ctrl(1)": "3",
            "x_ctrl(1)": "0.85d0",
            "max_age": "1.5d10",
            "logs_directory": "'LOGS_s2_mdwarf_mirror_f0p85'",
        },
    },

    # --- Stage 3: Closed-Loop Gyr Husbandry, Fast Starlifting, and Sirius A Spin-Up ---
    "s3_husbandry_isolum_4p57": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "2",
            "x_ctrl(10)": "4.57d9",
            "logs_directory": "'LOGS_s3_husbandry_isolum_4p57'",
        },
    },
    "s3_husbandry_isoirr_4p57": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "3",
            "x_ctrl(10)": "4.57d9",
            "logs_directory": "'LOGS_s3_husbandry_isoirr_4p57'",
        },
    },
    "s3_husbandry_isolum_2p0": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "star_job": {
            "load_model_filename": "'solar_2p00Gyr.mod'",
        },
        "controls": {
            "x_integer_ctrl(2)": "2",
            "x_ctrl(10)": "2.00d9",
            "logs_directory": "'LOGS_s3_husbandry_isolum_2p0'",
        },
    },
    "s3_fast_lift_clean": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "1",
            "x_ctrl(4)": "3.0d-7",
            "x_ctrl(5)": "0.10d0",
            "x_ctrl(6)": "0.50d0",
            "x_ctrl(7)": "0.00d0",
            "x_ctrl(10)": "4.57d9",
            "x_ctrl(11)": "1.0d4",
            "max_age": "4.573d9",
            "max_years_for_timestep": "5.0d3",
            "logs_directory": "'LOGS_s3_fast_lift_clean'",
        },
    },
    "s3_fast_lift_backheat": {
        "stage": 3,
        "base": "inlists/inlist_02_husbandry_closed_loop",
        "controls": {
            "x_integer_ctrl(2)": "1",
            "x_ctrl(2)": "10.0d0",
            "x_ctrl(4)": "3.0d-7",
            "x_ctrl(5)": "0.10d0",
            "x_ctrl(6)": "0.50d0",
            "x_ctrl(7)": "0.25d0",
            "x_ctrl(10)": "4.57d9",
            "x_ctrl(11)": "1.0d4",
            "max_age": "4.573d9",
            "max_years_for_timestep": "5.0d3",
            "logs_directory": "'LOGS_s3_fast_lift_backheat'",
        },
    },
    "s3_sirius_ctrl": {
        "stage": 3,
        "base": "inlists/inlist_03_spinup_and_lift",
        "controls": {
            "x_integer_ctrl(3)": "0",
            "logs_directory": "'LOGS_s3_sirius_ctrl'",
        },
    },
    "s3_sirius_spinup": {
        "stage": 3,
        "base": "inlists/inlist_03_spinup_and_lift",
        "controls": {
            "x_integer_ctrl(3)": "1",
            "x_logical_ctrl(1)": ".false.",
            "logs_directory": "'LOGS_s3_sirius_spinup'",
        },
    },
    "s3_sirius_spin_and_lift": {
        "stage": 3,
        "base": "inlists/inlist_03_spinup_and_lift",
        "controls": {
            "x_integer_ctrl(3)": "1",
            "x_logical_ctrl(1)": ".true.",
            "x_ctrl(5)": "0.02d0",
            "x_ctrl(6)": "0.50d0",
            "logs_directory": "'LOGS_s3_sirius_spin_and_lift'",
        },
    },
}


def render_inlist(name: str, spec: Dict[str, Any]) -> str:
    base = spec["base"]
    sj_overrides = spec.get("star_job", {})
    ct_overrides = spec.get("controls", {})

    lines = [
        f"! Auto-generated wrapper inlist for experiment: {name}",
        "&star_job",
        "   read_extra_star_job_inlist(1) = .true.",
        f"   extra_star_job_inlist_name(1) = '{base}'",
    ]
    for k, v in sj_overrides.items():
        lines.append(f"   {k} = {v}")
    lines += [
        "/",
        "&eos",
        "/",
        "&kap",
        "   read_extra_kap_inlist(1) = .true.",
        f"   extra_kap_inlist_name(1) = '{base}'",
        "/",
        "&controls",
        "   read_extra_controls_inlist(1) = .true.",
        f"   extra_controls_inlist_name(1) = '{base}'",
    ]
    for k, v in ct_overrides.items():
        lines.append(f"   {k} = {v}")
    lines += ["/", ""]
    return "\n".join(lines)


def run_one(work_dir: pathlib.Path, name: str, omp_threads: int) -> Dict[str, Any]:
    run_dir = work_dir / "runs"
    run_dir.mkdir(parents=True, exist_ok=True)
    inlist_path = run_dir / f"inlist_{name}"
    log_path = run_dir / f"{name}.out"
    pid_path = run_dir / f"{name}.pid"

    inlist_path.write_text(render_inlist(name, EXPERIMENTS[name]))

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    t0 = time.time()
    with open(log_path, "wb") as logf:
        proc = subprocess.Popen(
            [str(work_dir / "starkeeper_mesa"), str(inlist_path.relative_to(work_dir))],
            cwd=str(work_dir),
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
    selected: List[str] = []
    for name, spec in EXPERIMENTS.items():
        if args.only and name not in args.only:
            continue
        if args.stage and spec["stage"] not in args.stage:
            continue
        selected.append(name)

    # Ensure stage 0 runs complete before stages >= 1
    by_stage: Dict[int, List[str]] = {}
    for name in selected:
        st = EXPERIMENTS[name]["stage"]
        by_stage.setdefault(st, []).append(name)

    summary: List[Dict[str, Any]] = []
    for st in sorted(by_stage):
        batch = by_stage[st]
        print(f"=== Stage {st}: running {len(batch)} experiments (jobs={args.jobs}, omp={args.omp_threads}) ===", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futs = {pool.submit(run_one, work_dir, name, args.omp_threads): name for name in batch}
            for fut in concurrent.futures.as_completed(futs):
                res = fut.result()
                summary.append(res)
                print(f"  [{res['name']}] rc={res['rc']} ({res['seconds']}s)", flush=True)

    out_json = work_dir / "runs" / "sweep_summary.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
