#!/usr/bin/env python3
"""Extract actual accepted MESA models, including numerical and physical endpoints.

Pass the parent directories of independent case groups with --runs. If a case
was retried in a separate directory, pass only the final run for that case
using --case-dir. Ambiguous inputs are rejected.
"""

import argparse
import csv
import math
import re
from pathlib import Path


LSUN_ERG_S = 3.828e33
SEC_PER_YEAR = 365.25 * 86400
MSUN_G = 1.3271244e26 / 6.67430e-8  # MESA r26.04.1 const_def
FLOAT_WITHOUT_E = re.compile(r"^([+-]?\d*\.\d+)([+-]\d{3})$")
# (MESA history column, published column, multiplicative unit conversion)
COLUMNS = [
    ("model_number", "model_number", 1), ("star_age", "elapsed_yr", 1),
    ("time_step", "dt_yr", 1), ("photosphere_L", "L_surface_Lsun", 1),
    ("luminosity_ergs_s", "L_outer_erg_s", 1),
    ("effective_T", "Teff_K", 1), ("photosphere_r", "R_surface_Rsun", 1),
    ("tau_factor", "tau_factor", 1),
    ("star_mass", "M_total_Msun", 1), ("bh_mass_g", "M_BH_kg", 1e-3),
    ("bh_radius_cm", "R_B_cm", 1), ("bh_lum_erg_s", "L_BH_Lsun", 1/LSUN_ERG_S),
    ("L_center", "L_center_Lsun", 1), ("r_center_cm", "R_center_cm", 1),
    ("m_center_gm", "M_center_g", 1), ("bh_cavity_g", "M_cavity_g", 1),
    ("bh_inflow_g_s", "Mdot_in_kg_s", 1e-3), ("bh_efficiency", "epsilon", 1),
    ("bh_trap_ratio", "trap_ratio", 1), ("bh_spin", "spin", 1),
    ("bh_Ledd_erg_s", "L_Edd_Lsun", 1/LSUN_ERG_S),
    ("bh_Lconv_erg_s", "L_conv_max_Lsun", 1/LSUN_ERG_S),
    ("bh_kappa_rad", "kappa_rad_cm2g", 1), ("bh_kappa_eff", "kappa_eff_cm2g", 1),
    ("bh_bondi_supply_g_s", "Mdot_Bondi_kg_s", 1e-3),
    ("bh_host_tdyn_s", "host_tdyn_s", 1), ("bh_growth_time_s", "BH_growth_time_s", 1),
    ("bh_first_face_div_RB", "first_face_over_R_B", 1),
    ("bh_gas_cs_cm_s", "cs_B_cms", 1), ("bh_gas_rho_cgs", "rho_B_gcm3", 1),
    ("bh_gas_gamma1", "gamma1_B", 1), ("bh_conv_mass_frac", "conv_envelope_fraction", 1),
    ("conv_mx1_top", "conv_mx1_top", 1), ("conv_mx1_bot", "conv_mx1_bot", 1),
    ("conv_mx2_top", "conv_mx2_top", 1), ("conv_mx2_bot", "conv_mx2_bot", 1),
    ("bh_rad_mass_g", "M_rad_g", 1), ("bh_initial_total_g", "M_initial_total_g", 1),
    ("log_center_T", "log_center_T", 1), ("log_center_Rho", "log_center_Rho", 1),
    ("log_Lnuc", "log_Lnuc_Lsun", 1), ("max_conv_vel_div_csound", "max_conv_Mach", 1),
    ("num_zones", "num_zones", 1), ("rel_E_err", "rel_E_err", 1),
]
SUMMARY_COLUMNS = [
    "case", "models", "termination_code", "exit_code", "last_model", "elapsed_yr",
    "L_surface_Lsun", "Teff_K", "R_surface_Rsun", "max_L_surface_Lsun", "max_R_surface_Rsun",
    "M_BH_kg", "M_BH_frac_total", "R_B_frac_surface", "max_mass_budget_residual_frac",
    "integrated_growth_residual_frac_MBH",
]
BOUNDARY_STOPS = {
    "BH growth faster than host dynamical time", "Bondi cavity gas self-gravity",
    "Bondi radius reaches photosphere", "resolved gas exhausted",
}


def history_rows(path, columns=COLUMNS):
    with path.open() as history:
        names = next(line.split() for line in history if line.lstrip().startswith("model_number "))
        indices = [(names.index(name), label, factor) for name, label, factor in columns]
        rows = []
        for line in history:
            values = line.split()
            if not values:
                continue
            if len(values) != len(names):
                raise ValueError(f"incomplete history row in {path}: {values[:1]}")
            row = {}
            for idx, label, factor in indices:
                token = FLOAT_WITHOUT_E.sub(r"\1e\2", values[idx].replace("D", "E"))
                value = float(token) * factor
                if not math.isfinite(value):
                    raise ValueError(f"nonfinite {label} at model {values[0]}")
                row[label] = value
            # MESA may append after a backup/restart from an earlier checkpoint.
            while rows and rows[-1]["model_number"] >= row["model_number"]:
                rows.pop()
            rows.append(row)
        return rows


def write_table(path, columns, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.15g}" if isinstance(v, float) else v for k, v in row.items()})


def summarize(folder, out):
    status = (folder / "exit_code").read_text().strip()
    log = (folder / "run.log").read_text(errors="replace")
    reasons = re.findall(r"^termination code:\s*([^\n]+)", log, re.MULTILINE)
    reason = reasons[-1].strip() if reasons else "process exited without MESA termination code"
    summary = dict(case=folder.name, termination_code=reason, exit_code=status, models=0)
    history = folder / "LOGS/history.data"
    if not history.is_file():
        return summary
    rows = history_rows(history)
    if not rows:
        return summary
    # r26.04.1 may write the terminal trial after a pre-Newton guard. Its
    # model clock advances while all integrated accretion state stays frozen.
    if reason in BOUNDARY_STOPS and len(rows) > 1:
        prev, trial = rows[-2:]
        if (trial["elapsed_yr"] > prev["elapsed_yr"]
                and trial["M_BH_kg"] == prev["M_BH_kg"]
                and trial["M_rad_g"] == prev["M_rad_g"]):
            rows.pop()
    last = rows[-1]
    budget_errors = [
        abs((r["M_total_Msun"] * MSUN_G - r["M_initial_total_g"]) + r["M_rad_g"])
        / r["M_initial_total_g"] for r in rows
    ]
    if len(rows) > 1:
        received = math.fsum(
            r["dt_yr"] * SEC_PER_YEAR * r["Mdot_in_kg_s"] * (1 - r["epsilon"])
            for r in rows[1:]
        )
        summary["integrated_growth_residual_frac_MBH"] = (
            (last["M_BH_kg"] - rows[0]["M_BH_kg"]) - received
        ) / last["M_BH_kg"]
    summary.update(models=len(rows), last_model=int(last["model_number"]),
                   max_L_surface_Lsun=max(r["L_surface_Lsun"] for r in rows),
                   max_R_surface_Rsun=max(r["R_surface_Rsun"] for r in rows),
                   M_BH_frac_total=last["M_BH_kg"] / (last["M_total_Msun"] * MSUN_G * 1e-3),
                   R_B_frac_surface=last["R_B_cm"] / (last["R_surface_Rsun"] * 6.957e10),
                   max_mass_budget_residual_frac=max(budget_errors))
    summary.update({k: last[k] for k in ("elapsed_yr", "L_surface_Lsun", "Teff_K",
                                         "R_surface_Rsun", "M_BH_kg")})
    write_table(out / f"matrix_{folder.name}.csv", list(last), rows)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", nargs="+", type=Path, default=[])
    parser.add_argument("--case-dir", action="append", type=Path, default=[])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    paths = args.case_dir + [f.parent for root in args.runs for f in root.glob("*/exit_code")]
    if not paths or len({p.name for p in paths}) != len(paths):
        parser.error("select one finished directory per case")
    args.out.mkdir(parents=True, exist_ok=True)
    summary = [summarize(folder, args.out) for folder in sorted(paths)]
    write_table(args.out / "matrix_summary.csv", SUMMARY_COLUMNS, summary)


if __name__ == "__main__":
    main()
