#!/usr/bin/env python3
"""Extract accepted envelope velocities and energies, with MESA restart handling.

Call with an output directory followed by one or more completed case directories.
The generated tracks keep the integral envelope energies in MESA's native erg.
"""

import argparse
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "matrix"))
from extract_matrix import history_rows, write_table


COLUMNS = [
    ("model_number", "model_number", 1),
    ("star_age", "elapsed_yr", 1),
    ("time_step", "dt_yr", 1),
    ("bh_mass_g", "M_BH_kg", 0.001),
    ("bh_gas_rho_cgs", "rho_boundary_g_cm3", 1),
    ("bh_gas_cs_cm_s", "cs_boundary_cm_s", 1),
    ("bh_gas_gamma1", "Gamma1_boundary", 1),
    ("bh_radius_cm", "R_B_cm", 1),
    ("bh_cavity_g", "M_cavity_kg", 0.001),
    ("dynamic_timescale", "t_dyn_s", 1 / (2 * math.pi)),
    ("bh_growth_time_s", "t_growth_s", 1),
    ("bh_lum_erg_s", "L_BH_erg_s", 1),
    ("photosphere_r", "R_surface_Rsun", 1),
    ("photosphere_L", "L_surface_Lsun", 1),
    ("v_div_csound_max", "max_abs_radial_Mach", 1),
    ("v_div_csound_surf", "surface_radial_Mach", 1),
    ("v_surf", "v_surface_cm_s", 1),
    ("v_div_vesc", "v_surface_div_vesc", 1),
    ("total_radial_kinetic_energy", "E_kin_erg", 1),
    ("total_gravitational_energy", "E_grav_erg", 1),
    ("total_internal_energy", "E_internal_erg", 1),
    ("total_energy", "E_total_erg", 1),
    ("rel_E_err", "rel_step_energy_error", 1),
    ("rel_run_E_err", "rel_run_energy_error", 1),
    ("work_inward_at_center", "inner_work_erg_s", 1),
    ("v_center", "v_boundary_cm_s", 1),
    ("bh_first_face_div_RB", "inner_face_div_RB", 1),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("folders", nargs="+", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for folder in args.folders:
        rows = history_rows(folder / "LOGS" / "history.data", columns=COLUMNS)
        if not rows:
            raise ValueError(f"no accepted models for {folder}")
        # Scale of pressure work for a material piston at RB. The actual
        # inner surface admits a gas flux, so this is a diagnostic only.
        for previous, row in zip([None, *rows[:-1]], rows):
            power = 0.
            if previous and row["Gamma1_boundary"] > 0:
                pressure = row["rho_boundary_g_cm3"] * row["cs_boundary_cm_s"]**2 / row["Gamma1_boundary"]
                r0, r1 = previous["R_B_cm"], row["R_B_cm"]
                delta_volume = (4 * math.pi / 3) * (r1 - r0) * (r1*r1 + r0*r1 + r0*r0)
                power = pressure * delta_volume / (row["dt_yr"] * 31557600.)
            row["P_dV_dt_scale_erg_s"] = power
        write_table(args.out / f"hydro_{folder.name}.csv", list(rows[-1]), rows)


if __name__ == "__main__":
    main()
