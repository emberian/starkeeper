#!/usr/bin/env python3
"""Prepare a pre-main-sequence Sun and two central-accretion experiments."""
import argparse
from pathlib import Path


def write_case(directory, phase, seed):
    directory.mkdir(parents=True, exist_ok=True)
    job = (
        """create_pre_main_sequence_model = .true.
    change_initial_net = .true.
    new_net_name = 'pp_cno_extras_o18_ne22.net'
    save_model_when_terminate = .true.
    save_model_filename = 'solar_pms.mod'"""
        if phase == "pms"
        else """load_saved_model = .true.
    load_model_filename = '../pms/solar_pms.mod'"""
    )
    # Match the abundance calibration and overshoot from the authors' 10^-10 case.
    # The single-step PMS save freezes the same starting model for both seeds.
    controls = (
        "max_model_number = 1"
        if phase == "pms"
        else f"""max_age = 1.30d10
    x_integer_ctrl(1) = 2
    x_logical_ctrl(2) = .true.
    x_ctrl(1) = {seed:.16e}
    x_ctrl(2) = 0.08d0
    x_ctrl(3) = 0.1d0"""
    )
    (directory / "inlist").write_text(f"""&star_job
    {job}
    warn_run_star_extras = .false.
    history_columns_file = 'history_columns.list'
/
&eos
/
&colors
/
&kap
    Zbase = 0.016669112141916194d0
/
&controls
    initial_mass = 1d0
    initial_y = 0.2607859315548244d0
    initial_z = 0.016669112141916194d0
    mixing_length_alpha = 1.6639249313936648d0
    atm_T_tau_opacity = 'varying'
    do_conv_premix = .true.
    overshoot_scheme(1) = 'exponential'
    overshoot_zone_type(1) = 'any'
    overshoot_zone_loc(1) = 'any'
    overshoot_bdy_loc(1) = 'any'
    overshoot_f(1) = 0.01d0
    overshoot_f0(1) = 0.005d0
    mesh_delta_coeff = 0.7d0
    time_delta_coeff = 0.6d0
    min_dq = 1d-15
    min_dq_for_split = 1d-15
    min_dq_for_xa = 1d-15
    min_dq_for_xa_convective = 1d-7
    min_dq_for_logT = 1d-15
    mesh_min_dlnR = 1d-10
    max_surface_cell_dq = 1d-13
    max_center_cell_dq = 1d-10
    R_function_param = 1d-5
    R_function2_weight = 1d0
    R_function2_param1 = 0.99d0
    M_function_weight = 1d0
    max_allowed_nz = 20000
    history_interval = 1
    terminal_interval = 50
    write_profiles_flag = .false.
    photo_interval = 100
    {controls}
/
&pgstar
/
""")
    (directory / "history_columns.list").write_text(
        """model_number
num_zones
star_age
star_mass
luminosity
radius
Teff
log_LH
log_Lnuc
log_center_T
log_center_Rho
center h1
surface he4
mass_conv_core
conv_mx1_top
conv_mx1_bot
"""
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_case(args.output / "pms", "pms", 0)
    # MESA's IAU nominal GM_sun divided by CODATA G, in kg.
    solar_mass_kg = 1.988409870698051e30
    for exponent in (10, 8):
        write_case(args.output / f"seed{exponent}", "evolve", solar_mass_kg * 10**-exponent)


if __name__ == "__main__":
    main()
