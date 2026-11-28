#!/usr/bin/env python3
"""Prepare a pre-main-sequence Sun and two central-accretion experiments."""
import argparse
from pathlib import Path


def write_case(directory, stage, seed, initial_stage):
    directory.mkdir(parents=True, exist_ok=True)
    if seed == 0:
        setup = {
            "pms": "create_pre_main_sequence_model = .true.",
            "zams": """change_initial_Z = .true.
    new_Z = 0.016669112141916194d0
    change_initial_Y = .true.
    new_Y = 0.2607859315548244d0
    set_initial_dt = .true.
    years_for_initial_dt = 1000d0""",
        }[stage]
        job = f"""{setup}
    change_initial_net = .true.
    new_net_name = 'pp_cno_extras_o18_ne22.net'
    save_model_when_terminate = .true.
    save_model_filename = 'solar_{stage}.mod'"""
        controls = "max_model_number = 1" if stage == "pms" else "max_model_number = 10"
    else:
        job = f"""load_saved_model = .true.
    load_model_filename = '../{initial_stage}/solar_{initial_stage}.mod'"""
        controls = f"""max_age = 1.30d10
    x_integer_ctrl(1) = 2
    x_logical_ctrl(2) = .true.
    x_ctrl(1) = {seed:.16e}
    x_ctrl(2) = 0.08d0
    x_ctrl(3) = 0.1d0
    x_ctrl(4) = 0.05d0"""
    # The ZAMS file header must match the input Y,Z before the job changes them.
    mesh = "0.7d0" if seed == 0 else "1.2d0"
    time = "0.6d0" if seed == 0 else "1d0"
    use_zams_table = seed == 0 and stage == "zams"
    initial_y = "0.28d0" if use_zams_table else "0.2607859315548244d0"
    initial_z = "0.02d0" if use_zams_table else "0.016669112141916194d0"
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
    initial_y = {initial_y}
    initial_z = {initial_z}
    mixing_length_alpha = 1.6639249313936648d0
    atm_T_tau_opacity = 'varying'
    do_conv_premix = .true.
    overshoot_scheme(1) = 'exponential'
    overshoot_zone_type(1) = 'any'
    overshoot_zone_loc(1) = 'any'
    overshoot_bdy_loc(1) = 'any'
    overshoot_f(1) = 0.01d0
    overshoot_f0(1) = 0.005d0
    mesh_delta_coeff = {mesh}
    time_delta_coeff = {time}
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
    parser.add_argument("--initial-stage", choices=("pms", "zams"), default="pms",
                        help="choose pre-MS construction or composition-adjusted standard ZAMS")
    args = parser.parse_args()
    stage = args.initial_stage
    write_case(args.output / stage, stage, 0, stage)
    # MESA's IAU nominal GM_sun divided by CODATA G, in kg.
    solar_mass_kg = 1.988409870698051e30
    for exponent in (10, 8):
        write_case(args.output / f"seed{exponent}", "evolve", solar_mass_kg * 10**-exponent, stage)


if __name__ == "__main__":
    main()
