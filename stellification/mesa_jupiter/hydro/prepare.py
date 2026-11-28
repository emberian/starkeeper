#!/usr/bin/env python3
"""Prepare a radial-momentum run from a cooled Jupiter and the matrix controls."""

import argparse
from pathlib import Path
import re
from string import Template


HERE = Path(__file__).resolve().parent
MATRIX = HERE.parent / "matrix"


def insert_controls(inlist, group, settings):
    """Insert before the group terminator so these settings take precedence."""
    pattern = rf"(^&{group}\s*$[\s\S]*?)(^/)"
    result, count = re.subn(pattern, r"\g<1>" + settings + "\n/", inlist,
                            count=1, flags=re.MULTILINE)
    if count != 1:
        raise ValueError(f"missing namelist {group}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("host", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--closure", choices=["trapped", "bellinger", "unseeded"],
                        default="trapped")
    parser.add_argument("--acoustic", action="store_true",
                        help="resolve the first three hours at steps of at most 60 seconds")
    args = parser.parse_args()
    host = args.host.resolve(strict=True)
    inputs = Template((MATRIX / "inlist.template").read_text()).substitute(
        closure_number={"trapped": 3, "bellinger": 2, "unseeded": 0}[args.closure],
        seed_kg="9.38d20", spin_up=".false.")
    inputs = insert_controls(inputs, "star_job", """
    warn_run_star_extras = .false.
    change_initial_v_flag = .true.
    new_v_flag = .true.
    profile_columns_file = 'profile_columns.list'
    write_profile_when_terminate = .true.
    filename_for_profile_when_terminate = 'final_profile.data'""")
    # The same T(tau) pressure-temperature boundary as the matrix. The
    # interior face-momentum equations include acceleration dv/dt.
    settings = """
    use_Pvsc_art_visc = .true.
    profile_interval = 10
    max_num_profile_models = 30
    photo_interval = 50"""
    if args.acoustic:
        settings += """
    steps_before_use_velocity_time_centering = 0
    include_P_in_velocity_time_centering = .true.
    include_L_in_velocity_time_centering = .true.
    max_timestep = 60
    max_age_in_seconds = 10800"""
    inputs = insert_controls(inputs, "controls", settings)
    columns = (MATRIX / "history_columns.list").read_text().splitlines()
    columns += """dynamic_timescale v_div_csound_max v_div_csound_surf v_surf
        v_div_vesc total_radial_kinetic_energy total_gravitational_energy
        total_internal_energy total_energy rel_run_E_err work_inward_at_center
        v_center""".split()
    args.destination.mkdir()
    (args.destination / "host.mod").symlink_to(host)
    (args.destination / "inlist").write_text(inputs)
    (args.destination / "profile_columns.list").symlink_to(HERE / "profile_columns.list")
    (args.destination / "history_columns.list").write_text(
        "\n".join(dict.fromkeys(columns)) + "\n")


if __name__ == "__main__":
    main()
