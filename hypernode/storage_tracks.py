"""Continue a Gossage et al. 5 Gyr MESA profile with r26.04.1.

Input is five_gyr_profile.data from MESA_run_directories_to_5Gyr in
doi:10.5281/zenodo.15680676. Use the 00008M_dir non-rotating model.
"""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

COLUMNS = ("model_number", "star_age", "star_mass", "log_L", "log_R", "log_Teff",
           "log_center_T", "log_center_Rho", "center_h1", "center_he3", "center_he4",
           "total_mass_h1", "mass_conv_core", "power_nuc_burn", "rel_run_E_err")
INLIST = """&star_job
   load_saved_model = .true.
   load_model_filename = 'warm.mod'
   set_initial_dt = .true.
   years_for_initial_dt = 1d7
   history_columns_file = 'history_columns.list'
   show_log_description_at_start = .false.
/
&eos
/
&kap
   Zbase = {metal:.12f}
   kap_file_prefix = 'gs98'
   kap_lowT_prefix = 'lowT_Freedman11'
/
&controls
   initial_mass = {mass:.16f}
   initial_z = {metal:.12f}
   initial_y = 0.2703
   atm_option = 'table'
   atm_table = 'tau_100'
   mixing_length_alpha = 1.82
   energy_eqn_option = 'dedt'
   max_age = 1.3d13
   Teff_lower_limit = 200
   xa_central_lower_limit_species(1) = 'h1'
   xa_central_lower_limit(1) = 1d-4
   max_years_for_timestep = 1d11
   max_timestep_factor = 2.0
   mesh_delta_coeff = 1.5
   write_profiles_flag = .false.
   photo_interval = 1000000
   history_interval = 1
   terminal_interval = 10
/
&pgstar
/
"""


def make_model(source, destination):
    with source.open() as f:
        f.readline()
        names = f.readline().split()
        info = dict(zip(names, f.readline().split(), strict=True))
    p = np.genfromtxt(source, names=True, skip_header=5)
    if not np.array_equal(p["zone"], np.arange(1, len(p) + 1)):
        raise ValueError("Profile must be ordered from surface to center")
    dq = p["dm"] / np.sum(p["dm"])
    if not np.allclose(np.cumsum(dq[::-1])[::-1], p["q"], rtol=2e-9):
        raise ValueError("Profile shell weights disagree with mass coordinates")
    mass = float(info["star_mass"])
    z = np.dot(dq, p["z_mass_fraction_metals"])
    isotopes = ["h1", "he3", "he4", "c12", "n14", "o16", "ne20", "mg24"]
    xa = np.empty((len(p), len(isotopes)))
    for k, isotope in enumerate(isotopes[:-2]):
        xa[:, k] = p[isotope]
    # The published profile omits the radial neon column. Its tabulated total
    # and central share agree for this fully mixed near-threshold dwarf.
    xa[:, -2] = float(info["center_ne20"])
    xa[:, -1] = 1 - xa[:, :-1].sum(axis=1)
    for k, isotope in enumerate(isotopes[:-1]):
        if not np.isclose(mass * np.dot(dq, xa[:, k]), float(info["star_mass_" + isotope]),
                          rtol=3e-7, atol=1e-14):
            raise ValueError(f"Reconstruction changed total {isotope}")
    if np.any(xa < 0) or not np.allclose(xa[:, 3:].sum(axis=1), p["z_mass_fraction_metals"]):
        raise ValueError("Invalid composition or metal budget")
    # Preserve dimensionless M, R and L in the newer nominal solar units.
    # The donor uses 6.9598e10 cm and 1.9892e33 g per solar radius/mass.
    hydro = np.column_stack((np.log(10) * p["logRho"], np.log(10) * p["logT"],
                             np.log(6.957e10) + np.log(10) * p["logR"],
                             3.828e33 * p["luminosity"], dq))
    properties = {"M/Msun": mass, "model_number": 1, "star_age": float(info["star_age"]),
                  "n_shells": len(p), "species": len(isotopes), "net_name": "'basic.net'",
                  "initial_z": z, "mixing_length_alpha": 1.82, "Teff": float(info["Teff"]),
                  "power_nuc_burn": float(info["power_nuc_burn"])}
    with destination.open("w") as f:
        f.write("0 -- single nonrotating MESA model\n\n")
        for key, value in properties.items():
            f.write(f"{key:>28} {value}\n")
        f.write("\n" + " ".join(["lnd", "lnT", "lnR", "L", "dq", *isotopes]) + "\n")
        for j, row in enumerate(np.column_stack((hydro, xa)), 1):
            f.write(f"{j} " + " ".join(f"{x:.18e}" for x in row) + "\n")
    return mass, z


def run(profile, executable, directory):
    directory.mkdir(parents=True, exist_ok=False)
    mass, metal = make_model(profile, directory / "warm.mod")
    inlist = INLIST.format(mass=mass, metal=metal)
    (directory / "inlist").write_text(inlist)
    (directory / "history_columns.list").write_text("\n".join(COLUMNS) + "\n")
    with (directory / "terminal.log").open("w") as log:
        with subprocess.Popen([executable], cwd=directory, stdout=log,
                              stderr=subprocess.STDOUT) as process:
            (directory / "star.pid").write_text(f"{process.pid}\n")
            if process.wait():
                raise RuntimeError(f"See {directory / 'terminal.log'}")


def write_history(directory, output):
    history = np.genfromtxt(directory / "LOGS/history.data", skip_header=5, names=True)
    # Rejected or backed-up MESA steps can leave duplicate entries.
    accepted = []
    for row in np.atleast_1d(history):
        while accepted and accepted[-1]["model_number"] >= row["model_number"]:
            accepted.pop()
        accepted.append(row)
    ages = [row["star_age"] for row in accepted]
    if not accepted or not np.all(np.diff(ages) > 0):
        raise ValueError("Incomplete or out-of-order accepted history")
    with output.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(COLUMNS)
        for row in accepted:
            writer.writerow([f"{row[key]:.12g}" for key in COLUMNS])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("profile", type=Path)
    ap.add_argument("executable", type=Path)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--output", type=Path, default=Path("storage_tracks.csv"))
    ap.add_argument("--extract-only", action="store_true")
    args = ap.parse_args()
    if not args.extract_only:
        run(args.profile, args.executable.resolve(), args.directory)
    write_history(args.directory, args.output)
