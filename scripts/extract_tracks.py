#!/usr/bin/env python3
"""Extract compact evolutionary tracks, structure profiles, and distant-observer SEDs from MESA LOGS.

Computes synthetic optical-to-mid-infrared magnitudes (Gaia G/BP/RP proxies and WISE W3/W4 12/22 um
excesses for star + megastructure waste heat at configurable collector radius R_swarm) and writes
compact CSV summaries and SVG plots. Stdlib only.
"""

import argparse
import csv
import json
import math
import pathlib
from typing import Dict, List, Tuple

# Physical constants (cgs)
H_PLANCK = 6.62607015e-27
C_LIGHT = 2.99792458e10
K_BOLTZ = 1.380649e-16
SIGMA_SB = 5.670374419e-5
LSUN = 3.828e33
RSUN = 6.957e10
AU_CM = 1.495978707e13
PC_CM = 3.085677581491367e18


def parse_mesa_table(path: pathlib.Path) -> Tuple[Dict[str, str], List[Dict[str, float]]]:
    lines = path.read_text().splitlines()
    hdr_names = lines[1].split()
    hdr_vals = lines[2].split()
    header = dict(zip(hdr_names, hdr_vals))
    col_names = lines[5].split()
    rows: List[Dict[str, float]] = []
    for ln in lines[6:]:
        parts = ln.split()
        if not parts:
            continue
        row = {}
        for k, v in zip(col_names, parts):
            try:
                row[k] = float(v.replace("D", "E").replace("d", "e"))
            except ValueError:
                row[k] = float("nan")
        rows.append(row)
    return header, rows


def planck_nu(nu: float, temp: float) -> float:
    """Planck specific intensity B_nu(T) [erg s^-1 cm^-2 Hz^-1 sr^-1]."""
    if temp <= 0.0:
        return 0.0
    x = (H_PLANCK * nu) / (K_BOLTZ * temp)
    if x > 700.0:
        return 0.0
    if x < 1e-6:
        return (2.0 * nu * nu * K_BOLTZ * temp) / (C_LIGHT * C_LIGHT)
    return (2.0 * H_PLANCK * (nu ** 3) / (C_LIGHT * C_LIGHT)) / math.expm1(x)


def ab_mag_at_10pc(L_star_esc_cgs: float, T_star: float, L_ir_cgs: float, T_swarm: float, lam_um: float) -> float:
    """Monochromatic AB absolute magnitude M_AB at 10 pc for combined unobscured star + IR waste shell."""
    nu = C_LIGHT / (lam_um * 1e-4)
    # Normalization: int pi * B_nu(T) dnu = sigma * T^4 => L_nu = L_bol * (pi * B_nu(T) / (sigma * T^4))
    L_nu = 0.0
    if L_star_esc_cgs > 0.0 and T_star > 0.0:
        L_nu += L_star_esc_cgs * (math.pi * planck_nu(nu, T_star)) / (SIGMA_SB * (T_star ** 4))
    if L_ir_cgs > 0.0 and T_swarm > 0.0:
        L_nu += L_ir_cgs * (math.pi * planck_nu(nu, T_swarm)) / (SIGMA_SB * (T_swarm ** 4))
    if L_nu <= 0.0:
        return 99.0
    f_nu_10pc = L_nu / (4.0 * math.pi * ((10.0 * PC_CM) ** 2))
    return -2.5 * math.log10(f_nu_10pc) - 48.60


def downsample_rows(rows: List[Dict[str, float]], max_points: int = 250) -> List[Dict[str, float]]:
    if len(rows) <= max_points:
        return rows
    keep = {0, len(rows) - 1}
    step = (len(rows) - 1) / float(max_points - 1)
    for i in range(max_points):
        keep.add(int(round(i * step)))
    # Also retain points near rapid radius/luminosity transitions
    for i in range(1, len(rows) - 1):
        if abs(rows[i].get("log_R", 0.0) - rows[i - 1].get("log_R", 0.0)) > 0.008:
            keep.add(i)
    return [rows[i] for i in sorted(keep)]


def extract_all(work_dir: pathlib.Path, out_dir: pathlib.Path, r_swarm_au: float = 1.0) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    tracks_dir = out_dir / "tracks"
    tracks_dir.mkdir(parents=True, exist_ok=True)

    summary_rows: List[Dict[str, object]] = []
    r_swarm_cm = r_swarm_au * AU_CM

    candidates: List[Tuple[str, pathlib.Path]] = []
    for job_hist in sorted((work_dir / "runs").glob("*/LOGS/history.data")):
        candidates.append((job_hist.parent.parent.name, job_hist))
    seen_names = {c[0] for c in candidates}
    for logs_dir in sorted(work_dir.glob("LOGS_*")):
        hist_file = logs_dir / "history.data"
        rname = logs_dir.name.removeprefix("LOGS_")
        if hist_file.exists() and rname not in seen_names:
            candidates.append((rname, hist_file))

    for run_name, hist_file in candidates:
        _, rows = parse_mesa_table(hist_file)
        if not rows:
            continue

        thin = downsample_rows(rows)
        csv_cols = [
            "model_number", "star_age_Gyr", "star_mass", "log_L_surf", "L_bol_obs_Lsun",
            "L_Lnuc_Lsun", "L_ext_Lsun", "F_ext_Fsun", "Teff_bol_obs", "R_Rsun",
            "log_center_T", "log_center_Rho", "center_h1", "m_conv_env_Msun", "T_bcz_K",
            "mdot_lift_Msun_yr", "P_lift_Lsun", "P_torque_Lsun", "omega_div_omega_crit",
            "R_eq_div_R_pol", "irradiance_invariant", "delta_nu", "nu_max",
            "astero_dnu_scaling_ratio", "surf_li7", "surf_he4",
            "M_G_opt", "M_BP_minus_RP", "M_G_minus_W4",
        ]

        out_csv = tracks_dir / f"{run_name}.csv"
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=csv_cols)
            w.writeheader()
            for r in thin:
                L_esc = r.get("L_escaped_Lsun", 10.0 ** r.get("log_L", 0.0)) * LSUN
                L_ir = r.get("L_waste_IR_Lsun", 0.0) * LSUN
                T_obs = r.get("Teff_bol_obs", 10.0 ** r.get("log_Teff", 3.76))
                T_sw = (L_ir / (4.0 * math.pi * r_swarm_cm * r_swarm_cm * SIGMA_SB)) ** 0.25 if L_ir > 0 else 0.0

                m_bp = ab_mag_at_10pc(L_esc, T_obs, L_ir, T_sw, 0.51)
                m_g = ab_mag_at_10pc(L_esc, T_obs, L_ir, T_sw, 0.62)
                m_rp = ab_mag_at_10pc(L_esc, T_obs, L_ir, T_sw, 0.78)
                m_w4 = ab_mag_at_10pc(L_esc, T_obs, L_ir, T_sw, 22.1)

                w.writerow({
                    "model_number": int(r["model_number"]),
                    "star_age_Gyr": round(r["star_age"] * 1e-9, 7),
                    "star_mass": round(r["star_mass"], 6),
                    "log_L_surf": round(r["log_L"], 6),
                    "L_bol_obs_Lsun": round(r.get("L_bol_obs_Lsun", 10.0 ** r["log_L"]), 6),
                    "L_Lnuc_Lsun": round(10.0 ** r.get("log_Lnuc", -99.0), 6),
                    "L_ext_Lsun": round(r.get("L_ext_Lsun", 0.0), 6),
                    "F_ext_Fsun": round(r.get("F_ext_Fsun", 0.0), 6),
                    "Teff_bol_obs": round(T_obs, 2),
                    "R_Rsun": round(10.0 ** r["log_R"], 6),
                    "log_center_T": round(r["log_center_T"], 6),
                    "log_center_Rho": round(r["log_center_Rho"], 6),
                    "center_h1": round(r["center_h1"], 6),
                    "m_conv_env_Msun": round(r.get("m_conv_env_Msun", 0.0), 6),
                    "T_bcz_K": round(r.get("T_bcz_K", 0.0), 1),
                    "mdot_lift_Msun_yr": float(f"{r.get('mdot_lift_Msun_yr', 0.0):.5e}"),
                    "P_lift_Lsun": float(f"{r.get('P_lift_Lsun', 0.0):.5e}"),
                    "P_torque_Lsun": float(f"{r.get('P_torque_Lsun', 0.0):.5e}"),
                    "omega_div_omega_crit": round(r.get("omega_div_omega_crit", 0.0), 5),
                    "R_eq_div_R_pol": round(r.get("R_eq_div_R_pol", 1.0), 5),
                    "irradiance_invariant": round(r.get("irradiance_invariant", 0.0), 6),
                    "delta_nu": round(r.get("delta_nu", 0.0), 3),
                    "nu_max": round(r.get("nu_max", 0.0), 2),
                    "astero_dnu_scaling_ratio": round(r.get("astero_dnu_scaling_ratio", 1.0), 5),
                    "surf_li7": float(f"{r.get('surf_li7', 0.0):.5e}"),
                    "surf_he4": round(r.get("surf_he4", 0.0), 5),
                    "M_G_opt": round(m_g, 4),
                    "M_BP_minus_RP": round(m_bp - m_rp, 4),
                    "M_G_minus_W4": round(m_g - m_w4, 4),
                })

        # Find settled post-onset state (~4.67 Gyr = +100 Myr after 4.57 Gyr onset, if applicable) and final state
        r_start = rows[0]
        r_100m = min(rows, key=lambda x: abs(x["star_age"] - 4.67e9))
        r_end = rows[-1]
        summary_rows.append({
            "run": run_name,
            "n_steps": len(rows),
            "age_start_Gyr": round(r_start["star_age"] * 1e-9, 4),
            "age_end_Gyr": round(r_end["star_age"] * 1e-9, 4),
            "M_end_Msun": round(r_end["star_mass"], 5),
            "R_100Myr_Rsun": round(10.0 ** r_100m["log_R"], 5),
            "Teff_100Myr_K": round(r_100m.get("Teff_bol_obs", 10.0 ** r_100m["log_Teff"]), 1),
            "Lnuc_100Myr_Lsun": round(10.0 ** r_100m.get("log_Lnuc", -99.0), 5),
            "Mcz_100Myr_Msun": round(r_100m.get("m_conv_env_Msun", 0.0), 6),
            "Tc_100Myr_MK": round((10.0 ** r_100m["log_center_T"]) * 1e-6, 4),
            "dnu_100Myr_uHz": round(r_100m.get("delta_nu", 0.0), 2),
            "R_end_Rsun": round(10.0 ** r_end["log_R"], 5),
            "Teff_end_K": round(r_end.get("Teff_bol_obs", 10.0 ** r_end["log_Teff"]), 1),
            "Lnuc_end_Lsun": round(10.0 ** r_end.get("log_Lnuc", -99.0), 5),
            "center_h1_end": round(r_end["center_h1"], 6),
        })

    (out_dir / "summary.json").write_text(json.dumps(summary_rows, indent=2) + "\n")
    if summary_rows:
        with open(out_dir / "summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
            w.writeheader()
            w.writerows(summary_rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", default="mesa")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--swarm-au", type=float, default=1.0)
    args = ap.parse_args()
    extract_all(pathlib.Path(args.work_dir), pathlib.Path(args.out_dir), args.swarm_au)


if __name__ == "__main__":
    main()
