#!/usr/bin/env python3
"""Compare the cold MESA core with GS98 ÆSOPUS and nearby DFT-MD states.

--profile is the plain profile.data at 4.57 Gyr. --baseline is the accepted
MESA history for the same model with a Ceres seed and the usual BH workdir.
The two VizieR tables must include all columns (-out.all from J/AJ/156/149).
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "matrix"))
from extract_matrix import history_rows, write_table


G = 6.67430e-8               # cgs
C = 2.99792458e10
LSUN = 3.828e33
YEAR = 365.25*86400
CERES = 9.38e23              # g


def read_profile(path):
    with path.open() as f:
        header = next(row.split() for row in f if row.lstrip().startswith("zone "))
        return {key: col for key, col in zip(header, np.loadtxt(f, ndmin=2).T)}


def read_vizier(path):
    with path.open() as f:
        lines = (x.rstrip("\r\n") for x in f if x.strip() and not x.startswith("#"))
        names = next(lines).split("\t")
        next(lines)    # units
        next(lines)    # separator
        return list(csv.DictReader(lines, fieldnames=names, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="include the native photon opacity from the first BH step")
    for k in ("profile", "grid", "thermo", "transport", "out"):
        parser.add_argument("--"+k, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    p = read_profile(args.profile)
    i = np.argmax(p["zone"])
    log_t = p["logT"][i]
    rho = 10**p["logRho"][i]
    cs = p["csound"][i]
    log_r = p["logRho"][i] + 18 - 3*log_t
    with args.grid.open() as f:
        next(f)
        rs = np.asarray(next(f).split(), dtype=float)
        vals = np.loadtxt(f)
    ts = vals[:, 0]
    r_proj = min(log_r, rs[-1])
    interp = RegularGridInterpolator((ts,rs),vals[:,1:])
    aes = 10**interp([[log_t,r_proj]])[0]
    choices = [
        ("AESOPUS2.1_highR" if r_proj==log_r else "AESOPUS2.1_edge6", aes),
        ("MESA_effective_transport",p["opacity"][i]),
        ("fully_ionized_Thomson_reference",0.2*(1+0.7155))
    ]
    if args.baseline:
        # Common history coefficients are sampled from the pre-step model.
        first = next(r for r in history_rows(args.baseline) if r["kappa_rad_cm2g"] > 0)
        if abs(rho/first["rho_B_gcm3"]-1)>0.01 or abs(cs/first["cs_B_cms"]-1)>0.01:
            raise ValueError("Selected history begins at different core conditions")
        choices.insert(0, ("MESA_photons",first["kappa_rad_cm2g"]))

    radius = 2*G*CERES/cs**2
    radiation_pressure = 7.5657e-15 * 10**(4*log_t) / 3
    gas_pressure = 10**p["logP"][i] - radiation_pressure
    p_ratio = radiation_pressure/gas_pressure
    output = []
    for choice, kappa in choices:
        ratio = 3*kappa*rho*radius*cs/C
        edd = 4*np.pi*G*CERES*C/kappa
        output.append(dict(choice=choice, T_K=10**log_t, rho_gcm3=rho, cs_cms=cs, logR=log_r,
            kappa_cm2g=kappa, tau_B=kappa*rho*radius, L_Edd_Lsun=edd/LSUN, chi=ratio,
            P_rad_over_P_gas=p_ratio, Flammang_over_Edd=4*(1-1/p["gamma1"][i])*p_ratio,
            M_kg_at_chi_1=CERES*1e-3/ratio,
            Edd_efold_yr_at_eps_008=0.08/0.92*kappa*C/(4*np.pi*G*YEAR),
            Lconv_over_Ledd=16*np.pi*0.1*rho*(G*CERES)**2/(cs*p["gamma1"][i]*edd)))
    write_table(args.out / "opacity_cold_core.csv", list(output[0]), output)

    # Deep-envelope opacity support by mass. The hottest threshold excludes
    # the Freedman/GS98 blend; the AESOPUS criterion counts thermal coverage
    # of the high-R portion actually used by the alternate boundary calculation.
    all_r = p["logRho"] + 18 - 3*p["logT"]
    domain = [
        ("GS98_hot_regime_and_above_density_edge", (p["logT"] >= 3.88) & (all_r > 1)),
        ("AESOPUS_highR_tabulated", (p["logT"] >= ts[0]) & (p["logT"] <= ts[-1])
                                        & (all_r >= rs[0]) & (all_r <= rs[-1])),
        ("AESOPUS_T_in_range_above_density_edge", (p["logT"] >= ts[0]) & (p["logT"] <= ts[-1])
                                        & (all_r > rs[-1])),
    ]
    coverage = []
    for description, selected in domain:
        coverage.append(dict(domain=description, zones=np.count_nonzero(selected),
            mass_fraction=p["dm"][selected].sum()/p["dm"].sum(),
            outermost_face_R_over_Rsurf=(p["radius_cm"][selected].max()/p["radius_cm"].max()
                                         if np.any(selected) else "")))
    write_table(args.out / "opacity_host_coverage.csv", list(coverage[0]), coverage)

    # Compare states at the same logT and logrho without constructing a fictitious
    # 2D DFT table out of three discrete adiabats. Distances are in dex.
    thermo, transport = read_vizier(args.thermo), read_vizier(args.transport)
    cross = {(v["Name"].strip(), v["r"].strip()): v for v in transport}
    states = []
    for v in thermo:
        name, r = v["Name"].strip(), v["r"].strip()
        q = cross.get((name,r))
        if q is None:
            continue
        t, den = float(v["T"]), float(v["rho"])
        if not np.isclose(float(q["T"]),t,rtol=0.025):
            raise ValueError("Inconsistent paired DFT states")
        lr = np.log10(den)+18-3*np.log10(t)
        in_grid = ts[0] <= np.log10(t) <= ts[-1] and rs[0] <= lr <= rs[-1]
        a = 10**interp([[np.log10(t),lr]])[0] if in_grid else ""
        states.append(dict(object=name, r_frac=float(r), T_K=t,rho_gcm3=den,logR=lr,
                    dex_distance_to_Jupiter_core=np.hypot(np.log10(t)-log_t,np.log10(den/rho)),
                    kappa_DFT_cm2g=float(q["kappaR"]),kappa_AESOPUS2_1_cm2g=a))
    # Closest state on each published adiabat. Different entropy and composition
    # preclude treating any of the three numbers as the Jovian intrinsic opacity.
    nearest = [min((s for s in states if s["object"]==name),
                   key=lambda s:s["dex_distance_to_Jupiter_core"])
               for name in sorted({s["object"] for s in states})]
    write_table(args.out / "opacity_nearby_DFT.csv", list(nearest[0]), nearest)


if __name__ == "__main__":
    main()
