#!/usr/bin/env python3
"""Extract fast-lift histories, the orbital fusion bill and the dynamical scale checks."""
import argparse
import csv
from functools import lru_cache
import json
from io import StringIO
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

from sweep import BACK, PERIODS

LSUN = 3.828e26  # W
RSUN = 6.957e8  # m
MSUN = 1.3271244e20 / 6.67430e-11  # kg (same GM and G as MESA)
YEAR = 365.25 * 86400
C = 299792458.
ENERGY_H = .007 * C**2
ETA_FUS = .5  # thermal-to-useful external conversion efficiency


def dump(path, records):
    with path.open("w", newline="") as f:
        fields = dict.fromkeys(k for row in records for k in row)
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        for row in records:
            w.writerow({k: f"{v:.10g}" if isinstance(v, (float, np.floating)) else v
                        for k, v in row.items()})


@lru_cache(maxsize=4)
def initial_layers(path):
    """Mass coordinates and original composition of the model being uncovered."""
    lines = path.read_text().splitlines()
    header = next(i for i,line in enumerate(lines) if line.split()[:2] == ["lnd","lnT"])
    fields = ["zone", *lines[header].split()]
    shells = int(next(line.split()[-1] for line in lines[:header] if line.strip().startswith("n_shells")))
    m0 = float(next(line.split()[-1] for line in lines[:header] if line.strip().startswith("M/Msun")).replace("D","E"))
    rows = "\n".join(lines[header+1:header+1+shells]).replace("D","E")
    array = np.loadtxt(StringIO(rows), usecols=[fields.index(k) for k in ("dq","li7","he4")])
    if not np.isclose(sum(array[:,0]), 1, rtol=1e-10, atol=0):
        raise ValueError(f"Invalid zone masses in {path}")
    return m0, np.cumsum(array[:,0]), array[:,1], array[:,2]


def extract(job):
    info = json.loads((job / "status.json").read_text())
    run = {k: info[k] for k in ("tau_yr", "f_back", "resolution")}
    segments = []
    attempts = sorted(job.glob("attempt_[0-9][0-9][0-9][0-9]"))
    for attempt in attempts:
        seed = (attempt/"resume_model").read_text().strip()
        if seed == "base":
            segments = []
        else:
            segments = [a[a["model_number"] <= int(seed)] for a in segments]
        history = attempt/"LOGS/history.data"
        if not history.exists():
            continue
        lines = history.read_text().splitlines()
        if len(lines) <= 6:
            continue
        fields = lines[5].split()
        # A hard kill can leave an incomplete final line after the last photo.
        content = [line for line in lines[6:] if len(line.split()) == len(fields)]
        if content:
            chunk = np.loadtxt(StringIO("\n".join(content)), dtype=[(f,float) for f in fields], ndmin=1)
            segments = [a[a["model_number"] < chunk["model_number"][0]] for a in segments]
            segments.append(chunk)
    if not any(len(a) for a in segments):
        return dict(**run, termination=info["termination"], exit_code=info["exit_code"], models=0), None
    d = np.concatenate(segments)
    if np.any(np.diff(d["model_number"]) != 1):
        raise ValueError(f"Discontinuous accepted model numbers across restarts in {job}")
    mass = d["star_mass"]
    m0, exterior_fraction, li0, he0 = initial_layers((job / "base.mod").resolve())
    exposed = np.searchsorted(exterior_fraction, 1 - mass / m0).clip(0,len(li0)-1)
    time = d["star_age"] - info["start_age_yr"]
    dt = d["time_step"]
    rate = -d["star_mdot"]  # actual signed wind, report positive extraction
    p_mech = d["P_mech_Lsun"]
    p_fus = d["P_lift_Lsun"] / ETA_FUS
    h = d["surface_h1"]
    radius = 10**d["log_R"]
    rho, tc = 10**d["log_center_Rho"], 1e-6 * 10**d["log_center_T"]
    lnuc, lsurf = 10**d["log_Lnuc"], 10**d["log_L"]
    grav = d["eps_grav_integral"]
    li, he = d["surf_li7"], d["surf_he4"]
    # A finite-difference photosphere speed includes exposed material and motion
    # of the optical surface. It is a consistency check, not a gas Mach number.
    r_speed = np.zeros_like(radius)
    r_speed[1:] = RSUN * np.diff(radius) / (YEAR * dt[1:])
    r_speed_over_cs = np.abs(r_speed) / (d["photosphere_csound"] * .01)
    photosphere_area = 4 * np.pi * (d["photosphere_r"] * RSUN)**2
    sonic_flux = photosphere_area * (d["photosphere_cell_density"] * 1000) * (d["photosphere_csound"] * .01)
    extraction_mach = rate * MSUN / YEAR / sonic_flux
    dyn_over_strip = d["dynamic_timescale"] / YEAR * rate / mass
    h_burn_rate = p_fus * LSUN / ENERGY_H * YEAR / MSUN
    f_h = np.divide(h_burn_rate, rate*h, out=np.zeros_like(mass), where=rate > 0)
    series = dict(elapsed_yr=time, model=d["model_number"].astype(int),
                  mass_Msun=mass, rate_Msun_yr=rate, R_Rsun=radius, Lsurf_Lsun=lsurf,
                  Teff_K=10**d["log_Teff"], Tc_MK=tc, rhoc_g_cm3=rho, Lnuc_Lsun=lnuc,
                  Lgrav_Lsun=grav, P_mech_Lsun=p_mech, P_fus_Lsun=p_fus,
                  P_back_Lsun=d["extra_L"], X_H_surf=h, X_Li7_surf=li, X_He4_surf=he,
                  X_Li7_exposure_only=li0[exposed], X_He4_exposure_only=he0[exposed],
                  X_H_core=d["center_h1"], conv_env_Msun=d["m_conv_env_Msun"],
                  conv1_qbot=d["conv_mx1_bot"], conv1_qtop=d["conv_mx1_top"],
                  conv2_qbot=d["conv_mx2_bot"], conv2_qtop=d["conv_mx2_top"],
                  burned_fraction_of_lifted_H=f_h, L_div_Ledd=10**d["log_L_div_Ledd"],
                  rho_photo_g_cm3=d["photosphere_cell_density"], cs_photo_cm_s=d["photosphere_csound"],
                  R_photo_Rsun=d["photosphere_r"], extraction_mach=extraction_mach,
                  dyn_over_strip=dyn_over_strip, abs_dRdt_over_cs=r_speed_over_cs)
    if any(not np.all(np.isfinite(v)) for v in series.values()):
        raise ValueError(f"Nonfinite history in {job}")
    retry_lines = [m for attempt in attempts for m in re.findall(r"^\s*retry:\s*(.*)$",
                   (attempt/"run.out").read_text(errors="replace"), re.MULTILINE)]
    summary = dict(**run, termination=info["termination"], exit_code=info["exit_code"], attempts=len(attempts), models=len(time),
                   reported_retries=len(retry_lines), history_num_retries=int(d["num_retries"][-1]), final_time_yr=time[-1], M_end_Msun=mass[-1],
                   R_min_Rsun=min(radius), R_max_Rsun=max(radius), R_end_Rsun=radius[-1],
                   Lsurf_end_Lsun=lsurf[-1], Lnuc_end_Lsun=lnuc[-1],
                   Tc_end_MK=tc[-1], rhoc_end_g_cm3=rho[-1], X_Li7_end=li[-1],
                   X_Li7_exposure_only_end=li0[exposed[-1]], X_He4_exposure_only_end=he0[exposed[-1]],
                   X_He4_end=he[-1], X_He4_max=max(he), X_Li7_min=min(li),
                   Lgrav_min_Lsun=min(grav), Lgrav_max_Lsun=max(grav), Lgrav_end_Lsun=grav[-1],
                   rate_peak_Msun_yr=max(rate), rate_end_Msun_yr=rate[-1],
                   P_back_end_Lsun=d["extra_L"][-1], P_back_peak_Lsun=max(d["extra_L"]), P_fus_peak_Lsun=max(p_fus),
                   P_fus_peak_W=max(p_fus)*LSUN, P_fus_end_Lsun=p_fus[-1],
                   P_fus_end_W=p_fus[-1]*LSUN, E_fus_J=np.dot(dt, p_fus)*LSUN*YEAR,
                   H_burn_Msun=np.dot(dt, h_burn_rate), H_extracted_Msun=np.dot(dt,rate*h),
                   max_burn_fraction_H=max(f_h),
                   max_abs_dRdt_over_cs=max(r_speed_over_cs), max_L_div_Ledd=max(series["L_div_Ledd"]),
                   max_dyn_over_strip=max(dyn_over_strip), max_extraction_mach=max(extraction_mach), rel_run_E_err=d["rel_run_E_err"][-1],
                   mass_closure_Msun=(m0-mass[-1])-np.dot(rate, dt),
                   max_abs_backheat_error_Lsun=max(abs(d["extra_L"]-run["f_back"]*p_mech)))
    endpoint = attempts[-1]/"endpoint.data"
    if endpoint.is_file():
        with endpoint.open() as profile:
            next(profile)
            keys = next(profile).split()
            values = next(profile).split()
        summary["profile_end_model"] = int(values[keys.index("model_number")])
    if summary.get("profile_end_model") == int(d["model_number"][-1]):
        zones = np.atleast_1d(np.genfromtxt(endpoint, skip_header=5, names=True))
        dm_over_lsun = zones["dm"] / (LSUN*1e7)
        e = {col: np.dot(dm_over_lsun,zones[col]) for col in
             ("eps_grav","eps_mdot","eps_nuc_minus_non_nuc_neu","extra_heat","dwork_dm")}
        peak = np.argmax(zones["lum_rad_div_L_Edd"])
        summary.update(profile_Lgrav_end_Lsun=e["eps_grav"], Lmdot_end_Lsun=e["eps_mdot"],
                       profile_energy_closure_Lsun=(lsurf[-1] - e["eps_grav"] - e["eps_mdot"]
                           - e["eps_nuc_minus_non_nuc_neu"] - e["extra_heat"] + e["dwork_dm"]),
                       peak_local_Lrad_div_Ledd_end=zones["lum_rad_div_L_Edd"][peak],
                       q_peak_local_Lrad_div_Ledd_end=zones["q"][peak])
    for name, measure in (("sonic_supply", extraction_mach), ("surface_Eddington", series["L_div_Ledd"])):
        cross = np.flatnonzero(measure >= 1)
        crossing_mass = crossing_time = ""
        if len(cross):
            i = cross[0]
            lower = max(i - 1, 0)
            fraction = 0 if lower == i else (1 - measure[lower]) / (measure[i] - measure[lower])
            crossing_mass = mass[lower] + fraction * (mass[i] - mass[lower])
            crossing_time = time[lower] + fraction * (time[i] - time[lower])
        summary[f"{name}_cross_Msun"] = crossing_mass
        summary[f"{name}_cross_yr"] = crossing_time
    return summary, series


def figure(data, directory):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "svg.fonttype": "none", "svg.hashsalt": "fusion-funded-lifting"})
    colors = plt.cm.viridis(np.linspace(.08,.86,len(PERIODS)))
    curves = {k: v for k, v in data.items() if k[2]=="grid" and k[0] in PERIODS and k[1] in BACK}
    for fname, fields in (
        ("fast_lift_structure", [("R_Rsun", r"$R/R_\odot$"), ("Lgrav_Lsun",r"$L_{\rm grav}/L_\odot$"),
                                 ("X_Li7_surf",r"Surface $X(^7\mathrm{Li})$")]),
        ("fast_lift_power", [("P_fus_Lsun",r"$P_{\rm fus}/L_\odot$"),
                             ("Lnuc_Lsun",r"$L_{\rm nuc}/L_\odot$"), ("Tc_MK",r"$T_c$ (MK)")]),
    ):
        fig, axes = plt.subplots(3,3,figsize=(10.2,7.6),sharex=True,sharey="row",
                                 layout="constrained")
        for col, fb in enumerate(BACK):
            axes[0,col].set_title(rf"$f_{{\rm back}}={fb:.2f}$")
            for row,(key, label) in enumerate(fields):
                ax = axes[row,col]
                for tau, color in zip(PERIODS, colors):
                    s = curves.get((tau,fb,"grid"))
                    if s is None:
                        continue
                    ax.plot(s["mass_Msun"],s[key],lw=1.4,color=color,label=f"{tau/1e6:g} Myr")
                if key == "X_Li7_surf":
                    candidates = [track for (tau,back,res),track in curves.items() if back == fb]
                    if candidates:
                        track = min(candidates,key=lambda v: v["mass_Msun"][-1])
                        ax.plot(track["mass_Msun"],track["X_Li7_exposure_only"],ls=":",lw=1.3,
                                color=".22",label="Initial layers")
                        if col == 0:
                            ax.legend(handles=[ax.lines[-1]],fontsize=8,frameon=False)
                if key in ["X_Li7_surf","P_fus_Lsun","Lnuc_Lsun"]:
                    ax.set_yscale("log")
                if key == "Lgrav_Lsun":
                    ax.set_yscale("symlog", linthresh=.05)
                    ax.axhline(0,color=".55",lw=.5)
                ax.grid(alpha=.16)
                ax.set_xlim(1.005,.495)
                if col==0:
                    ax.set_ylabel(label)
                if row==2:
                    ax.set_xlabel(r"Remaining mass ($M_\odot$)")
        handles, labels = axes[0,0].get_legend_handles_labels()
        fig.legend(handles,labels,loc="outside upper center",ncol=5,frameon=False,
                   title=r"Initial stripping time $M_0/|\dot M|$")
        fig.savefig(directory / f"{fname}.svg",metadata={"Date":None})
        plt.close(fig)


def plot_limits(summaries, directory):
    fig, (supply, edd) = plt.subplots(1, 2, figsize=(8.8,3.6), layout="constrained")
    colors = {0: "#21618c", .02: "#ad660a", .1: "#8a3e70"}
    for fb, color in colors.items():
        rows = sorted((s for s in summaries if s["resolution"] == "grid" and s["f_back"] == fb and s["models"] > 0),
                      key=lambda s: 1/s["tau_yr"])
        for ax,key in ((supply,"max_extraction_mach"),(edd,"max_L_div_Ledd")):
            x = [1/s["tau_yr"] for s in rows]
            y = [s[key] for s in rows]
            ax.plot(x,y,lw=1.3,color=color,label=rf"$f_{{\rm back}}={fb:g}$")
            for s,xi,yi in zip(rows,x,y):
                ax.plot(xi,yi,color=color,marker="o" if s["termination"]=="star_mass_min_limit" else "x",
                        markersize=4)
    for ax in (supply, edd):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.axhline(1,color=".4",ls="--",lw=.8)
        ax.grid(alpha=.18)
        ax.set_xlabel(r"Commanded rate ($M_\odot$ yr$^{-1}$)")
    supply.set_ylabel(r"Peak $|\dot M|/(4\pi R_{\rm ph}^2\rho_{\rm ph} c_s)$")
    edd.set_ylabel(r"Peak surface $L/L_{\rm Edd}$")
    supply.legend(fontsize=8,frameon=False)
    fig.savefig(directory/"fast_lift_limits.svg",metadata={"Date":None})
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs", required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a = p.parse_args()
    summaries, rows, all_runs = [], [], {}
    for path in sorted(a.runs.glob("*/status.json")):
        s, v = extract(path.parent)
        summaries.append(s)
        if v is None:
            continue
        ids = {key:s[key] for key in ("tau_yr","f_back","resolution")}
        all_runs[tuple(ids.values())] = v
        # Retain endpoints, extrema, and 121 accepted rows across the evolution.
        indices = set(np.linspace(0,len(v["model"])-1,min(121,len(v["model"])),dtype=int))
        for field in v.values():
            indices.update([int(np.argmin(field)),int(np.argmax(field))])
        rows.extend(dict(**ids, **{k:x[i] for k,x in v.items()}) for i in sorted(indices))
    if not summaries:
        raise ValueError("No completed cases")
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"tracks").mkdir(exist_ok=True)
    (a.out/"figures").mkdir(exist_ok=True)
    dump(a.out/"fast_lift_summary.csv", sorted(summaries,key=lambda s:(s["tau_yr"],s["f_back"],s["resolution"])))
    if not rows:
        raise ValueError("No accepted models in completed cases; see fast_lift_summary.csv")
    dump(a.out/"tracks/fast_lift.csv",rows)
    checks=[]
    for (tau,fb,resolution), fine in all_runs.items():
        if resolution=="grid" or (tau,fb,"grid") not in all_runs:
            continue
        main_grid=all_runs[tau,fb,"grid"]
        keyfields = ["R_Rsun","Lnuc_Lsun","Lgrav_Lsun","X_Li7_surf","X_He4_surf","Tc_MK","rhoc_g_cm3"]
        # Compare at common mass, not model number or age.
        for target in [.99,.95,.9,.8,.7,.6,.501]:
            row=dict(tau_yr=tau, f_back=fb, resolution=resolution, M_Msun=target)
            for prefix,data in (("grid",main_grid),(resolution,fine)):
                x,index=np.unique(data["mass_Msun"],return_index=True)
                for k in keyfields:
                    value = ""
                    if len(x) >= 2 and x[0] <= target <= x[-1]:
                        value = PchipInterpolator(x,data[k][index],extrapolate=False)(target).item()
                    row[f"{prefix}_{k}"] = value
            checks.append(row)
    if checks:
        # A row uses the same column names for any kind of refinement.
        checks=[{k.replace(r["resolution"]+"_","refined_"):v for k,v in r.items()} for r in checks]
        dump(a.out/"fast_lift_convergence.csv",checks)
    figure(all_runs,a.out/"figures")
    plot_limits(summaries,a.out/"figures")


if __name__ == "__main__":
    main()
