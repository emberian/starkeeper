#!/usr/bin/env python3
"""Extract matched Ceres tracks and plot how the Rosseland mean changes observables."""
import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "matrix"))
from extract_matrix import history_rows, write_table

FIELDS = ("model_number","elapsed_yr","M_BH_kg","R_B_cm","L_BH_Lsun","L_surface_Lsun",
          "Teff_K","R_surface_Rsun","kappa_rad_cm2g","kappa_eff_cm2g","trap_ratio","epsilon",
          "Mdot_in_kg_s","Mdot_Bondi_kg_s","log_center_T","log_center_Rho","BH_growth_time_s")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("bellinger", "trapped"):
        p.add_argument("--native-"+name, type=Path, required=True)
        p.add_argument("--aesopus-"+name, type=Path, required=True)
    p.add_argument("--results", type=Path, required=True)
    p.add_argument("--figures", type=Path, required=True)
    args = p.parse_args()
    args.results.mkdir(parents=True,exist_ok=True)
    args.figures.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"stellar-opacity",
                         "font.size":9,"axes.spines.top":False,"axes.spines.right":False})
    fig, axes = plt.subplots(2,2,figsize=(8.7,5.8),sharex="col",layout="constrained")
    for col, (name,title) in enumerate((("bellinger","Eddington–convective cap"),
                                     ("trapped","Photon-trapped accretion"))):
        for version, label, color in (("native","MESA GS98","#23577b"),
                                      ("aesopus","ÆSOPUS high density","#bb4e35")):
            path = getattr(args,version+"_"+name)
            data = [r for r in history_rows(path) if r["kappa_rad_cm2g"] > 0]
            if version == "aesopus":
                table = [{field:r[field] for field in FIELDS} for r in data]
                write_table(args.results/f"opacity_ceres_{name}.csv", FIELDS, table)
            t = [r["elapsed_yr"] for r in data]
            surf = [r["L_surface_Lsun"] for r in data]
            mass = [r["M_BH_kg"]/9.38e20 for r in data]
            axes[0,col].loglog(t,surf,color=color,label=label)
            axes[1,col].loglog(t,mass,color=color)
            axes[0,col].plot(t[-1],surf[-1],".",color=color)
            axes[1,col].plot(t[-1],mass[-1],".",color=color)
        axes[0,col].set_title(title)
        axes[1,col].set_xlabel("Time since insertion (yr)")
        for ax in axes[:,col]:
            ax.grid(True,which="major",alpha=0.18)
    axes[0,0].set_ylabel(r"Surface luminosity ($L_\odot$)")
    axes[1,0].set_ylabel(r"Black hole mass / seed mass")
    axes[0,0].legend(frameon=False)
    fig.savefig(args.figures/"opacity_sensitivity.svg",metadata={"Date":None})


if __name__ == "__main__":
    main()
