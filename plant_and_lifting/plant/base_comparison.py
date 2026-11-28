"""Compare accepted solar-age states from the two initial-mesh histories and heat bias."""

import argparse
import csv
from pathlib import Path

import numpy as np

from cases import EPOCH
from extract_tracks import COLUMNS, read_history

FIELDS = {"R_Rsun": "log_R", "L_surf_Lsun": "log_L", "Teff_K": "log_Teff",
          "T_c_K": "log_center_T", "rho_c_g_cm3": "log_center_Rho",
          "L_nuc_Lsun": "log_Lnuc", "M_Msun": "star_mass", "Xc": "center_h1",
          "zones": "num_zones", "final_dt_yr": "time_step"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("production", type=Path)
    p.add_argument("pms", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    rows = []
    for label, d in (("unheated", args.production / "prep"),
                     ("heated", args.production / "prep_heat"),
                     ("pms_unheated", args.pms / "prep")):
        if not (d / "finished.json").exists():
            continue
        r = dict(zip(COLUMNS, read_history(d / "LOGS/history.data")[-1]))
        age = r["star_age"]
        if not np.isclose(age, EPOCH, atol=.001, rtol=0):
            raise ValueError(f"{label} age {age} differs from nominal epoch {EPOCH}")
        values = {col: (10**r[src] if src.startswith("log_") else r[src])
                  for col, src in FIELDS.items()}
        rows.append({"branch": label, "age_yr": age, **values})
    if rows:
        with args.output.open("w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
