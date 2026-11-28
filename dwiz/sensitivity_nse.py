"""Compare constrained NSE seeds on the prescribed wind isentrope at fixed Ye."""
import argparse
import csv
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pynucastro as pyna

from build_network import NUCLEI
from hot_wind import HotParcel
from sensitivity import BANDS
from yields import write_csv


def compare(rows):
    matched = next(
        r
        for r in rows
        if r["mode"] == "NSE_infall"
        and r["feed"] == "H"
        and r.get("entropy_advection", "False").lower() in ("false", "0", "")
        and float(r["mdot_edd"]) == 3e12
        and float(r["x_extract"]) == 57
        and float(r["expansion_dyn"]) == 3
        and float(r["Ye_structure"]) == 0.5
    )
    ye = float(matched["Ye_NSE_exit"])
    added = [f"{z}{a}" for z, (lo, hi) in BANDS.items() for a in range(lo, hi + 1)]
    # A wider equilibrium-only basis tests whether the 215-species switch
    # still piles up against its upper mass boundary. Require tabulated spin
    # and binding energy for every extra equilibrium nucleus.
    broad = set(NUCLEI) | set(added)
    elements = "he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn ga ge as se br kr rb sr y zr".split()
    for z, symbol in enumerate(elements, start=2):
        for a in range(max(z + 1, 2 * z - 4), min(100, int(np.ceil(2.6 * z)) + 1) + 1):
            name = f"{symbol}{a}"
            nuclide = pyna.Nucleus(name)
            if nuclide.spin_states and nuclide.nucbind:
                broad.add(name)
    result = []
    for label, selection in (
        ("baseline", NUCLEI),
        ("extended", sorted(set(NUCLEI) | set(added))),
        ("wide_equilibrium", sorted(broad)),
    ):
        nuclei = pyna.NSENetwork(inert_nuclei=selection).unique_nuclei
        table = SimpleNamespace(
            A=np.array([n.A for n in nuclei]),
            Z=np.array([n.Z for n in nuclei]),
            names=[n.short_spec_name.capitalize() for n in nuclei],
        )
        parcel = HotParcel(table)
        for temp in [8e9, 6e9, 4e9]:
            rho = float(matched["rho_extract_cgs"]) * (temp / float(matched["T_extract_K"])) ** 3
            y, _ = parcel.composition(rho, temp, ye)
            x = y * table.A
            err = abs(table.Z @ y - ye)
            assert err < 1e-9 and abs(x.sum() - 1) < 1e-9
            imax = np.argmax(x)
            result.append(
                dict(
                    basis=label,
                    species=len(y),
                    T_K=temp,
                    rho_cgs=rho,
                    Ye=ye,
                    charge_residual=err,
                    X_A_ge12=float(x[table.A >= 12].sum()),
                    X_Fe56=x[table.names.index("Fe56")],
                    X_free_n=x[table.names.index("N")],
                    X_A_gt56=float(x[table.A > 56].sum()),
                    leading_isotope=table.names[imax],
                    leading_X=x[imax],
                )
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("yields", type=Path)
    parser.add_argument("--out", type=Path, default=Path("sensitivity_nse.csv"))
    args = parser.parse_args()
    with args.yields.open() as f:
        write_csv(args.out, compare(csv.DictReader(f)))
