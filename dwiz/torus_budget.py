"""Inventory and thermal demands of the prescribed recirculating annuli.

Usage: python torus_budget.py [yield_table.csv] [torus_budget.csv]
Input times are in comoving seconds and mdot is baryonic mass per distant second.
"""
import argparse
import csv
import math
from pathlib import Path

from structure import C, G, kerr, orbit

HERE = Path(__file__).resolve().parent
WIDTH_OVER_RADIUS = 0.1  # single uniformly filled zone, radial coordinate width
MU_0 = 4.e-7 * math.pi


def budget(row):
    keys = ("mass_kg", "mdot_edd", "alpha", "spin", "feed", "x_extract", "boost")
    answer = {key: row[key] for key in keys}
    mass, x, spin = (float(row[key]) for key in ("mass_kg", "x_extract", "spin"))
    mdot = float(row["mdot_kg_s"])
    rg = G * mass * 1.e3 / C**2
    r = rg * x
    height = float(row["h_over_r"]) * r
    column = float(row["rho_extract_cgs"]) * height
    ut = kerr(x, spin)[3]
    # Integrate rho u^t sqrt(-g) over a narrow equatorial BL ring,
    # using its midplane density throughout |z| < H. CGS mass -> kg.
    zone_mass = 4 * math.pi * r**2 * WIDTH_OVER_RADIUS * column * ut * 1.e-3
    distant_hold = float(row["hold_s"]) * ut
    required = mdot * distant_hold
    rate = min(mdot, zone_mass / distant_hold)
    release = orbit(x, spin)[0] * (mdot * 1.e3) * C**2 / (4 * math.pi * rg**2)
    loss_flux = release * (float(row["f_rad"]) + float(row["f_nu"]))
    # One face flux divided by the half-column gives the comoving loss rate.
    loss_specific = loss_flux / column * 1.e-4  # erg/g/s -> J/kg/s
    fraction, delta = (float(row[key]) for key in ("wind_fraction", "delta_X_A12"))
    prodrate = rate * fraction * delta
    power = float(row["energy_inner_W"])
    return dict(answer, width_over_r=WIDTH_OVER_RADIUS, ring_baryonic_kg=zone_mass,
                required_baryonic_kg=required, inventory_ratio=required/zone_mass,
                feed_capacity_kg_s=rate, processed_fraction=rate/mdot,
                pressure_balance_T=math.sqrt(2*MU_0*0.1*float(row["pressure_cgs"])),
                local_cooling_W_per_kg=loss_specific,
                local_dwell_loss_J_per_kg=loss_specific*float(row["hold_s"]),
                proportional_wind_net_heavy_kg_s=prodrate,
                proportional_net_kg_per_inner_J=prodrate/power,
                selective_wind_net_heavy_kg_s=min(rate, mdot*fraction)*delta,
                resolved_delta=row["resolved_delta"], flags=row["flags"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path, default=HERE/"yield_table.csv")
    parser.add_argument("output", nargs="?", type=Path, default=HERE/"torus_budget.csv")
    args = parser.parse_args()
    with args.table.open() as stream:
        rows = [budget(row) for row in csv.DictReader(stream) if row["mode"] == "torus"]
    if not rows:
        raise ValueError("input contains no retained-torus trajectories")
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
