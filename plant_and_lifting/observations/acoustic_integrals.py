"""Acoustic travel time and sound-speed-gradient integrals on the actual GYRE inputs."""
import argparse
import csv
import gzip
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid


def profile(path, reference_uHz):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as f:
        n, _, radius, _, schema = f.readline().split()
        if schema != '101':
            raise ValueError(f'Expected MESA GYRE format 101 in {path}')
        r, pressure, rho, gamma1 = np.loadtxt(f, usecols=(1, 4, 6, 9), unpack=True)
    if len(r) != int(n) or r[0] != 0 or np.any(np.diff(r) <= 0):
        raise ValueError(f'Incomplete or unordered acoustic profile in {path}')
    c = np.sqrt(gamma1 * pressure / rho)
    acoustic_radius = trapezoid(1. / c, r)
    # Regular spherical centre: c(r)-c(0) is quadratic in r to leading order.
    # Piecewise linear c(r) elsewhere makes the integral of its slope/r analytic.
    increments = np.diff(c[1:]) / np.diff(r[1:]) * np.log1p(np.diff(r[1:]) / r[1:-1])
    integral = np.r_[0., 2. * (c[1] - c[0]) / r[1], increments].cumsum()
    reference_hz = reference_uHz * 1e-6
    surface = c[-1] / r[-1]
    peak = np.argmax(c)
    scale = -6. / (4. * np.pi**2 * reference_hz)
    return dict(radius_cm=float(radius), c_center_km_s=c[0] * 1e-5,
                r_sound_speed_peak_over_R=r[peak] / r[-1], c_peak_km_s=c[peak] * 1e-5,
                acoustic_radius_s=acoustic_radius, travel_dnu_uHz=5e5 / acoustic_radius,
                integral_dcdr_over_r_per_s=integral[-1], integral_inner_0p2R_per_s=np.interp(.2*r[-1], r, integral),
                surface_c_over_R_per_s=surface, reference_uHz=reference_uHz,
                asymptotic_r02=scale*(integral[-1]-surface))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('runs', type=Path, help='directory of saved pulse_models/*.gz or of raw MESA cases')
    ap.add_argument('out', type=Path)
    ap.add_argument('--stars', nargs='+', default=['kept', 'progenitor', 'mass_twin', 'hr_twin'])
    ap.add_argument('--frequency', type=float, default=2500., help='common acoustic frequency, microHz')
    args = ap.parse_args()
    rows = []
    for star in args.stars:
        path = args.runs / f'{star}.data.GYRE.gz'
        if not path.exists():
            path = args.runs / star / 'final.data.GYRE'
        rows.append(dict(star=star, **profile(path, args.frequency)))
    with args.out.open('w', newline='') as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k: v if isinstance(v, str) else f'{v:.10g}' for k, v in row.items()})


if __name__ == '__main__':
    main()
