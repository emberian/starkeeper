#!/usr/bin/env python3
"""Integrate MESA boundary and photospheric power across accepted matrix timesteps."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.constants import c, h, k

YEAR_S = 365.25 * 86400
LSUN_W = 3.828e26
RSUN_M = 6.957e8
GMSUN = 1.3271244e20
G = 6.67430e-11


def optical_fraction(temperature):
    """Blackbody energy between 400 and 700 nm, divided by bolometric energy."""
    temperature = np.asarray(temperature)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    xmin = h * c / (700e-9 * k * temperature)
    xmax = h * c / (400e-9 * k * temperature)
    span = (xmax - xmin) / 2
    x = (xmin + span)[..., None] + span[..., None] * nodes
    spectrum = x**3 * np.exp(-x) / (-np.expm1(-x))
    return 15 / np.pi**4 * span * (spectrum @ weights)


def integrate(path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"Empty matrix track: {path}")

    def col(name):
        return np.array([float(row[name]) for row in rows])

    age, dt = col('elapsed_yr'), col('dt_yr')
    if np.any(np.diff(age) <= 0) or np.any(dt <= 0):
        raise ValueError(f"Expected successive accepted steps in {path}")
    # Summing dt also works for short early steps near a large absolute host age.
    if not np.isclose(sum(dt), age[-1], rtol=1e-5, atol=1e-8):
        raise ValueError(f"Step durations do not cover elapsed time in {path}")

    surface, power = col('L_surface_Lsun'), col('L_center_Lsun')
    temperature, radius = col('Teff_K'), col('R_surface_Rsun') * RSUN_M
    mass = col('M_total_Msun')
    optical = optical_fraction(temperature)
    ebound = (GMSUN * mass[0])**2 / (G * radius[0])
    weights = dt * YEAR_S * LSUN_W
    ecenter, esurface = np.dot(weights, power), np.dot(weights, surface)
    imax = np.argmax(surface * optical)
    gr_to_dyn = col('BH_growth_time_s') / col('host_tdyn_s')
    radiated_rest_energy = col('M_rad_g')[-1] * 1e-3 * c**2
    # Steady spherical continuity at the Bondi boundary: v_r = mdot/(4 pi R_B² rho).
    # Diffusion using D=c/(3 kappa rho), compared with this flow's advection time.
    diffusion_to_advection = (
        3 * col('kappa_rad_cm2g') * 0.1 * col('Mdot_in_kg_s')
        / (4 * np.pi * c * col('R_B_cm') * 0.01)
    )
    trapped_steps = np.flatnonzero(diffusion_to_advection > 1)
    return dict(
        case=path.stem.removeprefix('matrix_'), duration_yr=age[-1],
        imposed_boundary_energy_J=ecenter, emitted_bolometric_energy_J=esurface,
        radiated_mass_equivalent_energy_J=radiated_rest_energy,
        emitted_optical_blackbody_J=np.dot(weights, surface * optical),
        initial_GM2_over_R_J=ebound, boundary_to_GM2_over_R=ecenter/ebound,
        peak_optical_blackbody_W=LSUN_W * surface[imax] * optical[imax],
        peak_optical_at_yr=age[imax], peak_optical_Teff_K=temperature[imax],
        maximum_optical_blackbody_fraction=max(optical),
        minimum_BH_growth_to_host_dyn_time=min(gr_to_dyn),
        initial_diffusion_to_inferred_advection=diffusion_to_advection[0],
        maximum_diffusion_to_inferred_advection=max(diffusion_to_advection),
        first_diffusion_above_inferred_advection_yr=age[trapped_steps[0]] if len(trapped_steps) else None,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tracks', nargs='+', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    rows = [integrate(path) for path in sorted(args.tracks)]
    with args.output.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
