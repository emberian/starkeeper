#!/usr/bin/env python3
"""Shoot along natural main-sequence tracks to match the kept star's photospheric L and Teff."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

import numpy as np


def endpoint(d):
    history = np.genfromtxt(d / 'LOGS/history.data', skip_header=5, names=True)
    return history[-1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('workspace', type=Path, help='directory with completed kept and progenitor cases')
    p.add_argument('--repo', type=Path, required=True)
    p.add_argument('--executable', type=Path, required=True)
    args = p.parse_args()
    root = args.workspace.resolve()
    kept = endpoint(root / 'kept')
    target = kept['L_bol_obs_Lsun']
    target_t = kept['Teff_bol_obs']
    coeval_mass = kept['star_mass']
    m0 = coeval_mass
    entry = Path(__file__).with_name('evolve.py')
    def run(name, *options):
        dest = root / name
        if not (dest / 'final.data.GYRE').exists():
            subprocess.run([sys.executable, str(entry), 'natural', str(dest), '--repo', str(args.repo),
                            '--executable', str(args.executable), *map(str, options)], check=True)
        return dest
    def cross(name, m, start):
        leaf = run(name, '--mass', m, '--model', start / 'final.mod', '--age', 2.5e10, '--luminosity', target)
        last = endpoint(leaf)
        if abs(last['L_bol_obs_Lsun'] / target - 1) > 4e-5:
            raise ValueError(f'{name}: luminosity crossing missed')
        return leaf, last['Teff_bol_obs'] - target_t
    coeval = run('mass_twin', '--mass', m0, '--age', kept['star_age'])
    if endpoint(coeval)['L_bol_obs_Lsun'] >= target:
        raise ValueError('mass twin exceeded the target luminosity before the coeval endpoint')
    m1 = 1.
    # The measured progenitor supplies a close initial slope anchor. All trial
    # tracks used to select the final twin hit the kept luminosity directly.
    anchor = root / 'progenitor'
    y1 = endpoint(anchor)['Teff_bol_obs'] - target_t
    points = []
    def measure(m):
        if abs(m - coeval_mass) < 1e-10:
            seed = coeval
        else:
            seed = run(f'seed_{m:.7f}', '--mass', m, '--age', 3e9)
        leaf, y = cross(f'cross_{m:.7f}', m, seed)
        points.append((m, leaf, y))
        return y
    y0 = measure(m0)
    # Refine a local secant in T_eff at fixed L. A 2 K tolerance is much
    # smaller than usual spectroscopic errors and keeps the residual explicit.
    for _ in range(5):
        if abs(y0) < 2.0:
            break
        m_next = m0 - y0 * (m1 - m0) / (y1 - y0)
        if not 0.75 < m_next < 1.04:
            raise ValueError('no local main-sequence HR match near the bracketing masses')
        m1, y1, m0 = m0, y0, m_next
        y0 = measure(m0)
    m, leaf, y = min(points, key=lambda point: abs(point[2]))
    if abs(y) > 2:
        raise ValueError('Teff residual is above tolerance')
    twin = root / 'hr_twin'
    if not twin.exists():
        twin.symlink_to(leaf.name, target_is_directory=True)
    if twin.resolve() != leaf.resolve():
        raise RuntimeError('a different HR twin already exists')
    with (root / 'shooting.csv').open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(('initial_mass_Msun','age_Gyr','L_Lsun','Teff_K','delta_Teff_K'))
        for mass, leaf, dt in [(1., anchor, endpoint(anchor)['Teff_bol_obs']-target_t), *points]:
            last = endpoint(leaf)
            w.writerow((f'{mass:.9g}',f"{last['star_age']*1e-9:.7f}",f"{last['L_bol_obs_Lsun']:.8f}",f"{last['Teff_bol_obs']:.4f}",f'{dt:.4f}'))


if __name__ == '__main__':
    main()
