#!/usr/bin/env python3
"""Extract inner-boundary, growth, and surface diagnostics from resolution runs."""
import argparse
import csv
from pathlib import Path
import re

SEED_G = 9.38e23
FIELDS = {'star_age': 'elapsed_yr', 'bh_mass_g': 'bh_mass_g',
          'bh_first_face_div_RB': 'first_face_div_RB', 'bh_radius_cm': 'RB_cm',
          'bh_gas_rho_cgs': 'rho_g_cm3', 'bh_gas_cs_cm_s': 'cs_cm_s',
          'bh_kappa_rad': 'kappa_rad_cm2_g', 'L_center': 'L_boundary_Lsun',
          'photosphere_L': 'L_surface_Lsun', 'effective_T': 'Teff_K',
          'photosphere_r': 'R_surface_Rsun', 'num_zones': 'num_zones'}
SHORT_EXP = re.compile(r'(?<=\d)([-+]\d{3})$')


def rows(history):
    accepted = []
    with history.open() as f:
        keys = next(line.split() for line in f if line.split()[:1] == ['model_number'])
        for line in f:
            if not line.strip():
                continue
            row = {k: float(SHORT_EXP.sub(r'e\1', v)) for k, v in zip(keys, line.split())}
            while accepted and accepted[-1]['model_number'] >= row['model_number']:
                accepted.pop()
            accepted.append(row)
    return [{'model_number': int(r['model_number']),
             **{name: r[k] for k, name in FIELDS.items()}} for r in accepted if r["bh_mass_g"] > 0]


def write(path, data):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator='\n')
        writer.writeheader()
        for row in data:
            writer.writerow({k: format(v, '.12g') if isinstance(v, float) else v
                             for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', nargs='+', metavar='label=case_dir')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    track, events = [], []
    for arg in args.runs:
        label, path = arg.split('=', 1)
        hist = rows(Path(path) / 'LOGS/history.data')
        for row in hist:
            track.append({'case': label, **row})
        # First accepted model across each threshold. Retain both sides of
        # the time bracket, which quantifies finite-output uncertainty.
        tests = [('first', lambda r: True)]
        for ratio in (1.01, 1.1, 2, 10, 100):
            tests.append((f'BH_{ratio:g}x_seed', lambda r, ratio=ratio: r['bh_mass_g'] >= ratio*SEED_G))
        for ratio in (2, 10, 100):
            tests.append((f'surface_L_{ratio:g}x_first', lambda r, ratio=ratio:
                          r['L_surface_Lsun'] >= ratio*hist[0]['L_surface_Lsun']))
        tests.append(('last', lambda r: r['model_number'] == hist[-1]['model_number']))
        for event, qualifies in tests:
            for i, row in enumerate(hist):
                if qualifies(row):
                    events.append({'case': label, 'event': event,
                                   'previous_elapsed_yr': hist[i-1]['elapsed_yr'] if i else 0, **row})
                    break
    write(args.output / 'resolution_ceres_track.csv', track)
    write(args.output / 'resolution_ceres_events.csv', events)


if __name__ == '__main__':
    main()
