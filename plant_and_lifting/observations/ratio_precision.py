"""Compare fixed-model r02 differences with empirical single-order frequency precision.

The Kepler reference is 16 Cyg B (KIC 12069449). Translate its individual mode
errors in relative frequency nu/numax. The second scenario rescales that template
to a 0.2 microHz dipole error at maximum power. No errors are assigned to the
model predictions and no independent-order assumption is made.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = Path(__file__).resolve().parent
REF_NUMAX = 2561.0  # microHz, Table 1 of Lund et al. (2017)


def read_rows(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f))


def precision_functions():
    rows = read_rows(HERE / '16cyg_b_errors.csv')
    result = {}
    for degree in (0, 1, 2):
        selected = sorted((float(row['freq_uHz']) / REF_NUMAX,
                           (float(row['lower_error_uHz']) + float(row['upper_error_uHz'])) / 2)
                          for row in rows if int(row['l']) == degree)
        x, sigma = np.array(selected).T
        result[degree] = PchipInterpolator(x, sigma, extrapolate=False)
    return result


def compare(root):
    """Apply the frequency errors to the same acoustic ridges as the GYRE analysis."""
    rows = read_rows(root / 'gyre_comparison.csv')
    models = read_rows(root / 'seismic/stellar_models.csv')
    modes = read_rows(root / 'seismic/gyre_modes.csv')
    kept = [r for r in rows if r['star'] == 'kept' and r['r02']]
    kept_model = next(m for m in models if m['star'] == 'kept')
    numax = float(kept_model['nu_max_scaling_uHz'])
    dipole = {int(m['n_pg']): float(m['freq_uHz']) for m in modes
              if m['star'] == 'kept' and int(m['l']) == 1 and int(m['n_g']) == 0}
    sigma = precision_functions()
    plato_scale = 0.2 / sigma[1](1.0)
    records = []
    for model in models:
        comparison = model['star']
        if comparison == 'kept':
            continue
        pairs = sorted((float(r['nu_radial_uHz']), float(r['r02'])) for r in rows
                       if r['star'] == comparison and r['r02'])
        predicted = PchipInterpolator(*zip(*pairs), extrapolate=False)
        slope = predicted.derivative()
        for row in kept:
            n = int(row['n'])
            nu0 = float(row['nu_radial_uHz'])
            if not 0.85 <= nu0 / numax <= 1.15:
                continue
            nu2 = nu0 - float(row['delta_nu02_uHz'])
            nu1, nu1_prev = dipole[n], dipole[n - 1]
            d1 = nu1 - nu1_prev
            ratio = (nu0 - nu2) / d1
            residual = ratio - predicted(nu0)
            # nu0 occurs in the ratio AND as the point at which the model is evaluated.
            deriv = np.array([1 / d1 - slope(nu0), -1 / d1, -ratio / d1, ratio / d1])
            errors = [sigma[degree](f / numax)
                      for degree, f in zip((0, 2, 1, 1), (nu0, nu2, nu1, nu1_prev))]
            kepler = np.linalg.norm(deriv * errors)
            if not np.isfinite(residual + kepler):
                raise ValueError(f'{comparison} order {n} lies outside a comparison or error template')
            records.append((comparison, n, nu0, ratio, predicted(nu0), residual,
                            kepler, kepler * plato_scale, abs(residual) / kepler,
                            abs(residual) / (kepler * plato_scale)))
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root', type=Path, help='plant_and_lifting directory')
    args = ap.parse_args()
    rows = compare(args.root)
    if not rows:
        raise ValueError('no comparable acoustic orders')
    with (args.root / 'observations/ratio_precision.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['comparison', 'n', 'freq_uHz', 'r02_kept', 'r02_natural_at_freq', 'difference',
                      'sigma_kepler', 'sigma_scaled_0p2', 'abs_diff_over_sigma_kepler',
                      'abs_diff_over_sigma_scaled_0p2'])
        out.writerows([[f'{x:.9g}' if isinstance(x, (float, np.floating, np.ndarray)) else x
                         for x in row] for row in rows])


if __name__ == '__main__':
    main()
