#!/usr/bin/env python3
"""Repeat the observable-band GYRE calculation with doubled spatial weights and scan density."""
import argparse
from pathlib import Path
import re
import subprocess

import numpy as np

from analyze import list_modes, separations, write


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--gyre', type=Path, required=True)
    args = parser.parse_args()
    case = args.directory.resolve()
    dest = case/'refined'
    dest.mkdir(exist_ok=True)
    if not (dest/'summary.h5').exists():
        input_model = dest/'final.data.GYRE'
        if not input_model.exists():
            input_model.symlink_to('../final.data.GYRE')
        base = Path(__file__).with_name('gyre.in').read_text()
        scan = "&scan\n  grid_type = 'LINEAR'\n  freq_units = 'UHZ'\n  freq_min = 1800\n  freq_max = 3400\n  n_freq = 241\n/\n"
        base = re.sub(r'&scan\n.*?(?=&grid\n)', scan, base, flags=re.S)
        for key in ('w_osc', 'w_exp', 'w_ctr'):
            base = re.sub(rf'({key} = )(\d+)',lambda m:m[1]+str(2*int(m[2])),base)
        (dest/'gyre.in').write_text(base)
        with (dest/'gyre.log').open('w') as log:
            proc = subprocess.Popen([str(args.gyre.resolve()),'gyre.in'],cwd=dest,stdout=log,stderr=subprocess.STDOUT)
            (dest/'gyre.pid').write_text(f'{proc.pid}\n')
            if proc.wait():
                raise SystemExit('GYRE refinement failed, see gyre.log')
    ref = list_modes(dest,args.directory.name)
    orig = list_modes(case,args.directory.name)
    frequencies = {(m['l'],m['n_pg']):m['freq_uHz'] for m in orig if 1800<=m['freq_uHz']<=3400}
    if set(frequencies) != {(m['l'],m['n_pg']) for m in ref}:
        raise ValueError('root sets differ on the refined acoustic grid')
    dnu = [m['freq_uHz']-frequencies[m['l'],m['n_pg']] for m in ref]
    ratios = {r['n']:r['r02'] for r in separations(orig)}
    dr = [r['r02']-ratios[r['n']] for r in separations(ref) if np.isfinite(r['r02'])]
    write(dest/'comparison.csv',[dict(star=args.directory.name,matched_modes=len(dnu),matched_ratios=len(dr),
                                      max_abs_freq_shift_uHz=max(map(abs,dnu)),max_abs_r02_shift=max(map(abs,dr)))])


if __name__=='__main__':
    main()
