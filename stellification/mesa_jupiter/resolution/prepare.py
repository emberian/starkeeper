#!/usr/bin/env python3
"""Prepare a Ceres-seed convergence run using the matrix inlist and cooled host.

mesh refines the original innermost cell, time tightens the BH growth step,
and mesh_time does both. Each output directory accepts the same star binary.
"""
import argparse
import math
from pathlib import Path
from string import Template

HERE = Path(__file__).resolve().parent
MATRIX = HERE.parent / 'matrix'
DQ_CENTER = 3e-14


def refine_core(host, output):
    """Prolong one uniform-density finite-volume cell onto concentric subcells.

    MESA writes the outer face lnR and luminosity, species mass fractions
    and cell-average lnd, lnT and dq. Each daughter inherits the thermodynamic
    state and composition. At fixed density, enclosed volume and mass scale
    as r**3. Interpolate L linearly in enclosed mass to preserve the original
    cell's specific luminosity gradient. This operation does not evolve age.
    """
    lines = host.read_text().splitlines()
    type_line = next(i for i, line in enumerate(lines) if '-- model for mesa/star' in line)
    n_shells_line = next(i for i, line in enumerate(lines) if line.split()[:1] == ['n_shells'])
    nz = int(lines[n_shells_line].split()[1])
    header = next(i for i, line in enumerate(lines) if line.split()[:5] == ['lnd', 'lnT', 'lnR', 'L', 'dq'])
    if any(line.split()[:1] in (['M_center'], ['R_center'], ['L_center']) for line in lines[:header]):
        raise ValueError("requires the unseeded gas-only host checkpoint")
    inner = lines[header + nz].split()
    if int(inner[0]) != nz:
        raise ValueError("inconsistent innermost zone index")
    number = lambda token: float(token.replace('D', 'E'))
    ln_r, lum, dq = map(number, inner[3:6])
    nsplit = max(0, math.ceil(math.log2(dq / DQ_CENTER)))
    fractions = [2.0**(-i) for i in range(nsplit+1)]
    daughter = []
    for i, enclosed in enumerate(fractions):
        df = enclosed - fractions[i+1] if i < nsplit else enclosed
        state = inner.copy()
        state[0], state[3], state[4], state[5] = (
            str(nz + i), f'{ln_r + math.log(enclosed)/3:.17e}',
            f'{enclosed*lum:.17e}', f'{df*dq:.17e}')
        daughter.append(' '.join(state))

    # Saved previous-step metadata describes the unrefined mesh; MESA starts
    # these runs with an explicit fresh dt. Drop the optional previous model
    # flag (bit 2 in r26.04.1 star/private/read_model.f90) and trailer.
    flags, comment = lines[type_line].split('--', 1)
    lines[type_line] = f'{int(flags) & ~4:14d} --{comment}'
    lines[n_shells_line] = f'{"n_shells":>32s}  {nz+nsplit:30d}'
    output.write_text('\n'.join(lines[:header+nz] + daughter) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['mesh', 'time', 'mesh_time'])
    parser.add_argument('host', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    host = args.host.resolve(strict=True)
    dest = args.output
    dest.mkdir(parents=True, exist_ok=False)
    inlist = Template((MATRIX / 'inlist.template').read_text()).substitute(
        closure_number=2, seed_kg='9.38d20', spin_up='.false.')
    controls = ''
    if args.case != 'time':
        # r26 remeshing uses exterior mass xq = 1 - q. Keep this target
        # safely representable in IEEE binary64 near xq = 1.
        controls += f'    max_center_cell_dq = {DQ_CENTER:.2e}\n    min_dq = 3d-15\n    min_dq_for_split = 3d-15\n'
        refine_core(host, dest / 'host.mod')
    else:
        (dest / 'host.mod').symlink_to(host)
    if args.case in ('time', 'mesh_time'):
        controls += '    x_ctrl(4) = 0.01d0\n'
    inlist = inlist.replace('&controls\n', '&controls\n' + controls)
    (dest / 'history_columns.list').write_text((MATRIX / 'history_columns.list').read_text())
    (dest / 'inlist').write_text(inlist)


if __name__ == '__main__':
    main()
