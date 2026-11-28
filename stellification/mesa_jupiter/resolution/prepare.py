#!/usr/bin/env python3
"""Prepare Ceres-seed Bellinger convergence runs against the matrix configuration.

First run the unseeded remesh case for 60 small steps, then use its refined.mod
for mesh and mesh_time. The time case uses the ordinary cold host directly.
Each generated directory is a normal MESA work directory.
"""
import argparse
from pathlib import Path
from string import Template

HERE = Path(__file__).resolve().parent
MATRIX = HERE.parent / 'matrix'

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('case', choices=['remesh', 'mesh', 'time', 'mesh_time'])
parser.add_argument('host', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
host = args.host.resolve(strict=True)
case = args.case
dest = args.output
dest.mkdir(parents=True, exist_ok=False)
inlist = Template((MATRIX / 'inlist.template').read_text()).substitute(
    closure_number=0 if case == 'remesh' else 2, seed_kg='9.38d20', spin_up='.false.')
controls = ''
if case != 'time':
    # Ordinary r26 remeshing uses exterior mass xq = 1 - q. Keep this
    # target safely representable in IEEE binary64 near xq = 1.
    controls += '    max_center_cell_dq = 3d-14\n    min_dq = 3d-15\n    min_dq_for_split = 3d-15\n'
if case in ('time', 'mesh_time'):
    controls += '    x_ctrl(4) = 0.01d0\n'
if case == 'remesh':
    controls += '    max_model_number = 60\n    max_years_for_timestep = 0.01d0\n'
    inlist = inlist.replace('&star_job\n', """&star_job
    save_model_when_terminate = .true.
    required_termination_code_string = 'max_model_number'
    save_model_filename = 'refined.mod'
""")
inlist = inlist.replace('&controls\n', '&controls\n' + controls)
(dest / 'host.mod').symlink_to(host)
(dest / 'history_columns.list').write_text((MATRIX / 'history_columns.list').read_text())
(dest / 'inlist').write_text(inlist)
