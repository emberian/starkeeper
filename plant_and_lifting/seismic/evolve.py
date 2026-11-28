#!/usr/bin/env python3
"""Write an isolated MESA case using the original husbandry experiment's physics."""
import argparse
import math
import os
import shutil
from pathlib import Path
import subprocess
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=['progenitor', 'kept', 'natural'])
    p.add_argument('directory', type=Path)
    p.add_argument('--repo', type=Path, required=True, help='checkout with original mesa/ and scripts/')
    p.add_argument('--executable', type=Path, required=True, help='original mesa/mk executable')
    p.add_argument('--model', type=Path, help='saved progenitor for kept, or earlier natural star of the same mass')
    p.add_argument('--photo', type=Path, help='optional binary MESA restart photo from the same experiment')
    p.add_argument('--age', type=float, help='termination age in yr')
    p.add_argument('--luminosity', type=float, help='terminate at this L/Lsun on the rising main sequence')
    p.add_argument('--pms-settling-steps', type=int, default=30,
                   help='initial numerical relaxation for NEW natural models (MESA default 300)')
    p.add_argument('--mass', type=float, default=1.)
    args = p.parse_args()
    repo = args.repo.resolve()
    sys.path.insert(0, str(repo / 'scripts'))
    from run_sweep import EXPERIMENTS, render_merged_inlist
    directory = args.directory.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    if (directory / 'LOGS/history.data').exists():
        p.error(f'existing history in {directory}, choose a fresh directory')
    kept = args.case == 'kept'
    if kept and not (args.model or args.photo):
        p.error('--model or --photo is required for kept')
    if args.case == 'natural' and not args.age:
        p.error('--age is required for natural')
    name = 's3_husbandry_isolum_2p0' if kept else 'prep_solar_2p0Gyr'
    spec = EXPERIMENTS[name].copy()
    profile = (repo / 'mesa/profile_columns.list').read_text() + '\nmu\nbrunt_N2_composition_term\nbrunt_N2_structure_term\n'
    (directory / 'profile_columns.list').write_text(profile)
    (directory / 'history_columns.list').write_bytes((repo / 'mesa/history_columns.list').read_bytes())
    sj = dict(spec['star_job'], history_columns_file="'history_columns.list'", profile_columns_file="'profile_columns.list'",
              write_profile_when_terminate='.true.', filename_for_profile_when_terminate="'final.data'",
              save_pulse_data_when_terminate='.true.', save_pulse_data_filename="'final.data.GYRE'")
    if args.case == 'natural' and not (args.model or args.photo):
        sj['pre_ms_relax_num_steps'] = str(args.pms_settling_steps)
    if args.photo:
        shutil.copyfile(args.photo.resolve(strict=True), directory/'restart_photo')
    if args.model:
        sj['load_model_filename'] = "'start.mod'"
        sj['load_saved_model'] = '.true.'
        sj['create_pre_main_sequence_model'] = '.false.'
        (directory / 'start.mod').symlink_to(args.model.resolve(strict=True))
    if not kept:
        sj['save_model_filename'] = "'final.mod'"
    age = args.age if args.age else (8.5e9 if kept else 2e9)
    ct = dict(spec['controls'], max_age=str(age), write_pulse_data_with_profile='.true.', pulse_data_format="'GYRE'",
              profile_interval='100000', calculate_Brunt_N2='.true.')
    if not kept:
        ct['initial_mass'] = str(args.mass)
    if args.luminosity:
        if args.case != 'natural' or not args.model:
            p.error('--luminosity requires a main-sequence natural starting --model')
        ct.update(log_L_upper_limit=str(math.log10(args.luminosity)), when_to_stop_atol='0.000005',
                  when_to_stop_rtol='0.0')
    (directory / 'inlist').write_text(render_merged_inlist(repo / 'mesa', directory.name, dict(spec, star_job=sj, controls=ct)))
    with (directory / 'run.log').open('w') as f:
        command = [str(args.executable.resolve()), 'inlist']
        if os.environ.get('STELLAR_ADMIT'):
            command[:0] = [sys.executable, os.environ['STELLAR_ADMIT']]
        job = subprocess.Popen(command, cwd=directory, stdout=f,
                               stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        (directory / 'mesa.pid').write_text(f'{job.pid}\n')
        rc = job.wait()
    stop = 'log_L_upper_limit' if args.luminosity else 'max_age'
    if rc or f'termination code: {stop}' not in (directory / 'run.log').read_text() or not (directory / 'final.data.GYRE').is_file():
        raise SystemExit(f'{directory.name} did not write the requested pulsation model, see run.log')


if __name__ == '__main__':
    main()
