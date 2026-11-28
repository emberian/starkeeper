# Reproducing the stellar models and spectra

Use MESA r26.04.1, its matching SDK, GYRE 8.1, and Python with NumPy, SciPy, h5py and Matplotlib. Run the commands on the compute machine in a copy of this checkout. The native MESA history and profile files are considerably larger than the CSV extracts. Set `REPO` to the checkout, `WORK` to an isolated compute directory, `PY` to the science Python executable, `MESA_DIR` and `MESASDK_ROOT` to the installations. `MESA_LOCAL_BIN` can point to a directory providing prerequisites such as `tcsh`. `MESA_CACHES_DIR` can point to existing warm microphysics tables.

```sh
A="$REPO/plant_and_lifting"
mkdir -p "$WORK"
cd "$WORK"
B="$A/batch"
export STELLAR_ADMISSION_DIR="$WORK/.admission" STELLAR_ADMIT="$A/admit.py"
export MPLCONFIGDIR="$WORK/mpl"
cp -R "$A/mesa_plant" plant-model
"$B" plant-build.pid ./plant-model/mk
EXE="$WORK/plant-model/starkeeper_mesa"
# The seed is x250 of the Wave 1 solar prep. Generate it if no copy is available.
cp -R "$REPO/mesa" seismic-model
"$B" wave1-build.pid ./seismic-model/mk
WAVE1="$WORK/seismic-model/starkeeper_mesa"
"$B" wave1-prep.pid "$PY" "$REPO/scripts/run_sweep.py" --work-dir "$WORK/seismic-model" --only prep_solar_4p57Gyr --omp-threads 1
PHOTO="$WORK/seismic-model/runs/prep_solar_4p57Gyr/photos/x250"
RUNS="$WORK/plant-runs"
"$B" seed.pid "$PY" "$A/plant/run_experiments.py" seed_452 --seed-photo "$PHOTO" --runs "$RUNS" --exe "$EXE"
"$B" prep.pid "$PY" "$A/plant/run_experiments.py" prep --runs "$RUNS" --exe "$EXE"
"$B" prep-heat.pid "$PY" "$A/plant/run_experiments.py" prep_heat --runs "$RUNS" --exe "$EXE"
"$B" sweep.pid "$PY" "$A/plant/run_experiments.py" sweep --runs "$RUNS" --exe "$EXE" --jobs 6
"$B" extract.pid "$PY" "$A/plant/extract_tracks.py" "$RUNS" "$A/tracks/plant"
"$B" drift.pid "$PY" "$A/plant/unforced.py" "$A/tracks/plant" "$A/unforced_continuation.csv"
"$B" response.pid "$PY" "$A/analysis/analyze_plant.py" "$A"
```

`batch` initializes the SDK before enabling strict unset-variable checks, pins numerical libraries to a single thread, records the launcher PID, and runs `swarm-build` with a 24 GiB limit. Set `SWARM_BUILD` to the executable if needed. The optional Linux admission wrapper coordinates the expected working sets of jobs sharing a cgroup. Each MESA run also records the solver PID. For independent analysis of the committed tracks, the `analyze_plant.py` command only requires the Python packages. `plant/cases.csv` lists the controls, drive amplitudes, biases, comparison tracks, and durations. `--only` on the sweep selects case names or glob patterns.

```sh
FAST="$WORK/fast-runs"
"$B" strip.pid "$PY" "$A/fast/sweep.py" --exe "$EXE" --model "$RUNS/prep/solar.mod" --runs "$FAST" --jobs 3
"$B" fast-extract.pid "$PY" "$A/fast/analyze.py" --runs "$FAST" --out "$A"
```

For the seismic experiment the stellar executable comes from the original `mesa/` directory. This preserves the reference evolution and the original controller gains, ramp, nuclear-luminosity blend, harvest limit and timestep limits. The following sequence regenerates both the early model and its descendant. The evolution driver also accepts a binary `--photo` for an exact continuation of an existing Wave 1 track.

```sh
SEIS="$WORK/seismic-runs"
mkdir -p "$SEIS"
"$B" progenitor.pid "$PY" "$A/seismic/evolve.py" progenitor "$SEIS/progenitor" --repo "$REPO" --executable "$WAVE1"
"$B" kept.pid "$PY" "$A/seismic/evolve.py" kept "$SEIS/kept" --repo "$REPO" --executable "$WAVE1" --model "$SEIS/progenitor/final.mod"
"$B" twins.pid "$PY" "$A/seismic/match.py" "$SEIS" --repo "$REPO" --executable "$WAVE1"
export GYRE_DIR="$WORK/gyre-8.1"
"$B" gyre-build.pid "$A/seismic/build_gyre.sh" "$GYRE_DIR"
for star in progenitor kept mass_twin hr_twin; do
    "$B" "gyre-$star.pid" "$A/seismic/spectrum.sh" "$SEIS/$star"
done
"$B" spectra.pid "$PY" "$A/seismic/analyze.py" "$SEIS" "$A"
"$B" errors.pid "$PY" "$A/observations/ratio_precision.py" "$A"
```

`observations/16cyg_b_errors.csv` contains the Kepler individual-frequency uncertainties used for the observational comparison. `observations/kepler_errors.py` refreshes them from the authors' VizieR table. [Lund et al. catalogue](https://doi.org/10.26093/cds/vizier.18350172)
