# Lead A Brief: The Sun as a Control Plant (Bode Plots & KH Zero), Fusion-Funded Sub-tau_KH Starlifting, and Live GYRE Asteroseismology

## Operating Rules & Discipline (Binding)
1. **Bar**: Read `TERMINAL.md`, `START.md`, `INTERVENTIONS.md`, `STARBOOST_AND_HUSBANDRY.md`, and `reviews/01-claude-wave1-review.md` in your worktree first. Do not shrink the question. Name concrete data structures, physical costs, and failure modes. **No evaluation harness or artificial scoreboard**—here the solar transfer function and GYRE frequency spectra *are* the physical measurements.
2. **Remote Build & Compute Host (`<build-host>`)**:
   - The Mac disk is nearly full; run all MESA and GYRE compilations/sweeps on `<build-host>` inside an isolated directory `$STARKEEPER_WORK/lanes/plant_and_fastlift/` (syncing your worktree's `plant_and_lifting/` code up via `rsync`).
   - Already built on `<build-host>`:
     - MESA `r26.04.1`: `MESA_DIR=$STARKEEPER_WORK/mesa-26.04.1`
     - MESA SDK `26.6.1`: `MESASDK_ROOT=$STARKEEPER_WORK/mesasdk` (add `$STARKEEPER_WORK/local/bin` to `PATH` *before* sourcing `$MESASDK_ROOT/bin/mesasdk_init.sh`, and source `mesasdk_init.sh` *before* `set -u`).
     - GYRE `8.1` standalone binary: `$STARKEEPER_WORK/mesa-26.04.1/gyre/gyre` (and `libgyre_mesa.a` in `$MESA_DIR/lib`).
     - Python 3.12 community-code venv: `$STARKEEPER_WORK/.venv/bin/python` (`numpy`, `scipy`, `matplotlib`, `astropy`, `h5py` installed—use `scipy` and `matplotlib` rather than hand-rolling FFT/least-squares/plots!).
   - Wrap heavy remote jobs in `SWARM_MEM_MAX=24G $HOME/.local/bin/swarm-build ...` with `OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 OMP_NUM_THREADS=1` and **always record a `.pid` file**.
   - **PID file or nothing**: NEVER run `pkill`, `killall`, or `kill -u` on any machine. Stop only processes you started, strictly by verifying `ps -fp $(cat file.pid)` and killing that PID.
   - **`$PAPERBIN` is SACRED & ADD-ONLY**: never delete, move, or overwrite anything there.
3. **File Ownership & Git Hygiene**:
   - Work ONLY inside this worktree (`-C` directory). You own `plant_and_lifting/` and `SOLAR_PLANT_AND_FAST_LIFTING.md` (do NOT modify `README.md`, `HORSESHIT.md`, `stellification/`, `dwiz/`, `hypernode/`, or `structures/`).
   - Commit named files at stable milestones (`git add plant_and_lifting/...`, NEVER `git add -A` or `git stash`, use `git -c commit.gpgsign=false commit -F <msgfile>`). Do NOT `git push`—the supervisor will review, critique, verify, and merge.
   - **Public-repo hygiene**: NEVER write private hostnames (`<build-host>`, `<host-b>`, `<host-c>`), account names, or local home-directory paths into committed code, docs, or commit messages (use env vars like `MESA_DIR` / CLI flags for paths). Credit yourself in commits with `Co-Authored-By: GPT-6.2 Astra <noreply@openai.com>`.
   - You may use Codex's built-in `multi_agent` subworkers if helpful; do NOT shell out to `codex exec` or `claude`.

---

## Technical Mission (Three Coupled MESA + GYRE Investigations)

### Part 1: The 4.57 Gyr Sun as a Control Plant (Bode Plots, KH Zero & Fast-Controller Instability)
In Wave 1 (`STARBOOST_AND_HUSBANDRY.md` §1.2), two issues hid the short-timescale gravothermal plant response:
- `inlist_00_solar_prep` used default `mesh_delta_coeff = 1.0`, whereas `inlist_01` used `0.8`, causing a step-273 core remesh blip right after `4.57 Gyr`.
- `s3_husbandry_*` fixed controller crossover at $\tau_c = 10^8\,\mathrm{yr} > 3\tau_{\rm KH}$ to avoid instability rather than measuring it.

**Do the actual measurement**:
1. Copy `mesa/` into `plant_and_lifting/mesa_plant/` and extend `src/run_star_extras.f90` cleanly to add sinusoidal modulation and step/impulse probing of both external heating $L_{\rm ext}(t) = L_0 + \delta L \sin(2\pi(t - t_0)/P)$ and mass-lifting rate $|\dot{M}_{\rm lift}(t)| = \dot{M}_0 + \delta\dot{M}\sin(2\pi(t - t_0)/P)$, plus uncompensated/proportional $L_{\rm surf}$-feedback (`mode_lift` variant without core $L_{\rm nuc}$ blending) at arbitrary $\tau_c$.
2. Prepare a clean $4.57\,\mathrm{Gyr}$ $1.0\,M_\odot$ base model **with the exact same `mesh_delta_coeff = 0.8d0` and `varcontrol_target`** used in the perturbation runs, verifying that an unforced continuation across $10^2\text{–}10^7\,\mathrm{yr}$ with small timesteps (`dt <= P/40`) is flat to $<10^{-4}$ with zero remesh blip.
3. Measure the linear frequency response (amplitude gain and phase lag in degrees, via least-squares harmonic projection over $\ge 3$ settled cycles after initial transient, cross-checked against small step responses) across periods $P \in \{10^2, 10^3, 10^4, 10^5, 3\times 10^5, 10^6, 3\times 10^6, 10^7, 3\times 10^7, 10^8, 3\times 10^8\}\,\mathrm{yr}$ for:
   - Input A: photospheric heat power $\delta L_{\rm ext}$ ($\Sigma_{\rm dep} = 10\,\mathrm{g\,cm^{-2}}$, e.g. $L_0 = 0.2\,L_\odot, \delta L = 0.05\,L_\odot$ so $L_{\rm ext} \ge 0$ everywhere),
   - Input B: mass-removal rate $\delta |\dot{M}|$ (around bias $\dot{M}_0$, so $|\dot{M}(t)| \ge 0$ everywhere — no accretion needed!),
   measuring outputs $(L_{\rm surf}, R, T_{\rm eff}, T_c, \rho_c, L_{\rm nuc})$.
4. Fit rational transfer-function poles and zeros (`scipy.optimize`) to extract the **exact Kelvin–Helmholtz pole(s) and right-half-plane (non-minimum-phase) zero** (if present, or characterize the exact phase lag!) on $\dot{M} \to L_{\rm surf}$. Then run closed-loop proportional feedback on $L_{\rm surf}$ at $\tau_c \in \{3\times 10^5, 3\times 10^6, 3\times 10^7, 10^8\}\,\mathrm{yr}$ to test directly whether fast feedback excites KH over-lifting oscillations and find the stability boundary $\tau_{c,\rm crit}$!

### Part 2: Fusion-Funded Sub-$\tau_{\rm KH}$ Fast Starlifting ($10^5\text{–}10^7\,\mathrm{yr}$)
Drop the starlight-only power ceiling (`Review §3b` & `§5b`): burning fraction $f_{\rm burn} = \Delta\phi_{\rm eff} / (\eta_{\rm lift}\eta_{\rm fus}\epsilon_{\rm H} c^2) \approx 3\times 10^{-4}/(\eta_{\rm lift}\eta_{\rm fus})$ of the lifted hydrogen in orbital fusion plants pays for lifting at any rate.
1. Strip the $4.57\,\mathrm{Gyr}$ $1.0\,M_\odot$ star down toward $0.50\,M_\odot$ (or until breakdown) at characteristic timescales $\tau_{\dot M} \equiv M_0 / |\dot M| \in \{10^5, 3\times 10^5, 10^6, 3\times 10^6, 10^7\}\,\mathrm{yr}$, testing clean lifting ($f_{\rm back} = 0$) vs parasitic downward back-heating ($f_{\rm back} \in \{0.02, 0.10\}$ of mechanical lifting power $P_{\rm lift}$).
2. Measure: orbital fusion reactor power bill $P_{\rm fus}$ (in $L_\odot$ and $\mathrm{W}$), stellar gravothermal luminosity $\int \epsilon_{\rm grav}\,dm$, radius excursion $R(t)$ (especially when back-heating $f_{\rm back} P_{\rm lift} \gg L_\odot$!), core decompression $(T_c, \rho_c, L_{\rm nuc})$, surface $\mathrm{^7Li}$ and $\mathrm{^4He}$ dredge-up, and the exact stripping rate / back-heating threshold where `adjust_mass` or hydrostatic balance breaks!

### Part 3: Live `GYRE` (`gyre-8.1`) Asteroseismology of a Kept Lazarus Star vs. Natural Twin
Can *PLATO*/*Kepler*-grade asteroseismology unmask a star whose luminosity was held constant for billions of years?
1. Run `s3_husbandry_isolum_2p0` (starting at $2.0\,\mathrm{Gyr}$) with `write_pulse_data_with_profile = .true.` and `pulse_data_format = 'GYRE'`, saving `.data.GYRE` profiles at e.g. $t = 8.5\,\mathrm{Gyr}$ ($M \approx 0.864\,M_\odot, L \approx 0.982\,L_\odot$).
2. Evolve an **unmanaged natural star** chosen to match the kept star's observable $(L, T_{\rm eff})$ (or match its current mass $M$ on the natural MS, and also compare against the $2.0\,\mathrm{Gyr}$ $1.0\,M_\odot$ progenitor at identical $L = 0.982\,L_\odot$!), saving `.data.GYRE` profiles.
3. Run `$STARKEEPER_WORK/mesa-26.04.1/gyre/gyre` for $\ell = 0, 1, 2, 3$ modes across $500\text{–}4500\,\mu\mathrm{Hz}$ (and low-frequency mixed/g-modes!). Compute large separations $\Delta\nu_0(n)$, small separations $\delta\nu_{02}(n) = \nu_{n,0} - \nu_{n-1,2}$, core-sensitive ratios $r_{02}(n) = \delta\nu_{02}(n)/\Delta\nu_1(n)$, and mixed-mode period spacings—showing quantitatively how the fossil core $\mu$-gradient betrays stellar husbandry!

## Deliverables (Commit in Worktree)
- `plant_and_lifting/` containing the MESA source/inlists, GYRE inlists, sweep/analysis Python scripts (using `scipy`/`matplotlib`), compact CSVs (`bode_heat.csv`, `bode_lift.csv`, `fast_lift_summary.csv`, `gyre_comparison.csv`, track CSVs), and publication-grade matplotlib SVG figures (`plant_and_lifting/figures/*.svg`).
- `SOLAR_PLANT_AND_FAST_LIFTING.md`: thorough, equation-and-number-grounded technical monograph reporting every measured curve, transfer-function pole/zero fit, fast-controller stability threshold, sub-$\tau_{\rm KH}$ breakdown map, and GYRE seismic diagnostic.
