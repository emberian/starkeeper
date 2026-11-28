# Lead B Brief: Stellifying Jupiter in MESA (`r26.04.1`) Following Bellinger et al. (2023)

## Operating Rules & Discipline (Binding)
1. **Bar**: Read `TERMINAL.md`, `START.md`, `sources/47-claude-orions-arm.md` (Find #25), `sources/VERIFICATION.md` (§3.1), `stellification/ostriker_settling.py`, and the full primary paper `$PAPERBIN/2023-bellinger-solar-evolution-central-black-hole-2312.06782.txt` (plus `$PAPERBIN/1999-ostriker-gaseous-dynamical-friction-9810324.txt`). Do not shrink the question. **No evaluation harness or artificial scoreboard.**
2. **Remote Build & Compute Host (`<build-host>`)**:
   - Run all MESA builds and evolutionary runs on `<build-host>` inside an isolated directory `$STARKEEPER_WORK/lanes/jupiter_mesa/` (syncing your worktree's `stellification/` directory up via `rsync`).
   - Already built on `<build-host>`:
     - MESA `r26.04.1`: `MESA_DIR=$STARKEEPER_WORK/mesa-26.04.1` (inspect `$MESA_DIR/star/test_suite/make_planets` or `irradiated_planet` for exact `create_initial_model` planetary controls in `r26.04.1`!).
     - MESA SDK `26.6.1`: `MESASDK_ROOT=$STARKEEPER_WORK/mesasdk` (prepend `$STARKEEPER_WORK/local/bin` to `PATH` before sourcing `$MESASDK_ROOT/bin/mesasdk_init.sh`, and source `mesasdk_init.sh` before `set -u`).
     - Python 3.12 community-code venv: `$STARKEEPER_WORK/.venv/bin/python` (`numpy`, `scipy`, `matplotlib`, `astropy`, `h5py`).
   - Wrap heavy remote jobs in `SWARM_MEM_MAX=20G $HOME/.local/bin/swarm-build ...` with `OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 OMP_NUM_THREADS=1` and **always record a `.pid` file**.
   - **PID file or nothing**: NEVER run `pkill`, `killall`, or `kill -u` on any machine. Stop only processes you started, strictly by PID file after checking `ps -fp $(cat file.pid)`.
   - **`$PAPERBIN` is SACRED & ADD-ONLY**: never delete, move, or overwrite anything there.
3. **File Ownership & Git Hygiene**:
   - Work ONLY inside this worktree (`-C` directory). You own `stellification/` and `STELLIFICATION.md` (do NOT modify `README.md`, `HORSESHIT.md`, `mesa/`, `plant_and_lifting/`, `dwiz/`, `hypernode/`, or `structures/`).
   - Commit named files at stable milestones (`git add stellification/...`, NEVER `git add -A` or `git stash`, use `git -c commit.gpgsign=false commit -F <msgfile>`). Do NOT `git push`—the supervisor will review, critique, verify, and merge.
   - **Public-repo hygiene**: NEVER write private hostnames (`<build-host>`, `<host-b>`, `<host-c>`), account names, or local home-directory paths into committed code, docs, or commit messages. Credit yourself with `Co-Authored-By: GPT-6.2 Astra <noreply@openai.com>`.
   - You may use Codex's built-in `multi_agent` subworkers if helpful; do NOT shell out to `codex exec` or `claude`.

---

## Technical Mission: Real MESA Evolution of a Black-Hole-Core Artificial Sun (Jupiter & Solar Benchmark)

Find #25 (`sources/47-claude-orions-arm.md`) asks for **"the light curve for an artificial sun and its lifetime"** when an asteroid-mass black hole ($M_{\rm BH} \sim 10^{18}\text{–}10^{22}\,\mathrm{kg}$, canonically Ceres mass $9.38\times 10^{20}\,\mathrm{kg}$) is dropped into a gas giant—and notes that this is the planetary counterpart of Bellinger et al. (2023, *ApJ* 959, 113) for primordial black holes inside stars.

1. **Create and cool a real $1.0\,M_{\rm J}$ ($9.54588\times 10^{-4}\,M_\odot$) planet in MESA `r26.04.1`**:
   - Use MESA's planetary creation path (`create_initial_model = .true.` with SCvH/CMS/FreeEOS + low-$T$ Freedman/Ferguson opacities, $Z = 0.0142$, $Y = 0.2703$, or coreless + rocky-core variants if supported via `relax_core`) evolved to $4.57\,\mathrm{Gyr}$ (`jupiter_4p57Gyr.mod`), checking that $R \approx 1.0\,R_{\rm J}$ and intrinsic $L, T_{\rm eff}$ match cold Jupiter.
2. **Ostriker (1999) dynamical-friction capture & inspiral on the actual MESA Jovian profile**:
   - Feed the saved $4.57\,\mathrm{Gyr}$ MESA `profile.data` directly into `stellification/ostriker_settling.py` (extending it with `scipy.integrate.solve_ivp` 2D rosette trajectories and a sweep across $M_{\rm BH} \in [10^{16}, 10^{23}]\,\mathrm{kg}$) to compute exact single-pass hyperbolic capture velocity ceilings $v_{\infty,\max}$, bound grazing capture times, and subsonic core settling times into the real MESA core!
3. **Implement Bellinger et al. (2023) Central Black-Hole Accretion & Inner-Cavity Evolution in MESA (`stellification/mesa_jupiter/src/run_star_extras.f90`)**:
   - Read Bellinger et al. (2023) §2–§3 carefully! Implement a restart-safe central black-hole evolution module in `run_star_extras.f90` tracking $M_{\rm BH}(t)$, Bondi radius $R_{\rm B}(t) = 2 G M_{\rm BH} / c_{s,\rm core}^2$, Bondi sound-crossing vs photon-diffusion ratio $t_{\rm diff}/t_{\rm ff}$ (`3 * kappa * rho * R_B * (c_s / c)` or exact Bondi integral), radiative efficiency $\epsilon$ (including thin-disc spin-up vs constant $\epsilon = 0.08\text{–}0.10$), inner core boundary or central heating $L_{\rm BH}(t)$ (`relax_M_center` / `dlgm_dt` or `mass_change` + central `other_energy_implicit` / `L_center`), and carefully handle what happens as $M_{\rm BH}/M_{\rm host}$ grows from $5\times 10^{-7}$ toward $O(1)$!
   - **Validation benchmark**: First run a $1.0\,M_\odot$ star with $M_{\rm BH,0} = 10^{-10}\,M_\odot$ and $10^{-8}\,M_\odot$ to verify your MESA implementation reproduces Bellinger et al. (2023)'s Hawking-star evolution qualitatively and quantitatively!
   - **Jovian stellification matrix**: Evolve `jupiter_4p57Gyr.mod` in MESA across:
     - Seed masses $M_{\rm BH,0} \in \{10^{18}\,\mathrm{kg}, 9.38\times 10^{20}\,\mathrm{kg}\text{ (Ceres)}, 10^{22}\,\mathrm{kg}\}$ (and a $30\,M_{\rm J}$ brown dwarf comparison!),
     - Sub-Bondi feedback closures:
       1. **Radiative Eddington limit** ($L_{\rm BH} = L_{\rm Edd} = 4\pi G M_{\rm BH} c / \kappa$, $\dot{M}_{\rm BH} = \frac{1-\epsilon}{\epsilon}\frac{L_{\rm Edd}}{c^2}$),
       2. **Bellinger convective-maximum cap** ($L_{\rm BH} = \min(L_{\rm Edd}, L_{\rm conv,\max})$ at the Bondi sphere, Bellinger Eq. 4–6),
       3. **Photon-trapped / advective radiative-efficiency suppression** when $R_{\rm trap} > R_{\rm B}$ ($t_{\rm diff} > t_{\rm ff}$), testing where a steady convective "Hawking planet / artificial micro-sun" exists vs where runaway Bondi consumption occurs (testing OA's "7 of 23 collapsed" lore in real MESA hydrodynamics!).
   - Also check rotational angular-momentum circularization ($r_{\rm circ} / r_{\rm ISCO}$ as a function of $M_{\rm BH}$ given Jupiter's $9.925\,\mathrm{hr}$ spin!) and compute the resulting insolation / equilibrium temperatures at **Io, Europa, Ganymede, and Callisto** along the real MESA light curves $(L(t), T_{\rm eff}(t), R(t))$!

## Deliverables (Commit in Worktree)
- `stellification/mesa_jupiter/` (clean compilable MESA workdir with `run_star_extras.f90` and inlists), updated `stellification/ostriker_settling.py` + sweep/analysis scripts, extracted MESA track CSVs (`stellification/results/*.csv`), and `matplotlib` SVG figures (`stellification/figures/*.svg`).
- `STELLIFICATION.md`: deep technical monograph presenting the MESA $1\,M_\odot$ Bellinger validation, Ostriker settling on the MESA Jovian profile, full MESA artificial-sun light curves $(L(t), T_{\rm eff}(t), R(t))$, interior convection/expansion behavior, Galilean moon habitability windows, and breakdown thresholds.
