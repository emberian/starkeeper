# HORSESHIT.md — What Still Lies in Our Stack, and What Replaces Each Lie

Naming an approximation is not fixing it. This file tracks the active physical approximations, unresolved multi-dimensional effects, and boundary assumptions remaining in our committed `starkeeper` code after Wave 2, paired with the concrete solver or measurement needed next.

*(Historical Wave 1 issues caught by external review—unread stdlib scripts, conflated Ostriker damping conventions, luminosity-only lifting caps, fluid-only ring assumptions, and sister-repo collage—are archived in [`reviews/01-claude-wave1-review.md`](reviews/01-claude-wave1-review.md) alongside GPT-6.2 Astra's control-surface framing critique in [`reviews/02-astra-framing-critique.md`](reviews/02-astra-framing-critique.md).)*

---

## 1. Stellar Evolution, Plant Identification & Asteroseismology

1. **Pending completion of matched-mesh MESA Bode, fast-stripping, and $(L, T_{\rm eff})$-twin tracks**:
   - **Status**: `plant_and_lifting/` has landed the matched-mesh MESA source (`mesa_plant/src/run_star_extras.f90`), harmonic/rational pole-zero fitters, sub-$\tau_{\rm KH}$ stripping sweep driver, and live `GYRE 8.1` eigenvalues on the $8.50\,\mathrm{Gyr}$ kept star vs. its $2.00\,\mathrm{Gyr}$ progenitor (`r_02 = 0.0436` vs. `0.0984`). Under our 4-core shared-host cap, the matched-mesh $4.57\,\mathrm{Gyr}$ base model (`runs_matched/prep`), the coeval/HR-matched natural seismic twins (`mass_twin`, `hr_twin`), and the Bode/fast-stripping MESA grids are finishing sequentially so `bode_heat.csv`, `bode_lift.csv`, `fast_lift_summary.csv`, and the twin `GYRE` columns can be populated from converged runs.
   - **Note on Wave 1 `s1_*` tracks**: As caught in [`reviews/02-astra-framing-critique.md`](reviews/02-astra-framing-critique.md), refining `mesh_delta_coeff` (`1.0 -> 0.8`) on load in Wave 1's `inlist_01` triggered a transient core-convection mixing step (`center_h1: 0.298 -> 0.377`), explaining the small TAMS offset (`8.27` vs `8.10 Gyr`) while leaving the large envelope-destruction and radius-saturation behavior intact.
2. **1D spherical/shellular hydrodynamics vs. 2D/3D baroclinic MHD**:
   - Above $\overline{F}_{\rm ext} \approx 2.0\,F_\odot$, a $1\,M_\odot$ star loses its surface convection zone ($M_{\rm cz} = 0$), invalidating Ritter–Zhang–Kolb horizontal isentropy under anisotropic polar sails; likewise 1D Roche distortion stops short of equatorial Keplerian decretion disks ($\Omega \to \Omega_{\rm crit}$). Closing this requires **[ESTER](https://github.com/ester-project/ester)** (2D baroclinic fast rotators) and **[AthenaK](https://github.com/IAS-Astrophysics/athenak)** (radiation-MHD).
3. **Planck + single-shell photometry vs. line-blanketed radiative transfer**:
   - `scripts/extract_tracks.py` uses blackbody Gaia/WISE bands and a single-temperature dust shell, missing top-down chromospheric emission inversions ($\mathrm{Ca\,II}$ H&K, $\mathrm{H}\alpha$, UV), dissociated molecular bands, and inclined-swarm phase curves (**[MSG](https://github.com/rhdtownsend/msg)** / **SYNSPEC** + **RADMC-3D**).
4. **Adiabatic `GYRE` eigenfrequencies without non-adiabatic mode amplitudes**:
   - `plant_and_lifting/seismic/` computes linear adiabatic frequencies; predicting observable signal-to-noise for mixed modes at $350\text{–}480\,\mu\mathrm{Hz}$ requires stochastic convective excitation / damping rates.

---

## 2. Planetary Stellification & Black-Hole Micro-Discs

1. **Pending Jovian Bondi evolution matrix & high-density opacity ceiling**:
   - **Status**: `stellification/` has landed the validated MESA Bondi-cavity hook (`solar_bellinger_fig2.csv`, $1.2\times 10^{-14}$ restart accuracy) and planetary cooling/capture infrastructure; the cooled $1\,M_{\rm J}$ and $30\,M_{\rm J}$ Bondi evolution tracks finish once the host cooling/vanilla runs complete on our 4-core budget.
   - **Physical limits (`STELLIFICATION.md` §2)**: MESA's GS98 opacity tables clamp at $\log \mathcal{R} = 1$ in cold high-density planetary cores, and $\chi = 3\kappa\rho_B R_B c_s/c$ measures sound-crossing diffusion rather than the self-consistent radiation-hydrodynamic infall velocity $v_r$; resolving whether an initially Eddington-throttled Jovian Bondi cavity stays convective or collapses requires 3D GRRMHD with non-ideal high-density $\mathrm{H/He}$ opacities.
2. **Height-integrated micro-discs, ion collisionality & prescribed wind expansion (`dwiz/`)**:
   - While `dwiz/weak_bound.md` rigorously rules out single-pass pure-$\mathrm{H}$ $pp/pep$ burning across $10^{15}\text{–}10^{32}\,\mathrm{kg}$ independent of cooling branch, the positive yield candidates (pure-$^4\mathrm{He}$ $78\,\mu\mathrm{s}$ torus at $B \approx 5\times 10^8\,\mathrm{T}$ and hyperaccreting NDAF winds) rely on height-integrated closures, prescribed expansion timescales, and thermalized Maxwellian ions (`dwiz/structure_grid.csv` explicitly flags `ion_collisionality`, `few_particles`, `helm_edge`, and `above_ReacLib_10GK` where those assumptions break).

---

## 3. $10^{13}\,\mathrm{yr}$ Storage, Rings, Shellworlds & Propulsion Swarms

1. **Secular averaging error over $10^{13}\,\mathrm{yr}$ and non-stationary Galactic history (`hypernode/`)**:
   - `hypernode/secular_bounds.csv` encloses pairwise clearances in outward-rounded interval arithmetic for the *secular* Hamiltonian, leaving mean-motion resonance diffusion (Arnold/Nekhoroshev drift over $\sim 10^{12}$ outer periods) and Milky Way–M31 merger / halo substructure evolution outside the proof.
2. **Axisymmetric defects & decoupled long/short toroidal ring bands (`structures/`)**:
   - `structures/shellworld_fem.py` traces nonlinear Riks paths for axisymmetric polar dimples and eigenmodes; 3D non-axisymmetric imperfections, rib-corner stress concentrations, and brittle Weibull statistics will lower critical diameters further.
   - `structures/rogue_ring.py` and `ring_global_control.py` match straight-cylinder 3D Bessel modes at short wavelengths to toroidal $n \le 128$ modes at long wavelengths; full 3D toroidal PDE coupling and bounded-input worst-case disturbance guarantees remain open.
   - `structures/swarm_engine.py` assumes an angularly conditioned ion beam ($T \lesssim 10^4\,\mathrm{K}$ or magnetic nozzle cooling so $>90\%$ of ions stay within the $3^\circ$ fan) and selective off-star sail transmission.
