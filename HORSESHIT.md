# HORSESHIT.md — What Still Lies in Our Stack, and What Replaces Each Lie

Naming an approximation is not fixing it, and refuting a forum estimate is the start of an engineering design, not the end. This file tracks the concrete idealizations and unresolved physics inside our committed `starkeeper` code so every caveat pairs directly with the measurement or solver replacing it.

*(See [`reviews/01-claude-wave1-review.md`](reviews/01-claude-wave1-review.md) for the adversarial audit that caught several Wave 1 overclaims—unread stdlib scripts, conflated Ostriker damping times, luminosity-only lifting accounting, fluid-only ring assumptions, and sister-repo collage—which were removed or corrected before Wave 2.)*

---

## 1. Active Approximations in Our Committed MESA Stack

### 1.1 Mesh-Refinement Onset Blip at $t_{\rm start}$ (`s1_*` Stage 1 Tracks)

* **Where it lives**: [`mesa/inlists/inlist_00_solar_prep`](mesa/inlists/inlist_00_solar_prep) (`mesh_delta_coeff = 1.0` default) vs. [`mesa/inlists/inlist_01_steady_heat_flux`](mesa/inlists/inlist_01_steady_heat_flux) (`mesh_delta_coeff = 0.8`), plus `s1_ctrl_unperturbed` bypassing `apply_onset_timestep_caps` when `any_intervention = .false.`.
* **What goes wrong**: When `inlist_01` loads `solar_4p57Gyr.mod` with a finer mesh target and $50\text{–}250\,\mathrm{yr}$ onset timesteps, `mesh_adjust` splits core zones around step 273 (`4.5700004 Gyr`), producing a brief numerical remesh transient in `log_center_T` before relaxing long before $+100\,\mathrm{Myr}$. While post-relaxation ($+100\,\mathrm{Myr}$ to TAMS) tracks are unaffected, short-period ($10^2\text{–}10^4\,\mathrm{yr}$) phase/gain measurements require preparing and perturbing on an identical mesh and timestep schedule.
* **Replacement**: Prepare a dedicated `mesh_delta_coeff = 0.8` equilibrium base model and run matched-mesh step and sinusoidal perturbations across periods $10^2\text{–}10^9\,\mathrm{yr}$ to measure clean solar Bode plots.

### 1.2 Conservative Controller Bandwidth ($\tau_c = 10^8\,\mathrm{yr}$) Instead of Measured Plant Limits

* **Where it lives**: [`mesa/inlists/inlist_02_husbandry_closed_loop`](mesa/inlists/inlist_02_husbandry_closed_loop) and [`INTERVENTIONS.md` §5](INTERVENTIONS.md).
* **What goes wrong**: Setting $\tau_c = 10^8\,\mathrm{yr} > 3\tau_{\rm KH}$ made `s3_husbandry_*` converge smoothly by staying slower than thermal relaxation, leaving the most interesting control question—the exact frequency of the Sun's Kelvin–Helmholtz non-minimum-phase response and the fastest stable closed-loop bandwidth—unmeasured.
* **Replacement**: Drive $L_{\rm ext}$ and $\dot M$ sinusoidally and with steps across $10^2\text{–}10^9\,\mathrm{yr}$ in MESA to measure the Sun's transfer function $G(i\omega)$ directly, and run fast ($\tau_c < \tau_{\rm KH}$) proportional feedback to observe the onset of KH over-lifting oscillations.

### 1.3 1D Spherical & Shellular Hydrodynamics vs. 2D/3D Baroclinic MHD

* **Where it lives**: [`mesa/src/run_star_extras.f90`](mesa/src/run_star_extras.f90) (`mode_heat = 4` split-hemisphere Ritter–Zhang–Kolb proxy; shellular rotation + 1D Roche distortion capped near $\Omega/\Omega_{\rm crit} \approx 0.85\text{–}0.90$; spherical `mass_change`).
* **What goes wrong**:
  1. **Radiative envelopes are not horizontally isentropic.** Our Stage 1 MESA runs show that above $\overline{F}_{\rm ext} \approx 2.0\,F_\odot$, a $1\,M_\odot$ star's surface convection zone vanishes completely ($M_{\rm cz} = 0$). Without convective entropy equalization (or on radiative stars like Sirius A), anisotropic polar heating drives baroclinic thermal winds and meridional circulation rather than uniform 1D expansion.
  2. **1D Roche polynomials stop short of equatorial Keplerian shedding ($\Omega \to \Omega_{\rm crit}$)**, where real fast rotators form a 2D baroclinic structure (`ESTER`) feeding a viscous decretion disk.
* **Replacement**: Couple 2D baroclinic structure (**[ESTER](https://github.com/ester-project/ester)**) + viscous Keplerian decretion-disk boundary conditions for near-critical spin-lifting, and 2D/3D radiation-MHD (**[AthenaK](https://github.com/IAS-Astrophysics/athenak)**) for anisotropic polar irradiation.

### 1.4 Blackbody + Single-Shell Grey Photometry and $\Delta\nu$ Scaling Laws

* **Where it lives**: [`scripts/extract_tracks.py`](scripts/extract_tracks.py).
* **What goes wrong**:
  1. Planck curves miss molecular dissociation ($\mathrm{TiO, H_2O, H^-}$) and top-down chromospheric emission inversions ($\mathrm{Ca\,II}$ H&K, $\mathrm{H}\alpha$, UV), while single-temperature isotropic shells miss viewing-angle phase curves of polar statites or inclined rings.
  2. Scaling $\Delta\nu \propto \sqrt{M/R^3}$ tracks mean density but misses the steep core molecular-weight ($\mu$) and sound-speed scars left inside a Lazarus-kept star (`s3_husbandry_isolum_2p0` reaches $\rho_c = 849\,\mathrm{g\,cm^{-3}}$ while holding $L = 0.983\,L_\odot$).
* **Replacement**: Run **[GYRE](https://github.com/rhdtownsend/gyre)** (`gyre-8.1`, built inside our MESA installation) on saved structural profiles of kept vs. natural solar models at matched $(L, T_{\rm eff})$ to compute true $\ell = 0, 1, 2, 3$ eigenfrequencies and core-sensitive $r_{02}(n)$ ratios; pull in **[MSG](https://github.com/rhdtownsend/msg)** / **SYNSPEC** + **RADMC-3D** for irradiated spectra and 3D swarm SEDs.

---

## 2. Physics Traps to Avoid in the Non-Solar Megastructure Builds

1. **Luminosity-only starlifting budgets**: $\tau_{\dot M,\min} = \tau_{\rm KH}/(\eta\alpha)$ bounds lifting *only* if powered solely by ambient starlight. Because lifting $1\,\mathrm{kg}$ from the solar photosphere costs $GM_\odot/R_\odot \approx 1.91\times 10^{11}\,\mathrm{J\,kg}^{-1}$ whereas fusing lifted $^1\mathrm{H} \to {^4\mathrm{He}}$ releases $\sim 6.3\times 10^{14}\,\mathrm{J\,kg}^{-1}$, burning $\sim 0.03\%/\eta$ of the lifted hydrogen in orbital reactors self-funds sub-$\tau_{\rm KH}$ stripping ($10^5\text{–}10^7\,\mathrm{yr}$). The real physical limits are reactor throughput, parasitic back-heating, and MESA hydrodynamic/core response under rapid decompression.
2. **Stellification requires MESA, not closed-form polytropes**: Following Bellinger et al. (2023), a central black hole inside Jupiter or a star must be evolved as an inner source/sink inside MESA using realistic $\mathrm{H/He}$ equation-of-state and opacity tables (`SCvH`/OPAL/Freedman) seeded by Ostriker (1999) dynamical-friction settling (`stellification/ostriker_settling.py`), rather than analytic polytropes.
3. **DWIZ black-hole mass scaling**: In a thin $\alpha$-disc at fixed Eddington ratio, $t_{\rm vis}$ grows with $M_{\rm BH}$ while midplane density and temperature drop—so moving to a larger black hole does not rescue single-pass pure-hydrogen weak burning; test the exact scaling across $M_{\rm BH}$ and magnetic residence times $\tau_{\rm res}$ with **`pynucastro`**.
4. **Elastic stiffness vs. fluid beading on the Rogue Ring, and local vs. global causality**:
   - At Bear's $70.6\,\mathrm{yr}$ period the ring is a solid/composite structure supporting $\sim 1.1\,\mathrm{TPa}$ hoop compression, not an inviscid Chandrasekhar–Fermi fluid cylinder. Since the self-gravitational stress scale is $G\rho^2 a^2 \approx 30\,\mathrm{GPa}$ (below diamond-class shear moduli), finite elastic shear stiffness changes the $m \sim 8.4\times 10^4$ varicose dispersion relation qualitatively and may stabilize short modes passively.
   - Even in the fluid ($P = 17.60\,\mathrm{yr}$) regime, the fastest unstable wavelength is $\lambda_{\rm fast} \approx 2.30\times 10^8\,\mathrm{m} \approx 0.77\,\mathrm{light\text{-}seconds}$: a local damping loop only needs neighbors a few wavelengths away, never global ring consensus.
5. **Hypernode $10^{13}\,\mathrm{yr}$ storage**: Toy short-arc integrations prove nothing on $10^{13}\,\mathrm{yr}$ horizons; evaluate whether storing solar mass as managed $\sim 0.08\text{–}0.10\,M_\odot$ red/brown dwarfs beats passive cold tanks, integrate surviving architectures in **`REBOUND` (`WHFast` + `IAS15`)** with field-star flybys and galactic tides, and bound long-term drift with secular theory and interval/Taylor-model enclosures.
