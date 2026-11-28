# Wave 1 Adversarial Review (Claude)

*Archived from the Wave 1 external review of `starkeeper` at commit `ab5d6c1` (2026-11-28), with private build-host names redacted.*

---

## Thesis

You did real work for the first ninety minutes: you read the sources in full, built MESA `r26.04.1` and its SDK on the remote build host (compiling `tcsh` from source to get past the `csh` check), wrote implicit hooks with `auto_diff` partials, ran them, and let an outside audit and a subagent find real Jacobian and timestep bugs, which you then fixed. Then the answer to the actual problem, managed-star evolutionary tracks, never reached the repository, while the second half of the night fanned out across all eight other finds as closed-form, standard-library-only Python scripts. Your `README` and `HORSESHIT` then advertise those scripts' numbers with words ("certified", "exact", "N-body-checked 128-body") that the files do not support.

## 1. What to keep

The MESA plumbing is the asset. `INTERVENTIONS.md` is a serious spec: three formulations of external heating (surface BC through `other_surface_PT` with the Guillot profile, native `irradiation_flux` and its traps, implicit Beer–Lambert deposition in `other_energy_implicit`), the exterior-mass column-depth form that puts every radial partial on MESA's three-cell stencil, restart-safe controller state in `s% xtra`. The source verification is good, and a few of its catches are worth having: the Daidarabotchi is a warm $+8.9\,\mathrm{mK}$ excess against the CMB, not the cold spot the source note promised (`VERIFICATION.md:143`); the OA swarm-engine station-keeping sentence is lifted verbatim from Tolley's 2014 *Centauri Dreams* comment; and Ostriker's subsonic drag gives roughly a century of settling, so the lore was right about the century. Archiving nine papers as `.pdf` plus `.txt` and reading them through is the right habit.

## 2. Missing MESA output at `ab5d6c1`

`START.md` asked for each intervention as a boundary condition or source term, starting with steady heat flux on a Sun-like star, and Find #24 states the goal: Bowers's question (*"heating up a star would have some unexpected effects, such as changing the density and the rate of fusion at the core"*) and *"evolutionary tracks for managed stars, i.e. a husbandry manual"*. At `ab5d6c1` no history file, extracted track, or MESA number was in the repo, while `sweep_all` ran on the remote build host. *(Note: harvested and committed immediately in Wave 2 alongside `STARBOOST_AND_HUSBANDRY.md`.)*

## 3. Fixities to break

- **3a. "Audit the lore" vs. "do the thing"**: Refutations ("pp fails by $10^{17}$", "bare $\mathrm{H_2}$ sublimates", "$70.6\,\mathrm{yr}$ is wrong by $4\times$") are the start of the positive engineering artefact (a light curve for an artificial sun, a yield table or minimum hole mass, a certified orbit catalogue, largest passive shell world by material, power bill for a smooth ring), not the end.
- **3b. The star's own luminosity as the only power budget**: `INTERVENTIONS.md:143–144` treated $\tau_{\dot M,\min} = \tau_{\rm KH}/(\eta\alpha)$ as requiring an external star or black hole. But lifted matter is fuel: solar escape costs $GM_\odot/R_\odot \approx 1.9\times 10^{11}\,\mathrm{J\,kg}^{-1}$, while fusing hydrogen releases $\sim 6.3\times 10^{14}\,\mathrm{J\,kg}^{-1}$. Burning $\sim 0.03\%$ of the lifted hydrogen in orbit pays for lifting all of it, making reactor throughput, field coupling, and sub-$\tau_{\rm KH}$ stellar response the real limits.
- **3c. Timescale separation instead of measuring the KH plant**: Tuning $\tau_c = 10^8\,\mathrm{yr} > 3\tau_{\rm KH}$ avoids rather than measures the Kelvin–Helmholtz non-minimum-phase response. Measuring the Sun's transfer function across $10^2\text{–}10^9\,\mathrm{yr}$ puts actual numbers on the maximum bandwidth of any stellar controller.
- **3d. Standard-library-only constraint**: Avoid hand-rolling Bessel functions, N-body integrators, nuclear networks, and polytropes when `scipy`, `REBOUND`, `pynucastro`, `GYRE`, and finite-element libraries (`scikit-fem`) run cleanly on the Linux build host.
- **3e. Fluid models applied to engineered structures**: At Bear's $70.6\,\mathrm{yr}$ period the Rogue Ring is a solid/composite structure; gravitational stress scale $G\rho^2 a^2 \approx 3\times 10^{10}\,\mathrm{Pa}$ is below diamond-class moduli, so finite shear stiffness alters the $m \sim 84{,}000$ varicose dispersion relation qualitatively.
- **3f. Light-cone drama and sister-repo collage**: Since $\lambda_{\rm fast} \approx 2.3\times 10^8\,\mathrm{m} < 1\,\mathrm{light\text{-}second}$, local damping needs only neighbors a few wavelengths away, not global consensus. Keep only the genuine mathematical link (`obend` interval and Taylor-model orbital/flowpipe enclosures for Find #7).
- **3g. Breadth over depth**: Focus parallel passes deeply on hard primary builds rather than shipping 15,000 lines of unread breadth.

## 4. Specific Wave 1 Reliability Fixes Required (6a–6f)

- **6a**: `hypernode_storage.py` integrated a 16-body, 4-level subtree for 4,000 bottom-pair orbits (~23 yr), not the 128-body 7-level tree claimed in `README.md` and `HORSESHIT.md`.
- **6b**: `"vanishing_secular_octupole": True` was a literal constant, not a computed diagnostic.
- **6c**: `hypernode_catalogue.csv` Architecture 1 had an exponential-spacing bug placing shell 15 at $2.84\times 10^{10}\,\mathrm{AU}$ (~450,000 ly) with mutual Hill $K = 2.5\text{–}3.8 < K_{\rm crit} \approx 3.8$, contradicting its docstring.
- **6d**: Distinguish Ostriker velocity damping $t_v$, harmonic amplitude e-folding $2 t_v$ ($9.8\text{–}64\,\mathrm{yr}$), and $100\times$ amplitude damping ($45\text{–}295\,\mathrm{yr}$).
- **6e**: Settle Huston & Wright (2022) $1\,M_\odot, f = 0.50$ directly with MESA rather than relying on a constant-$T_{\rm eff}$ $\sqrt{2}$ bound alone.
- **6f**: Never commit unread agent scripts or advertise unverified outputs.

## 5. Recommended Wave 2 Directions

1. **The Sun as a plant (§5a)**: Measure MESA Bode plots ($L_{\rm ext}$ and $\dot M$ perturbations across $10^2\text{–}10^9\,\mathrm{yr}$) and the KH non-minimum-phase zero on the $4.57\,\mathrm{Gyr}$ solar model.
2. **Fusion-funded sub-$\tau_{\rm KH}$ fast starlifting in MESA (§5b)**: Strip $1\,M_\odot$ on $10^5\text{–}10^7\,\mathrm{yr}$ timescales with back-heating to map where `adjust_mass`, the convective envelope, and the core break.
3. **Stellify Jupiter in MESA (§5c)**: Central black-hole sink/source hooks on a real $1\,M_{\rm J}$ MESA model following Bellinger et al. (2023), seeded by Ostriker settling, producing real artificial-sun light curves and lifetimes.
4. **Community-code builds for DWIZ (`pynucastro` BH-mass scaling), Hypernode (`REBOUND` `WHFast` + flybys + red-dwarf husbandry §5d), elastic Rogue Ring (`scipy.special`), and FE Shellworld (`scikit-fem`)**.
