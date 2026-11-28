# starkeeper

Stellar evolution with an engineer in the loop: heat it, spin it, lift it, move it, take it apart.

Orion's Arm describes stars and substellar bodies as managed objects: starboost (heating a star from outside to change what it does), starlifting, stellification by dropped black hole, black-hole accretion forges, mirror-swarm stellar engines, self-gravitating rings, and the Matrioshka hypernode that disassembles the star first. `starkeeper` checks the underlying physics against primary literature and puts boundary conditions, implicit source terms, and feedback controllers directly into **MESA (`r26.04.1`)** and community astrophysics solvers to measure what a managed star does across thermal and nuclear timescales—and what it looks like from far away.

---

## Where things are

- [`START.md`](START.md) & [`TERMINAL.md`](TERMINAL.md): problem framing and session rules.
- [`sources/`](sources/) & [`sources/VERIFICATION.md`](sources/VERIFICATION.md): the nine Orion's Arm finds collected on 2026-11-27 in [nextember](https://github.com/emberian/nextember), paired with primary-source verification against peer-reviewed papers (Huston & Wright 2022; Scoggins & Kipping 2023; Guillot 2010; Ritter, Zhang & Kolb 2000; Tannock et al. 2021; Ostriker 1999; Bellinger et al. 2023; Walker & Wardle 2019; Horatschek & Petroff 2008) and complete archival forum threads.
- [`INTERVENTIONS.md`](INTERVENTIONS.md): mathematical specification of stellar interventions for MESA `r26.04.1`—surface vs. 2-face exterior-mass Beer–Lambert irradiation (`other_surface_PT`, Guillot 2010, `other_energy_implicit` on MESA's 3-cell stencil), split-hemisphere polar sails, enthalpy-consistent mass lifting (comparing luminosity-limited vs. orbital-fusion-funded sub-$\tau_{\rm KH}$ stripping), shellular torque injection (`other_torque_implicit`), and closed-loop Lazarus husbandry (`s% xtra`).
- [`STARBOOST_AND_HUSBANDRY.md`](STARBOOST_AND_HUSBANDRY.md) & [`results/`](results/): evolutionary tracks ([`results/tracks/`](results/tracks/)), summary metrics ([`results/summary.csv`](results/summary.csv)), and figures ([`results/figures/`](results/figures/)) from 30 MESA `r26.04.1` runs covering:
  - **Steady heat flux on a $4.57\,\mathrm{Gyr}$ $1\,M_\odot$ star** ($\overline{F}_{\rm ext}/F_\odot \in [0.01, 10.0]$, Guillot BCs, and deep $\Sigma_{\rm dep} = 10^5\text{–}10^9\,\mathrm{g\,cm^{-2}}$ injection): photospheric heating erases the solar convective envelope by $2.0\,F_\odot$, saturates post-transient radius bloat near $1.50\,R_\odot$, and perturbs core fusion $L_{\rm nuc}$ by $\lesssim 1.4\%$, whereas radiative-zone deposition ($\Sigma_{\rm dep} = 10^9\,\mathrm{g\,cm^{-2}}$) bloats $R$ to $1.635\,R_\odot$ ($2.444\,R_\odot$ at TAMS) and throttles $L_{\rm nuc}$.
  - **Passive mirror starboost (`1.0 M_sun` and `0.25 M_sun`)**: MESA rerun of Huston & Wright (2022) $1\,M_\odot, f = 0.50$ (`R = 1.203 R_sun` at $+100\,\mathrm{Myr}$, `1.509 R_sun` at TAMS, reproducing their Fig. 8 rather than their $>3\times$ prose); MESA polar-sail test on a $0.25\,M_\odot$ M dwarf (`s_eff = 0.85` shifts equatorial $T_{\rm eff}$ by only $+4.5\%$ to $3{,}882\,\mathrm{K}$ while slashing core fusion by $76\%$).
  - **Closed-loop Lazarus husbandry, fast lifting & Sirius A rejuvenation**: PI isoluminosity/isoirradiance regulation extending $1\,M_\odot$ main-sequence life to $9.09\text{–}10.68\,\mathrm{Gyr}$; $3\,\mathrm{Myr}$ sub-$\tau_{\rm KH}$ stripping; and spinning/lifting a $2.063\,M_\odot$ Sirius A model down into a long-lived $0.241\,M_\odot$ convective red dwarf.
- [`mesa/`](mesa/) & [`scripts/`](scripts/): compiled MESA `r26.04.1` hooks ([`mesa/src/run_star_extras.f90`](mesa/src/run_star_extras.f90)), stage inlists ([`mesa/inlists/`](mesa/inlists/)), sweep runner ([`scripts/run_sweep.py`](scripts/run_sweep.py)), and track/plot extractors ([`scripts/extract_tracks.py`](scripts/extract_tracks.py), [`scripts/plot_results.py`](scripts/plot_results.py)).
- [`stellification/ostriker_settling.py`](stellification/ostriker_settling.py): Mach-dependent gaseous dynamical-friction settling (Ostriker 1999, Eqs. 12–15) and BHL capture module accepting MESA radial profiles to seed central black-hole stellification runs.
- [`HORSESHIT.md`](HORSESHIT.md) & [`reviews/`](reviews/): unsparing audit of active model approximations and external reviews (`reviews/01-claude-wave1-review.md`).

---

## Active Wave 2 Directions

1. **The Sun as a Control Plant & `GYRE` Asteroseismology**: Measure MESA Bode amplitude/phase responses of $(L_{\rm surf}, R, T_{\rm eff}, T_c, \rho_c, L_{\rm nuc})$ to sinusoidal and step perturbations in $L_{\rm ext}$ and $\dot M$ across periods $10^2\text{–}10^9\,\mathrm{yr}$—putting an exact number on the Kelvin–Helmholtz non-minimum-phase zero and maximum husbandry controller bandwidth—and run `GYRE` (`\ell = 0, 1, 2, 3`) on kept vs. natural solar profiles at matched $(L, T_{\rm eff})$.
2. **Fusion-Funded Sub-$\tau_{\rm KH}$ Starlifting in MESA**: Strip a $1\,M_\odot$ star on $10^5\text{–}10^7\,\mathrm{yr}$ timescales powered by fusing $\sim 0.03\%/\eta$ of the lifted hydrogen in orbit, mapping where `adjust_mass`, the convective envelope, and the core break under back-heating.
3. **Stellifying Jupiter in MESA**: Evolve a $1\,M_{\rm J}$ MESA model with a central black-hole source/sink across radiative-Eddington, convective-maximum, and photon-trapped Bondi closures (following Bellinger et al. 2023) to obtain artificial-sun light curves and lifetimes.
4. **Community-Code Megastructure Physics (`pynucastro`, `REBOUND`, `scipy`, `scikit-fem`)**: Exact BH-mass scaling and nuclear yields in micro-discs (`pynucastro`); $10^{13}\,\mathrm{yr}$ `REBOUND` (`WHFast` + flybys + galactic tide) orbital vs. red-dwarf husbandry storage; coupled elastic-gravitational Rogue Ring dispersion (`scipy.special`) and local causal damping power budgets; and finite-element imperfection buckling of $1/r^2$ shellworlds across material space (`scikit-fem`).

---

## Relation to Sister Repositories

`starkeeper` is an astrophysics and continuum-mechanics repository and mostly stands apart from the distributed capability-OS repositories in [whatember](https://github.com/emberian/whatember). Where a genuine mathematical connection exists is continuous-time dynamical verification:

- **[obend](https://github.com/emberian/obend) & [spice-smt-bench](https://github.com/emberian/spice-smt-bench)**: Find #7 (*Matrioshka Hypernode*) asks for a certified-stable disassembled star, and closed-loop stellar husbandry asks for guaranteed stability margins on a non-minimum-phase gravothermal plant. `obend`'s interval and Taylor-model ODE flowpipe enclosures (`taylor-model@1`) and polynomial Lyapunov / Control-Barrier-Function checkers (`sos-lyapunov-cbf@1`) are direct tools for certifying secular/orbital tube bounds and closed-loop stellar controller invariants once the underlying physical plant models are measured.
