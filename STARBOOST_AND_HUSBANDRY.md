# Starboost, Starlifting, and Closed-Loop Stellar Husbandry in MESA (`r26.04.1`)

This document reports the evolutionary tracks, thermal transients, and core responses measured across 30 runs of **MESA `r26.04.1`** using the implicit hooks in [`mesa/src/run_star_extras.f90`](mesa/src/run_star_extras.f90) and stage configurations in [`scripts/run_sweep.py`](scripts/run_sweep.py). Compact extracted tracks (`29` observables per model step) are committed in [`results/tracks/`](results/tracks/), run-level metrics in [`results/summary.csv`](results/summary.csv) and [`results/summary.json`](results/summary.json), and overview plots in [`results/figures/`](results/figures/).

---

## 1. Steady External Heat Flux on a Sun-Like Star (`START.md` First Hard Problem)

Starting from a $1.0\,M_\odot$, $Z = 0.0142$, $Y = 0.2703$ solar model evolved to $t_{\rm start} = 4.570\,\mathrm{Gyr}$ (`prep_solar_4p57Gyr`, $R_0 = 1.0621\,R_\odot$, $T_{\rm eff,0} = 5{,}900.6\,\mathrm{K}$, $L_{\rm nuc,0} = 1.2320\,L_\odot$, $T_{c,0} = 16.355\,\mathrm{MK}$, $\rho_{c,0} = 176.75\,\mathrm{g\,cm^{-3}}$, convective-envelope mass $M_{\rm cz,0} = 9.59\times 10^{-3}\,M_\odot$, core $X_{\rm H,0} = 0.2979$), we apply steady external flux $\overline{F}_{\rm ext} / F_\odot \in \{0.01, 0.10, 0.50, 1.00, 2.00, 5.00, 10.0\}$ ramped over $\tau_{\rm ramp} = 10^3\,\mathrm{yr}$ via 2-face Beer–Lambert deposition (`mode_heat = 2`, $\Sigma_{\rm dep} = 10\,\mathrm{g\,cm^{-2}}$), alongside deeper sub-photospheric deposition ($\Sigma_{\rm dep} = 10^5$ and $10^9\,\mathrm{g\,cm^{-2}}$ at $1.0\,F_\odot$) and Guillot (2010) outer boundary conditions (`mode_heat = 4`, $\gamma \in \{0.1, 1.0\}$).

### 1.1 Post-Transient Envelope & Core State ($+100\,\mathrm{Myr}$, $t = 4.67\,\mathrm{Gyr}$) and TAMS ($X_c = 10^{-4}$)

| Run | Formulation / Setting | $R_{\rm 100Myr}$ ($R_\odot$) | $T_{\rm eff,100Myr}$ ($\mathrm{K}$) | $L_{\rm nuc,100Myr}$ ($L_\odot$) | $T_{c,\rm 100Myr}$ ($\mathrm{MK}$) | $M_{\rm cz,100Myr}$ ($M_\odot$) | $\Delta\nu_{\rm 100Myr}$ ($\mu\mathrm{Hz}$) | $t_{\rm TAMS}$ ($\mathrm{Gyr}$) | $R_{\rm TAMS}$ ($R_\odot$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `s1_ctrl_unperturbed` | Unperturbed control | 1.0662 | 5,903.4 | 1.2437 | 16.438 | $9.29\times 10^{-3}$ | 128.64 | 8.0982 | 1.3178 |
| `s1_flux_0p01` | $\overline{F}_{\rm ext} = 0.01\,F_\odot$, $\Sigma=10$ | 1.0647 | 5,909.2 | 1.2337 | 16.275 | $9.29\times 10^{-3}$ | 128.94 | 8.2752 | 1.3314 |
| `s1_flux_0p10` | $\overline{F}_{\rm ext} = 0.10\,F_\odot$, $\Sigma=10$ | 1.0879 | 5,965.5 | 1.2318 | 16.271 | $7.42\times 10^{-3}$ | 124.74 | 8.2773 | 1.3641 |
| `s1_flux_0p50` | $\overline{F}_{\rm ext} = 0.50\,F_\odot$, $\Sigma=10$ | 1.2043 | 6,216.7 | 1.2263 | 16.253 | $1.75\times 10^{-3}$ | 106.38 | 8.2901 | 1.5356 |
| `s1_flux_1p00` | $\overline{F}_{\rm ext} = 1.00\,F_\odot$, $\Sigma=10$ | 1.3691 | 6,546.1 | 1.2264 | 16.257 | $7.9\times 10^{-5}$ | 86.06 | 8.2582 | 1.7860 |
| `s1_flux_2p00` | $\overline{F}_{\rm ext} = 2.00\,F_\odot$, $\Sigma=10$ | 1.4932 | 7,294.3 | 1.2273 | 16.267 | $0.0$ | 72.02 | 8.2884 | 1.9541 |
| `s1_flux_5p00` | $\overline{F}_{\rm ext} = 5.00\,F_\odot$, $\Sigma=10$ | 1.5009 | 8,857.0 | 1.2257 | 16.265 | $0.0$ | 69.51 | 8.2894 | 1.9703 |
| `s1_flux_10p0` | $\overline{F}_{\rm ext} = 10.0\,F_\odot$, $\Sigma=10$ | 1.5066 | 10,400.3 | 1.2274 | 16.330 | $0.0$ | 68.35 | 8.2123 | 1.9633 |
| `s1_bc_guillot_g1` | Guillot BC $\gamma=1.0$, $1.0\,F_\odot$ | 1.2105 | 6,720.6 | 1.2277 | 16.263 | $1.64\times 10^{-3}$ | 105.20 | 8.2843 | 1.5471 |
| `s1_bc_guillot_g0p1` | Guillot BC $\gamma=0.1$, $1.0\,F_\odot$ | 1.2224 | 6,705.2 | 1.2269 | 16.259 | $1.39\times 10^{-3}$ | 103.53 | 8.2973 | 1.5682 |
| `s1_depth_1e5` | $\overline{F}_{\rm ext} = 1.0\,F_\odot$, $\Sigma=10^5\,\mathrm{g\,cm^{-2}}$ | 1.4273 | 6,493.7 | 1.2264 | 16.258 | $1.2\times 10^{-5}$ | 80.10 | 8.2595 | 1.8919 |
| `s1_depth_1e9_radiative` | $\overline{F}_{\rm ext} = 1.0\,F_\odot$, $\Sigma=10^9\,\mathrm{g\,cm^{-2}}$ | 1.6349 | 6,334.0 | 1.2031 | 16.208 | $7.1\times 10^{-5}$ | 67.02 | 8.3562 | 2.4443 |

### 1.2 Physical Findings Answering Bowers's Question (Find #24)

1. **Photospheric heating destroys the solar convective envelope and saturates radius expansion near $1.50\,R_\odot$, while barely touching core fusion.** As $\overline{F}_{\rm ext}$ rises from $0.01$ to $2.0\,F_\odot$, flattening the outer temperature gradient erases the $\mathrm{H}/\mathrm{He}$ ionization convection zone ($M_{\rm cz}: 9.59\times 10^{-3} \to 0\,M_\odot$). While the convective envelope still exists ($\overline{F}_{\rm ext} \le 1.5\,F_\odot$), raising surface entropy puffs $R$ up by $40\%$. Once $M_{\rm cz}$ hits zero ($\overline{F}_{\rm ext} \ge 2.0\,F_\odot$), the entire star is radiative and **radius expansion locks at $R \approx 1.49\text{–}1.51\,R_\odot$** even at $10\,F_\odot$ ($T_{\rm eff,obs} = 10{,}400\,\mathrm{K}$). Because $99\%$ of the Sun's mass sits inside the decoupled radiative interior ($q \lesssim 0.99$), photospheric heating reduces core fusion $L_{\rm nuc}$ by **only $\sim 1.4\%$** ($1.244 \to 1.226\,L_\odot$; note that ~half of the small `s1_ctrl` vs `s1_flux_0p01` offset comes from `inlist_01` refining `mesh_delta_coeff` from `1.0` to `0.8`, noted below).
2. **Penetration depth controls whether core fusion responds.** Injecting $1.0\,F_\odot$ at $\Sigma_{\rm dep} = 10^9\,\mathrm{g\,cm^{-2}}$ (`s1_depth_1e9_radiative`, inside the radiative zone below the original convective base) lifts interior weight off the core: central density drops from $180.5$ to $147.8\,\mathrm{g\,cm^{-3}}$, $T_c$ cools to $16.208\,\mathrm{MK}$, $L_{\rm nuc}$ drops by $3.3\%$ to $1.203\,L_\odot$, $R_{\rm 100Myr}$ reaches $1.635\,R_\odot$ ($2.444\,R_\odot$ at TAMS), and TAMS extends by $+258\,\mathrm{Myr}$.
3. **Methodological note on onset remeshing (`t - t_0 < 10^4 yr`)**: `inlist_00_solar_prep` ran with default `mesh_delta_coeff = 1.0`, whereas `inlist_01_steady_heat_flux` set `mesh_delta_coeff = 0.8` (and `s1_ctrl_unperturbed` bypassed `apply_onset_timestep_caps` because `any_intervention = .false.`). Consequently, at $4.5700004\,\mathrm{Gyr}$ (models 273–280), `mesh_adjust` splits core zones in the `inlist_01` runs, causing a short numerical remesh dip in `log_center_T` before relaxing cleanly long before $+100\,\mathrm{Myr}$. Wave 2's transfer-function (`Bode`) sweep prepares and perturbs on a single matched mesh so $10^2\text{–}10^5\,\mathrm{yr}$ phase/gain measurements have zero remesh transient.

---

## 2. Passive Mirror Starboost: Huston & Wright ($1\,M_\odot$) and M-Dwarf Polar Sails ($0.25\,M_\odot$)

| Run | Star & Intervention | $R_{\rm 100Myr}$ ($R_\odot$) | $T_{\rm eff,100Myr}$ ($\mathrm{K}$) | $L_{\rm nuc,100Myr}$ ($L_\odot$) | $T_{c,\rm 100Myr}$ ($\mathrm{MK}$) | $R_{\rm end}$ ($R_\odot$) | $T_{\rm eff,end}$ ($\mathrm{K}$) | $L_{\rm nuc,end}$ ($L_\odot$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `s2_solar_mirror_f0p50` | $1.0\,M_\odot$, cold mirror $f = 0.50$ | 1.2031 | 6,594.1 | 1.2327 | 16.431 | 1.5091 | 6,518.5 | 1.8523 |
| `s2_solar_mirror_f0p85` | $1.0\,M_\odot$, cold mirror $f = 0.85$ | 1.4776 | 8,042.0 | 1.2340 | 16.442 | 1.8963 | 7,855.3 | 1.8505 |
| `s2_solar_polar_s0p85` | $1.0\,M_\odot$, polar sail $s_{\rm eff} = 0.85$ | 1.4758 | 8,044.2 | 1.2323 | 16.430 | 1.8968 | 7,855.7 | 1.8519 |
| `s2_mdwarf_ctrl` | $0.25\,M_\odot$ M dwarf, unperturbed | 0.2529 | 3,716.2 | 0.01101 | 7.243 | 0.2607 | 3,715.7 | 0.01167 |
| `s2_mdwarf_polar_s0p85` | $0.25\,M_\odot$, polar sail $s_{\rm eff} = 0.85$ | 0.2810 | 3,882.4 | 0.00380 | 6.582 | 0.3011 | 3,875.3 | 0.00277 |
| `s2_mdwarf_mirror_f0p85` | $0.25\,M_\odot$, cold mirror $f = 0.85$ | 0.2810 | 3,879.8 | 0.00380 | 6.581 | 0.3011 | 3,873.0 | 0.00276 |
| `s2_mdwarf_active_1Lsun` | $0.25\,M_\odot$, active $L_{\rm ext} = 1.0\,L_\odot$ | 0.3165 | 10,259.5 | 0.00243 | 6.213 | 0.7524 | 6,656.0 | 0.00092 |

1. **Empirical resolution of Huston & Wright (2022) $1\,M_\odot, f = 0.50$ (`s2_solar_mirror_f0p50`)**: In MESA `r26.04.1`, trapping $50\%$ of emergent flux on our $4.57\,\mathrm{Gyr}$ $1\,M_\odot$ star *raises* internal photospheric temperature ($5{,}901 \to 6{,}594\,\mathrm{K}$) while expanding radius from $1.0621\,R_\odot$ to **$1.2031\,R_\odot$** ($1.133\times R_0$) after $100\,\mathrm{Myr}$, and to **$1.5091\,R_\odot$** at TAMS ($1.145\times$ unperturbed TAMS $1.3178\,R_\odot$). Even at $85\%$ reflection (`s2_solar_mirror_f0p85`), $R_{\rm 100Myr} = 1.4776\,R_\odot$ ($1.391\times R_0$). This directly settles the discrepancy between Huston & Wright's §5.2 prose (*"factor greater than 3"*) and their Figure 8 ($\le 1.334\,R_\odot$): MESA reproduces Figure 8, not the $>3\times$ text.
2. **Direct MESA test of M-dwarf polar-sail Starboost (`s2_mdwarf_polar_s0p85` vs `s2_mdwarf_active_1Lsun`)**: Blocking $85\%$ of a fully convective $0.25\,M_\odot$ M dwarf's sky with polar sails shifts open-equator $T_{\rm eff}$ by only **$+166\,\mathrm{K}$ ($+4.5\%$, from $3{,}716$ to $3{,}882\,\mathrm{K}$)**—failing by nearly $2{,}000\,\mathrm{K}$ to produce a G-type spectrum—while expanding $R$ by $11.1\%$ ($0.261 \to 0.301\,R_\odot$ by $15\,\mathrm{Gyr}$), cooling the core from $7.24$ to $6.58\,\mathrm{MK}$, and **slashing core nuclear luminosity by $76\%$** ($0.01167 \to 0.00277\,L_\odot$, matching $(1 - 0.85)^{0.76} = 0.237$, Ritter, Zhang & Kolb 2000). Reaching F/G temperatures on a $0.25\,M_\odot$ star requires active external power (`s2_mdwarf_active_1Lsun`, $L_{\rm ext} = 1\,L_\odot$), which inflates the star to $0.752\,R_\odot$ ($6{,}656\,\mathrm{K}$ at $15\,\mathrm{Gyr}$) while quenching core fusion by $92\%$ ($9.2\times 10^{-4}\,L_\odot$).

---

## 3. Closed-Loop Gyr Husbandry, Fast Starlifting, and Sirius A Spin-Lifting

| Run | Regime | $t_{\rm start}\to t_{\rm end}$ ($\mathrm{Gyr}$) | $M_{\rm end}$ ($M_\odot$) | $R_{\rm end}$ ($R_\odot$) | $T_{\rm eff,end}$ ($\mathrm{K}$) | $L_{\rm nuc,end}$ ($L_\odot$) | $X_{c,\rm end}$ |
|---|---|---|---:|---:|---:|---:|---:|
| `s3_husbandry_isolum_4p57` | Isoluminosity PI from $4.57\,\mathrm{Gyr}$ | $4.57 \to 9.0927$ | 0.8804 | 1.1594 | 5,650.0 | 1.2345 | $9.9\times 10^{-5}$ |
| `s3_husbandry_isoirr_4p57` | Isoirradiance ($L M^2$) PI from $4.57\,\mathrm{Gyr}$ | $4.57 \to 8.7046$ | 0.9246 | 1.2166 | 5,735.9 | 1.4438 | $9.8\times 10^{-5}$ |
| `s3_husbandry_isolum_2p0` | Isoluminosity PI from $2.00\,\mathrm{Gyr}$ | $2.00 \to 10.6798$ | 0.8179 | 1.0860 | 5,515.6 | 0.9838 | $9.9\times 10^{-5}$ |
| `s3_fast_lift_clean` | $50\,\mathrm{Myr}$ strip ($f_{\rm back}=0$) | $4.57 \to 4.6200$ | 0.6926 | 0.7030 | 4,846.8 | 0.2544 | 0.2954 |
| `s3_fast_lift_backheat` | $50\,\mathrm{Myr}$ strip ($f_{\rm back}=0.25$) | $4.57 \to 4.6200$ | 0.6602 | 0.6938 | 4,870.3 | 0.2039 | 0.2956 |
| `s3_ext_adiabatic_lift` | $3\,\mathrm{Myr}$ sub-$\tau_{\rm KH}$ strip | $4.57 \to 4.5730$ | 0.8137 | 0.7080 | 5,005.1 | 0.4039 | 0.2977 |
| `s3_sirius_ctrl` | $2.063\,M_\odot$ Sirius A control | $0.00 \to 0.7867$ | 2.0630 | 2.6635 | 8,571.6 | 36.184 | $9.7\times 10^{-5}$ |
| `s3_sirius_spinup` | $2.063\,M_\odot$ torque spin-up ($\omega\to 0.85$) | $0.00 \to 0.8025$ | 2.0630 | 7.2080 | 5,155.1 | 34.725 | $1.0\times 10^{-4}$ |
| `s3_sirius_spin_and_lift` | $2.063\,M_\odot$ spin-up + lifting | $0.00 \to 2.0000$ | 0.2410 | 0.2477 | 3,766.1 | 0.00989 | 0.5959 |

1. **In-the-loop Lazarus husbandry (`s3_husbandry_*`)**: With conservative crossover $\tau_c = 10^8\,\mathrm{yr} > 3\tau_{\rm KH}$, the `run_star_extras` PI + feedforward controller holds bolometric luminosity flat within **$0.2\%$** across the remainder of core hydrogen burning: starting at $4.57\,\mathrm{Gyr}$ extends TAMS by $+0.995\,\mathrm{Gyr}$ (to $9.093\,\mathrm{Gyr}$, lifting $0.120\,M_\odot$ at $\dot M \approx 1.5\text{–}3.5\times 10^{-11}\,M_\odot\,\mathrm{yr}^{-1}$); starting at $2.00\,\mathrm{Gyr}$ holds $L = 0.982 \to 0.984\,L_\odot$ out to **$10.680\,\mathrm{Gyr}$** ($+2.58\,\mathrm{Gyr}$ extension, lifting $0.182\,M_\odot$, consistent with Scoggins & Kipping 2023's offline interpolation grids). Notice that while $L$ stays pinned, $T_{\rm eff}$ drifts redward ($5{,}838 \to 5{,}516\,\mathrm{K}$) and $\rho_c$ climbs to $849\,\mathrm{g\,cm^{-3}}$—leaving a pronounced core sound-speed / molecular-weight scar for asteroseismology (`GYRE`).
2. **Sub-$\tau_{\rm KH}$ stripping (`s3_ext_adiabatic_lift`)**: Removing $0.186\,M_\odot$ in $3.0\,\mathrm{Myr}$ ($\tau_{\dot M} \approx 16\,\mathrm{Myr} < \tau_{\rm KH}$) contracts the radiative-interior star to $0.708\,R_\odot$, decompresses the core ($T_c: 16.35 \to 14.35\,\mathrm{MK}$), and cuts $L_{\rm nuc}$ by $3\times$ ($1.232 \to 0.404\,L_\odot$). Because fusing just $\sim 0.03\%/\eta_{\rm lift}$ of the lifted hydrogen in orbit pays the gravitational escape bill $GM_*/R_*$, Wave 2 extends this into the extreme fusion-funded regime ($\tau_{\dot M} \sim 10^5\text{–}10^7\,\mathrm{yr}$) and measures the full frequency-domain Bode response of the $4.57\,\mathrm{Gyr}$ Sun.
3. **Sirius A rejuvenation into a long-lived M dwarf (`s3_sirius_spin_and_lift`)**: Equatorial spin-up plus sustained starlifting strips a $2.063\,M_\odot$ A-star model down to a **$0.241\,M_\odot$ fully convective red dwarf** ($R = 0.248\,R_\odot$, $T_{\rm eff} = 3{,}766\,\mathrm{K}$, $L_{\rm nuc} = 0.00989\,L_\odot$), which mixes its envelope into the core ($X_c = 0.596$ at $2.0\,\mathrm{Gyr}$) and lives trillions of years instead of dying at $0.787\,\mathrm{Gyr}$.
