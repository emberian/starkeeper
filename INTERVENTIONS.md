# Stellar-Engineering Interventions as MESA Boundary Conditions and Source Terms

This document formulates each starboost and starlifting intervention from `START.md` and `sources/47-claude-orions-arm.md` (Find #24) as an explicit outer boundary condition or volumetric/shellular source term accepted by **MESA** (`r26.04.1`), starting from the simplest case — a steady external heat flux on a $1\,M_\odot$ star — and extending to passive reflection, depth-targeted beam heating, mass extraction, equatorial magnetic spin-up, and closed-loop Gyr husbandry controllers.

For every intervention we specify:
1. The physical equations and conservation laws (mass, momentum, energy, angular momentum, and external power budget).
2. The exact MESA `r26.04.1` Fortran hook, procedure pointer, `star_info` arrays, and `auto_diff` Jacobian partials.
3. Computational costs (timestep constraints across dynamical, superadiabatic, convective-envelope Kelvin–Helmholtz, whole-star Kelvin–Helmholtz, and nuclear timescales).
4. Physical and numerical failure modes.

---

## 0. MESA `r26.04.1` Discretization and State Layout

MESA solves the 1D Lagrangian equations of stellar structure and evolution on an adaptive mesh of `nz = s% nz` spherical (or shellular equipotential) mass shells indexed $k = 1, \dots, \mathrm{nz}$ from the **outer surface ($k = 1$, $m_1 = M_*$, $q_1 = 1$)** to the **center ($k = \mathrm{nz}$)**.

| Quantity | MESA `star_info` field | Type & Units | Location |
|---|---|---|---|
| Cell mass / relative mass | `s% dm(k)`, `s% dq(k)` | `real(dp)` ($\mathrm{g}$, dimensionless) | Cell center $k$ |
| Enclosed mass / mass fraction | `s% m(k)`, `s% q(k)` | `real(dp)` ($\mathrm{g}$, $m_k / M_*$) | Outer face of cell $k$ |
| Hydrodynamic state vector | `s% xh(1:nvar_hydro, k)` | `real(dp)`: $(\ln\rho_k, \ln T_k, \ln r_k, L_k, [v_k, \dots])$ | $\rho, T$ cell-centered; $r, L, v$ at outer face |
| Chemical mass fractions | `s% xa(1:species, k)` | `real(dp)` ($\sum_i X_{i,k} = 1$) | Cell center $k$ |
| Specific energy source | `s% extra_heat(k)` | `type(auto_diff_real_star_order1)` ($\mathrm{erg\,g^{-1}\,s^{-1}}$) | Cell center $k$ |
| Built-in irradiation source | `s% irradiation_heat(k)` | `real(dp)` ($\mathrm{erg\,g^{-1}\,s^{-1}}$, **no AD partials**) | Cell center $k$ |
| Specific angular momentum / spin | `s% j_rot(k)`, `s% omega(k)` | `real(dp)` ($\mathrm{cm^2\,s^{-1}}$, $\mathrm{rad\,s^{-1}}$) | Outer face of cell $k$ |
| Specific external torque | `s% extra_jdot(k)` | `real(dp)` ($\mathrm{cm^2\,s^{-2}} = \mathrm{erg\,g^{-1}}$) | Outer face of cell $k$ |
| Implicit torque Jacobian | `s% d_extra_jdot_domega_00(k)` | `real(dp)` ($\mathrm{cm^2\,s^{-1}}$) | Outer face of cell $k$ |
| Total mass-change rate | `s% mstar_dot` | `real(dp)` ($\mathrm{g\,s^{-1}}$; $< 0$ for lifting) | Global scalar |
| Surface BC targets | `s% P_surf`, `s% T_surf` | `real(dp)` ($\mathrm{dyn\,cm^{-2}}$, $\mathrm{K}$) | Outer face of cell $1$ |
| Restart-persistent controller state | `s% xtra(1:num_xtra)` | `real(dp)` (saved in binary photos) | Global array |
| Inlist user parameters | `s% x_ctrl(1:num_x_ctrls)` | `real(dp)` (`&controls` namelist) | Global array |

### Energy equation inside the Newton–Raphson solver

In `star/private/hydro_energy.f90` (`get1_energy_eqn` and `setup_sources_and_others`), MESA assembles the per-cell energy residual in `eps_grav` form as:
$$\mathcal{R}_{E,k} = -\frac{L_k - L_{k+1}}{\mathrm{dm}_k} + \epsilon_{{\rm nuc},k} - \epsilon_{\nu,k} + \epsilon_{{\rm grav},k} + \epsilon_{{\rm extra},k} + \epsilon_{{\rm irr},k} + \epsilon_{\dot{M},k} + \epsilon_{{\rm other},k} = 0,$$
where `extra_heat_ad = s% extra_heat(k)` carries full first-order automatic-differentiation (`auto_diff_real_star_order1`) partial derivatives with respect to the 3-cell stencil $(k-1, k, k+1)$ variables `(lnd, lnT, lnR, L, ...)`, whereas `s% irradiation_heat(k)` and `s% eps_mdot(k)` are added to `sources_ad%val` with **zero Jacobian partials**.

Furthermore, `star/private/evolve.f90` calls `s% other_energy` **once per timestep before the Newton solve**, whereas `star/private/hydro_eqns.f90` (line 142) calls `s% other_energy_implicit` **inside every Newton–Raphson iteration**. Any intervention whose injected power depends on evolving surface variables ($R_1$, $L_1$, $T_{\rm eff}$) must use `use_other_energy_implicit = .true.` with exact `auto_diff` partials to maintain quadratic Newton convergence and avoid explicit timestep oscillations.

---

## 1. Steady External Heat Flux on a Sun-like Star (`START.md` First Problem)

### 1.1 Physical scales of the $1\,M_\odot$ target

A present-day Sun-like star ($M_* = 1\,M_\odot = 1.9884\times 10^{33}\,\mathrm{g}$, $R_0 = 1\,R_\odot = 6.957\times 10^{10}\,\mathrm{cm}$, $L_0 = 1\,L_\odot = 3.828\times 10^{33}\,\mathrm{erg\,s^{-1}}$, $T_{\rm eff,0} = 5772\,\mathrm{K}$, unperturbed surface flux $F_\odot = \frac{L_\odot}{4\pi R_\odot^2} = 6.294\times 10^{10}\,\mathrm{erg\,cm^{-2}\,s^{-1}}$) has four distinct radial zones and four separated timescales that govern its response to an external heat flux $\overline{F}_{\rm ext}$ (sphere-averaged $\mathrm{erg\,cm^{-2}\,s^{-1}}$; dimensionless flux ratio $\xi \equiv \overline{F}_{\rm ext}/F_0$):

1. **Photosphere ($\tau \approx 2/3$, $P_{\rm ph} \approx g/\kappa_{\rm ph} \sim 10^5\,\mathrm{dyn\,cm^{-2}}$, column depth $\Sigma_{\rm ph} = P_{\rm ph}/g \approx 3.6\,\mathrm{g\,cm^{-2}}$, mass $\Delta M_{\rm ph} \sim 10^{-10}\,M_\odot$)**: relaxes on the radiative thermal time $\tau_{\rm th,ph} \sim \frac{c_P T_{\rm ph} \Sigma_{\rm ph}}{F_\odot} \sim 10\,\mathrm{s}$.
2. **Superadiabatic boundary layer ($P_{\rm ph} < P < P_B$, $T_0 < T < T_B \approx 1.2\times 10^4\,\mathrm{K}$, $\Delta M_{\rm sa} \sim 10^{-10}\text{–}10^{-9}\,M_\odot$)**: acts as the **entropy valve** (Ritter, Zhang & Kolb 2000, §5.1). Raising surface temperature $T_{\rm surf}$ flattens $\nabla = d\ln T/d\ln P$ across this radiative bottleneck, throttling outward interior heat loss $F_{\rm int} = \sigma T_{\rm surf}^4 - \overline{F}_{\rm ext}$.
3. **Adiabatic convective envelope ($0.98 \lesssim m/M_* \le 1$, $M_{\rm cz} \approx 0.02\,M_\odot$, base temperature $T_{\rm bcz} \approx 2.1\times 10^6\,\mathrm{K}$, column depth $\Sigma_{\rm bcz} \approx 6.5\times 10^8\,\mathrm{g\,cm^{-2}}$)**: relaxes on the **convective-envelope Kelvin–Helmholtz timescale**
   $$\tau_{\rm KH,cz} \approx \frac{G M_* M_{\rm cz}}{R_0 L_0} \approx 6\times 10^5\,\mathrm{yr}.$$
   Blocked interior luminosity ($L_{\rm int} < L_{\rm nuc}$) is stored as mechanical expansion work ($\epsilon_{\rm grav} < 0$) across the convective zone, inflating $R_*$ and lifting the convective boundary outward toward a fully radiative structure as $T_{\rm bath} = (\overline{F}_{\rm ext}/\sigma)^{1/4} \to T_B \approx 10^4\,\mathrm{K}$.
4. **Radiative interior and burning core ($0 \le m/M_* \lesssim 0.98$)**: relaxes on the **whole-star Kelvin–Helmholtz timescale** $\tau_{\rm KH} = \frac{G M_*^2}{R_0 L_0} \approx 3.1\times 10^7\,\mathrm{yr}$ and evolves chemically on the **nuclear timescale** $\tau_{\rm nuc} \approx 9\times 10^9\,\mathrm{yr}$. Because radiative heat transport follows $L_{\rm rad} \propto -r^4 T^3 \kappa^{-1} dT/dm$, heat injected at the surface *cannot* diffuse inward against a positive temperature gradient $dT/dr < 0$; the core feels surface heating only indirectly via hydrostatic pressure unloading at the base of the expanding envelope.

### 1.2 Formulation A — Modified Outer Boundary Condition (`atm_irradiated` and `other_surface_PT`)

When external radiation of mean absorbed flux $\overline{F}_{\rm ext} \equiv \sigma T_{\rm eq}^4$ has opacity $\kappa_{\rm v}$ in the incoming beam band and Rosseland/Planck thermal opacity $\kappa_{\rm th}$ in the outgoing infrared/optical band ($\gamma \equiv \kappa_{\rm v}/\kappa_{\rm th}$), angle-averaged two-stream radiative equilibrium in a plane-parallel hydrostatic atmosphere ($\tau = \kappa_{\rm th} P / g$) yields the Guillot (2010, Eq. 49) / Guillot & Havel (2011, Eq. 6) temperature profile implemented in `atm/private/atm_irradiated.f90`:
$$T^4(\tau) = \frac{3}{4} T_{\rm int}^4 \left(\tau + \frac{2}{3}\right) + \frac{3}{4} T_{\rm eq}^4 \left[\frac{2}{3} + \frac{2}{3\gamma}\left\{1 + \left(\frac{\gamma\tau}{2} - 1\right)e^{-\gamma\tau}\right\} + \frac{2\gamma}{3}\left(1 - \frac{\tau^2}{2}\right) E_2(\gamma\tau)\right],$$
where $\sigma T_{\rm int}^4 \equiv \frac{L_1}{4\pi R_1^2}$ is the **net** interior flux entering the bottom of the atmosphere and $E_2(x) = \int_1^\infty t^{-2} e^{-xt}\,dt$.

#### Native MESA control mapping (`&controls`)
```fortran
atm_option = 'irradiated_grey'
atm_irradiated_opacity = 'iterated'
atm_irradiated_T_eq = 5772d0          ! (F_ext / sigma)^(1/4) [K]
atm_irradiated_kap_v_div_kap_th = 1d0 ! gamma = kap_v / kap_th
atm_irradiated_P_surf = 3d5           ! [dyn cm^-2], base of atmosphere
```

#### Two traps in native `irradiated_grey` (verified in `atm_irradiated.f90`) and the `other_surface_PT` fix

1. **Definition of `s% L(1)` and `s% Teff`**: Because the incoming flux $\sigma T_{\rm eq}^4$ is absorbed and re-emitted *above* $k=1$, energy conservation across the atmosphere gives emergent bolometric flux $F_{\rm out}(\tau=0) = \sigma T_{\rm int}^4 + \sigma T_{\rm eq}^4$, while the net interior luminosity remains $L_1 = 4\pi R_1^2 \sigma T_{\rm int}^4$. In `atm_irradiated.f90` (lines 197–200), MESA leaves `s% Teff = T_int`, **not** the observable bolometric effective temperature
   $$T_{\rm eff,obs} = \left(T_{\rm int}^4 + T_{\rm eq}^4\right)^{1/4} = \left(\frac{L_1}{4\pi R_1^2 \sigma} + \frac{\overline{F}_{\rm ext}}{\sigma}\right)^{1/4}.$$
   Any HR-diagram or photometric observable computed from `irradiated_grey` must reconstruct $L_{\rm bol,obs} = L_1 + 4\pi R_1^2 \overline{F}_{\rm ext}$ and $T_{\rm eff,obs}$.
2. **Fixed-$P_{\rm surf}$ optical-depth drift during bloating**: `irradiated_grey` requires fixing `atm_irradiated_P_surf`. Under strong irradiation ($T_{\rm eq} \gtrsim 8000\,\mathrm{K}$), $\mathrm{H}^-$ opacity rises by orders of magnitude while $g = G M_*/R_1^2$ drops; a fixed $P_{\rm surf}$ shifts $\tau_{\rm base} = P_{\rm surf}\kappa/g$ from $\sim 2$ to $> 10^3$ (or $< 0.1$ at high $g$), causing `eval_irradiated` opacity iteration (`max_iters = 50`) to fail.
3. **Optical-depth-anchored `other_surface_PT` boundary condition**: By setting `use_other_surface_PT = .true.` and evaluating the irradiated $T(\tau)$ relation at fixed optical depth $\tau_{\rm surf} = 2/3$ with iterated hydrostatic pressure $P_{\rm surf} = \frac{\tau_{\rm surf} g}{\kappa(\rho, T_{\rm surf})}\left(1 + P_{\rm extra}\right)$, we retain exact analytic partial derivatives:
   $$T_{\rm surf}^4 = T_{\rm int}^4 + \mathcal{C}(\gamma)\,T_{\rm eq}^4, \qquad \mathcal{C}(\gamma) = \frac{3}{4}\left[\frac{2}{3} + f_1\!\left(\frac{2\gamma}{3}, \frac{2}{3}\right) + f_2\!\left(\frac{2\gamma}{3}, \frac{2}{3}\right)\right],$$
   $$\frac{\partial \ln T_{\rm surf}}{\partial L_1} = \frac{T_{\rm int}^4}{4 L_1 T_{\rm surf}^4}, \qquad \frac{\partial \ln T_{\rm surf}}{\partial \ln R_1} = \begin{cases} -\dfrac{T_{\rm int}^4}{2 T_{\rm surf}^4} & (\text{fixed flux } \overline{F}_{\rm ext} = \sigma T_{\rm eq}^4), \\[8pt] -\dfrac{1}{2} & (\text{fixed external power } L_{\rm ext} = 4\pi R_1^2 \sigma T_{\rm eq}^4), \end{cases}$$
   $$\ln P_{\rm surf} = \ln\!\left(\frac{2 G M_1}{3 R_1^2 \kappa_1}\right), \qquad \frac{\partial \ln P_{\rm surf}}{\partial \ln R_1} = -2, \quad \frac{\partial \ln P_{\rm surf}}{\partial \ln M_1} = 1, \quad \frac{\partial \ln P_{\rm surf}}{\partial \ln \kappa_1} = -1, \quad \frac{\partial \ln P_{\rm surf}}{\partial L_1} = 0.$$
   Notice that for $\gamma = 1$, $\mathcal{C}(1) \approx 0.93$, and in the deep-penetration limit $\gamma \to 0$ (beam absorbed near/below the photosphere), $T_{\rm surf}^4 \to T_{\rm int}^4 + T_{\rm eq}^4$ ($\mathcal{C} \to 1$).

### 1.3 Formulation B — Native Column-Depth Volumetric Injection (`irradiation_flux`) and Its Failure Modes

MESA provides two `&controls` scalars (`star/private/star_utils.f90`, lines 1849–1866):
```fortran
irradiation_flux = 2.5176d11          ! = 4 * F_ext [erg cm^-2 s^-1]
column_depth_for_irradiation = 100d0  ! Sigma_irr [g cm^-2]
```
`eval_irradiation_heat(s, k)` computes $\Delta q_{\rm irr} = \frac{4\pi R_1^2 \Sigma_{\rm irr}}{M_*}$ and sets $\epsilon_{{\rm irr},k} = \frac{0.25\,\texttt{irradiation\_flux}}{\Sigma_{\rm irr}}$ for cells with $1 - q_k < \Delta q_{\rm irr}$ (with linear interpolation across the straddling cell).

- **Factor-of-4 convention**: Because `0.25d0` averages a unidirectional beam over a sphere ($\pi R^2 / 4\pi R^2$), a sphere-averaged flux $\overline{F}_{\rm ext}$ **must** be passed as `irradiation_flux = 4 * F_ext`.
- **Failure modes**:
  1. `eval_irradiation_heat` returns `real(dp)` with $\partial \epsilon_{\rm irr}/\partial \ln R_1 = 0$. When $\overline{F}_{\rm ext} \gtrsim F_\odot$, envelope expansion changes $4\pi R_1^2 \overline{F}_{\rm ext}$ significantly within a single Kelvin–Helmholtz step; the missing Jacobian term stalls Newton convergence beyond `iter > 15`, triggering repeated `retry` and `dt` collapse.
  2. The piecewise-linear cutoff at $1 - q_k = \Delta q_{\rm irr}$ has a discontinuous derivative with respect to cell boundaries during `mesh_adjust`.

### 1.4 Formulation C — Implicit Beer–Lambert Source Term (`other_energy_implicit` with `auto_diff`)

To treat arbitrary external fluxes ($\xi \in [10^{-3}, 10^2]$) and arbitrary deposition depths — from chromospheric/photospheric absorption ($\Sigma_{\rm dep} \sim 1\text{–}10\,\mathrm{g\,cm^{-2}}$) down to deep resonant/relativistic particle or opacity-window heating in the convective zone ($\Sigma_{\rm dep} \sim 10^5\,\mathrm{g\,cm^{-2}}$) or radiative tachocline ($\Sigma_{\rm dep} \sim 10^9\,\mathrm{g\,cm^{-2}}$) — we implement `other_energy_implicit` using MESA's `auto_diff_real_star_order1`.

Let $m_1^{\rm ext} = 0$, $m_{k+1}^{\rm ext} = \sum_{j=1}^k \mathrm{dm}_j$ be the accumulated exterior mass above cell interface $k$ (evaluated without catastrophic cancellation), defining interface column depths $y_1^{\rm top} = 0$, $y_k^{\rm top} = \frac{m_k^{\rm ext}}{4\pi r_k^2}$ ($k > 1$), and $y_k^{\rm bot} = y_{k+1}^{\rm top} = \frac{m_{k+1}^{\rm ext}}{4\pi r_{k+1}^2}$ across shells $k = 1, \dots, \mathrm{nz}$ (using $R_{\rm center}$ at $k = \mathrm{nz}$), with characteristic attenuation column $\Sigma_{\rm dep} > 0$ (truncated at $y_{\max} = 25\,\Sigma_{\rm dep}$, normalized by $N = 1 - \exp(-\min(y_{\max}, y_{\rm center})/\Sigma_{\rm dep})$). Because $y_{k+1}^{\rm top} \equiv y_k^{\rm bot}$ identically at every interface and depends only on local interface radius $r_k$ (and $r_{k+1}$), the telescoping cell weights $w_k = N^{-1}(e^{-a_k} - e^{-b_k})$ ($a_k = y_k^{\rm top}/\Sigma_{\rm dep}$, $b_k = \min(25, y_k^{\rm bot}/\Sigma_{\rm dep})$) sum to unity to machine precision and live **100% on MESA's 3-cell hydrodynamic stencil**:
$$\epsilon_{{\rm ext},k} = \frac{P_{\rm in}\,w_k}{\mathrm{dm}_k}, \qquad \frac{\partial w_k}{\partial \ln r_k} = +2 N^{-1} a_k e^{-a_k} \;(\texttt{i\_lnR\_00}), \qquad \frac{\partial w_k}{\partial \ln r_{k+1}} = -2 N^{-1} b_k e^{-b_k} \;(\texttt{i\_lnR\_p1}),$$
where:
- **Mode C1 (Fixed external power $P_{\rm in} = L_{\rm ext}$, e.g. laser/reactor array of constant wattage)**: $L_{\rm ext}$ is independent of $R_1$; `s% L(1)` equals $L_{\rm int} + L_{\rm ext}$ and `s% Teff` **directly equals the true bolometric $T_{\rm eff,obs}$** because all heat is injected interior to $k=1$.
- **Mode C2 (Fixed external flux $\overline{F}_{\rm ext} = \sigma T_{\rm bath}^4$, e.g. radiation bath or constant-intensity beam)**:
  $$P_{\rm in}(R_1) = 4\pi R_1^2 \overline{F}_{\rm ext}.$$
  In addition to the exact 2-face radial derivatives `i_lnR_00` and `i_lnR_p1` on every active shell $k$, we populate $\partial P_{\rm in}/\partial\ln R_1 = 2 P_{\rm in}$ in `i_lnR_00` at $k=1$ and `i_lnR_m1` at $k=2$ directly inside `other_energy_implicit`, and enforce onset/ramp timestep caps in both `extras_start_step` (before step 1 after `load_saved_model`) and `extras_finish_step`.

---

## 2. Passive Mirror Starboost (Polar Sails vs. Mirrored Dyson Shell)

### 2.1 Isotropic / Cold-Mirrored Shell Feedback ($0 \le f < 1$)

A cold specularly reflecting swarm covering solid-angle fraction $f = 1 - t$ returns fraction $f$ of the star's actual emergent luminosity $L_1$ back to the star: $L_{\rm ext} = f L_1$. In cell $k = 1$, the exact instantaneous reflection source is:
$$\epsilon_{{\rm mirror},1} = \frac{f\,\max(0, L_1)}{\mathrm{dm}_1}, \qquad \frac{\partial \epsilon_{{\rm mirror},1}}{\partial L_1} = \frac{f}{\mathrm{dm}_1} \;\;(\texttt{d1Array(i\_L\_00)}),$$
which enforces $(1 - f) L_1 = L_2 + D_1$ (where $D_1$ collects first-cell gravothermal and nuclear terms) **even during rapid Kelvin–Helmholtz transients**, with $L_{\rm escaped} = (1 - f) L_1$ and zero outward mirror waste IR for a lossless reflector.
- **Comparison with Huston & Wright (2022, §§2.3–2.4 & §7)**: Huston & Wright injected $\frac{f}{1-f}(2 L_2^{(n)} - L_2^{(n-1)})$ explicitly in `other_energy`, requiring onset ramping above $f = 0.25$ and omitting the extrapolator for their $f = 0.50$ low-mass models. Evaluating $f L_1 / \mathrm{dm}_1$ implicitly inside `other_energy_implicit` with exact on-diagonal `i_L_00` Jacobian coupling allows clean, un-extrapolated convergence up to $f = 0.85\text{–}0.95$.

### 2.2 Anisotropic Polar-Reflector Starboost (`Starbooster` / Henson Geometry)

In Keith Henson's and Todd Drashner's geometry, polar mirrors block net outward heat loss over solid-angle fraction $s_{\rm eff} \in [0, 1)$, leaving an open equatorial belt of area $4\pi R_1^2 (1 - s_{\rm eff})$ facing orbiting planets. Following Ritter, Zhang & Kolb (2000, Eqs. 9 & 52), horizontal isentropy on isobars in the adiabatic convection zone makes the interior 1D-symmetric while modifying the outer Stefan–Boltzmann boundary condition in `other_surface_PT`:
$$L_1 = 4\pi R_1^2 (1 - s_{\rm eff})\,\sigma T_{\rm surf,open}^4 \implies \ln T_{\rm surf,open} = \frac{1}{4}\ln\!\left(\frac{L_1}{4\pi \sigma R_1^2 (1 - s_{\rm eff})}\right),$$
with exact partials $\frac{\partial \ln T_{\rm surf}}{\partial L_1} = \frac{1}{4 L_1}$ and $\frac{\partial \ln T_{\rm surf}}{\partial \ln R_1} = -\frac{1}{2}$ (plus gradual ramp $s_{\rm eff}(t) = s_{\max}(1 - e^{-(t-t_0)/\tau_{\rm ramp}})$ over $\tau_{\rm ramp} \sim 10^3\,\mathrm{yr}$ to resolve the initial superadiabatic transient).

- **Failure mode (physical, not numerical)**: On fully convective M dwarfs ($M \lesssim 0.35\,M_\odot$), the $\mathrm{H}^-$ Hayashi boundary locks $T_{\rm surf,open}$ to within $< 1\%$ while $L_{\rm nuc}$ drops as $(1 - s_{\rm eff})^{0.75}$ (see `sources/VERIFICATION.md` §2.2). On radiative-core G dwarfs ($1\,M_\odot$), $L_{\rm nuc}$ stays nearly constant while $R_1$ expands and the convective zone retreats; thus polar mirrors *do* raise equatorial $T_{\rm surf,open}$ on a $1\,M_\odot$ or $2\,M_\odot$ star, at the cost of reducing total open-angle flux if $R_1$ inflates strongly.

---

## 3. Starlifting (Mass Extraction and Energetic Coupling)

### 3.1 Power-budgeted mass extraction (`other_wind` / `other_adjust_mdot`)

Removing stellar envelope plasma at rate $|\dot{M}_{\rm lift}| = -\dot{M}_* > 0$ from radius $R_1$ to orbital or asymptotic storage radius $a$ requires minimum mechanical power
$$P_{\rm lift} = \frac{|\dot{M}_{\rm lift}|}{\eta_{\rm lift}}\,\Delta\phi_{\rm eff}, \qquad \Delta\phi_{\rm eff} = G M_* \left(\frac{1}{R_1} - \frac{1}{a}\right) - \frac{1}{2} f_{\rm rot} v_{\rm eq}^2,$$
where $\eta_{\rm lift} \in (0, 1]$ is end-to-end lifting efficiency and $f_{\rm rot} \in [0, 1]$ is the fraction of equatorial rotational kinetic energy recovered (for equatorial launch into a circular orbit of radius $a = R_{\rm eq}$, $\Delta\phi_{\rm eff} = \frac{G M_*}{2 R_{\rm eq}}(1 - \omega^2)$; see §4.2 for the mandatory torque replenishment term).

If the lifting infrastructure harvests fraction $\alpha_{\rm harv} \in (0, 1]$ of the star's bolometric output $L_{\rm bol,out}$, the **energy-limited starlifting rate** is:
$$|\dot{M}_{\rm lift}| = \min\!\left(|\dot{M}_{\rm cmd}|,\; \frac{\eta_{\rm lift}\,\alpha_{\rm harv}\,L_{\rm bol,out}}{\Delta\phi_{\rm eff}}\right).$$
For a present-day $1\,M_\odot$ star ($\Delta\phi_{\rm eff} = G M_\odot / R_\odot = 1.9076\times 10^{15}\,\mathrm{erg\,g^{-1}}$):
$$|\dot{M}_{\max}| = 3.185\times 10^{-8}\,\eta_{\rm lift}\,\alpha_{\rm harv}\left(\frac{L_*}{L_\odot}\right)\left(\frac{R_*}{R_\odot}\right)\left(\frac{M_\odot}{M_*}\right)\,M_\odot\,\mathrm{yr}^{-1}.$$
Notice the fundamental Kelvin–Helmholtz identity for escape from $R_*$ to infinity:
$$\tau_{\dot{M},\min} \equiv \frac{M_*}{|\dot{M}_{\max}|} = \frac{G M_*^2 / R_*}{\eta_{\rm lift}\,\alpha_{\rm harv}\,L_*} = \frac{\tau_{\rm KH}}{\eta_{\rm lift}\,\alpha_{\rm harv}}.$$
At $\eta_{\rm lift}\alpha_{\rm harv} = 0.10$, $|\dot{M}_{\max}| = 3.185\times 10^{-9}\,M_\odot\,\mathrm{yr}^{-1}$ ($\tau_{\dot{M}} = 314\,\mathrm{Myr}$); at $\eta_{\rm lift}\alpha_{\rm harv} = 1$, $\tau_{\dot{M},\min} = \tau_{\rm KH} = 31.4\,\mathrm{Myr}$. **Crucially, however, this $\tau_{\rm KH}$ ceiling applies only when lifting is powered exclusively by harvesting the star's ambient luminosity ($\eta_{\rm lift}\alpha_{\rm harv} \le 1$).** Because the lifted plasma is itself nuclear fuel—solar escape costs $G M_\odot / R_\odot \approx 1.91\times 10^{11}\,\mathrm{J\,kg}^{-1}$, whereas fusing $^1\mathrm{H} \to {^4\mathrm{He}}$ yields $0.007\,c^2 \approx 6.3\times 10^{14}\,\mathrm{J\,kg}^{-1}$—**fusing just $\sim 3.0\times 10^{-4}/\eta_{\rm lift}$ ($0.03\%/\eta_{\rm lift}$) of the lifted hydrogen in orbital fusion reactors self-funds escape lifting at arbitrary rates** (equivalently setting $\alpha_{\rm harv} \gg 1$ in `x_ctrl(5)` without needing an external star or black hole). Once orbital fusion pays the gravitational bill, the true physical bottlenecks become orbital reactor power throughput, electromagnetic/beam coupling efficiency and parasitic back-heating ($f_{\rm back}$), and how the star's envelope and core respond hydrodynamically and thermally to mass loss on sub-$\tau_{\rm KH}$ timescales ($10^5\text{–}10^7\,\mathrm{yr}$).

### 3.2 Parasitic thermal back-heating during laser/magnetic starlifting

In chromospheric boil-off or laser-assisted lifting (Mulvey & Bowers 2001/2009; Matloff 2017), a fraction $f_{\rm back} \in [0, 1)$ of the lifting beam power $P_{\rm lift}$ is absorbed below the sonic point and heats the photosphere/upper envelope:
$$L_{\rm ext,back} = f_{\rm back}\,P_{\rm lift} = \frac{f_{\rm back}}{\eta_{\rm lift}}\,|\dot{M}_{\rm lift}|\,\Delta\phi_{\rm eff}.$$
In MESA, `other_wind` (or `other_adjust_mdot`) sets `s% mstar_dot = -Mdot_lift` while `other_energy_implicit` simultaneously injects $L_{\rm ext,back}$ with column depth $\Sigma_{\rm dep}$. Meanwhile, MESA's built-in `adjust_mass` module automatically remaps the composition profile $X_i(q)$ onto the stripped mass $M_* - |\dot{M}_{\rm lift}|\Delta t$ and evaluates the mass-adjustment gravothermal work `s% eps_mdot(k)` throughout the envelope.

### 3.3 Concrete numerical costs and failure modes of starlifting in MESA

1. **Advective mass-stripping Courant limit in `adjust_mass`**: MESA's Lagrangian mass-relabeling algorithm (`star/private/adjust_mass.f90`) splits the star into a homologous inner region ($q \le q_{\rm match}$) and an Eulerian-advected outer region ($q > q_{\rm match}$). If $|\dot{M}|\Delta t$ exceeds the mass of the outer non-homologous region ($\sim 10^{-3}\,M_*$), `adjust_mass` fails to bracket conservation of species or generates huge `eps_mdot` spikes. **Required timestep cap**: enforce $\Delta t \le f_{\Delta M} \frac{M_*}{|\dot{M}_{\rm lift}|}$ with $f_{\Delta M} \le 10^{-3}$ (`delta_mdot_limit`, `max_years_for_timestep`, or `s% max_timestep` in `extras_check_model`).
2. **Adiabatic vs. Kelvin–Helmholtz response bifurcation**:
   - Slow lifting ($\tau_{\dot{M}} \equiv M_*/|\dot{M}| \gg \tau_{\rm KH} \approx 30\,\mathrm{Myr}$, e.g. Lazarus-star husbandry at $|\dot{M}| \sim 2\times 10^{-11}\,M_\odot\,\mathrm{yr}^{-1}$): the star stays in thermal equilibrium along the ZAMS/MS homology relation $L \propto M^{4.5}$, $R \propto M^{0.8}$, shrinking smoothly with step sizes $\Delta t \sim 5\text{–}20\,\mathrm{Myr}$ (~500 steps per $10\,\mathrm{Gyr}$, ~25 CPU-seconds).
   - Externally powered fast lifting ($\tau_{\dot{M}} \sim 1\text{–}7\,\mathrm{Myr} < \tau_{\rm KH}$, requiring $\alpha_{\rm harv} > 1$ external power): a radiative-interior star with positive adiabatic mass–radius exponent ($\zeta_S \equiv (\partial \ln R/\partial \ln M)_S > 0$) contracts adiabatically while a fully convective star ($\zeta_S \approx -1/3$) expands; in both cases $|\epsilon_{\rm grav}|$ rivals $L_{\rm nuc}$, decompressing and cooling the core on a Myr timescale and requiring $\Delta t \sim 10^3\,\mathrm{yr}$.
3. **Composition-discontinuity surfacing**: When stripping removes $> 0.02\,M_\odot$ from an evolved $1\,M_\odot$ star, first $\mathrm{^7Li}$-depleted plasma ($T > 2.5\times 10^6\,\mathrm{K}$) reaches the photosphere; when stripping removes $> 0.4\text{–}0.7\,M_\odot$, $\mathrm{^4He}$-enriched and CNO-processed core layers surface, jumping mean molecular weight $\mu$ and Rosseland opacity $\kappa$ at $k=1$. Standard `atm_table` tables (fixed solar $Y$) become inconsistent once surface $Y > 0.35$; `atm_option = 'T_tau'` with iterated OPAL/Ferguson opacities remains valid at arbitrary $(X, Y, Z)$.

---

## 4. Equatorial Magnetic Spin-Up and Rotationally Assisted Starlifting

### 4.1 Shellular rotation and implicit magnetic stator torque (`other_torque_implicit`)

With `rotation_flag = .true.`, MESA evolves shellular angular velocity $\Omega_k = \texttt{s\% omega(k)}$ and specific angular momentum $j_k = i_{{\rm rot},k} \Omega_k$ via `star/private/solve_omega_mix.f90`, applying centrifugal pressure/temperature corrections `fp_rot(k)` and `ft_rot(k)` to hydrostatic and radiative equilibrium, and tracking surface critical break-up speed:
$$\Omega_{\rm crit}^2 = (1 - \Gamma_{\rm Edd})\,\frac{G M_*}{R_{\rm eq}^3}, \qquad R_{\rm eq} \to \frac{3}{2} R_{\rm pol} \;\;\text{as}\;\; \omega \equiv \frac{\Omega_{\rm surf}}{\Omega_{\rm crit}} \to 1.$$

An orbital ring of magnetic accelerators couples to the outer envelope mass fraction $\Delta q_{\rm mag}$ ($1 - q_k \le \Delta q_{\rm mag}$), applying torque $\dot{J}_{\rm ext}$ clamped smoothly as $\Omega_k$ approaches target fraction $\omega_{\rm target} \in (0, 0.98)$ of $\Omega_{\rm crit}$:
$$\dot{j}_{{\rm ext},k} = \frac{\dot{J}_0}{\Delta M_{\rm mag}}\,W_{\rm mag}(q_k)\,\max\!\left(0,\, 1 - \frac{\Omega_k}{\omega_{\rm target}\Omega_{\rm crit}}\right), \qquad \Delta M_{\rm mag} = \sum_m \mathrm{dm}_{{\rm bar},m} W_{\rm mag}(q_m),$$
with exact implicit tridiagonal Jacobian diagonal entry in `other_torque_implicit`:
$$\texttt{s\% d\_extra\_jdot\_domega\_00(k)} = -\frac{\dot{J}_0}{\Delta M_{\rm mag}\,\omega_{\rm target}\Omega_{\rm crit}}\,W_{\rm mag}(q_k) \quad (\text{for } \Omega_k < \omega_{\rm target}\Omega_{\rm crit}).$$

### 4.2 Equatorial angular-momentum shedding (`other_j_for_adjust_J_lost`) and the No-Free-Lunch Theorem

When mass is lifted specifically from the equatorial belt ($\theta = \pi/2$) rather than isotropically over the sphere, each gram carries specific angular momentum $j_{\rm eq} = R_{\rm eq}^2 \Omega_{\rm surf}$ (vs. spherical shell average $\frac{2}{3} R^2 \Omega_{\rm surf}$). We enforce this in MESA via `use_other_j_for_adjust_J_lost = .true.`:
$$\texttt{j\_for\_mass\_loss} = f_{\rm eq}\,R_{\rm eq}^2\,\Omega_{\rm surf}, \qquad f_{\rm eq} \in \left[\frac{2}{3},\, 1\right] \quad (f_{\rm eq} = 1 \text{ for pure equatorial rim extraction}).$$

**Energy–Angular-Momentum Accounting**:
- Lifting mass $|\dot{M}|$ from the equator at $\omega = \Omega_{\rm surf}/\Omega_{\rm crit}$ into a low circular equatorial orbit ($v_{\rm orb} = \sqrt{G M_*/R_{\rm eq}}$) requires radial/azimuthal launch power at the equator of only $P_{\rm nozzle} = \frac{G M_* |\dot{M}|}{2 R_{\rm eq}}(1 - \omega^2) \to 0$ as $\omega \to 1$.
- **However**, shedding $j_{\rm eq} = R_{\rm eq}^2 \Omega_{\rm surf}$ drains stellar angular momentum at rate $\dot{J}_{\rm shed} = -|\dot{M}| R_{\rm eq}^2 \Omega_{\rm surf}$. Maintaining steady $\omega$ requires the magnetic stator ring to supply continuous torque $\dot{J}_{\rm ext} = |\dot{M}| R_{\rm eq}^2 \Omega_{\rm surf}$ at minimum shaft power
  $$P_{\rm torq,maint} = \Omega_{\rm surf}\dot{J}_{\rm ext} = \omega^2 \frac{G M_* |\dot{M}|}{R_{\rm eq}}.$$
- Consequently, **primordial rapid rotation** (a B/A star *born* near break-up, Find #24 `tid=5047`) provides a genuine free rotational energy credit $E_{\rm rot,0} = \frac{1}{2} I_* \Omega_0^2 \approx 0.03\text{–}0.04\,G M_*^2 / R_*$ (sufficient to lift $\sim 6\%\text{–}10\%$ of $M_*$ before spinning the star down), whereas **artificial spin-up** of a slow rotator (such as the Sun or Sirius A, whose observed $v \sin i \approx 16\,\mathrm{km\,s}^{-1}$ gives $\omega_0 \approx 0.04$) does **not** reduce total steady-state energy per gram lifted; instead, it trades radial levitation hardware for azimuthal induction hardware while triggering rotational shear/Eddington–Sweet mixing inside the star.

### 4.3 Failure modes of near-critical rotation in 1D shellular MESA

1. **Break-up singularity ($\omega \ge 1$)**: MESA's Endal–Sofia polynomial fit for $(f_P, f_T)$ and `v_div_v_crit` diverges or clamps hard at $\omega \to 1$, causing `hydro_rotation` to reject steps. Target $\omega_{\rm target}$ must be bounded at $\le 0.90\text{–}0.95$, or coupled to MESA's rotational wind boost (`mdot_omega_power = 0.43d0`) / custom centrifugal shedding $\dot{M}_{\rm eq} = \dot{M}_0 (1 - \omega/\omega_{\rm crit})^{-\beta}$ so mass loss self-regulates $\omega < 1$.
2. **Rotational mixing of core fuel ("accidental rejuvenation")**: Spinning up the envelope creates a steep shear layer $d\Omega/dr$ across the radiative zone (`D_SSI_factor`, `D_SH_factor`, `D_ES_factor`, Tayler–Spruit `am_nu_ST_factor`). In $1\,M_\odot$ and $2\,M_\odot$ stars, strong shear mixes fresh $\mathrm{^1H}$ inward to the core and $\mathrm{^4He}$/$\mathrm{^{14}N}$ outward while burning surface $\mathrm{^7Li}$ — dramatically altering main-sequence lifetime and spectroscopic abundances even before significant mass is lifted!

---

## 5. Closed-Loop Gyr Husbandry Controllers (`run_star_extras` State Machine)

To simulate a star **with an engineer in the loop over $10^9\text{–}10^{10}\,\mathrm{yr}$** in a single forward MESA run (replacing offline trial-and-interpolate scripts), we embed a discrete-time bounded PI + feedforward controller in `extras_finish_step` + `other_adjust_mdot` + `other_energy_implicit`, storing controller state in `s% xtra(1:16)` so runs are exact across photo restarts.

### 5.1 Control targets

At $t \ge t_{\rm start}$ (e.g. $t_{\rm start} = 4.57\,\mathrm{Gyr}$ for modern Sol, or $2.0\,\mathrm{Gyr}$ for comparison against Scoggins & Kipping 2023), the controller captures initial reference values $(L_{\rm ref}, M_{\rm ref}, R_{\rm ref}, T_{\rm eff,ref})$ into `s% xtra` and regulates a chosen invariant $y(t)$ to $y_{\rm ref}$:

1. **Isoluminosity husbandry** (lifted mass stored *inside* habitable orbit, or stationary Dyson habitat):
   $$y(t) = \ln\!\left(\frac{L_{\rm bol,out}(t)}{L_{\rm ref}}\right) \to 0.$$
2. **Isoirradiance husbandry** (lifted mass expelled *outside* habitable planet's orbit, conserving planetary angular momentum $M_*(t) a_{\rm p}(t) = \text{const} \implies F_{\rm p} \propto L_*(t) M_*(t)^2$):
   $$y(t) = \ln\!\left(\frac{L_{\rm bol,out}(t)\,M_*(t)^2}{L_{\rm ref}\,M_{\rm ref}^2}\right) \to 0.$$
3. **Thermostatted Starboost + Starlifting** (maintaining both habitable irradiance *and* colour temperature $T_{\rm eff,obs}$ or suppressing solar brightening via combined mass lifting and external reflection/heating within available swarm power $\alpha_{\rm harv} L_{\rm bol,out}$).

### 5.2 Control law, anti-windup, and plant bandwidth

Removing mass $\delta M < 0$ lowers equilibrium nuclear luminosity on the Kelvin–Helmholtz timescale ($\delta \ln L_{\rm eq} \approx \alpha_L \delta \ln M$ with $\alpha_L \approx 4.5$), while simultaneously injecting a gravothermal work term $\epsilon_{\rm grav}$ across the envelope and core on timescale $\tau_{\rm KH}$. Whether the $\dot{M} \to L_{\rm surf}$ transfer function possesses a right-half-plane (non-minimum-phase) zero—and at what crossover period $\tau_c < \tau_{\rm KH}$ fast proportional feedback triggers Kelvin–Helmholtz over-lifting oscillations—is a quantitative property of the solar plant that must be **measured** via sinusoidal/step Bode sweeps rather than assumed.

For the baseline billion-year husbandry tracks (`s3_husbandry_*`), we adopt a conservative crossover $\tau_c = 10^8\,\mathrm{yr} > 3\tau_{\rm KH}$ (while leaving `x_ctrl(14) = tau_c` free to sweep into $\tau_c \in [10^5, 10^7]\,\mathrm{yr}$ to test closed-loop instability directly):
1. **Zero-offset bolometric integral + core-damped proportional error**: Capture unforced $(L_{\rm bol,0}, L_{\rm nuc,0}, M_0)$ at $t_{\rm start}$ (`L_nuc = Lsun * s% power_nuc_burn`). Integrate the observable invariant error $e_b(t)$ while damping the proportional channel with core nuclear luminosity $e_p(t)$ (both zero at $t_{\rm start}$):
   $$e_b(t) = \ln\!\left(\frac{L_{\rm bol,out}(t)}{L_{\rm bol,0}}\right) + n_M \ln\!\left(\frac{M_*(t)}{M_0}\right), \qquad e_p(t) = \frac{1}{2} e_b(t) + \frac{1}{2}\left[\ln\!\left(\frac{L_{\rm nuc}(t)}{L_{\rm nuc,0}}\right) + n_M \ln\!\left(\frac{M_*(t)}{M_0}\right)\right].$$
2. **Bounded PI + nuclear-aging feedforward law with conditional anti-windup**:
   $$|\dot{M}_{\rm cmd}(t_n)| = \mathrm{clip}\!\left(\dot{M}_{\rm ff}(M_*) + K_P\,e_p(t_n) + K_I\,I_n,\; 0,\; |\dot{M}_{\max,E}|\right), \qquad I_n = \mathrm{clip}\!\left(I_{n-1} + e_b(t_n)\Delta t_n,\; -I_{\max},\; I_{\max}\right)$$
   (freezing $I_n$ when the actuator is saturated in the windup direction), with feedforward $\dot{M}_{\rm ff}(M_*) = \frac{M_*}{(\alpha_L + n_M)\,\tau_{\rm MS}(M_*)}$ ($\sim 2.2\times 10^{-11}\,M_\odot\,\mathrm{yr}^{-1}$ for $1\,M_\odot$), proportional gain $K_P = \frac{M_*}{(\alpha_L + n_M)\,\tau_c}$ ($\tau_c = 10^8\,\mathrm{yr} > 3\tau_{\rm KH}$), integral gain $K_I = \frac{K_P}{4\tau_c}$, and per-step slew limit $|\dot{M}_n - \dot{M}_{n-1}| \le 0.25\,\max(\dot{M}_{\rm ff}, |\dot{M}_{n-1}|) + 10^{-12}\,M_\odot\,\mathrm{yr}^{-1}$.

---

## 6. Summary Matrix of Interventions and MESA Hooks

| Intervention | Physical Control Knob | MESA Hook / Control | Key `star_info` Data Written | Dominant Failure Mode |
|---|---|---|---|---|
| **1A. Atmospheric Irradiation** | $T_{\rm eq} = (\overline{F}_{\rm ext}/\sigma)^{1/4}$, $\gamma = \kappa_{\rm v}/\kappa_{\rm th}$ | `other_surface_PT` (or `atm_option = 'irradiated_grey'`) | `lnT_surf`, `lnP_surf` + 8 analytic partials | `s% Teff` reports $T_{\rm int}$ unless bolometric flux added; fixed-$P_{\rm surf}$ optical-depth drift |
| **1B. Built-in Column Heating** | `4 * F_ext`, $\Sigma_{\rm irr}$ | `irradiation_flux`, `column_depth_for_irradiation` | `s% irradiation_heat(1:nz)` | Factor-of-4 planet convention; zero AD partials stall Newton solver for $\overline{F}_{\rm ext} \gtrsim F_\odot$ |
| **1C. Depth-Resolved Starboost** | $L_{\rm ext}$ or $\overline{F}_{\rm ext}$, $\Sigma_{\rm dep}$ | `use_other_energy_implicit = .true.` | `s% extra_heat(1:nz)` (`auto_diff_real_star_order1`) | Convective envelope vanishes above $T_{\rm bath} \approx 10^4\,\mathrm{K}$; requires $\tau_{\rm KH,cz}$-resolved ramp |
| **2A. Mirrored Shell Feedback** | Reflection fraction $f \in [0, 0.95]$ | `use_other_energy_implicit = .true.` | `s% extra_heat(k)` with `i_L_p1` AD partial | Quenches M-dwarf core fusion; explicit hooks oscillate for $f > 0.25$ |
| **2B. Polar-Sail Starbooster** | Blocked sky fraction $s_{\rm eff} \in [0, 0.95]$ | `use_other_surface_PT = .true.` | `lnT_surf` shifted by $-\frac{1}{4}\ln(1-s_{\rm eff})$ | Fails physically on convective M dwarfs ($t \approx -0.003$); expands $R_*$ on $1\,M_\odot$ |
| **3. Power-Limited Starlifting** | $|\dot{M}_{\rm cmd}|$, $\alpha_{\rm harv}$, $\eta_{\rm lift}$, $f_{\rm back}$ | `other_adjust_mdot` + `other_energy_implicit` | `s% mstar_dot`, `s% extra_heat(1:nz)` | `adjust_mass` failure if $|\dot{M}|\Delta t \gtrsim 10^{-3} M_*$; sub-stellar quenching near $0.075\,M_\odot$ |
| **4. Spin-Up & Equatorial Lift** | $\dot{J}_0$, $\omega_{\rm target}$, $f_{\rm eq}$ | `other_torque_implicit` + `other_j_for_adjust_J_lost` | `s% extra_jdot`, `s% d_extra_jdot_domega_00`, `j_for_mass_loss` | Break-up divergence if $\omega \to 1$; shear mixing dredges $\mathrm{^4He}$ and destroys $\mathrm{^7Li}$ |
| **5. Closed-Loop Husbandry** | $L_{\rm target}$ or $\mathcal{F}_{\rm target}$, $\tau_c$ | `extras_finish_step` + `other_adjust_mdot` | `s% xtra(1:16)`, `s% mstar_dot` | KH phase-lag oscillation if proportional feedback acts on uncompensated $L_{\rm surf}$ at $\tau_c < \tau_{\rm KH}$ |
