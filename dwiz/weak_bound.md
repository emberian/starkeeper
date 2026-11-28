# A continuous ceiling on one-pass pp and pep burning

For a pure-hydrogen inflow, pressure support limits how much reaction exposure can be accumulated during one viscous pass. The argument below never chooses a thermal branch, cooling mechanism or radial temperature profile. It applies to the circular Kerr stress and drift prescription in [the radial model](structure_notes.md), with unscreened JINA rates and fixed $Y_p=Y_e=1$. It bounds the pp and pep **initiation events per incoming baryon**, integrated over every part of the pass at $0.01\le T_9\le10$. Direct proton-to-neutron electron capture, burning on seeds, changes of composition and externally imposed storage have different rates or clocks.

Across every $10^{15}\le M/{\rm kg}\le10^{32}$, $10^{-3}\le\dot m\le100$ and $10^{-3}\le\alpha\le0.3$, the ceilings from any finite feed radius down to the stated extraction radius are

| Spin | Extraction boundary | pp events per input baryon | pep events per input baryon |
|---|---|---:|---:|
| Every $-1<a<1$ | $10 r_g$ | $<6.086\times10^{-9}$ | $<2.489\times10^{-6}$ |
| $-0.8$ | its ISCO | $<7.163\times10^{-11}$ | $<1.834\times10^{-8}$ |
| $0$ | its ISCO | $<1.944\times10^{-10}$ | $<5.751\times10^{-8}$ |
| $+0.8$ | its ISCO | $<2.374\times10^{-9}$ | $<1.009\times10^{-6}$ |
| $+0.9$ | its ISCO | $<6.642\times10^{-9}$ | $<3.403\times10^{-6}$ |

These conservative ceilings rule out appreciable initiation by the pp and pep channels alone on these segments even between the sampled masses, rates and viscosities. The ordinary grid's actual largest combined count from $100 r_g$ to $10 r_g$ is $1.98\times10^{-14}$. Most of the allowance in the proof comes from permitting any thermal state consistent with the pressure floors. A pure-hydrogen hyperaccretor can bypass them by direct electron capture on free protons. [Continuous enclosures](weak_bound.csv) · [Measured grid](structure_grid.csv)

## Eliminate the inflow time

Write $r_g=GM/c^2$, $x=R/r_g$, let $f$ denote the dimensionless Page–Thorne heating kernel, and let $s=S r_g/c$ and $w=\omega_z r_g/c$ denote the circular shear and vertical frequency. Eliminating thickness from the stress and continuity equations gives two exact identities in the model,

$$
\rho t_{\rm vis} =
\frac{\dot m c^4}{\kappa_{\rm H}\eta\alpha^2}
\frac{G_x}{c_s^5},
\qquad
\rho c_s^3 =
\frac{\dot m c^3}{\kappa_{\rm H}\eta\alpha r_g} J_x,
\qquad
G_x=\frac{x^2 f^2w^3}{s^4},\quad J_x=\frac{f w^2}{s^2}.
$$

Here $t_{\rm vis}=d\tau/|d\ln x|$, $\eta=0.1$, $\kappa_{\rm H}=\sigma_T/m_u$ and $c_s^2=P/\rho$. The rate per baryon is $\rho\lambda_{pp}/2$ or $\rho^2\lambda_{pep}/2$ in the molar convention of REACLIB. Both contain the identical-proton symmetry factor. The ideal ion pressure alone gives $c_s^2\ge A=kT/m_u$. Thus pp is bounded by the geometric integral, times the maximum of $\lambda_{pp}/A^{5/2}$, times $\dot m c^4/(2\kappa_{\rm H}\eta\alpha^2)$. This already holds independently of the hole mass.

## Bound the extra density in pep

Let $z=p_F/(m_ec)$ and $\rho=\rho_z z^3$ where $\rho_z=m_u(m_ec/\hbar)^3/(3\pi^2)$. Filling the lowest electron momentum states at zero temperature minimizes their pressure at fixed charge density. Its Fermi integral obeys

$$
\frac{P_{e,0}}{\rho}=
\frac{m_ec^2}{m_u z^3}\int_0^z\frac{u^4\,du}{\sqrt{1+u^2}}
\ge \frac{m_e c^2}{5m_u}\frac{z^2}{\sqrt{1+z^2}} .
$$

Define the deliberately weaker $D=m_e c^2/(10\sqrt 2 m_u)$. Then $c_s^2\ge A+D\min(z^2,z)$. This leaves a factor of two of slack in the cold-Fermi inequality. The code separately checks the slack against the log-bilinear HELM pressure actually used, taking the minimum tabulated corner pressure over the full relevant temperature range in each density strip and comparing with the maximum cold-pressure floor in that strip. The smallest ratio exceeds 1.8317. The analytic argument assumes a physical ideal electron–positron gas. Clamping an EOS above its maximum tabulated density would invalidate that extrapolation.

* For $z\le1$, maximize $\rho_z z^3/(A+Dz^2)^{5/2}$ over all positive $z$. It peaks at $z^2=3A/(2D)$, with value $\rho_z(3/2)^{3/2}/[(5/2)^{5/2}D^{3/2}A]$. The additional ceiling $\rho_z/A^{5/2}$ follows from $z\le1$.
* For $z\ge1$, the second transport identity supplies $\rho_z D^{3/2}z^{9/2}\le\rho c_s^3\le \dot m_{\max} c^3\sup J_x/(\kappa_{\rm H}\eta\alpha_{\min}r_{g,\min})$. Call the resulting upper limit $z_{\max}$, enlarged to at least one. Now $z^3/(A+Dz)^{5/2}$ increases with $z$, so substitution of $z_{\max}$ bounds the extra density factor even at relativistic degeneracy.

Multiplying these bounds by $\lambda_{pep}(T)$, then maximizing over the whole temperature interval, handles any correlation of temperature, density and residence time without assuming how the flow cools. All prefactors use $\dot m=100$, $\alpha=0.001$ and, where necessary, $M=10^{15}$ kg. They are upper bounds for every interior point of the requested parameter ranges.

## Continuous enclosures

Let $B=1-3/x+2a/x^{3/2}$, $V=1-4a/x^{3/2}+3a^2/x^2$ and $\delta=1-2/x+a^2/x^2$. The zero-stress integral $I=\int_{x_{\rm ISCO}}^x (dL/du)du/u^t$ satisfies $0\le I\le L(x)-L_{\rm ISCO}$. On the stable circular branch angular momentum increases outward, and $(u^t)^2-1=(3/x+a^2/x^3)/B\ge0$. Substitution into $G_x,J_x$ gives

$$
G_x=\frac{4 I^2 V^{3/2}\sqrt B}{9 x^{7/2}\delta^4},
\qquad
J_x=\frac{2 I V}{3 x^{7/2}\delta^2}.
$$

The calculation encloses the geometric integral in 768 closed logarithmic radius intervals. For fixed spin it uses the Kerr ISCO and its angular momentum, also enclosed. For every spin $-1<a<1$ at $x\ge10$ it uses the looser bound $I\le L(x)$ and evaluates the spin as one interval. Above $x=1000$, $L<1.01\sqrt x$, $B<1$, $V<1.001$ and $\delta\ge0.998$, whence $G_x<0.5 x^{-5/2}$ and $J_x<0.7 x^{-3}$. The table includes the integral of this tail out to infinite feed radius.

On each of 1,024 closed logarithmic temperature intervals, the seven-coefficient exponential sets loaded from the installed **pynucastro 3.2.0** ReacLibLibrary are evaluated with directed interval arithmetic. A single upper bound per interval covers every temperature between its endpoints, including extrema between samples. The geometric and nuclear bounds use 35-decimal-digit mpmath intervals. The final conversion to a binary64 upper endpoint rounds outwards. The proof concerns the exact published rate parametrizations under the disc assumptions. The fitted pep density dependence is extrapolated if the electron distribution becomes strongly degenerate. Dense-plasma screening, nonthermal particles and continued burning in an extracted outflow would change the physical problem. [JINA REACLIB](https://reaclib.jinaweb.org/) · [pynucastro rate representation](https://pynucastro.github.io/pynucastro/pynucastro.rates.reaclib_rate.html)

Run `python weak_bound.py` alongside the radial model's HELM table to regenerate [the continuous bounds](weak_bound.csv). The `inf` rows allow any finite feeding radius. An `ISCO` row bounds all stable radii for its fixed spin. All tabulated upper limits can include temperature segments the actual flow never visits. Their purpose is to establish a ceiling between and beyond the sampled grid points.
