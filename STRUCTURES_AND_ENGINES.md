# Structures and stellar engines

## The Rogue Ring above and below its fluid equilibrium spin

The thin-ring solution describes a homogeneous fluid in circular equilibrium. Its leading rotation term is $\Omega_{\rm eq}^2=\pi G\rho(a/b)^2[\log(8b/a)-5/4]$. It makes Bear's ring turn once in 17.60 years. Keeping the same ring circular at 70.6 years requires a mean compressive stress $\rho b^2(\Omega_{\rm eq}^2-\Omega^2)=1.12$ TPa. That load matters to the lowest global modes even when the material can resist local beading. [Horatschek & Petroff, Eqs. 15, 17, 46 and Table A1](https://arxiv.org/abs/0802.0078) · [Bear's ring](https://www.orionsarm.com/forum/showthread.php?tid=5038)

### Out-of-plane buckling

A material point with small vertical displacement $w\propto\exp(in\theta)$ feels the vertical gravity of the displaced line and a geometric stiffness from the equilibrium hoop force. For a circular, inextensible, slender Kirchhoff rod with bending energy $EI\int\kappa^2 ds/2$, linear mass density $\Lambda=\rho\pi a^2$ and $n a/b\ll1$, combining the two terms before removing the cross-section cutoff gives

$$
\omega_z^2=n^2\Omega^2+
\frac{G\Lambda}{b^2}\int_0^{2\pi}
\frac{1-\cos(n\theta)-n^2(1-\cos\theta)}
{[2\sin(\theta/2)]^3}\,d\theta+
\frac{EI}{\Lambda b^4} n^2(n^2-1).
$$

The subtracted term comes from the inward radial acceleration that sets the mean hoop stress. Its logarithmic divergence cancels the one in the vertical force. For $n=0$ the rigid translation has zero frequency. For $n=1$ the inertially fixed tilt appears at $\Omega$ in material coordinates. For $n=2$ the integral is exactly $-4$. At 70.6 years that mode grows in **10.88 years**, and $n=3$ grows in **4.00 years**. At the equilibrium spin both vertical modes oscillate. These are leading slender-ring results. An assumed $E=1$ TPa contributes only $1.54\times10^{-26}\ {\rm s^{-2}}$ to $n=2$, compared with the net $-8.49\times10^{-18}\ {\rm s^{-2}}$ at the slow spin. [Vertical calculation](structures/ring_vertical.py) · [Computed modes](structures/ring_vertical.json)

## What a distant observer could measure

Daidarabotchi's quoted size and power give a redshifted thermodynamic excess of **8.61 mK**, equivalent to just **5.33 nJy** over its unresolved disk in a 20%-wide 100 GHz band. Its optical shadow depends on illumination behind the shell. For Argus, a one-metre fringe at M31 requires a **1.27-light-year** projected baseline at 500 nm. On the full 1,000-light-year aperture the open-loop centre-to-edge focus tolerance at M31 is **2.59 m in target range**. Recording both optical polarizations across 450–550 nm would consume **$3.06\times10^{25}$ bytes per year** across 8,000 stations. [Band contrasts, geometry, photon and correlation budgets](structures/optics.md)
