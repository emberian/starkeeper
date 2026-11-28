# Structures and stellar engines

The same self-gravity that supports a shell's surface or pulls a star after its swarm also couples their motions. These calculations follow the reaction forces through the structures, then test whether the resulting equilibria survive disturbances.

## The Rogue Ring above and below its fluid equilibrium spin

The thin-ring solution describes a homogeneous fluid in circular equilibrium. Its leading rotation term is $\Omega_{\rm eq}^2=\pi G\rho(a/b)^2[\log(8b/a)-5/4]$. It makes Bear's ring turn once in 17.60 years. Keeping the same ring circular at 70.6 years requires a mean compressive stress $\rho b^2(\Omega_{\rm eq}^2-\Omega^2)=1.12$ TPa. That load matters to the lowest global modes even when the material can resist local beading. [Horatschek & Petroff, Eqs. 15, 17, 46 and Table A1](https://arxiv.org/abs/0802.0078) · [Bear's ring](https://www.orionsarm.com/forum/showthread.php?tid=5038)

### What an elastic section can carry

For the 83,600-bead disturbance, the critical incremental shear modulus ranges from **23.39 GPa at $\nu=0.50$ to 59.70 GPa at $\nu=0.30$**. At $\nu=0.30$ a longer wave with $ka=0.025$ already requires **260.06 GPa**. The surface Bessel determinant is analytic in the incompressible case. At finite compressibility the hydrostatic background and the perturbed volume density couple the interior equations. A radial spectral determinant uses exact exterior Bessel matching and converges to the incompressible solution. The model specifies the incremental constitutive law in a configuration with 94.1 GPa central pressure. [Elastic derivation, dispersion and convergence](structures/ring_solid.md)

With a freely slipping fluid core and a resolved compressible sleeve, the minimum structural **mass** fractions for the target bead are 32.50% diamond, 48.45% SiC and 52.55% for the optimistic isotropic CNT material. Steel never stabilizes that bead at the prescribed mean density. On the slow-spinning hoop, the gravity-coupled **in-plane** oval mode grows in **7.45 years**, even with a full-section Young modulus of 1 TPa. [Sleeve assumptions and numerical roots](structures/ring_solid.json)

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

### A local control law for the fluid

At the equilibrium spin the fastest fluid bead e-folds in **74.1 minutes**. The controller measures circumferential strain, estimates its rate, and varies the pressure from two opposing ballast streams. Its stencil reaches 20,615 km along the ring. Light travel, ballast transit and the velocity servo enter the plant. At 1 kPa RMS weather pressure correlated over 600 s, fractional sensor noise of $10^{-9}$ per one-second sample, and the specified impact flux, the resolved, poloidally averaged surface ripple is **3.02 cm RMS**. The operating delay is **9.73 s**, against a calculated minimum delay margin of **50.77 s** on the wavenumber scan. A Gaussian disturbance model supports finite-time exceedance probabilities for a one-metre ripple. An absolute bound over all realizations would need bounded inputs. [Controller, disturbances and exceedance calculation](structures/ring_control.md)

At each cross-section the gross shuttle flux is **$5.25\times10^{15}$ kg/s**, and the RMS signed bulk-fluid flux is **$2.18\times10^{13}$ kg/s**. The moving ballast is $3.73\times10^{-8}$ of the ring mass. The DC tension ties alone require another $3.73\times10^{-5}$ under the assumed specific strength. Turnaround losses and AC drive losses consume **$7.12\times10^{27}$ W, or 18.6 solar luminosities**. Depositing that heat on the surface would require 2.79 MW/m² of heat rejection. This operating point assumes a cold fluid with heat export, 100 km/s shuttles and $10^{-5}$ fractional energy loss per turnaround. [Operating point and loss budget](structures/ring_control.json)

**The longest waves set the gain.** In material coordinates let $U,V$ be radial and tangential displacements in units of $b$. The line strain is $e=U+inV$ and fixed fluid volume gives $h=-ae/2$. The planar model integrates the Hessian of the same softened pair potential used for the bending modes. A local axial stiffness per unit line mass $G\Lambda[1-2\log(\epsilon b/a)]$ matches the straight-cylinder limit $\omega^2\simeq G\Lambda k^2[1-2K_0(ka)]$. A variable compressive ballast stress produces both the tangential pressure-gradient force and the radial curvature force. The quadratic eigenproblem includes Coriolis acceleration and the observer/servo transfer with its physical delay. At $n=2$ the rotating stiffness changes sign at a head gain of **334.17 m/s²** (specific pressure head per metre of ripple). The chosen gain is 367.58 m/s². In the matched model all internal slow poles for $0\leq n\leq128$ decay at this gain. The integrated narrow-resonance contribution of these modes is about 0.079 mm RMS under the same weather and sensor spectra. The near-neutral quadrupole damps over 23 million years, so initial global errors matter even when stationary disturbances are small. The matching covers the long-wave limit, and the straight-cylinder calculation supplies the local band. A full three-dimensional toroidal stochastic solution would also resolve their overlap and coupling to other poloidal modes. [Toroidal calculation](structures/ring_global_control.py) · [Global mode results](structures/ring_global_control.json)

## What a distant observer could measure

Daidarabotchi's quoted size and power give a redshifted thermodynamic excess of **8.61 mK**, equivalent to just **5.33 nJy** over its unresolved disk in a 20%-wide 100 GHz band. Its optical shadow depends on illumination behind the shell. For Argus, a one-metre fringe at M31 requires a **1.27-light-year** projected baseline at 500 nm. On the full 1,000-light-year aperture the open-loop centre-to-edge focus tolerance at M31 is **2.59 m in target range**. Recording both optical polarizations across 450–550 nm would consume **$3.06\times10^{25}$ bytes per year** across 8,000 stations. [Band contrasts, geometry, photon and correlation budgets](structures/optics.md)
