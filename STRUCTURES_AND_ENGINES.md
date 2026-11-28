# Structures and stellar engines

Bear's ring can suppress a bead while its major circle buckles. Miller's shell can carry its weight while its black hole drifts off centre. A swarm can redirect wind while transmitting little of the mission thrust. Each calculation follows both the local force and the motion of the larger system.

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

**The longest waves set the gain.** In material coordinates let $U,V$ be radial and tangential displacements in units of $b$. The line strain is $e=U+inV$ and fixed fluid volume gives $h=-ae/2$. The planar model integrates the Hessian of the same softened pair potential used for the bending modes. A local axial stiffness per unit line mass $G\Lambda[1-2\log(\epsilon b/a)]$ matches the straight-cylinder limit $\omega^2\simeq G\Lambda k^2[1-2K_0(ka)]$.

A variable compressive ballast stress produces both the tangential pressure-gradient force and the radial curvature force. The quadratic eigenproblem includes Coriolis acceleration and the observer/servo transfer with its physical delay. At $n=2$ the rotating stiffness changes sign at a head gain of **334.17 m/s²** (specific pressure head per metre of ripple). The chosen gain is 367.58 m/s². In the matched model all internal slow poles for $0\leq n\leq128$ decay at this gain. The integrated narrow-resonance contribution of these modes is about 0.079 mm RMS under the same weather and sensor spectra. The near-neutral quadrupole damps over 23 million years, so initial global errors matter even when stationary disturbances are small. The matching covers the long-wave limit, and the straight-cylinder calculation supplies the local band. A full three-dimensional toroidal stochastic solution would also resolve their overlap and coupling to other poloidal modes. [Toroidal calculation](structures/ring_global_control.py) · [Global mode results](structures/ring_global_control.json)

## How large can a passive shellworld be?

**A freely floating, elastic shell around a point mass has no passively stable centred diameter in this model.** Newton's shell theorem makes the gravitational energy invariant under a rigid displacement of the spherical cavity relative to the hole. The displacement changes the load on individual material points. With finite compliance, the translation couples to a dipolar deformation and the stiffness acquires a negative eigenvalue. A centering actuator can address that mode. The remaining size limit then depends on material and defect geometry. [Derivation and full-sphere dipole eigenvalues](structures/shell_fem.md)

For Miller's 10 km outer diameter, one gravity at the **5.2 km hilltops** requires a $3.973\times10^{18}$ kg hole. The shell has two 10 m faces and 180 m of foam. In this design the core needs a **2.21 MPa** compressive strength under the modeled load. The assumed 1.68 MPa core crushes first, well before elastic buckling. That threshold provides a material requirement for the fictional foam. [Original geometry](https://www.orionsarm.com/eg-article/52faf68bdaa6d) · [Material inputs and stresses](structures/shell_design.md)

At fixed $R/t=100$ and $\delta/t=0.1$, the table gives the **largest centred, load-carrying diameter** for each section with a surface payload of 10% of structural mass. Both a local dimple and the lowest buckling eigenmode are imposed as initial shapes. The nonlinear solver tracks each equilibrium through its first tangent instability and evaluates stresses along the loading path. A uniform external-pressure benchmark at $R/t=200$ agrees with Zoelly's critical load within 0.16%. The production loads instead use $GM/r^2$ at deformed quadrature points through the faces, foam and webs. [FE formulation and mesh refinements](structures/shell_fem.md) · [Diameter sweep from 1 to 100,000 km](structures/shell_design_sweep.csv)

| Material or section | Diameter (km) | First limit |
|---|---:|---|
| S355 steel | 12.5 | Yield |
| Ti-6Al-4V | 33.2 | Yield |
| Reaction-bonded boron carbide / SiC | 153 | Buckling |
| Sintered SiC | 162 | Buckling |
| CNT/epoxy coupon surrogate | 12.6 | Buckling |
| Graphene oxide/glass/epoxy coupon surrogate | 17.2 | Buckling |
| Bulk polycrystalline diamond | 275 | Compression |
| Diamond foam sandwich | 42.4 | Core crush |
| Ribbed diamond foam sandwich | 11.8 | Core crush near web |

![FE equilibrium load versus pole displacement and knockdown versus initial defect size for a centred solid shell](structures/shell_fem_paths.svg)

At $R/t=100$ and $\nu=0.30$, changing the initial polar dimple from $0.001t$ to $1.0t$ lowers the critical load from 99.0% to 30.7% of the perfect-shell load. At $0.1t$, the dimple gives 70.6%, while an eigenmode-shaped defect gives 60.0%. The paths apply to the specified axisymmetric defects. Joints, sharp rib corners, strength statistics and imperfections that break axial symmetry can change the first failure. [Equilibrium paths](structures/shell_fem_paths.csv) · [Limit loads](structures/shell_fem_limits.csv)

**An active 300.2 km SiC example** uses mechanically locked tendons for static trim, piezoelectric layers for shape control and movable ballast to centre the hole. The open round shell has unstable spherical harmonic degrees 15–22. A 0.107 Hz curvature servo gives positive controlled stiffness for the checked degrees 2–50 and on a descending imperfect equilibrium. A separate 1.11 mHz servo controls the dipole. With the stated 100 Pa harmonic disturbance, the design draws **499 GW**, dominated by piezoelectric leakage. Actuators, tendons and ballast occupy 8.76% of structural mass inside the 10% allowance. [Actuator authority, stress, power and centering budget](structures/shell_design.md)

## Accelerating a star with wind deflectors

Wind redirected toward $-\hat z$ gains negative axial momentum. **The deflectors receive positive axial momentum.** A displaced belt above the equator pulls the star toward $+\hat z$ gravitationally. In the accelerating frame its gravity, orbital centripetal acceleration, radiation pressure, wind reaction and inertial force must all balance. Outgoing ions also exchange gravitational momentum with the star as they escape. The solver follows this exchange to the hyperbolic asymptote and accounts for the axial momentum of escaping light. [Force balance and streamlines](structures/swarm_balance.md) · [Tolley's proposal and source verification](sources/VERIFICATION.md)

The solar wind's entire natural momentum flux is only $5.04\times10^{14}$ N. Even perfect collimation would take **274 million years** to move a solar mass one light-year from rest. The modeled three-belt orbital engine uses lifted wind, has $7.78\times10^{17}$ kg in orbit and delivers **0.00326 N per kg of collimator** through the wind. The example statites deliver **0.00561 N/kg**. At $3\times10^{-10}$ and $2\times10^{-8}\ {\rm m\,s^{-2}}$ the orbital belts supply respectively $4.25\times10^{-6}$ and $6.38\times10^{-8}$ of the required stellar thrust. A direct nozzle supplies the balance. The minimum lift powers are **0.964 and 64.2 solar luminosities**, with travel times of **252,000 and 30,800 years** from rest over one light-year at fixed acceleration. A nozzle/power plant rated at an assumed 1 kW/kg reduces the lower-acceleration all-hardware figure to **0.00162 N/kg**. [Technology comparison](structures/swarm_balance_technologies.csv) · [Mission budgets](structures/swarm_balance.json)

The nozzle fraction depends on the architecture. A force-balanced belt covering 32.5% of the sky can supply the whole thrust by redirecting an isotropically lifted flow. For the two accelerations, this takes $1.03\times10^{23}$ or $6.89\times10^{24}$ kg in orbit and **2.01 or 134 solar luminosities**. These are continuum equilibrium designs. The orbit and plume-clearance calculation below uses the sparse three-belt design. All of the collimation results assume an accepted, angularly bounded ion beam. A $10^5$ K unconditioned flow puts only 30% of ions inside the nominal 3° fan at 618 km/s. [Magnetic and electrostatic deflector requirements](structures/swarm_balance.md)

## What a distant observer could measure

Daidarabotchi's quoted size and power give a redshifted thermodynamic excess of **8.61 mK**, equivalent to just **5.33 nJy** over its unresolved disk in a 20%-wide 100 GHz band. Its optical shadow depends on illumination behind the shell. For Argus, a one-metre fringe at M31 requires a **1.27-light-year** projected baseline at 500 nm. On the full 1,000-light-year aperture the open-loop centre-to-edge focus tolerance at M31 is **2.59 m in target range**. Recording both optical polarizations across 450–550 nm would consume **$3.06\times10^{25}$ bytes per year** across 8,000 stations. [Band contrasts, geometry, photon and correlation budgets](structures/optics.md)

## Reproducing the calculations

From the repository root, these commands write to a fresh output directory. The reference runs used NumPy 2.5.5, SciPy 1.18.1, scikit-fem 12.0.2, REBOUND 5.2.3 and Astropy 8.0.3. The orbital calculation uses a C compiler for the REBOUND force callback. Matplotlib 3.11.2 renders the shell figure from the saved continuation paths.

```sh
mkdir -p structures/run
python structures/rogue_ring.py --json structures/run/ring_solid.json
python structures/rogue_ring.py --fluid --json structures/run/ring_control.json
python structures/ring_vertical.py > structures/run/ring_vertical.json
python structures/ring_global_control.py --solid structures/run/ring_solid.json --control structures/run/ring_control.json > structures/run/ring_global_control.json
python structures/shellworld_fem.py --survey structures/run
python structures/shell_design.py --data structures/run --out structures/run
python structures/swarm_engine.py --output structures/run --formation 2010
python structures/optics_and_dysons.py > structures/run/optics.json
```
