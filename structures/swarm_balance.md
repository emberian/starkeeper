# Find 71 · Wind momentum delivered to the star

The three orbiting collection belts deliver **0.00326 N to the star per kilogram of collimator**. They intercept 0.197% of an artificially lifted isotropic wind with $\dot M v_\infty=10^{18}$ N. At $3\times10^{-10}$ m/s² this supplies 4.25 parts per million of the required stellar thrust. A 32.5%-sky alternative carries the entire thrust through gravity, at the cost of $1.03\times10^{23}$ kg of orbiting hardware and at least $2.01\,L_\odot$ in lift power.

OA describes both stellar excitation and focusing by outlying rings. A photospheric nozzle applies its thrust at the star. An outlying deflector applies force to a spacecraft, which must transmit it to the star. Tolley proposed pulse timing and swarm gaps. Caplan's fusion candle provides another coupling mechanism by directing a second stream onto the star. The calculations below concern a gravity-coupled swarm and a separately budgeted star-bound nozzle. [OA design](https://www.orionsarm.com/eg-article/49f85ad889279) · [Tolley's July 2014 comment](https://www.centauri-dreams.org/2014/06/30/building-the-bowl-of-heaven/) · [Caplan 2019](https://doi.org/10.1016/j.actaastro.2019.08.027)

## Signed force and angular capture

Use $+z$ for the star's acceleration, $u=z/r$, $s=\sqrt{1-u^2}$ and $g=GM_*/r^2$. Let $A_w$ be the effective projected wind aperture, $m$ the all-up element mass and $p(u)=(1+\alpha u^2)/(1+\alpha/3)$ the normalized angular profile. The intercepted mass flux is $d\dot M=\dot M p(u)A_w/(4\pi r^2)$. The pressureless radial stream arrives at $v=\sqrt{v_\infty^2+2GM_*/r}$. Two meridional channels direct equal mass towards $\pm\sin\gamma\,\hat R-\cos\gamma\,\hat z$ at the same local speed, with $\gamma=3^\circ$ and $q=\cos\gamma$. With $\eta=d\dot M v/(mg)$, the reaction on the element is

$$
\mathbf F_w/m=\eta g(\hat r+q\hat z).
$$

The wind gains negative axial momentum and the element gains **positive** axial momentum. The inward stellar pull on an element ahead of the star balances its recoil. The reciprocal pull on the star points forward. The inertial term in the accelerating star frame is $-a_*\hat z$. For example, the inner belt sees a local axial wind load of $4.11\times10^{-3}$ m/s², millions of times the translational acceleration in the lower-thrust case.

A specular optical collector of face area $A_s$ and normal $\hat n$ feels $\mathbf F_{\rm rad}/m=\beta g(\hat r\cdot\hat n)_+^2\hat n$, where $\beta=2LA_s/(4\pi cGM_*m)$. Choose $\hat n=\hat R$ so each reflected photon preserves its axial momentum. The circular displaced orbit then satisfies

$$
u=\frac{\eta q-a_*/g}{1-\eta},\qquad
\Omega^2=\frac{g}{r}(1-\eta-\beta s).
$$

A statite requires $\beta=(1-\eta)/s$. At the three orbital design points the reflected chief ray clears the photosphere by impact parameters of 19–178 solar radii. Incident rays across the finite solar disk clear it too. The point-source pressure incurs a fractional correction of order $(R_*/r)^2$. The technology comparisons reef the sail edge-on near the equator to prevent back illumination. A photon striking the star would contribute an additional absorption or scattering impulse. Steering that tilts the sail changes the axial momentum of escaping radiation.

### Gravity on the redirected gas

Even an elastic bend changes the path on which the star decelerates the wind. Follow each outbound hyperbola to its asymptote $\hat d_\infty$. With $\mathbf h=\mathbf r\times\mathbf v$, $\mathbf e=\mathbf v\times\mathbf h/GM_*-\hat r$ and $e=|\mathbf e|>1$,

$$
\hat d_\infty=-\hat e/e+\sqrt{1-e^{-2}}\,(\hat h\times\hat e).
$$

The far-field change from letting the intercepted gas escape radially is $F_{w,\infty}=d\dot M v_\infty(u-\langle d_{\infty,z}\rangle)$. The rest of the symmetric outflow escapes on its original trajectories. The change in the gas's gravitational pull is $F_{w,\infty}-F_{w,\mathrm{local}}$. Thus the stellar share is

$$
F_{*,w}=mgu+(F_{w,\infty}-F_{w,\mathrm{local}})=F_{w,\infty}-ma_*.
$$

For the inner orbital belt at the low acceleration the local impulse rate is $6.417\times10^{14}$ N. The changed gas trajectory contributes $-3.720\times10^{12}$ N to the star, leaving $6.379\times10^{14}$ N delivered. Solar gravity widens the outside of that fan to $3.390^\circ$ from the exhaust axis. Direct SciPy DOP853 integration of the inward-tilted ray to 800 AU agrees with its asymptotic direction to $7.3\times10^{-10}$ rad. The gas characteristic assumes an isolated stationary star in its instantaneous rest frame. The launch region crosses in days, with $a_*r/v_\infty^2<8\times10^{-9}$ within 1 AU even in the high-acceleration case.

## Hardware and plume assumptions

An ideal electrostatic mirror uses a barrier normal to $\hat r-\hat d$ for output direction $\hat d$. A proton reverses its normal velocity when $eV>m_p v^2\sin^2(\Delta/2)/2$, where $\cos\Delta=\hat r\cdot\hat d$. The normals lie in the meridional plane perpendicular to orbital motion. Specular reflection therefore conserves energy in the stellar frame as well. A sector magnet needs $\int B_\perp dl=(m_p v/e)\Delta$ for the design rigidity. The orbital belts require 1.17–1.52 kV for protons or 0.0112–0.0137 T m of field integral. Supporting the incident ram pressure alone requires 3.0–7.5 µT magnetic pressure fields. Ion charge-to-mass ratio, electron shielding, field topology, neutralization and rigidity spread determine how much of the installed aperture can meet the angular acceptance. Published single-loop trajectory and electric-sail PIC calculations address scattering and shielding but do not establish this collimator's throughput. [Gros 2017](https://arxiv.org/abs/1707.02801) · [Hoshi et al. 2016](https://doi.org/10.5194/angeo-34-845-2016)

The budget assumes a cold, accepted inlet. At a transverse proton temperature of $10^5$ K the one-axis rms spread is $2.67^\circ$ at 618 km/s. Even a beam aimed on-axis puts only 47% of its particles inside $3^\circ$ in the small-angle Gaussian model. The two-facet fan puts 30% there. At 400 km/s the respective fractions are 23% and 18%. A hot input needs conditioning, a larger plume allowance or reduced accepted throughput. The formation experiment measures clearance of the bounded model exhaust. Thermal tails can extend beyond it.

Each reference ring occupies a latitude band of half-width $\Delta u=0.004$. Its installed mass satisfies $m_{\rm belt}(A_w/m+sA_s/m)=0.20(4\pi r^2\Delta u)$, so the sum of projected areas uses 20% of the band. The sail fits behind the upstream ion aperture, $sA_s\le A_w$, avoiding extra foil drag. The center streamline sets incidence. Finite angular footprints set population and clearance allowances.

| Radius (AU) | $\eta$ | Latitude | Period (yr) | Wind aperture (m²/kg) | Captured mass (kg/s) | Stellar N/kg |
|---|---:|---:|---:|---:|---:|---:|
| 0.40 | 0.10 | 6.37° | 0.283 | 166 | $9.31\times10^8$ | 0.00409 |
| 0.65 | 0.20 | 14.46° | 0.625 | 332 | $1.09\times10^9$ | 0.00349 |
| 1.00 | 0.32 | 28.03° | 1.300 | 532 | $1.17\times10^9$ | 0.00278 |

At $\beta=0.10$ the orbital sail uses 65.3 m²/kg. The formation controller has up to twice this membrane area installed for trim, which fits behind the smallest wind aperture. A 2 g/m² optical membrane and 0.5 g per effective square metre of wind aperture then consume 34–53% of an element's mass. These are design allocations. The statite comparison uses $\eta=(0.30,0.33,0.36)$ to shade its larger sail with the upstream ion aperture and needs $\beta=0.770$–0.775. Allocating 0.5 g/m² each to sail and deflector leaves at least 44% for structure, cooling and control. The installed performance of these configurations remains speculative.

### Thrust per kilogram by technology

Each single-belt design solves $M_*a_*=F_{*,w}$ without a direct nozzle. Each uses 0.65 AU, a 20% bus mass fraction and the same packing allowance. $\chi=A_{w,\mathrm{installed}}/A_{s,\mathrm{installed}}$ and $\Sigma_w$ refers to effective ion aperture. A throttle limits $\eta\le0.32$, solving the latitude for each angular flux. Both reefed and idle installed mass count.

| Collector / deflector | $\Sigma_s,\Sigma_w$ (g/m²) | $\chi$ | Natural isotropic (N/kg) | Lifted isotropic (N/kg) | Polar-enhanced lifted (N/kg) |
|---|---:|---:|---:|---:|---:|
| Solid ion-reflector panels | 20, 20 | 1 | $8.47\times10^{-8}$ | $1.70\times10^{-4}$ | $8.46\times10^{-5}$ |
| Magnetic sectors | 5, 0.5 | 10 | $3.39\times10^{-6}$ | $6.57\times10^{-3}$ | $6.57\times10^{-3}$ |
| Electrostatic grid | 10, 0.1 | 50 | $1.13\times10^{-5}$ | $6.57\times10^{-3}$ | $6.57\times10^{-3}$ |

Natural solar wind uses $2\times10^{-14}\,M_\odot$/yr at 400 km/s. The lifted stream has $10^{18}$ N of terminal radial momentum at 617.7 km/s. The polar case uses $\alpha=3$, giving twice the angular mean flux at the pole and half at the equator. The last two lifted designs hit the same gravity-imposed operating point with different throttle settings and total forces. The absolute ceiling from collimating the entire natural wind is $5.04\times10^{14}$ N, or $2.54\times10^{-16}$ m/s². Even this ideal ceiling takes 274 Myr to move one light-year from rest.

## Nozzle share, power and mass

Choose the star-bound nozzle thrust $F_n=M_*a_*-\sum F_{*,w}$. Lifting new plasma from radius $R_*$ costs at least $v_\infty/2+GM_*/(R_*v_\infty)$ watts per newton of terminal thrust. This reaches its minimum at $v_\infty=v_{\rm esc}=617.7$ km/s. The total includes the entire isotropic feed, including wind that escapes the belts. It uses ideal conversion, neglects stellar spin and takes the initial solar mass and radius. Travel times use constant acceleration from rest through the destination.

| Geometry | $a_*$ (m/s²) | Wind share of stellar thrust | Direct nozzle (N) | Minimum $L_\odot$ | Travel 1 ly (yr) |
|---|---:|---:|---:|---:|---:|
| Three orbiting belts | $3\times10^{-10}$ | $4.25\times10^{-6}$ | $5.965\times10^{20}$ | 0.964 | 251,659 |
| Three orbiting belts | $2\times10^{-8}$ | $6.38\times10^{-8}$ | $3.977\times10^{22}$ | 64.17 | 30,822 |
| Three statite belts | $3\times10^{-10}$ | $3.34\times10^{-6}$ | $5.965\times10^{20}$ | 0.964 | 251,659 |
| Three statite belts | $2\times10^{-8}$ | $5.01\times10^{-8}$ | $3.977\times10^{22}$ | 64.17 | 30,822 |

The orbital collimators weigh $7.78\times10^{17}$ kg and the statites $3.55\times10^{17}$ kg. Their respective wind-coupled outputs are 0.00326 and 0.00561 N/kg. Dividing *all* stellar thrust by *only* the orbital collimator mass gives 767 and 51,143 N/kg, omitting the power plant and nozzle. An all-in lift plant rated at an assumed 1 kW of delivered lift power per installed kilogram brings the lower-acceleration system to **0.00162 N/kg**. At 100 kW/kg it would give **0.162 N/kg**. The rating includes collection or fuel processing, nozzle, power conversion and heat rejection. No measured system rating is available. The high case needs a source beyond solar luminosity. Integrating the initial mass flow over the trips would remove about 0.39% and 3.15% of the star respectively. A full-trip model must evolve the stellar mass and throttle.

### A broader gravity-coupled engine

Populate a continuous belt at 0.65 AU over $0.15\le u\le0.80$, intercepting every incoming streamline there. At each latitude choose $\eta=(u+a_*/g)/(u+q)$ and set the optical area to 1% of the ion aperture. All rings admit circular orbits. The mass supporting each latitude interval is

$$
dm=\frac{\dot M v(r)(u+q)}{2(gu+a_*)}\,du.
$$

Quadrature gives a stellar force of $0.4789\dot M v_\infty$ at 32.5% sky coverage. The southern wind escapes undisturbed, and the positive incoming axial momentum of the northern stream contributes to the force. This design needs **zero direct nozzle thrust**. At the lower acceleration it requires $1.03\times10^{23}$ kg in orbit, $2.02\times10^{15}$ kg/s of isotropic lift and $2.01\,L_\odot$. At the higher acceleration these rise to $6.89\times10^{24}$ kg, $1.34\times10^{17}$ kg/s and $134.0\,L_\odot$. Both deliver 0.00577 N/kg of collimator. This is a continuum force balance. The time integration covers the sparse three-ring formation. The continuous belt would require separate packing, differential rotation and plume-interaction analyses.

For the cylindrical-sail family at $r\ll\sqrt{GM_*/a_*}$, support of positive axial load places elements ahead of the star. Intercepting the entire northern half of an isotropic wind and redirecting it along the axis can change at most $\int_0^1(1+u)du/2=0.75$ times $\dot M v_\infty$. Approaching the equator demands diverging mass in the limit $a_*/g\to0$. At the lower requested acceleration with one solar luminosity of ideal lift power, this angular ceiling already requires at least $[F-0.75L/v_{\rm esc}]/(0.25F)=0.883$ of stellar thrust from a direct nozzle. The finite belt gives a stricter requirement. One-sided mass ejection at the source transfers its launch recoil directly to the star and changes this accounting.

Regenerate the tables from the repository root with **python structures/swarm_engine.py --output structures**. The ring table resolves capture, local recoil, gravitational transmission and escaping ray geometry. The technology table includes twelve wind/profile cases. [Ring operating points](swarm_balance_rings.csv) · [Technology sweep](swarm_balance_technologies.csv) · [Mission budgets](swarm_balance.json) · [Formation solver](swarm_formation.py)
