# A black hole inside Jupiter

How soon after capture would Jupiter brighten enough to warm Europa, and how long would the light last? The two clocks start at different events. A passage through Jupiter can leave a black hole on a wide orbit with most of the time between passages spent in vacuum. After it settles, the hole can supply power at the center for many thermal times, or swallow material with very little emergent light. A satellite receives the luminosity at the photosphere. Setting that luminosity equal to the instantaneous accretion power would discard much of the physics of this experiment.

Martyn Fogg proposed a black hole of order $10^{-4}$ Earth masses and estimated a temperate interval of ten to a hundred million years using Eddington-limited growth. Orion’s Arm adopted a roughly Ceres-mass seed and added a century of settling and an account of seven collapses in 23 attempts. The seed mass and the time scales make physical hypotheses. The frequency would also require a distribution of real hosts, seeds, and accretion conditions. [Fogg (1989)](https://www.academia.edu/4166938/Stellifying_Jupiter_A_First_Step_to_Terraforming_the_Galilean_Satellites) · [Drashner and Campbell (2009)](https://www.orionsarm.com/eg-article/4a48d58c84350)

## From the black hole to the photosphere

MESA evolves the fluid outside a central boundary. Bellinger et al. place that boundary at the Bondi radius $R_B=2GM_\bullet/c_s^2$, with the adiabatic sound speed taken just outside the cavity. An assumed free-fall cusp $\rho=\rho_B(r/R_B)^{-3/2}$ gives $M_{\rm cav}=(8\pi/3)\rho_B R_B^3$. The mass sourcing gravity at the boundary is $M_\bullet+M_{\rm cav}$. Gas in the cavity still belongs to the host. Converting accreted rest mass to radiation reduces the mass of the entire system by $L_{\rm BH}/c^2$ per unit time. These three masses provide a check on any implementation that shrinks the envelope as the central object grows. [Bellinger et al. (2023), §2](https://arxiv.org/abs/2312.06782)

For rest-mass inflow $\dot M_{\rm in}$ and radiative efficiency $\epsilon$, the luminosity and gravitational BH growth obey

$$
L_{\rm BH}=\epsilon\dot M_{\rm in}c^2,\qquad
\dot M_\bullet=(1-\epsilon)\dot M_{\rm in}.
$$

Two powers govern efficient feedback. In cgs units,

$$
L_{\rm E}=4\pi G M_\bullet c/\kappa,\qquad
L_{\rm conv}=16\pi\eta\,\rho_B(GM_\bullet)^2/(\Gamma_1c_s).
$$

The latter estimates the energy flux that subsonic convection can carry through the Bondi sphere, with $\eta=0.1$. It scales as $M_\bullet^2$ at fixed host state. The Eddington limit scales as $M_\bullet$. Their equality occurs at $M_\bullet=c\,c_s\Gamma_1/(4\eta G\rho_B\kappa)$. The first published solar sequence uses the smaller of the two powers and $\epsilon=0.08$. Its comparison sequence uses the convective cap alone. Neither expression for $L_{\rm conv}$ is the rest-mass supply of an unthrottled Bondi flow. [Bellinger et al. (2023), Eqs. 2–4 and §3.1](https://arxiv.org/abs/2312.06782)

An Eddington-powered object at fixed opacity and efficiency has an e-folding time $t_E=[\epsilon/(1-\epsilon)]\,\kappa c/(4\pi G)$. This is a local growth time. Expansion can change $\kappa$, $\rho_B$ and $c_s$, opening or closing an accretion channel. Once the accretion time approaches the envelope’s dynamical time $\sqrt{R^3/(GM)}$, following a sequence of hydrostatic structures also loses its justification. Bellinger et al. stopped when the Bondi sphere occupied about half the stellar radius at a BH mass of about $0.05\,M_\odot$. Their published solar integrations end with most of the star still outside the hole. [Bellinger et al. (2023), §§3.1, 4.4–4.5](https://arxiv.org/abs/2312.06782)

### Feeding and trapping

We compare three closures. The Eddington run prescribes $L_{\rm E}$ at all seed masses. This imposes a regulated inflow even if the local convective ceiling is lower. The efficient Bellinger run takes $\min(L_{\rm E},L_{\rm conv})$. The trapped run also enforces a supply limit. With $\chi=3\kappa\rho_B R_B c_s/c$, it sets

$$
\epsilon_{\rm eff}=\epsilon_0\exp[-\chi/(6\pi)],\qquad
\dot M_B=\pi\rho_B(GM_\bullet)^2/c_s^3,\qquad
L_{\rm BH}=\min(L_{\rm E},L_{\rm conv},\epsilon_{\rm eff}\dot M_B c^2).
$$

Here $\dot M_B$ is the adiabatic Bondi scale with fixed dimensionless coefficient $\lambda=1/4$. Applying that coefficient at every $\Gamma_1$ is a choice about the inner flow. At very large $\chi$, the implementation uses $\dot M_{\rm in}=\dot M_B$ directly. Almost all the rest mass can then enter the BH while the planet radiates only its pre-existing heat. On this branch the ratio of BH growth time to Bondi sound-crossing time is $[32/(3(1-\epsilon))]M_\bullet/M_{\rm cav}$. Growth can be much slower than the *local* crossing time while the global envelope falls out of thermal equilibrium. The exponential efficiency follows the 2024 photon-diffusion model. The 2023 paper discusses trapping without using this prescription in its published tracks. [Caplan, Bellinger and Santarelli (2024), §4.4](https://link.springer.com/article/10.1007/s10509-024-04270-1)

The two nominal transition criteria can be compared without evaluating another opacity. Dividing the luminosity limits gives $L_{\rm conv}/L_E=2\eta\chi/(3\Gamma_1)$. For $\eta=0.1$, $\Gamma_1=5/3$, the caps cross at $\chi=25$. At $\chi=1$ the exponential still transmits 95% of its original efficiency. The appearance of a fast, dim solution therefore depends on how the feedback changes the *mass supply*.

There is a second consistency check. $\chi$ compares diffusion with a **sound crossing**. Under spherical continuity the velocity associated with the *actual prescribed rate* is $v_r=\dot M_{\rm in}/(4\pi R_B^2\rho_B)$. With $D=c/(3\kappa\rho_B)$ the resulting diffusion-to-advection ratio is $\chi_{\rm flow}=3\kappa\dot M_{\rm in}/(4\pi c R_B)=\chi(v_r/c_s)$. If accretion is Eddington-regulated, this reduces to $3c_s^2/(2\epsilon c^2)$ at fixed state, which is extremely small in a cold planet. With the raw Bondi rate adopted here, $v_r/c_s=1/16$, so even in that limit the two diagnostics differ. These expressions assume spherical steady flow and spatially constant coefficients over the diagnostic length. The trapped sequence tests what happens when leakage is prescribed by a short Bondi dynamical time. The fate of an initially throttled flow requires a radiation-hydrodynamic solution that determines its infall speed.

The workdir evaluates the photon Rosseland mean separately from MESA’s effective radiative-plus-conductive transport coefficient. Conduction transports heat without exerting the same radiative acceleration. This distinction matters even with convection carrying most of the luminosity outside the Bondi sphere. It also matters where the opacity *table* ends. The supplied GS98 high-temperature tables go up to $\log\mathcal R=1$, with $\log\mathcal R=\log_{10}(\rho/{\rm g\,cm^{-3}})-3\log_{10}(T/{\rm K})+18$. Above that density MESA holds the table coordinate at its upper edge. The local Eddington and diffusion estimates inherit this behavior. A formula for photon trapping cannot establish a physical opacity at an unmeasured pressure. Modern high-density opacity calculations extend this domain and identify substantial nonideal effects. [MESA opacity implementation](https://github.com/MESAHub/mesa/blob/26.04.1/kap/private/kap_eval_fixed.f90) · [Marigo et al. (2024)](https://arxiv.org/abs/2409.10905)

### Mass, mesh and time

The seed adds mass to the existing host. Each trial MESA step uses the last accepted BH state, holds the computed accretion power at the inner luminosity boundary, and advances the BH by $(1-\epsilon)\dot M_{\rm in}\Delta t$. Material outside the cavity has mass $M_{\rm ext}=M_{\rm initial}-E_{\rm rad,BH}/c^2-M_\bullet-M_{\rm cav}$. The energy in this identity is the time integral of BH power at the inner boundary. Energy arriving at the photosphere also includes the host’s contraction, cooling, nuclear sources and changes in stored heat. Integrating the two luminosities independently measures that difference.

A restart test loaded a native MESA photo at model 5 of a seeded solar run. Seven subsequent accepted models, through age 3.95805 Myr, reproduced the uninterrupted ages, BH masses, cavity radii, boundary powers, surface properties and convective mass fractions at history precision. The fixed-efficiency identity $(M_\bullet-M_{\rm seed})/M_{\rm rad}=(1-\epsilon)/\epsilon=11.5$ held to a relative error of $1.2\times10^{-14}$. This checks the accumulated mass and time across a restart. Spatial and physical reliability require independent comparisons.

The remap preserves each shell’s fractional share of the resolved envelope. This represents withdrawal from well-mixed gas. With a composition gradient, the approximation can give a different result from removing only the innermost fluid parcels. The first resolved cell supplies the thermodynamic state for the Bondi condition. Its outer face can be many Bondi radii from the cavity wall for small seeds. As the hole grows, a decreasing scale separation also compromises the assumed point-mass potential inside the cavity. The code checks cavity self-gravity, remaining resolved gas and the photospheric radius. A numerical stop may precede any of those conditions. Direct collapse, a thin-disc wind, the amount of ejected mass and a final black-hole mass all require physics beyond this boundary.

The public 2023 source contains a relevant difference from the stated equations. In the released $10^{-10}\,M_\odot$ workdir, the routine divides BH plus cavity mass in grams by $M_\odot$ before calling the startup relaxation, which expects solar masses. On subsequent updates it assigns that same number to the field `M_center`, declared in grams. The present implementation writes grams on every step. This can change the influence of central gravity, particularly when the inner boundary has expanded substantially. The released source identifies a reproducibility issue. The plotted histories alone cannot identify the binary that produced them. [Released routine](https://github.com/earlbellinger/black-hole-sun/blob/61a95053d76d4fb193e13b582b46aaf347a1fb91/sep_pbh_grid/grid/M%3D1_MBHf%3D-10/src/run_star_extras.f90#L143-L166) · [MESA r23.05.1 field units](https://github.com/MESAHub/mesa/blob/23.05.1/star_data/public/star_data_step_input.inc#L18-L29)

## Capture and delivery to the center

In a frozen spherical profile, the dissipative force follows the local gas density, sound speed and relative speed. Ostriker’s linear calculation gives a drag acceleration $4\pi G^2 M_\bullet\rho I(\mathcal M)/v^2$. At $\mathcal M\ll1$, $I\simeq\mathcal M^3/3$, so the velocity damping rate is $4\pi G^2M_\bullet\rho_c/(3c_{s,c}^3)$. In a uniform, weakly damped harmonic core the orbital amplitude takes *two* velocity e-folding times to decline by $e$. A factor of 100 in amplitude takes a further factor $\ln 100$. Mathematical rest at the origin takes infinitely long in this approximation. A chosen terminal radius gives a finite observable. [Ostriker (1999), Eqs. 12–18](https://arxiv.org/abs/astro-ph/9810324)

The calculations integrate planar position, velocity and drag work from inward to outward surface crossing. The single-pass ceiling solves $v_\infty^2/2=\int |a_{\rm drag}|v\,dt$ on the dissipative trajectory. A given pericenter labels the orbit that *would* occur without drag in the extended mass distribution. Carrying the work as its own variable retains the small energy loss of a light seed. The calculation renews a local wake of finite extent on a curved orbit in stratified, stationary gas. Under these assumptions a converged zero of the energy equation is well-defined. Actual wake memory, reflection at core boundaries, magnetic fields and rotation can change the physical drag. Circular-orbit calculations in an infinite uniform medium recover a similar subsonic azimuthal force, while Ostriker noted that a finite core could weaken it after a wave crossing. [Ostriker (1999), §3 and footnote 5](https://arxiv.org/abs/astro-ph/9810324) · [Kim and Kim (2007)](https://arxiv.org/abs/0705.0084)

Capture at the formal ceiling has vanishing binding energy. To test whether the hole could return to the planet at all in the Solar System, we calculate its exterior two-body apocenter after an initially parabolic passage. The apocenter and time outside the gas follow exactly from the exit energy and angular momentum in the planet’s exterior potential. We compare that apocenter to $R_H=a_J(M_J/3M_\odot)^{1/3}$ using $a_J=5.202887$ au. An orbit far beyond this scale is sensitive to solar tides. Long-term survival within it also depends on the three-body trajectory and the moons. [JPL planetary elements](https://ssd.jpl.nasa.gov/planets/approx_pos.html)

## What a Galilean satellite sees

Io, Europa, Ganymede and Callisto are placed on fixed circular orbits at 421,800, 671,100, 1,070,400 and 1,882,700 km from the planet’s center. The incident radial flux from the host is $F_r=L_{\rm surf}/(4\pi a^2)$. For an isotropically emitting spherical photosphere, a small spherical moon intercepts oblique as well as radial rays. Its globally averaged absorbed thermal input is $(1-A)F_r f/4$, where $f=2/[1+\sqrt{1-(R/a)^2}]$. This factor approaches one for a distant source and two at first contact. The exterior illumination calculation stops at the first intersection of the expanding photosphere with the orbit. Fixed orbits omit tides, atmospheric drag and future movement of the satellites. [JPL mean satellite elements](https://ssd.jpl.nasa.gov/sats/elem/sep.html)

A gray Bond albedo $A=0.30$ and complete heat redistribution give $\sigma T_{\rm eq}^4=(1-A)(F_r f+F_\odot)/4$. The results include host-only heating and a comparison with present sunlight at 5.204 au. In the point-source, host-only limit the photospheric luminosities required to put each moon between 273.15 and 373.15 K are as follows.

| Moon | Lower $L/L_\odot$ | Upper $L/L_\odot$ |
|---|---:|---:|
| Io | $1.05\times10^{-5}$ | $3.67\times10^{-5}$ |
| Europa | $2.67\times10^{-5}$ | $9.29\times10^{-5}$ |
| Ganymede | $6.78\times10^{-5}$ | $2.36\times10^{-4}$ |
| Callisto | $2.10\times10^{-4}$ | $7.31\times10^{-4}$ |

Water’s 1-bar melting and boiling points serve as luminosity markers. A bare satellite cannot retain surface liquid solely by reaching this range. Pressure, atmospheric escape, heat redistribution, greenhouse opacity, ultraviolet and particle irradiation, tides and phase change all matter. Fogg’s original estimates used a different convention, including solar input, a day-side redistribution factor and a 216–277 K equilibrium interval. The companion calculation retains that convention to test his proposed interval directly. The measured observable in both cases is the duration between bolometric flux crossings. [Fogg (1989)](https://www.academia.edu/4166938/Stellifying_Jupiter_A_First_Step_to_Terraforming_the_Galilean_Satellites)

Heat and visible light can also give different answers. A 1,200 K blackbody emits only $3.37\times10^{-5}$ of its power between 400 and 700 nm. For each trajectory the band estimate integrates the Planck spectrum at MESA’s $T_{\rm eff}$ and multiplies by photospheric $L$. Molecular absorption, clouds and any direct high-energy escape demand spectral radiative transfer. Bolometric warming alone supplies no measure of photosynthetically active light.

## Rotation and the inner flow

For a rigidly rotating envelope with Jupiter’s 9.925-hour period, the equatorial specific angular momentum sampled at $R_B$ is $j_{\rm eq}=\Omega R_B^2$. This is an optimistic supply estimate because different latitudes carry different angular momenta and the unresolved flow can exchange them. The Newtonian circularization radius is $r_{\rm circ}=j_{\rm eq}^2/(G M_\bullet)$. At fixed $c_s$ and spin, $r_{\rm circ}/r_{\rm ISCO}$ rises as $M_\bullet^2 c_s^{-8}$. Modest changes of inner sound speed matter far more than they would in an Eddington luminosity estimate.

For a Schwarzschild hole $r_{\rm ISCO}=6GM_\bullet/c^2$ and $j_{\rm ISCO}=\sqrt{12}GM_\bullet/c$. The relativistic angular-momentum criterion $j_{\rm eq}=j_{\rm ISCO}$ therefore occurs at $r_{\rm circ}/r_{\rm ISCO}=2$ using the Newtonian circularization estimate. The optional coherent prograde thin-disc run evolves the radiative efficiency from $1-\sqrt{8/9}=0.0572$ up to about 0.32 at the imposed $a_*=0.998$ cap. For masses with $j_{\rm eq}\ll j_{\rm ISCO}$ this run measures a sensitivity to efficiency. The available rotation at $R_B$ would need an additional source of angular momentum to sustain that disc. [Bellinger et al. (2023), §4.4](https://arxiv.org/abs/2312.06782) · [Bardeen, Press and Teukolsky (1972)](https://doi.org/10.1086/151796)
