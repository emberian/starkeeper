# Flying the wind-deflector belts

Incoming radial wind redirected toward $-\hat z$ pushes the deflectors toward the exhaust's upstream hemisphere. Gravity from hardware at positive latitude then pulls the star forward. The formation considered here also has a photospheric nozzle. Its stellar acceleration is an input to the orbital plant. The controller estimates that acceleration in flight. This implements the station-keeping question posed in the source article. [Momentum and energy budget](swarm_balance.md) · [Orion's Arm propulsion swarm](https://www.orionsarm.com/eg-article/49f85ad889279)

## Plant and sail authority

Let $r$ be spherical distance, $R$ cylindrical radius, $u=z/r$ latitude coordinate, $g=GM/r^2$ gravity and $w$ wind momentum received per unit hardware mass per second. Two meridional beams from each element leave at $3^\circ$ from the negative axis with mean direction $-q\hat z$, $q=\cos 3^\circ$. The deflector feels $w(\hat r+q\hat z)$. The model uses local speed and flux,

$$
w=\eta_i g\,\frac{v(r)}{v(r_i)}
 \left[1+0.01\sin(1.73t/T_0+0.8r_i/{\rm AU})\right],\qquad
v(r)=\sqrt{v_\infty^2+2GM/r},\quad v_\infty=617.7\ {\rm km/s}.
$$

Here $T_0=\sqrt{{\rm AU}^3/(GM)}$. The sinusoid represents an assumed coherent weather disturbance of period 0.578 yr. The nominal sail normal points cylindrically outward. A commanded unit normal $\hat n$ and illuminated area parameter $b$ produce specular acceleration $b g[\max(0,\hat r\cdot\hat n)]^2\hat n$. Nominal $b=\beta=0.10$. Installed area allows $0\le b\le0.20$ and a 10° tilt. In a star-centered, translating, nonrotating frame, the plant sums wind, reflected light, $-g\hat r$ and $-a_*\hat z$.

At the design flux each circular orbit satisfies

$$
u_i=\frac{\eta_i q-a_*/g_i}{1-\eta_i},\qquad
n_i^2=\frac{g_i}{r_i}\left[1-\eta_i-\beta\sqrt{1-u_i^2}\right].
$$

| Radius (AU) | Wind acceleration / gravity | Nominal latitude | Period (yr) |
|---:|---:|---:|---:|
| 0.40 | 0.10 | 6.37° | 0.283 |
| 0.65 | 0.20 | 14.46° | 0.625 |
| 1.00 | 0.32 | 28.03° | 1.300 |

Nominal latitudes and clock rates use $a_*=0$. Star acceleration changes the latitude inferred by the controller. Wind momentum acts from the start of every run. Two opposite tracers per belt begin with signed 25 km radial, 8 km axial and 2 mm/s radial-rate perturbations. REBOUND IAS15 integrates their nonlinear Cartesian equations, including the inverse-square sail and local wind at every force evaluation. A compiled callback evaluates physical forces. [IAS15 documentation](https://rebound.hanno-rein.de/integrators/ias15/)

## Measurements and commands

A stellar-frame astrometric solution resolves position to an assumed 10 m per channel and Doppler to $10^{-5}$ m/s. A separate proper accelerometer resolves $2\times10^{-10}$ m/s² per axial read, with a common $2\times10^{-12}$ m/s² bias. Adding gravitational acceleration computed from the range solution gives $f_z$. Its time integral minus the measured star-relative velocity change estimates stellar acceleration,

$$
\widetilde a_* = \frac{1}{6}\sum_{i=1}^6\left[
\frac{f_{i,0}+4f_{i,1/2}+f_{i,1}}{6}
-\frac{v_{z,i,1}-v_{z,i,0}}{\Delta t}\right].
$$

Half-step samples resolve smooth changes in wind loading. Boundary readings use the sail setting actually held on each side of the update. An exponential filter starts at zero with time constant 0.6 inner orbits. Controllers use the previous tick's broadcast estimate, allowing 51.6 hours for communication. The largest possible path between sensors is about 1,000 light-seconds.

At each tick the estimated $a_*$ selects the reference latitude. Each belt retains its original longitude clock. A radial feed-forward term supplies the resulting change in centripetal acceleration. Feedback acts on measured Cartesian displacement and velocity in the rotating reference frame. The Jacobian includes the Coriolis, centrifugal, gravity, wind and sail terms. The continuous Riccati equation uses $Q=\mathrm{diag}(4,4,4,1,1,1)$ and $R=I_3$ in units $r_i$ and $1/n_i$. Zero-order-hold eigenvalues check the update cadence. The requested total photon acceleration fixes the sail normal by its direction and the illuminated area by its magnitude and incidence. Commands are held in the moving cylindrical basis until the next tick. Sunlight supplies the accumulated maneuver-equivalent $\Delta v$. Electrical gimbal and membrane losses depend on the hardware.

## Independent secular calculation

Switch on the real stellar acceleration with gusts and controls disabled. Axial symmetry conserves specific angular momentum $h=R^2n$. The Jacobian $J=\partial_{(R,z)}(f_R+h^2/R^3,f_z)$ gives the mean displacement from the initial ring. Bounded epicycles have zero mean in the linear steady limit, giving $J(\overline{\delta R},\overline{\delta z})^T=(0,a_*)^T$. Each direct mean covers 120 outer orbits. Finite-window endpoint epicycles contribute to the discrepancy. On the outer belt the predicted mean $(\delta R,\delta z)$ is $(-16.80,-23.18)$ km at the lower acceleration and $(-1120,-1545)$ km at the higher one. All six direct displacement vectors agree with their linear means within 0.13%. In a 12-outer-orbit controlled repeat at the lower acceleration, tightening the IAS15 precision parameter from 10⁻⁹ to 10⁻¹¹ preserved the reported maximum tracking error and sail tilt. Acceleration-estimator RMSE changed by less than 4 × 10⁻²¹ m/s².

## Exhaust flight between moving structures

The star-centered nozzle and each individual deflector outlet have separate swept volumes. Each belt occupies a single row of 64 longitude sectors, at most 20% of the azimuthal pitch per aperture, extending $\pm0.004$ in $u$. The six simulated trajectories can be copied by azimuthal rotation to populate the row under axisymmetric forcing and repeated measurement realizations. The same clearance calculation applies to other sectors respecting the reported position and velocity bounds.

An unbound ray bends through $2\arctan[GM/(b_\infty v_\infty^2)]$ from incoming to outgoing infinity, with $b_\infty=h_{\rm ray}/v_\infty$. Lower bounds on launch radius and angular momentum across each perturbed belt give maximum bending of 0.72°, 0.46°, and 0.33°. A 5° half-angle envelope also covers stellar-frame acceleration during beam transit. It encloses both split rays and interior directions. The clearance assumes a bounded discharge angle and ballistic propagation into an optically thin medium. Finite-temperature velocity tails can illuminate hardware outside that envelope. The momentum budget gives thermal capture fractions for a wind without angular selection or cooling.

The continuous tracking tube uses sample endpoints and a force bound. A one-sided Taylor bound first closes a trial tube of 0.02 AU over each sample interval. Within it, gravity, the complete wind load, fully deployed sail and reference centripetal acceleration bound the relative inertial second derivative by $A$. The Cartesian tracking error is then at most its largest endpoint value plus $A\Delta t^2/8$. A beam starting anywhere on an outlet can widen transversely by at most $\Delta z\tan5^\circ$ over the downstream overlap. Each other belt's entire radial interval lies beyond that spread. Within the same belt, neighboring sectors are separated in longitude. The clearance includes both tracking tubes, full aperture widths and the angle swept during the longest band crossing at $v_\infty\cos5^\circ$.

Each outlet opens on the starward face of an ideal thin spherical collecting patch. The northward source latitude exceeds the beam angle. Both rays move radially inward throughout the occupied latitude interval, faster than the source surface can follow even at the intersample velocity bound. This clears the outlet's own patch. Volumetric coils or support struts crossing an exit would need an explicit hardware layout.

## Recoil of the star during tracking

At each belt, the finite optical/magnetic hardware occupies a latitude band of half-width 0.004. Its mass and steady wake come from the companion force balance. Let $D$ bound the center's trajectory tube plus the furthest edge of that band relative to the nominal point. The possible change in the star's pull from each belt is at most $2mGM D/(r-D)^3$. The separate gas bound allows the entire redirected wake to vary. For an escaping parcel, its radius at age $t$ is at least $\max[r_{\rm peri,min},v_\infty t\cos5^\circ-z_{\max}]$. Integrating $GM/r(t)^2$ using this envelope bounds its total gravitational impulse per kg. The analogous undisturbed radial stream contributes at most $GM/[(r-D)v_\infty]$. Multiplication by peak captured mass flow bounds the instantaneous wake even when launch rates vary in time, since the same age-dependent bound holds for every emitted parcel. Adding the nominal steady wake magnitude gives a bound on the change in stellar force.

The specular return ray clears the entire photosphere, including its finite angular radius over each collecting belt. The calculation assumes sails respond to incident starlight and transmit off-star rays from other belts. Directional selection is geometrically possible because all reflected rays miss the stellar disk. Conventional opaque sails would require tracing secondary illumination. Axial photon momentum generated during trim appears in the outgoing radiation budget. The star feels the displaced hardware and perturbed gas through gravity. The JSON records both contributions to the nozzle correction and the separate bound on photon momentum.

## Domain and reproduction

The frozen-epoch calculation holds $GM$, luminosity, design apertures and mean outflow constant. At the higher acceleration nozzle fuel drawdown over 2,613 years is of order $a_*t/v_\infty\simeq2.7\times10^{-3}$ of the stellar mass. A companion adiabatic calculation follows the changing reference with fixed terminal speed, wind throughput, photon aperture and luminosity. It evolves $\dot M=-(Ma_*-T_{\rm wind}+P_{\rm iso})/v_\infty$ with the steady ring thrust and the isotropic feed momentum rate. At each epoch the updated field and local wind speed determine $R(t),z(t),n(t)$, while the angular-momentum change requires a trim $(1/R)\,d(R^2n)/dt$. Over 2,613 years the higher-acceleration case loses 0.267% of its stellar mass. The inner reference falls 7.69 turns behind its original clock and the outer reference falls 2.18 turns behind. Retiming and displacement require at most $1.09\times10^{-9}$ m/s² of reference slewing, or 70–89 m/s integrated per belt. This is a secular extension of the fixed-mass Cartesian integration. Swarm self-gravity, detailed nozzle attachments, plasma interactions beyond the outlet, and deployment or loss of sectors would require additional inputs.

Run `python structures/swarm_formation.py --output swarm_formation.json` with NumPy, SciPy, REBOUND 5.2.3 and a C compiler. `--acceleration` selects physical cases independently. [Force callback](swarm_formation_force.c) · [Orbit, estimator and clearance calculation](swarm_formation.py)
