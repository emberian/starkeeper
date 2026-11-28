# Local ballast control of the fluid Rogue Ring

The reference body has uniform density 1,000 kg m⁻³, circular section of radius 21,180.5 km, and major radius 20.425 AU. Horatschek and Petroff's thin-ring angular velocity (Eq. 46) gives an equilibrium period of 17.60 years. The following controller acts on departures from this free-fluid equilibrium. Its shuttles supply a controllable stress. Simply moving masses inside a closed cell gives no net cell impulse. [Horatschek and Petroff (2008)](https://arxiv.org/abs/0802.0078)

## Input to the fluid

Let $h(s,t)$ denote the poloidally uniform free-surface displacement, $s$ arc length, $a$ the section radius, $k=m/b$, and $x=ka$. A longitudinal irrotational perturbation has velocity potential proportional to $I_0(kr)$. Perturbing the gravitational potential across the displaced surface gives $\delta\Phi(a)=-4\pi G\rho a I_0(x)K_0(x)h$. The Lagrangian normal-stress condition supplies the surface term $g_0h$, where $g_0=2\pi G\rho a$. If immersed reaction grids exert the longitudinal force per unit mass $-\partial_s H$ across the *whole cross-section*, integrating Euler's equation gives

$$
\partial_t\phi(a)=-g_0h-\delta\Phi(a)-H-p_{\rm weather}/\rho,
\qquad \partial_t h=k[I_1(x)/I_0(x)]\,\phi(a).
$$

Thus the bulk axial pressure potential $H$ (m² s⁻²) has the same transfer to $h$ as an applied normal surface pressure $\rho H$. The immersed grids receive equal and opposite forces from neighboring links. Distributing the impulse of a single axial rail through the fluid would require a separate hydrodynamic model. The resulting free growth coefficient and pressure admittance are

$$
S_k=4\pi G\rho\,x\frac{I_1}{I_0}\left(I_0K_0-\tfrac12\right),
\qquad B_k=k I_1/I_0,\qquad
\ddot h+4\nu k^2\dot h=S_k h-B_k(H+p_{\rm weather}/\rho).
$$

The small damping term uses the weak-viscosity surface-wave closure with $\nu=1$ m² s⁻¹. The inviscid maximum has $x=0.579608$, wavelength 229.61 Mm, azimuthal mode 83,615 and growth time 4,447.37 s. Instability ends at $x=1.066718$. These reproduce the primary cylinder calculation. [Chandrasekhar (1953), §III](https://adsabs.harvard.edu/pdf/1953MNRAS.113..667C) · [Radwan and Elhefnawy (1992), Eq. 33](https://przyrbwn.icm.edu.pl/APP/PDF/82/a082z3p09.pdf)

## Local hardware and feedback

Each 896.29 km link contains two equally populated opposing magnetically guided streams with bias speed $v_0=100$ km s⁻¹. The linear mass of the ring is $\lambda=\pi a^2\rho$. Splitting the ballast fraction $f$ equally between directions gives total absolute flux $f\lambda v$ across a cut and a push $F=f\lambda v^2$ on each turnaround. A force-controlled tension tie across the same link balances the steady ram force $F_0$. Slow payout keeps its prescribed tension constant on bead timescales. In this model the mean axial stress vanishes at the fluid equilibrium spin. A cross-section receives $F_{j-1/2}-F_{j+1/2}$, which telescopes around the hoop. This closes momentum conservation. For a pressure head command $H_j$, a speed servo uses $v_j=(v_0^2+H_j/f)^{1/2}$ and a local tachometer. Linearization gives $\delta v_j=H_j/(2fv_0)$. Spreading the finite force difference uniformly through each axial cell multiplies the baseband admittance by $\operatorname{sinc}^2(k\Delta s/2)$, with $\operatorname{sinc}(z)=\sin(z)/z$. Any weak coupling, backflow through sparse grids, unbalanced DC tension, or finite acoustic response changes this plant.

Each section senses its mean circumferential strain $h/a$. Exterior radial gravimetry on the displaced surface measures $\delta g/g_0=(2xI_0K_1-1)h/a$, so the distinction matters when calibrating a gravity channel. The reference run uses the strain channel, with independent fractional RMS noise $10^{-9}$ in a 1 s average (2.12 cm equivalent range). At the fastest wavelength that corresponds to a fractional gravity noise $\sigma_{\delta g/g}=7.18\times10^{-10}$ at the displaced surface. A two-state continuous-time Kalman filter integrates a constant-velocity prior with white acceleration to estimate $h,\dot h$. It is local to each sensor. A sensor with innovation $e=y-\hat h$ updates $\dot{\hat h}=\hat v+L_1e,\ \dot{\hat v}=L_2e$ with $L_1=0.05657$ s⁻¹, $L_2=0.00160$ s⁻². Track strain and gradient estimates need to be coherent around the poloidal section.

The commanded head is $K_h\hat h+K_v\hat v$ averaged over two consecutive length-24 box stencils (99.5%) plus a direct tap (0.5%). The symmetric triangular stencil spans 23 neighbors in each direction, at most 20.61 Mm or 0.090 fastest wavelengths away. Only the differences of these heads drive the fluid. Link speeds track commands with a 2 s servo time and an explicit 9.733 s pure delay, comprising 0.77 s of signaling/actuation and one full ballast flight of 8.963 s. These hardware figures specify the assumed device. They have not been demonstrated at this scale.

The fastest-mode two-state regulator and local observer use continuous algebraic Riccati equations. Time is scaled by $T=(4\pi G\rho)^{-1/2}$ and head by $H_0=a/T^2$ per metre. In these coordinates the regulator minimizes the integral of $q^2h^2+(T\dot h)^2+(H/H_0)^2$. The code searches $q$ and $f$ for the lowest stationary electrical dissipation in this family. The constraints include a 20% static gain margin at the cylinder fundamental, a 10% margin above the matched toroidal $m=2$ threshold (334.17 m s⁻²), a 12-standard-deviation pressure envelope and the ripple criterion. The minimum is at the toroidal gain floor, $K_h=367.58$ m s⁻², $K_v=3.1562\times10^5$ m s⁻¹. Spatial Fourier transforms diagonalize the analysis. The deployed gains and stencil are fixed local coefficients.

## Excitation and spatial scope

The weather load is an assumed 1 kPa RMS *circumference-averaged* pressure, exponentially correlated over one minor radius and 600 s in time. For impulses the model uses a mass flux of $10^{-15}$ kg m⁻² s⁻¹ of $10^{-6}$ kg grains traveling at 20 km s⁻¹, Poisson in area and time, with full radial momentum deposition. It subtracts the mean impact pressure. Dividing an impulse by the cell's $1.19\times10^{14}$ m² free surface gives its contribution to the bead mode. This averaging keeps high-angular-order local craters outside the smoothness specification. Either input spectrum can differ from conditions on a particular ring.

The spatial covariance integral covers the azimuthal fundamental through the cell Nyquist wavenumber, $ka\simeq74.2$. The $m=0$ volume-changing mode is excluded by conservation. Wavelengths down to two grid spacings are represented as a band-limited field. Higher-frequency aliases of discrete grid forces and nonaxisymmetric weather require additional plant models. The straight-cylinder expansion has a controlled geometric scale separation at the fast bead and loses it when $m$ is of order unity. A separate matched toroidal model tests the slow poles of those modes and sets the gain floor. The covariance table uses cylinder response functions. [Matched global modes](ring_global_control.py)

The program solves each mode's Lyapunov equation, sums the stationary covariances, compares two quadrature resolutions and compares first- and second-order Padé delay realizations. For the actual exponential delay it also forms the characteristic equation $P(s)+Q(s)e^{-s d}=0$. For each checked $k$ it verifies the zero-delay poles, solves $|P(i\omega)|^2-|Q(i\omega)|^2=0$ as a real polynomial in $\omega^2$, and obtains the first delay crossing from phase. Across the wavenumber mesh the least delay margin was 50.77 s near $ka=2.62$. This is a numerical search in $k$ with exact temporal crossing equations.

## Operating point and power

| Steady quantity | Result |
|---|---:|
| RMS ripple / radial speed | 0.03023 m / $6.524\times10^{-5}$ m s⁻¹ |
| RMS commanded specific pressure / rate | 5.901 m² s⁻² / 0.9075 m² s⁻³ |
| Ballast fraction / inventory | $3.727\times10^{-8}$ / $1.008\times10^{24}$ kg |
| Absolute ballast flux crossing each cut, both directions | $5.253\times10^{15}$ kg s⁻¹ |
| RMS modulation of that absolute flux | $4.158\times10^{13}$ kg s⁻¹ |
| RMS **signed fluid** line flux across each cut | $2.183\times10^{13}$ kg s⁻¹ |
| RMS ballast speed variation | 792 m s⁻¹ |
| Turnaround / AC drive / station standby | $5.626\times10^{27}$ / $1.495\times10^{27}$ / $2.142\times10^{11}$ W |
| **Electrical loss for the entire ring** | **$7.121\times10^{27}$ W ($18.60\,L_\odot$)** |

Throughputs refer to one cross-section. Each counterstream returns the same mass as its partner carries forward. By mass conservation the signed fluid flux for a mode is $2\lambda\dot h/(ak)$ in amplitude, with the spatial quadrature phase. A link supplies $5.25\times10^{20}$ N of bias force at either end, plus RMS modulation $\lambda H_{\rm rms}=8.32\times10^{18}$ N. The adjacent difference supplies the required force on each fluid cell. The DC reaction ties see an equivalent cross-sectional pressure of 0.373 MPa. Even at an assumed allowable *specific* tension of $10^7$ J kg⁻¹ their minimum inventory is another $3.73\times10^{-5}$ of the ring mass. The track, fluid-coupling vanes and tension-servo masses would add to this. Curvature contributes an outward acceleration $H/b$ from the varying compressive member.

The sizing model assigns a $10^{-5}$ irrecoverable fraction of shuttle kinetic energy per turnaround, one turnaround per $\Delta s/v$. The loss is $P_{\rm turn}=(10^{-5}) f M\langle v^3\rangle/(2\Delta s)$, expanded to second order in the small pressure variations about $v_0$. A drive with force constant $K_F$, electrical resistance $R_e$, and moving module mass $m_e$ draws $I^2R_e$ at force $K_F I$. The assumed reflected loss coefficient is $\chi=m_eR_e/K_F^2=0.1$ s, giving $P_{\rm drive}=\chi f M\langle\dot v^2\rangle$ for AC speed correction. Both coefficients represent input electricity including refrigeration at the assumed operating point. The nominal 10 kW of standing electrical load per section adds little here. The magnitude of the mean mechanical power exchanged with the fluid is bounded by $2 M H_{\rm rms}\dot h_{\rm rms}/a=9.84\times10^{20}$ W. Thermal rejection is a design constraint in its own right. Dissipating the electrical bill uniformly on the free surface would give 2.79 MW m⁻², equivalent to a blackbody temperature near 2,648 K. A cold fluid ring with these parameters requires remote heat rejection. Magnetic strength, heat export, and high-pressure fluid constitutive behavior are hardware dependencies outside the model.

The pressure and velocity covariances are a stationary $\mathcal H_2$ calculation. Doubling the spatial quadrature order changes the five reported RMS quantities by at most 0.040%, and changing the delay approximation from first to second order changes them by at most 0.030%. Gaussian noise precludes an absolute displacement guarantee for every realization and all time. For one year starting in the modeled stationary state, a Rice level-crossing bound applied to the weather/sensor response gives probability below $10^{-143}$ for a 0.9 m excursion anywhere in the spatial band. A $16\times$ oversampled azimuth grid and the trigonometric Bernstein inequality cover inter-grid peaks. Centered impacts contribute $3.25\times10^{-19}$ m RMS. Applying $\mathbb E[\sup h^2]\leq \mathbb E[h^2(0)]+2T_{\rm obs}\sigma_h\sigma_{\dot h}$ bounds the probability of a separate 0.1 m impact excursion by $1.47\times10^{-21}$. The actuator is sized to remain inside the range $|H|\leq0.19 f v_0^2$ (speed within 10% of bias). Its modeled probability of leaving that range anywhere on the ring during the same year is below $1.6\times10^{-12}$. These are tail estimates for the linear closed loop, conditional on its input spectra, operating hardware and selected spatial band. Startup, actuator outages and individual impacts visible on local terrain need different specifications.

Run the standalone script to print these results, or change the assumed weather and sensor levels with its command-line options. The JSON records the reference calculation. [Solver](ring_control.py) · [Reference output](ring_control.json)
