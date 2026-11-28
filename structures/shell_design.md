# How large a 1 g shell can the material carry?

A centered shell with a structural depth of 1% of its outer radius carries its weight and a 10% payload to **12.5 km diameter in S355 steel, 162 km in sintered SiC, and 275 km in bulk diamond** in the modeled imperfection family. Steel yields, SiC buckles, and diamond reaches its compressive limit. A separate instability affects *all* of these sizes if the black hole and shell can move relative to each other.

## Why centering changes the answer

Let the outer structural radius be $R$, measured before elastic contraction, and choose $GM_{\rm BH}=gR^2$. A perfectly spherical shell has constant gravitational potential throughout its cavity. Translating it rigidly relative to the hole therefore costs zero energy, to all orders while the hole stays inside. If $T$ is this displacement and $K$ the consistent stiffness of the loaded equilibrium, $T^TKT=0$. Yet $KT\ne0$. Translation changes the central force on each material point, and the resulting dipolar tidal load has nonzero projection on an elastic deformation. A positive-semidefinite symmetric $K$ would require $KT=0$. There is a negative-stiffness direction for every finite elastic stiffness and nonzero central mass. For a distorted shell, the gravitational potential in its empty cavity still obeys Laplace's equation and cannot have a strict local minimum there.

Thus **no free passive diameter has both structural stability and restoring centering** under these assumptions. The table gives the more practical material limits when relative translation is controlled. The finite-element Legendre calculation actually resolves the degree-one mode, including its exactly neutral rigid-translation limit at zero load. The active example below closes this loop. [FE formulation, benchmarks and branches](shell_fem.md)

## Load capacity with centering

The design family fixes $R/t=100$. The budget is the whole wall depth, with an attached inert outer skin of mass 0.10 times the structural mass. At outer area $4\pi R^2$, a solid wall has structural areal mass $\rho t[1-t/R+(t/R)^2/3]$. Both foam sections use two $0.05t$ faces surrounding a $0.90t$ core and the same depth budget. Effective core density and modulus are $0.05\rho_f$ and $0.0025E_f$. The ribbed variant replaces foam by solid annular webs. Each material uses two stress-free initial shapes, an eigenmode-affine defect and a pair of localized pole dimples, both $0.1t$ deep. The smaller first-failure diameter governs. The companion FE study resolves the amplitude and aspect-ratio dependence. [Nonlinear shell mechanics](shell_fem.md)

| Material or section | $E/\rho$, MJ/kg | $\sigma_c/\rho$, kJ/kg | Elastic buckling diameter, km | First material or stability limit, km | First event |
|---|---:|---:|---:|---:|---|
| S355 structural steel | 26.8 | 45.2 | 34.9 | 12.5 | von Mises yield |
| Ti-6Al-4V | 25.7 | 187 | 34.1 | 33.2 | von Mises yield |
| Reaction-bonded B₄C/SiC | 123 | 1,018 | 153 | 153 | Buckling |
| Sintered SiC | 130 | 1,238 | 162 | 162 | Buckling |
| CNT/epoxy coupon surrogate | 9.64 | 148 | 12.6 | 12.6 | Buckling |
| Graphene oxide/glass/epoxy coupon surrogate | 13.2 | 129 | 17.2 | 17.2 | Buckling |
| Bulk polycrystalline diamond | 285 | 1,140 | 351 | 275 | Face compression |
| Diamond/foam sandwich | 285* | 1,140* | 329 | 42.4 | Core crush |
| Ribbed diamond/foam sandwich | 285* | 1,140* | 264 | 11.8 | Core crush at web |

\* Face properties. All diameters include the actual foam/web mass. The sharp solid-to-foam interfaces make the last local stress sensitive to the web radius, mesh and bonding detail. These are continuum failure-onset estimates at room temperature and nominal material strengths. A factor of safety, crack population, joints, directional layup, bond failure and non-axisymmetric dimple buckling would require a specified design. The computed shell-plus-payload mass is at most $4.50\times10^{-4}M_{\rm BH}$ at the listed limits. The gravity model includes the hole alone. Shell gravity becomes significant far beyond these limits at the upper end of the diameter grid.

Geometric similarity lets the same nonlinear branch answer the radius sweep without rerunning geometrically identical meshes. Each state gives $\Lambda=g\rho_f R/E_f$, tangent stability and through-thickness stresses. The code locates the first zero of the tangent and interpolates the first crossing of a stress cap *along the initially stable branch*. At fixed shape, a critical $\Lambda_*$ gives $D_{\max}=2E_f\Lambda_* /(\rho_f g)$. Metals use equivalent stress, while brittle grades use compressive and tensile principal stresses. The solar-system scale does not change this conversion. [1–100,000 km sweep](shell_design_sweep.csv) · [Material thresholds, strength sensitivity and active budgets](shell_design.json)

- **Metals.** Steel uses $E=210$ GPa, $\rho=7850$ kg/m³ and 355 MPa yield, corresponding to the thin S355 plate grade. Ti-6Al-4V uses $E=113.8$ GPa, $\rho=4430$ kg/m³ and 830 MPa yield. We assume equal tensile/compressive von Mises yield and ideal load transfer between plates. [SSAB S355 plate](https://www.ssab.com/-/media/files/en/zero/data_sheet_2423_ssab_s355k2n_zero_2025_01_21.pdf) · [ECSS Ti-6Al-4V table D-11](https://ecss.nl/wp-content/uploads/2023/02/ECSS-E-HB-32-23A-Rev.1%286February2023%29.pdf)
- **Carbides.** Schunk reports $350$ GPa, $2850$ kg/m³, and $2.90$ GPa compressive strength for reaction-bonded B₄C in SiC. We assign a 100 MPa tensile ceiling to this grade. Sintered SiC uses $410$ GPa, $3150$ kg/m³, 3.90 GPa compression and 250 MPa tension. Both are represented on the $\nu=0.17$ FE branch. The listed SiC coupon value is 0.16. [Schunk CarSIK-B₄C](https://www.schunk-group.com/technical-ceramics/en/materials/boron-carbide) · [Calix sintered SiC](https://www.calixceramics.com/materials/sintered-silcon-carbide/)
- **Nanocarbon laminates.** Kim et al.'s CNT-CoF/epoxy compression tests give $13.1$ GPa actuator-based modulus, $201.6$ MPa strength and $1359$ kg/m³. For a graphene oxide-modified glass/epoxy laminate, the rounded scenario uses $25$ GPa and $245$ MPa from the measured range and an assumed density of $1900$ kg/m³. Using these coupon inputs in both surface directions and $\nu=0.30$ defines two isotropic surrogates. Directional stiffness, shear failure and delamination would require specimen layup data. [NASA TM-20250008896, tables 1–2](https://ntrs.nasa.gov/api/citations/20250008896/downloads/NASA-TM-20250008896.pdf) · [Rafiee et al., table 3](https://publications.polymtl.ca/61964/1/2025_Rafiee_Compression_Impact_Residual_Strength_Impact.pdf)
- **Diamond and foam.** Bulk CVD measurements span $986$–(1079) GPa. We use $1.0$ TPa, $3510$ kg/m³, $\nu=0.10$, a 4 GPa polycrystal compressive ceiling and a conditional 250 MPa tensile cap. The model assigns the foam a crushing plateau $0.30(0.05)^{3/2}(0.5\,\mathrm{GPa})=1.68$ MPa, based on bending of struts with a 0.5 GPa flexural limit. This is a *design assumption* for a hypothetical diamond foam. Its strength and the web details strongly affect the answer. [Measured bulk CVD diamond properties](https://doi.org/10.1016/0925-9635%2894%2990176-7) · [NIST polycrystalline strength ranges](https://srdata.nist.gov/CeramicDataPortal/Scd/Z00095)

Miller specifies a **10 km outer diameter, two 10 m diamondoid faces and a 180 m foam core**. The 1 g hilltops are 5,200 m from the hole. Their implied $3.973\times10^{18}$ kg hole produces $1.0816g$ at the structural surface. With his proportions $R/t=25$, our foam assumption gives a first crush at 8.22 km for exactly 1 g at the structure. Elastic buckling lies far above the published size. The computed peak core compression at the published dimensions and hilltop gravity is **2.21 MPa** against the assumed 1.68 MPa plateau. Refining the mesh shifts the inferred crush-load crossing by 0.25% here and 0.31% in the ribbed shell. [Miller's article](https://www.orionsarm.com/eg-article/52faf68bdaa6d)

## Active support with a finite mass and power budget

Consider a **300.2 km diameter SiC shell**, 1,501 m deep. The operating load is $1.10$ times the round FE bifurcation load. Degrees 15 through 22 have growing shape modes. The fastest, degree 19, grows as $e^{0.0337t}$ for time in seconds. For degree $l\ge2$, let radial displacement be $wP_l(\cos\theta)$. The curvature signal is $c_l w$, with $c_l=[l(l+1)-2]/r^2$ at midradius $r$. Opposed piezoelectric layers apply a bending moment per unit width governed by

$$
 (1+\tau s)M_l=-D_a(1+t_v s)c_l w_l .
$$

Outer and inner moment arms react against each other. Local curvature and curvature rate provide the feedback. A one-pole actuator has a **0.107 Hz bandwidth**, $t_v=29.6$ s, $D_a=0.310D$, and a twelve-samples-per-wavelength pitch of 3.48 km for the shortest open-loop unstable wave. On a sphere each azimuthal orientation shares the degree's eigenvalue.

For a finite-element sensor matrix $C$ with work-conjugate actuator $C^T$, static control adds $D_a C^TC$ to the tangent. With $t_v>\tau$, the remaining dynamic part is positive-real damping since $D_a(1+t_v s)/(1+\tau s)=D_a+D_a(t_v-\tau)s/(1+\tau s)$. The full round radial FE blocks for degrees 2–50 have minimum controlled $\omega^2\rho R^2/E=+0.0570$. The reflected meridian calculation also tests a genuinely descending equilibrium with a $0.1t$ eigenmode defect. At $0.99988$ of its first limit load the lowest local eigenvalue moves from $-0.0114$ to $+0.160$ in these units on engaging curvature feedback about that state. This shows local stabilization at an accessible reference shape. Finite-amplitude recovery after a snap and unrestricted asymmetric perturbations of the dimple remain open.

A 1.50 m degree-19 fabrication error requires a static moment equivalent to **14.65 MV/m** on the piezos alone, far above the assigned 0.50 MV/m ceiling. Mechanically locked titanium tension couples take 99% of this trim. Peak tendon stress including pretension is 486 MPa against an 830 MPa cap. The remaining DC field is 146 kV/m. For a 100 Pa polar-amplitude degree-19 harmonic load at 5.37 mHz, the reduced shell response is 9.90 mm peak and the AC field is 23.4 kV/m. These amplitudes use the low-frequency membrane-condensed shell impedance and the measured FE instability timescale. The uncorrected reduced model predicts a growth rate of 0.0279/s. FE checks include 2.61 GPa peak compression and zero tensile stress on the spherical structural branch, and 3.34 GPa compression and 20.5 MPa tension on the tested postfold branch. Trim bending and tendon pretension add at most 19.4 MPa to the round-shell stress estimate.

Each of the two piezo layers and two tendon layers has an equivalent thickness of $0.01t$. The electrical stacks are segmented and mechanically isolated from the steady shell strain. Their combined areal mass is 7.77% of structural mass, with another 1% assigned to centering ballast. This leaves 1.23% for mounting, sensors, power electronics and payload within the FE's 10% allowance. Load transfer uses the full opposed-skin lever arm. Production-scale transducer lifetime, mounting capacity and structural acoustic losses are outside the active model.

| Steady supply or load, one stated shape disturbance | Value |
|---|---:|
| Leakage in both polarized layers, resistivity $10^{10}\ \Omega\,\mathrm m$ | 469 GW |
| Dielectric loss, $\epsilon_r=1800$ and $\tan\delta=0.015$ | 0.477 GW |
| Power electronics, 5% of 31.8 GVA capacitive turnover | 1.59 GW |
| Control electronics allowance, $0.1\ \mathrm{W\,m^{-2}}$ | 28.0 GW |
| Mechanical disturbance power absorbed | 0.119 GW |
| **Electrical supply including centering** | **499 GW** |

The Legendre mean-square spatial factor is $1/(2l+1)$ for unit polar amplitude. The sinusoidal drive has a further factor $1/2$. Leakage scales with squared DC field, so accuracy of the locked trim controls this budget. Mechanical power absorbed is heat from the external disturbance. The electrical calculation uses $d_{31}=175$ pm/V, $Y_p=66$ GPa and $\nu_p=0.31$, with nominal low-field material data extrapolated to the stated operating frequency. [Ceramic mechanical constants](https://www.bostonpiezooptics.com/ceramic-materials-pzt) · [Piezoelectric actuator loss and resistivity](https://piezo.com/pages/piezoelectric-actuators) · [Piezo material data](https://info.piezo.com/hubfs/Data-Sheets/piezo-PZT-5A_PZT-5H-material-properties.pdf)

### Centering the black hole

A rigid translation has zero curvature signal. Its FE-coupled dipolar instability grows at $6.96\times10^{-4}\ \mathrm{s^{-1}}$. Estimate the offset from angular and range measurements to probes near the hole. Adjust the ballast surface density by $b\cos\theta$ along the estimated displacement axis on an internal meridional guide network. Its field at the hole is $4\pi G b/3$, and the shell receives the equal and opposite force. With $x$ the shell's geometric center relative to the hole and $\Sigma$ the total carried and structural areal mass, the reduced low-frequency model is

$$
 \ddot x=\gamma^2 x-\beta b-\alpha\ddot b,\quad
 \beta=(1+M_{\rm BH}/M_{\rm supported})4\pi G/3,\quad \alpha=R/(3\Sigma).
$$

The last term accounts for the shell CM shift due to moved ballast. A second-order density servo tracks $b_c=k_px+k_v\dot x$ with 1.11 mHz natural frequency and damping ratio 0.7. All four coupled poles decay, the slowest at $1.09\times10^{-3}\ \mathrm{s^{-1}}$. For a 1 cm peak residual at 0.111 mHz, the needed density dipole is $0.0437\ \mathrm{kg\,m^{-2}}$ and peak equatorial flux is $2.15\times10^6\ \mathrm{kg\,s^{-1}}$, at just $49\ \mu\mathrm{m/s}$. A one-hour drag time and 90% efficient drive give a 0.501 MW upper bound for this centering cycle. Probe navigation and shape–ballast coupling at frequencies near the elastic modes need a more detailed implementation.

Run `python shell_design.py` beside the three FE tables. Running `python shellworld_fem.py --help` shows the FE regeneration options. [Design solver](shell_design.py) · [Active and passive results](shell_design.json)
