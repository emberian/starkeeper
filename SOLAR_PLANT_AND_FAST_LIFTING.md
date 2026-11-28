# Heat, mass loss, and the seismic record of stellar husbandry

## Which Sun?

The transfer experiment asks how a solar-age, initially one-solar-mass model responds to a small change in absorbed power or mass loss. The stripping experiment follows the same model far outside that linear regime. The seismic experiment starts the Wave 1 isoluminosity controller much earlier, at 2 Gyr, and compares its 8.5 Gyr descendant with natural stars. These choices matter physically. A derivative measured at one mass, composition and age need not describe a star that has lost half its mass.

The experiments use MESA r26.04.1 with $Z=0.0142$, $Y=0.2703$, mixing-length parameter 1.90 and `pp_extras.net`. In particular, the solar-age model has its own radius, luminosity and thermal time. The natural time against which to compare inferred relaxation times is

$$
t_{\rm KH}=\frac{G M^2}{R L_{\rm surf}}.
$$

A Kelvin–Helmholtz time is an energy divided by a luminosity. A thermal pole is inferred from the frequency dependence of a particular input and output. Even a precisely known $t_{\rm KH}$ therefore leaves open which parts of the star couple to a given experiment.

The open-loop measurements use $u_H=L_{\rm ext}$ in $L_\odot$ and $u_M=|\dot M_{\rm lift}|$ in $M_\odot\,{\rm yr}^{-1}$. A positive $u_M$ removes mass. Photospheric deposition is interior to the outermost luminosity face, so $L_{\rm surf}$ includes the reprocessed heat. The orbital reactor is external. It contributes light to the modeled star only through the specified downward heat leakage. All powers in watts use $L_\odot=3.828\times10^{26}\ {\rm W}$.

A two-face Beer–Lambert kernel distributes the prescribed power in cell mass. If $y$ denotes the exterior column, the cell between $y_a$ and $y_b$ receives power proportional to $\exp(-y_a/\Sigma)-\exp(-y_b/\Sigma)$ with $\Sigma=10\ {\rm g\,cm^{-2}}$. MESA evaluates the radial derivatives during its implicit solve. The mass hook subtracts $u_M$ through `other_adjust_mdot` before MESA remaps the mesh and solves the stellar equations. A finite rectangular pulse uses the fraction of an accepted step that overlaps the forcing interval. This definition gives the prescribed injected energy or removed mass when a step straddles the pulse edge. [MESA source](plant_and_lifting/mesa_plant/src/run_star_extras.f90)

## The kept star and its progenitor at nearly equal luminosity

The Wave 1 feedback controller produced a star with $M=0.874752\,M_\odot$ and $L=0.982654\,L_\odot$ at exactly 8.5 Gyr. The original 2 Gyr star had $L=0.982111\,L_\odot$. Over those 6.5 Gyr the central hydrogen mass fraction fell from 0.54583 to 0.04095 and central density rose from 111.99 to 405.11 g cm$^{-3}$. The inherited composition profile changes the restoring force for a displacement and the acoustic speed in the burning core. [Stellar models](plant_and_lifting/seismic/stellar_models.csv)

| Quantity | Kept star, 8.5 Gyr | Progenitor, 2 Gyr |
|---|---:|---:|
| $R/R_\odot$ | 1.03641 | 0.96882 |
| $T_{\rm eff}$ (K) | 5644.95 | 5837.75 |
| Central mean molecular weight | 1.25235 | 0.70385 |
| $c(0)$ (km s$^{-1}$) | 450.08 | 538.30 |
| Radius of maximum sound speed, $r/R$ | 0.0913 | 0 |
| $\Delta\nu_0$ at the star's own $\nu_{\max}$ (μHz) | 122.415 | 144.105 |
| $r_{02}$ at a common frequency of 2465.90 μHz | 0.04363 | 0.09835 |
| Median consecutive dipole period spacing, 35–100 μHz (s) | 786.98 | 1948.99 |

The kept core is hotter ($17.95$ versus $14.63$ MK), yet sound travels more slowly at its center. On the actual pulsation grid $c=(\Gamma_1P/\rho)^{1/2}$ rises to 488.73 km s$^{-1}$ at $0.0913R$ before falling outward. The progenitor has its maximum at the center. The integral $\int_0^{0.2R} (dc/dr)\,dr/r$ changes sign, from $-1.072\times10^{-3}$ to $+1.259\times10^{-3}\ {\rm s}^{-1}$. By contrast the acoustic travel times $\int_0^R dr/c=3379$ and 3950 s predict large separations of 147.98 and 126.59 μHz. They capture the direction of the measured large-separation shift. [Sound-speed integrals](plant_and_lifting/observations/acoustic_integrals.csv) · [Mode separations](plant_and_lifting/gyre_comparison.csv)

At 2465.90 μHz the difference in $r_{02}$ is 0.05472. Propagating individual Kepler frequency errors from 16 Cyg B gives a single-order uncertainty of 0.000642. Rescaling the dipole precision at maximum power to 0.2 μHz gives 0.00297 for this order. Even the second assumption separates these two structures, whose effective temperatures also differ by 193 K. Stellar age, composition and prior mass loss can change the same quantities. Attribution of an observed difference to engineered mass loss requires testing the natural comparison population. [Precision by radial order](plant_and_lifting/observations/ratio_precision.csv)
