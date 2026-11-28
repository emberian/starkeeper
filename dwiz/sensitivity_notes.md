# What changes when neutron captures can pass iron-56?

This comparison follows the pure-hydrogen feed around a $6\times10^{30}$ kg hole at $\dot m=3\times10^{12}$, $\alpha=0.01$, and spin 0.9. The disc structure uses $Y_e=0.5$. The reacting material evolves its own $Y_e$. At $r=57GM/c^2$ the wind starts at $1.3062\times10^{10}$ K and $4.1450\times10^8$ g/cm³. Its prescribed expansion time is three local dynamical times, 0.01872 s. The wind reaches the 100 MK kinetic endpoint about 2.43 s after launch, so reported isotopes can subsequently undergo radioactive decay. All model choices, including free-nucleon weak equilibration above 8 GK, are shared by the two trajectories. The published 88-species network ends at mass number 56. The enlarged network fills contiguous calcium-through-germanium isotope bands, reaches mass number 76, and includes 215 species and 2,189 linked rates. This changes both the accessible neutron-rich isotopes below $A=56$ and the capture paths above it. The comparison measures their combined effect. [Isotope ranges and calculation](sensitivity.py)

## A controlled comparison at the 8 GK switch

Hold the electron fraction at the original wind's $Y_e=0.42649244$ and compare the two equilibrium bases at identical density and temperature. At 8 GK the density is $9.523\times10^7$ g/cm³, where the kinetic network resumes. The original equilibrium basis assigns 47.66% of the mass to $^{56}$Fe. Extending the basis reduces that to **0.06633%** while increasing the mass fraction with $A\ge12$ from 48.57% to 64.79%. This difference arises before taking even one kinetic freeze-out step. At 4 GK the small-basis result nearly saturates the charge ceiling for a mixture of iron-56 and free neutrons, $X(^{56}\mathrm{Fe})=56Y_e/26=0.91860$. It leaves 8.14% of the mass in free neutrons. The enlarged basis binds nearly all of those neutrons and leaves $X_n=1.16\times10^{-5}$.

| $T$ (GK) | $X(^{56}\mathrm{Fe})$, 88 nuclei | $X(^{56}\mathrm{Fe})$, 215 nuclei | $X(A>56)$, 215 nuclei |
| ---: | ---: | ---: | ---: |
| 8 | 0.47660 | $6.633\times10^{-4}$ | 0.18061 |
| 6 | 0.90973 | $1.671\times10^{-5}$ | 0.36133 |
| 4 | 0.91860 | $3.181\times10^{-7}$ | 0.72264 |

The 6 and 4 GK rows continue the *equilibrium* calculation at fixed $Y_e$ along $\rho\propto T^3$. At 4 GK the extended equilibrium basis places 41.74% of the mass in $^{66}$Ni. An independent 717-species equilibrium basis reaching zirconium and $A=100$ gives 41.24% for that isotope, $X(A>56)=0.72229$, and $X(^{56}\mathrm{Fe})=3.387\times10^{-7}$. At the 8 GK restart the extended and wide bases differ by 0.00012 in $X(A\ge12)$. Expansion and reaction times decide whether a cooling wind actually reaches that distribution. [Matched equilibrium states](sensitivity_nse.csv) · [pynucastro equilibrium and direct integration](https://pynucastro.github.io/pynucastro/NSE-direct-integration.html)

## Reproducing the comparison

From the `dwiz` directory, generate the control with `python build_network.py baseline`. Run `python sensitivity.py --build extended --compare baseline extended --prefix sensitivity` to compute both kinetic trajectories. Generate the fixed-charge equilibrium comparison with `python sensitivity_nse.py yield_table.csv`. The kinetic calculation uses the generated C++ rates, an analytical abundance Jacobian and SciPy BDF during infall and wind freeze-out. The scalar weak evolution on the hot equilibrium segment uses Radau with the derivative of the constrained NSE composition. Every kinetic run checks baryon conservation and positivity. The independent Python neutron-decay table gives the charge-changing flux for a test mixture of free neutrons and helium, and a baryon-neutral perturbation checks the Jacobian.
