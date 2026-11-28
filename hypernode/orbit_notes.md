# A compact brown-dwarf inventory

The catalogue places exactly one solar mass in sixteen equal objects. Initially circular, coplanar orbits group adjacent leaves by twos, then by fours, eights and sixteens. Each terminal object has mass 0.0625 solar masses and an assumed radius of 0.10 solar radii. Their mutual gravity supplies the binding. Depositing a central engine or drawing down individual leaves changes this initial-value problem. Conversion and transfers need a new trajectory. The Cartesian leaf states and fifteen relative Kepler elements determine the same initial condition in AU, years and solar masses, with model gravitational constant $G=4\pi^2$. [Leaf catalogue](orbit_catalogue.csv) · [Binary nodes](orbit_nodes.csv)

Within tier $l=0,1,2,3$, binary $j$ has $a=0.020(6^l)(1+0.012j)$ AU. The widths range from 0.020–0.02168 AU at the bottom to 4.32 AU at the top. Four tiers suffice because each tier doubles the stored mass. The ratio 216 of widest to narrowest separation is a real cost of this design. Continuing the same construction down to small planets would add factors of six per tier. The slight size differences break exact equality between sister periods, although near-commensurate combinations can remain. The extreme initial periods are 0.0080 and 8.979 years. The youngest, most inflated phase of a newly assembled brown dwarf requires its own radius and thermal evolution.

## Measuring the sixteen-body orbit

REBOUND advances all sixteen mutually gravitating material bodies in Cartesian space. The WHFast Hamiltonian split uses the library's ordinary Jacobi ordering. In a balanced tree some fast binaries appear in its interaction step. Every run uses a fixed step of $P_{\min}/80$ or $P_{\min}/160$, safe mode 0, corrector 11 and preservation of the unsynchronized integrator state. We synchronize for measurements, reconstruct both child centres of mass at every node, and calculate relative two-body osculating $a$ and the eccentricity vector directly from their separation and velocity. Each leaf has semimajor axis $a/2$ about its immediate pair centroid, with the same eccentricity as its partner. A leaf orbit about the total barycentre has several frequencies, so it has no single Keplerian semimajor axis. An all-pair separation guard at $4R_{\rm BD}$ runs every integration step, twice the contact separation. The recorded min/max element ranges are synchronized samples. [WHFast implementation](https://doi.org/10.1093/mnras/stv1257) · [Integrator options](https://rebound.hanno-rein.de/integrators/whfast/) · [Orbit statistics](orbit_integrations.csv) · [All node extrema](orbit_extrema.csv) · [Individual leaves](orbit_leaf_extrema.csv)

Over 30,000 shortest periods (26.73 outer periods), an independent adaptive IAS15 run took 1,136,661 steps, retained total energy to $1.11\times10^{-13}$ relative at the sampled times, reached $e=0.04535$, and measured a minimum separation of 0.019523 AU. Compared at 4,712 common epochs, the greatest discrepancy between the per-node **eccentricity maxima** was 0.00213 at $P_{\min}/80$ and 0.000886 at $P_{\min}/160$. The greatest discrepancy in any sampled semimajor-axis extremum was respectively 0.000418 and 0.000537 times that node's initial semimajor axis. Sampled maximum energy error fell from $2.52\times10^{-5}$ to $6.25\times10^{-6}$. At 400 shortest periods with denser sampling the corresponding eccentricity discrepancies were 0.00220 and 0.000762. Different accumulated phases affect finite-sample extrema. These comparisons test the scale of the orbital envelopes. [IAS15](https://doi.org/10.1093/mnras/stu2164)

## Which stability inequalities apply?

At each nonterminal binary we resolve both possible inner children. Mardling & Aarseth's equation 90 gives a critical exterior pericentre in units of the inner semimajor axis,

$$C(e,q)=2.8[(1+q)(1+e)/(1-e)^{1/2}]^{2/5}.$$

Here $q=1$ for every projection. Their binary–binary prescription multiplies this by $1+0.1\min(a_1/a_2,a_2/a_1)$ at zero inclination, with the wider child governing. We evaluate both child inequalities and use 1.1 as an upper bound on the correction when combining sampled extrema. The original paper describes the correction as empirical even for quadruples. Applying it recursively to the top two tiers is an extrapolation. The familiar $2\sqrt{3}$ mutual-Hill-radius spacing assumes two small planets orbiting one dominant mass. This catalogue consists entirely of comparable-mass binaries. [Mardling & Aarseth 2001, §§4.1–4.2](https://adsabs.harvard.edu/pdf/2001MNRAS.321..398M) · [Petit, Laskar & Boué 2018](https://doi.org/10.1051/0004-6361/201833088)

A finite-mass Hill check is possible for each *projected* triple. Collapse the exterior sister subtree to its monopole and resolve the two child centroids inside the binary under test. In their centre-of-mass frame let $E<0$ be total Newtonian energy, $J$ angular momentum, $I=\sum m_i r_i^2$, and $U=\sum_{i<j}Gm_i m_j/r_{ij}>0$. Sundman's inequality, optimized over scale at fixed shape, requires $I U^2\ge -2EJ^2$. A sufficient condition that the tight pair cannot exchange partners in this isolated triple is that $-2EJ^2$ exceeds all three collinear Euler saddle values of $I U^2$. We minimize $I U^2$ at unit end-to-end separation over the position of the middle body in each ordering. Its midpoint gives a conservative upper bound on each minimum. The initial ratio uses the actual Cartesian energy, including the angle-dependent potential. These triple energies and angular momenta are exchanged with the rest of the actual sixteen-body system. [Marchal 1984](https://www.sciencedirect.com/science/article/pii/0094576584900821) · [Donnison 2010](https://academic.oup.com/mnras/article/406/3/1918/978194)

We also bound the Hill margin conditional on the measured ranges of all osculating elements. For equal inner masses $m,m$, outer mass $2m$, relative inner apocentre bound $r_{\max}$ and exterior pericentre bound $R_{\min}$, Jensen's inequality gives

$$-E\ge \frac{Gm^2}{2a_{\max}}+\frac{G(2m)^2}{2A_{\max}}-\frac{G(2m)^2 r_{\max}^2}{8R_{\min}^3}.$$

The mean inverse distance from the outer body to either inner mass is at least $(R^2+r^2/4)^{-1/2}$. Coplanar prograde angular momentum adds directly. Each binary contributes at least $\mu\sqrt{GM a_{\min}(1-e_{\max}^2)}$. For the gap between finite surfaces, start with the terminal radius. The equal-mass barycentric extent of each subtree is half its relative apocentre bound plus the larger of its two child extents. Subtract both child extents from the parent's pericentre bound. Applying this recursion at all fifteen nodes covers all 120 pairs. [Hierarchy checks](orbit_stability.csv)

## What a material brown dwarf changes

In isolation, the circular quadrupole gravitational-wave coalescence time of the tightest pair is

$$t_{\rm GW}=\frac{5c^5 a^4}{256G^3m_1m_2(m_1+m_2)}=1.052\times10^{14}\ {\rm yr}.$$

Holding the isolated evolution law fixed would shrink its separation by 2.47% in $10^{13}$ yr. Shrinking the whole catalogue at fixed masses brings this pair to its isolated merger boundary at $a_{\rm in}=0.0111$ AU or $a_{\rm out}=2.40$ AU. Eccentricity, internal tides, resonant passage, spins and mass changes alter the actual inspiral. [Peters 1964](https://doi.org/10.1103/PhysRev.136.B1224)

Even a circular osculating catalogue has time-dependent physical tides. A separate IAS15 integration sampled the forcing by all fifteen neighbours at 20,480 midpoints spaced by $P_{\min}/16$. For leaf $i$, $E=\sum_{j\ne i}Gm_j(3\hat n\hat n^{\mathsf T}-\mathbf{1})/r_{ij}^3$ is the Newtonian tidal tensor. The potential Love number $k_2$ and constant time lag $\Delta t$ give body-frame equilibrium-tide heating

$$\langle P_i\rangle=\frac{k_2\Delta t\,R^5}{6G}\left\langle\left\|\dot E-\Omega [J_z,E]\right\|_F^2\right\rangle.$$

Here $J_z$ generates rotations about the orbital normal. We differentiate the tensor analytically using the REBOUND positions and velocities, then minimize this quadratic over a single constant aligned spin per leaf. For one synchronized circular companion the formula vanishes. With a small free eccentricity it recovers the usual leading power per body, $(21/2) k_2\Delta t\,Gm'^2R^5 n^2e^2/a^6$. The optimized spins in the full hierarchy span 0.986–1.014 times the nominal binary frequency. Heating per leaf is $(2.59\text{–}6.18)\times10^{18}$ W, at $k_2\Delta t=1$ s. The two half-window means expose finite-time variation. [Hut 1981](https://ui.adsabs.harvard.edu/abs/1981A%26A....99..126H/abstract) · [Heller et al. 2010](https://faculty.washington.edu/rkb9/publications/hjbgh10.pdf) · [Heating by leaf](orbit_tides.csv)

The pair binding energy divided by the summed heating is $(4.37\text{–}9.84)\times10^{11}$ yr for that lag. Requiring this instantaneous energy budget to last $10^{13}$ yr gives the tightest condition $k_2\Delta t\lesssim0.0437$ s. Free eccentricity can damp, angular momentum can move between tiers, brown-dwarf radii can contract, and spins and mode dissipation can evolve. A merger time would require evolving them. The geometrically scaled family supplies an inverse design rule. At fixed masses, radii and lag, rescaling every separation by $s$ changes the tensor derivative as $s^{-9/2}$, heating as $s^{-9}$, and binding energy as $s^{-1}$. The corresponding minimum outer size is $4.32[k_2\Delta t/(0.0437\,{\rm s})]^{1/8}$ AU. Compare that lower size with the upper size from stellar encounters before choosing a Galactic orbit.

## Reproducing the integrations

Use Python 3.12 with REBOUND 5.2.3, NumPy, SciPy and Matplotlib. From the directory containing the scripts, run the catalogue generator, then run the eight named trajectories. Each case has a distinct output prefix, so they can run independently. The analysis combines their tables and uses the finer long trajectory for the catalogue margins. The last command computes the material-tide diagnostic in a separate integration.

~~~sh
python orbits.py --catalogue
for case in short80 short160 ias15 check80 check160 check_ias15 long long160
do
    python orbits.py --case "$case"
done
python orbit_analysis.py
python orbit_tides.py
~~~
