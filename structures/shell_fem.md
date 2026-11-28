# Shellworld load paths in a point-mass field

A 10 km outer diameter and two 10 m faces around a 180 m core imply $R/t=25$. Setting $GM=9.80665(5200\,\mathrm{m})^2$ gives $M=3.973\times10^{18}$ kg, $g=10.61\ \mathrm{m\,s^{-2}}$ at the structural outside and $11.51\ \mathrm{m\,s^{-2}}$ at the inside. The diameter survey sets 1 g at the structural outside. [Hawking's Not Here](https://www.orionsarm.com/eg-article/52faf68bdaa6d)

## Structural model

`shellworld_fem.py` uses curved, axisymmetric, biquadratic solid-shell elements. Each meridian element carries radial and tangential displacement at nine nodes. It resolves transverse shear, transverse normal stress and load transfer between layers. Scikit-fem generates the mesh, interpolation, gradients, boundary facets and quadrature. The physical mapping is analytic in angle even on a coarse mesh. A point at colatitude $\theta$ and depth $z\in[-t,0]$ starts at $r=R+z+d(\theta)$. Separate elements span each face and the core. Elements meet at both edges of each radial web in the ribbed section. Faces, core and webs have perfect bonds. [scikit-fem](https://scikit-fem.readthedocs.io/en/latest/)

Let $w,u$ be radial and meridional displacement. The meridional block and azimuthal stretch of the exact deformation gradient in the local spherical frame are

$$
F_2=\begin{pmatrix}
1+w_{,r} & (w_{,\theta}-u)/r\\
u_{,r} & 1+(u_{,\theta}+w)/r
\end{pmatrix},\qquad
F_{\phi\phi}=1+(w+u\cot\theta)/r .
$$

The comma-$\theta$ derivative holds physical radius fixed, so the implementation subtracts $d'(\theta)\partial_z$ from the angle derivative on its computational mesh. With $H=(F^TF-I)/2$, St Venant–Kirchhoff energy per reference volume is $\lambda(\mathrm{tr}\,H)^2/2+\mu H:H$. This is a small-material-strain elastic law with finite rotations. For the gravity residual and tangent, the code differentiates

$$
\Pi_g=-GM\int\frac{dm}{|\boldsymbol x|},\qquad
\boldsymbol x=(r+w)\hat e_r+u\hat e_\theta,\qquad
dm=2\pi\rho r^2\sin\theta\,dr\,d\theta .
$$

The same potential acts on attached dead mass integrated over the actual outer reference face. The faces, core and each web have their own density at each Gauss point. A 3-by-3 rule integrates each volume element, and three points integrate a surface face. Gravity always points to the central mass, including after meridional motion. A separate benchmark differentiates enclosed volume under uniform hydrostatic pressure, including the changing normal and area.

The dead skin adds 10% of structural mass, distributed uniformly per outer reference area. In the foam section each face occupies 5% of the depth. The remaining 90% has $E_c/E_f=0.0025$ and $\rho_c/\rho_f=0.05$. Face and foam have $\nu=0.10$. In the ribbed version, face material replaces the foam across annular, through-depth webs with 8% angular duty cycle and 22.5° pitch. Core strength, actual foam topology, adhesion and fabricated material quality would need independent characterization.

## Limit loads

An unloaded imperfection is stress free. The `eigen` profile uses the radial trace of the first perfect-shell tangent mode, normalized to maximum amplitude $\delta$, directed inward at the pole and extended radially through all layers. The `dimple` profile depresses each pole with Gaussian angular width $\sqrt{t/R}$ and peak $\delta$. Reflection through the equator allows the nonlinear calculations to use one hemisphere. The limit loads refer to this centered, axisymmetric, mirror-symmetric family. One-sided or nonaxisymmetric disturbances can encounter an earlier instability. Other defect widths, creep, large-volume brittle defects and shell self-gravity may change the capacity. If the shell carries comparable mass to the hole, the potential and the 1 g normalization require a coupled self-gravity calculation.

The perfect spherical branch is continued in its radial subspace. At each load, the full meridional tangent $K$ is assembled and the first zero of the smallest generalized eigenvalue of $(K,K_0)$ is located. Radial ribs break spherical symmetry, so the perfect ribbed shell follows its own nonlinear equilibrium. The arc-length predictor and Newton corrector use a plane normal to the previous tangent in the plane of load and pole deflection. The full equilibrium equations are enforced at every step. The code checks positive definiteness at each converged point, reduces the step at its first loss, interpolates that zero and continues onto the unstable branch. Following only pole deflection or the largest sampled load can skip the first instability on small-defect shells. Local stresses are Gauss-point extrema of the Cauchy tensor. A local allowable reached earlier caps the usable load. [Hutchinson, *Buckling of spherical shells revisited*](https://groups.seas.harvard.edu/hutchinson/papers/RevisitingSphericalShells-2016.pdf) · [Lee et al., experiments with controlled defects](https://dspace.mit.edu/entities/publication/4d4ad01f-b978-427b-ac17-d6ac5891c328)

For $R/t=100,\ \nu=0.30$, the perfect solid loses stability at $g\rho R/E=0.010660$, with degree 18. Computing $\kappa=g_\mathrm{crit}(d)/g_\mathrm{crit}(0)$ gives

| Defect height $\delta/t$ | Polar dimple | Eigenmode |
|---:|---:|---:|
| 0.001 | 0.990 | 0.970 |
| 0.01 | 0.939 | 0.882 |
| 0.10 | 0.706 | 0.600 |
| 0.30 | 0.487 | 0.377 |
| 1.00 | 0.307 | 0.383 |

The eigenmode column turns slightly upward at unit defect height. The lowest of the two computed capacities keeps falling with defect size. These are paths for two specified defect shapes, with no lower-bound guarantee for arbitrary imperfections.

At $R/t=100,\ \delta/t=0.1$, the diamond-face foam sandwich gives $g\rho_f R/E_f=0.00636$ (dimple) and 0.00567 (eigenmode). The annular-web variant gives 0.00501 and 0.00455 even though it loses a smaller fraction of its perfect-shell capacity. Here the added dead mass and its latitude dependence outweigh the added stiffness. The ribbed model's first mode contains several degrees, with the largest normalized Legendre projection at degree 4 on the primary mesh.

For the 10 km story geometry, the nominal diamond-face proxy $E_f=1\ \mathrm{TPa},\ \rho_f=3500\ \mathrm{kg\,m^{-3}}$ sees $g\rho_f R/E_f=1.86\times10^{-4}$. The refined $R/t=25$ dimple and eigenmode structural limits at $\delta/t=0.1$ are about 0.0101 and 0.00992. Those are centered elastic-limit ratios at the specified dead mass. With the 1.68 MPa foam crush allowable in [the material survey](shell_design.py), the eigenmode defect reaches local core failure at a load of only 0.000142. In that material model the story geometry exhausts its core-strength margin before reaching 1 g at the hilltops.

## Numerical checks and the dipole

* At $R/t=200,\ \nu=0.3$, uniform external pressure gives perfect $p/E=3.04614\times10^{-5}$. Zoelly's $2(t/R_m)^2/\sqrt{3(1-\nu^2)}$ at the midsurface radius $R_m=R-t/2$ gives $3.04133\times10^{-5}$, a 0.16% difference.
* At $R/t=100,\ \nu=0.30,\ \delta/t=0.1$, the primary 64-element solid and a refined 88-element solid with twice the radial resolution and half the continuation step differ by 0.24% in dimple load and 0.32% in eigenmode load. At the same aspect ratio the sandwich's primary and refined eigenmode loads agree to 0.02%. The thick $R/t=25$ sandwich develops a shorter-wave instability. The 64-to-128 refinement shifts the dominant degree from 58 to 68 and changes the eigenmode-seeded capacity by 6.8%. Going to 176 meridional elements and three radial elements per layer shifts the degree to 72 and changes the dimple load by 0.023% from the 128-element case. Precise wrinkle degree requires greater resolution than the global load. For the ribbed sandwich at aspect 100, the 64-to-96 refinement with doubled radial resolution changes the eigenmode load by 0.31% and the load at the assumed core-crush threshold by 0.31%. The continuum model retains ideal sharp, bonded web junctions.
* The spherical SiC example also separates the exact angular Legendre harmonics $w=W(r)P_\ell(\cos\theta)$, $u=U(r)\partial_\theta P_\ell$ using the same radial Q2 fields, constitutive tangent, gravity Hessian and consistent structural-plus-skin mass. At 1.1 times the perfect FE load, degrees 15–22 are unstable. The fastest has $\ell=19,\ \omega^2\rho R^2/E=-0.19699$. Each degree on the spherical base has $2\ell+1$ orientations in three dimensions.

**A free hole and elastic shell have a centering instability even below structural buckling.** For a rigid translation $T$, Newton's shell theorem gives $K_{TT}=0$ at every spherical equilibrium, including after uniform radial compression. A dipolar radial shape perturbation $B\cos\theta\,\hat e_r$ has a nonzero gravity cross term with translation along the axis. The gravity Hessian per unit mass is $GM(I-3\hat r\hat r^T)/r^3$, giving $K_{TB}=-2GM\int\cos^2\theta\,dm/r^3$. Elastic energy is translation invariant. The determinant of this two-coordinate tangent is $-K_{TB}^2<0$ for every nonzero gravity load. Allowing the hole to move changes the relative inertia and leaves this sign intact. The harmonic calculation represents rigid translation exactly and obtains $\omega^2\rho R^2/E=-5.56\times10^{-5}$ for degree 1 at 90% of the centered critical load. At zero load the numerical residual has magnitude below $10^{-10}$. A **passive structural diameter** here is a diameter at which the shell can carry its load **conditional on centering**. Every unrestrained, unmodified spherical elastic shell in this point-mass model has an unstable perturbation.

## Reproduction

Run `python shellworld_fem.py --survey .` from this directory with NumPy, SciPy and scikit-fem. For one path, use `python shellworld_fem.py --section sandwich --aspect 25 --nu .1 --deltas .1 --n 128 --nrad 2 --prefix example`. All calculations are nondimensional. In gravity rows the load is $g\rho_f R/E_f$, and in the uniform-pressure benchmark it is $p/E_f$. The structural mass column is $M_\mathrm{shell}/(4\pi\rho_f R^3)$. The dead skin is additional. Only points before the first zero of the minimum tangent belong to the initially stable branch.

* [Limit loads and knockdowns](shell_fem_limits.csv)
* [Equilibrium paths and local face/core stresses](shell_fem_paths.csv)
* [Pressure benchmark and mesh refinements](shell_fem_validation.csv)
* [SiC degree-by-degree tangent spectrum](shell_fem_active.csv)
