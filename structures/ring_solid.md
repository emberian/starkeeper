# Elastic Rogue Ring

At the fluid-equilibrium spin, a uniform effective solid with Poisson ratio 0.30 needs **59.70 GPa** of incremental shear modulus to arrest the original fastest bead. At the incompressible limit it needs **23.39 GPa**. Even a 90 GPa solid leaves a longer local mode unstable. At the claimed 70.6-year spin the additional 1.121 TPa hoop compression introduces a separate bending instability.

## Reference configuration

Let the tube radius be $a=21{,}180.5$ km, the major radius $b=20.425$ AU, and the current mass density $\rho=1000$ kg m$^{-3}$. Locally $\Phi'_0=g=2\pi G\rho r$ and $p_0=\pi G\rho^2(a^2-r^2)$. The shear stress unit $G\rho^2 a^2$ is 29.942 GPa and the hydrostatic central pressure is 94.065 GPa. The reference configuration is an engineered equilibrium with these *current* stresses and density. Its material incremental Cauchy stress is $\Delta\sigma=\lambda(\nabla\cdot u)I+2\mu e(u)$, $\lambda=2\mu\nu/(1-2\nu)$. A graded stress-free density or assembly prestress is needed at finite bulk modulus. The ambient-pressure density and two elastic constants of an ordinary, initially unstressed material do not specify its equilibrium or tangents under this load. Composition gradients, creep, cracking and stiffness changes with depth require additional material data.

For the torus $\Omega_{\rm eq}^2=\pi G\rho(a/b)^2[\ln(8b/a)-5/4]$ to leading order. This gives 17.5953 yr. Hereafter $\ell$ denotes the poloidal index about the tube, while $n=kb$ counts waves around the major circle. At $x=ka=0.58$, $n=83{,}672$ and $2\pi/k=2.2945\times10^8$ m. Straight-cylinder modes apply for $a/b\ll x$. The local solid dispersion uses the hydrostatic reference at the equilibrium spin. An anisotropically crushed composite at the slow spin would need new tangent data. [Horatschek & Petroff, Eqs. 15, 17, 46 and Table A1](https://arxiv.org/abs/0802.0078)

## Boundary-value dispersion relation

Use $\exp[i(\ell\theta+kz-\omega t)]$ and $d=\nabla\cdot u$. Mass conservation gives $\delta\rho=-\rho d$ inside and a surface sheet $+\rho u_r$. The Eulerian stress change includes the advected hydrostatic stress, $\delta\sigma=\Delta\sigma-\rho gu_rI$. Linear momentum and Poisson's equation give

$$
-\rho\omega^2 u=\mu\nabla^2u+(\lambda+\mu)\nabla d
   -\rho\nabla(gu_r)+\rho d g\,e_r-\rho\nabla\phi,\qquad
\nabla^2\phi=-4\pi G\rho d .
$$

Impose regularity on axis and $\Delta\sigma e_r=0$ on the material surface. The potential is continuous with $\phi'_{\rm out}-\phi'_{\rm in}=4\pi G\rho u_r$ and $\phi_{\rm out}\propto K_\ell(kr)$. At $\nu=1/2$ impose $d=0$ with pressure as a multiplier. At finite $\nu$ the $r$-dependent initial gravity couples the interior compression and shear fields. We solve the full variable-coefficient problem. Using only a free-cylinder Pochhammer–Chree determinant with added surface gravity would omit both volume terms.

Lengths in the code are in units of $a$, stresses in $G\rho^2a^2$ and squared frequencies in $G\rho$. Write $u=(U,iV,iW)$. The regular displacement fields $U\pm V$ use Jacobi polynomials in $r^2$ multiplied by $r^{|\ell\mp1|}$ for $\ell=1$. At $\ell=0$ the radial and axial powers are 1 and 0 and the uncoupled azimuthal torsion is omitted. One exact harmonic $I_\ell(xr)$ plus $r^{\ell+2}$ times polynomials spans the interior potential approximation. The dispersion relation is the limit of $\det[C_N(x,\mu,\nu)-\omega^2 M_N]=0$ with the free-traction rows and exact exterior Bessel matching. The implementation solves this pencil with SciPy's generalized eigenvalue solver. At marginality solve $\det[C_N(x,0,\nu)+\mu(C_N(x,1,\nu)-C_N(x,0,\nu))]=0$ and take the largest positive root. The sign of the lowest $\omega^2$ gives the stability side.

The incompressible cylinder also has a **closed surface determinant**. With $s=\omega^2$, $q^2=x^2-s/\mu$, $H=I_\ell(xr)/x^\ell$ and $f_j=I_j(qr)/q^j$, the regular columns $(U,V,W)$ are

$$
(H',\ell H/r,xH),\quad
(\ell f_\ell/r,f'_\ell,0),\quad
(x f_{\ell+1},-\ell x f_{\ell+1}, f_\ell).
$$

The middle column is required for $\ell=1$. In the last column these formulas apply to $\ell=0,1$ with $V$ as written. The traction rows evaluated at $r=1$ are

$$
2\mu U'+2\pi[1-2 I_\ell(x)K_\ell(x)]U-sH,\qquad
\mu(V'-V+\ell U),\qquad \mu(W'+xU).
$$

The term $sH$ occurs only in the first column and the middle row drops out at $\ell=0$. The gravitational surface potential is $-4\pi I_\ell(x)K_\ell(x)U(1)$. The zero of the resulting $2\times2$ or $3\times3$ determinant gives each dispersion branch after removing the trivial basis degeneracy at $s=0$ by differentiation. The code evaluates Bessel functions and their derivatives directly with SciPy, including imaginary $q$ for propagating shear modes.

| $\nu$ | Critical $\mu$, bead, GPa | Critical $\mu$, kink sector, GPa | Lowest bead $\omega^2$ at 90 GPa, s$^{-2}$ | Lowest kink $\omega^2$ at 90 GPa, s$^{-2}$ |
|---:|---:|---:|---:|---:|
| 0.20 | 83.28 | 29.68 | $1.764\times10^{-8}$ | $6.613\times10^{-8}$ |
| 0.30 | 59.70 | 21.24 | $7.423\times10^{-8}$ | $6.865\times10^{-8}$ |
| 0.45 | 30.80 | 7.69 | $1.304\times10^{-7}$ | $7.147\times10^{-8}$ |
| 0.50 | 23.39 | 0 | $1.437\times10^{-7}$ | $7.223\times10^{-8}$ |

Values refer to $ka=0.58$. The finite-$\nu$ family changes its bulk modulus along with shear at fixed $\nu$. Its $\mu\to0$ limit differs from an incompressible fluid. For that fluid, the surface branch obeys $s=2\pi x(I'_\ell/I_\ell)(1-2I_\ell K_\ell)$ in dimensionless units. It gives 4,447.4 s per e-fold at $ka=0.58$, the Chandrasekhar–Fermi benchmark. At $ka=0.3,0.1,0.025$ the $\nu=0.30$ bead thresholds increase to **92.61, 162.89, 260.06 GPa**. All three are still local to this ring. The line-density perturbation's long-range potential contains $K_0(x)\sim-\ln x$, so fixing the fastest fluid wavenumber cannot establish whole-ring stability. [Chandrasekhar & Fermi, §III](https://doi.org/10.1086/145732)

Radial orders 6, 9 and 11 give the same 59.70057 GPa critical modulus and $6.86503\times10^{-8}\ \mathrm{s}^{-2}$ kink eigenvalue at 90 GPa. At $\nu=1/2$ the analytical surface determinant gives 23.38881177 GPa. Its lowest oscillation or growth branch agrees with the full interior BVP for both indices across the listed $ka$ sweep. As the shear modulus falls to $10^{-4}G\rho^2a^2$, the growing solid surface branch approaches the fluid $\omega^2$ to 0.0135%. [Numerical values](ring_solid.json)

## Steel, SiC, CNT and diamond sleeves

A homogenized solid and a dense outer sleeve use material differently. For an isotropic mixture with a shear-free phase, the uniform-strain bound $\mu_{\rm eff}\le f_V\mu_s$ gives a necessary $f_M\ge (\rho_s/\rho)(\mu_{\rm crit}/\mu_s)$. The table uses the most favorable homogeneous incompressible threshold for that bound. For a resolved two-layer design we instead surround an incompressible fluid with a radially contiguous elastic sleeve. Both have uniform *current* phase densities, hydrostatic reference stress and freely slipping contact. With sleeve mass fraction $f_M$ and outer radius one, its inner radius is $h=\sqrt{1-f_M\rho/\rho_s}$ and the remaining fluid density is $\rho_c=(1-f_M)\rho/h^2$. All designs retain the prescribed total mass per unit length.

| Sleeve | Assumed $\rho_s$, kg m$^{-3}$ | $\mu_s$, GPa | $\nu_s$ | Homogeneous lower mass bound | Resolved sleeve stable mass interval at $ka=0.58$ | Sleeve depth at onset | Core density at onset |
|---|---:|---:|---:|---:|---:|---:|---:|
| Steel | 7,850 | 79 | 0.29 | 232% | none | — | — |
| SiC | 3,210 | 180 | 0.17 | 41.7% | 48.45–70.89% | 1,664 km | 607 kg m$^{-3}$ |
| CNT composite, assumed isotropic tangent | 1,500 | 100 | 0.30 | 35.1% | 52.55–95.22% | 4,108 km | 730 kg m$^{-3}$ |
| Diamond | 3,515 | 535 | 0.10 | 15.4% | 32.50–100% | 1,003 km | 744 kg m$^{-3}$ |

At the endpoints corresponding to threshold crossings the stiffness is marginal. A heavier sleeve displaces a denser fraction of the mass outside an increasingly light core. The computed second crossing for SiC and the CNT scenario is a consequence of varying both the density profile and the sleeve thickness. These intervals refer to the target varicose mode. Engineering a retained isotropic 100 GPa shear tangent in a macroscopic CNT network is an explicit technology assumption. The steel, ceramic and diamond inputs are nominal properties used as current tangents in this model. NIST gives 179 GPa for sintered SiC at room temperature. Measured diamond single-crystal elastic constants yield a polycrystal shear modulus near 535 GPa. Geological-time performance at ring pressure remains unmeasured. [NIST SiC data](https://srdata.nist.gov/CeramicDataPortal/Pds/Scdscs) and [diamond elasticity measurements](https://journals.aps.org/pr/abstract/10.1103/PhysRev.105.116)

In each annulus the finite-compressibility equations above use its own density and $g(r)=2\pi G[\rho_s r+(\rho_c-\rho_s)h^2/r]$ with consistent length units. The fluid potential is regular $I_0$ while the outer potential decays as $K_0$. At $r=h$ continuity of normal displacement and traction gives $\lambda d+2\mu U'=\rho_c(gU+\phi)$ at zero frequency. There is zero tangential traction and a potential-derivative jump $4\pi G(\rho_c-\rho_s)U$. Two analogous exterior conditions apply with vacuum. A Legendre collocation determinant gives the largest critical $\mu$ at each mass fraction. At 50% diamond the threshold converges to 176.90976 GPa at radial orders 6, 9 and 12.

For an independent incompressible sleeve calculation, form the two-interface elastic stiffness from $I_0,K_0$ displacement potentials and their static shear partners. Eliminate both tangential tractions, retaining the two normal interface displacements. Add the gravitational stiffness
$K^g_{ij}=r_i\Delta\rho_i g_i\delta_{ij}-4\pi G r_i\Delta\rho_i r_j\Delta\rho_j I_0(kr_<)K_0(kr_>)$, with signed density jumps $\rho_c-\rho_s,\rho_s$. Here the neutral determinant is only $2\times2$. At 50% diamond it gives 171.246585 GPa against 171.246623 GPa at $\nu=0.49999$ in the separate compressible solver.

## Major-circle bending

The **additional** mean hoop compression at spin $\Omega$ is $\sigma=\rho b^2(\Omega_{\rm eq}^2-\Omega^2)$. It is 1.1212 TPa at 70.6 yr and vanishes at the fluid-equilibrium speed. A circular elastic rod under prescribed uniform normal pressure has the classical in-plane Euler threshold $\sigma_n=(n^2-1)EI/(A_c b^2)$, with $A_c=\pi a^2$ and $I/A_c=a^2/4$. Even assigning the full load-bearing cross-section $E=1$ TPa gives only 36.0 Pa at $n=2$, 96.1 Pa at 3, and 180.2 Pa at 4. A body that compressed would require substantial additional axial strength as well as stiffness.

For the actual ring, gravity changes as the ring deforms. To estimate this effect, retain the inextensional in-plane displacement $u=e^{in\theta}(e_r+i e_\theta/n)$, including its tangential motion. Approximate the mutual potential by a mass-conserving slender line with kernel $-G/(b\sqrt{|e_r-e_r'|^2+\epsilon^2})$. Matching the undeflected radial force to the Horatschek–Petroff angular speed fixes $\epsilon=8.901\times10^{-6}$. For $L=\pi a^2\rho$, $c=e_r-e_r'$, $D=\sqrt{|c|^2+\epsilon^2}$ and $v=u-u'$, the contribution to the quadratic stiffness per unit mass and unit radial-amplitude squared is

$$
K_g={GL\over 2b^2}\int_0^{2\pi}\!
 \left( {|v|^2\over D^3}-3{|c\cdot v|^2\over D^5}\right)d\theta' .
$$

Add hoop compression $-(\Omega_{\rm eq}^2-\Omega^2)(n-1/n)^2$ and elastic bending $EI(n^2-1)^2/(\rho A_c b^4)$, divide by the modal inertia $1+n^{-2}$, and subtract $\Omega^2$ for the centrifugal term to obtain $K$. The two quadratures of the mode mix through Coriolis with coefficient $C=4n\Omega/(1+n^2)$. Growth requires $K+C^2/4<0$ and has rate $\sqrt{-K-C^2/4}$. At 70.6 yr this gives e-folding times **7.45, 3.78 and 2.45 yr** for $n=2,3,4$. All three have positive discriminant at equilibrium spin. This calculation includes the large, stabilizing change in mutual gravity that a uniform normal-load Euler calculation omits. It resolves the inextensional planar branch of a calibrated line model. A three-dimensional prestressed torus may also support extension, torsion, out-of-plane motion and coupled modes. [Vertical-mode calculation](ring_vertical.py)

Run `python structures/rogue_ring.py --json structures/ring_solid.json` for the tables. Use `--ka 0.58 --ell 1 --mu-gpa 90 --nu 0.3` for one solid mode or `--fluid` for the controlled-fluid model.
