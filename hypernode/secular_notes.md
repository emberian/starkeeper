# Secular dynamics of the sixteen-reservoir inventory

The coplanar circular tree has fifteen relative binary orbits. Its fastest apsidal precession period is about 2.18 yr and its slowest is 793 yr in the Newtonian, orbit-averaged model. Tilting the entire tree gives a zero-frequency mode. Redistributing a tilt within the tree gives periods from 1.65 to 330 yr. The hierarchy has a finite, calculable tolerance to eccentricity. Even if **each mean eccentricity initially lies anywhere in [0, 0.05]**, a planar system with the catalogue masses and axes maintains a positive gap between every pair of dwarf surfaces in the secular model.

## Which orbits couple?

Use the same right-minus-left child-centroid vector as the orbit catalogue. For an ancestor binary $k$, each physical leaf pair split across its two children has separation $\mathbf R_k+\sum_i b_i\mathbf r_i$. Each nonzero descendant coefficient $b_i$ is a signed half for this equal-mass tree. Summing these interactions once at the lowest common ancestor retains both branches and distant ancestors. Write $\Lambda_i=\mu_i\sqrt{GM_i a_i}$ for the circular orbital angular momentum and $m=1/16\,M_\odot$ for a leaf mass. The linear mode coordinates are $\sqrt{\Lambda_i}e_i\exp(i\varpi_i)$ and $\sqrt{\Lambda_i}I_i\exp(i\Omega_i)$. The matrices are real symmetric in these coordinates. The hierarchical secular expansion generalizes the usual Laplace–Lagrange treatment to comparable component masses. [Hamers & Portegies Zwart, 2016](https://arxiv.org/abs/1511.00944)

At quadrupole order each descendant–ancestor pair has weight

$$
K_{ik}=\frac{3Gm^2}{4}\frac{a_i^2}{a_k^3}\sum_{\rm split\ pairs} b_i^2.
$$

Add $K_{ik}$ to both apsidal diagonals. The tilt contribution has diagonal entries $-K_{ik}$ and symmetric off-diagonal entries $+K_{ik}$. Divide element $(i,j)$ of each assembled matrix by $\sqrt{\Lambda_i\Lambda_j}$ to obtain rad/yr in the catalogue units.

At octupole order every pair coefficient $\sum b_i^3$ vanishes exactly. **Three-binary couplings survive.** For $i$ inside $u$ inside $k$, the cubic potential includes a term proportional to $\sum b_i^2 b_u$. Averaging independent mean anomalies uses $\langle r_i^a r_i^b\rangle=a_i^2\delta^{ab}/2$ in the circular orbital plane, $\langle\mathbf r_u\rangle=-3a_u\mathbf e_u/2$ and $\langle\hat{\mathbf R}_k/R_k^4\rangle=\mathbf e_k/[a_k^4(1-e_k^2)^{5/2}]$. The resulting addition to the normalized apsidal matrix is

$$
 g_{uk}^{(3,i)}=\frac{9Gm^2}{8\sqrt{\Lambda_u\Lambda_k}}\frac{a_i^2a_u}{a_k^4}\sum_{\rm split\ pairs}b_i^2 b_u.
$$

The 28 signed contributions partially cancel between sister orbits with slightly different semimajor axes. For instance $L0\_0$ and $L0\_1$ supply $+1.7308\times10^{-4}$ and $-1.7726\times10^{-4}$ rad/yr to the same $L1\_0,L2\_0$ entry. The largest net entry is $4.38\times10^{-6}$ rad/yr (rounded up). At this order the eccentricity–eccentricity coupling requires no inclination, and pure tilt couples only at even multipole order. [Signed coefficients for all triplets](secular_octupoles.csv)

## Accuracy of the frequencies

A fourth-order and higher check matters at spacing ratios near six. The computed octupole apsidal and nonzero nodal frequencies differ by as much as 4.2% from the corresponding sorted frequencies at order 16. The maximum order-10 to order-16 changes are $9.89\times10^{-8}$ and $2.18\times10^{-7}$ rad/yr respectively. These are frequencies of perturbations about the circular coplanar equilibrium. The exactly circular mean system has zero eccentricity amplitude at every frequency. The CSV gives angular frequency, period and largest action-weighted component of every mode. [Mode table](secular_modes.csv)

For the higher orders put $x_i=b_i a_i/a_k$ and average the actual leaf-pair potential, expanded as $(1+z)^{-1/2}(1+\bar z)^{-1/2}/R_k$ in the complex displacement ratio. An inner ring moment with powers $(p,q)$ and $s=p+q$ has a constant term only for $p=q$. Its coefficient of $e_i^2$ for $p=q$ is $s(s+1)/4$, and the term linear in $e_i$ for $|p-q|=1$ is $-(s+2)/2$, after dividing out $a_i^s$. The inverse moment of the outer separation gives the same diagonal factor and linear factor $(s-1)/2$. A product of one-variable polynomials $F_i(t)=\sum_{l\ge0} x_i^{2l}t^l/(l!)^2$ accumulates the circular moments. Replacing one or two factors by their derivatives gives each eccentricity Hessian element. The tilt Hessian follows by inclining the orbits about one common axis and collecting $(I_i-I_j)^2$ in the inverse distance. Both formulae reduce independently to the explicit quadrupole and octupole matrices. [Multipole implementation](secular_multipoles.py)

For $\rho=\sum_i|x_i|<1$, the absolute binomial-convolution coefficients for inverse distance sum to one at each degree $s$. The corresponding inverse-cube sum is $(s+1)(s+2)/2$. The eccentricity-moment derivatives above give an upper bound $(s+2)^2\rho^s$ per omitted degree per normalized leaf potential before action factors. The tilt kernel carries an additional $|x_i x_j|/2$, with $x_k=1$, and starts its omitted inverse-cube series at degree $17-\#\{i,j\ne k\}$. Summing these geometric-polynomial tails using outward-rounded arithmetic and bounding the spectral norm by the maximum absolute row sum yields truncation errors below $4.45\times10^{-7}$ rad/yr (apsidal) and $2.06\times10^{-8}$ rad/yr (nodal) at order 16. These bounds apply to multipole truncation of the averaged Hamiltonian. The tabulated eigenvalues use double-precision diagonalization. Short-period forcing, resonant combinations of mean longitudes and the errors of orbit averaging can exceed the truncation errors. [Hamers, 2020](https://arxiv.org/abs/2004.08327)

## Eccentricity and surface-clearance enclosures

There is a stronger way to bound eccentricities than propagating the phase of an approximate linear mode for ten trillion years. In the fully mean-anomaly-averaged Hamiltonian each $\Lambda_i$ is exactly constant, and spatial rotation symmetry conserves the sum of orbital angular momenta. Relative to a fixed axis, define

$$
C=\sum_i\Lambda_i(1-\sqrt{1-e_i^2}\cos I_i).
$$

Every summand is nonnegative. If $d_i=C_{\max}/\Lambda_i<1$, then $e_i\le\sqrt{d_i(2-d_i)}$ at all times in this Hamiltonian, including nonlinear eccentricity exchanges and all hierarchy orders. The proof extends to binary trees because their Jacobi relative coordinates give an exact decomposition of total angular momentum. [Laskar & Petit, 2017](https://doi.org/10.1051/0004-6361/201630022)

The interval calculation uses 55 decimal digits in `mpmath.iv` and exports outward-rounded endpoints. At each node it subtracts both child extents from the lower bound on the separation of their barycentres. An extent is the maximum child extent plus half the maximum relative separation for equal child masses. At each leaf it includes $0.10\,R_\odot$ of material.

| Initialization or condition | Largest enclosed eccentricity | Smallest enclosed gap between surfaces |
| --- | ---: | ---: |
| Secular mean elements with all $e_i,I_i\le0.001$, angles in radians | 0.03050 | 0.01846 AU |
| Secular mean elements with all $e_i\le0.05$, coplanar | 0.90826 | 0.0009049 AU |
| Isolated osculating coordinates, initially circular and coplanar, conditional on all $\lvert a_i(t)/a_i(0)-1\rvert\le0.001$ | 0.64110 | 0.0062407 AU |

The last row uses angular momentum conservation directly in the unaveraged Newtonian equations. For a per-node drift cap $\delta$ the numerator is bounded by $\sum_i\Lambda_{i,0}[\sqrt{1+\delta}-\sqrt{1-e_0^2}\cos I_0]$, and the denominator is at least $\Lambda_{i,0}\sqrt{1-\delta}$. This is a sufficient condition on the *continuous* action history. A sampled integration can refute this particular condition or exhibit short-period motion. It cannot prove the condition for the full storage horizon. Osculating elements specified circular in the catalogue need a short-period transformation before assigning their mean initial eccentricities. [Node-by-node bounds](secular_bounds.csv)

Independent geometric bounds on discarded potential energy are tabulated alongside the clearances. If the two child centre-offset bounds sum to $q R_{\min}$, then $|P_s(\cos\theta)|\le1$ bounds the tail above octupole by $q^4/(1-q)$ times the monopole of that split. The small initial mean-element box gives $q<0.203$ at all tiers. Dissipation, deliberate mass transfer and flyby torques change the actions or the angular momentum and require a new enclosure after an intervention.

The circular gravitational-wave inspiral limit and physical tidal forcing of the sixteen dwarfs are calculated with the catalogue. [Dissipative constraints](orbit_notes.md#what-a-material-brown-dwarf-changes)

Regenerate the three tables from the repository root with `python hypernode/secular.py`. The input masses, radii, axes and binary labels are taken directly from the orbit constructor. [Orbit constructor](orbits.py)
