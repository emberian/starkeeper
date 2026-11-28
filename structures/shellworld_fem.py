"""Axisymmetric curved Q2 solid-shell finite elements and Riks continuation.

Run with --help for the dimensionless experiments. R is the perfect outer
radius, t is the radial depth. Units use R, face E, face density as 1.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.sparse import bmat, coo_matrix, csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh, splu, spsolve
from scipy.special import eval_legendre
from skfem import Basis, ElementQuad2, FacetBasis, MeshQuad


def section_profile(section, h, theta, z):
    """Stiffness, density relative to faces and core mask. Webs replace foam."""
    core = (z > -.95 * h) & (z < -.05 * h) if section != "solid" else np.zeros_like(z, bool)
    web = (np.abs((theta / (np.pi / 8) + .5) % 1 - .5) < .04) & core
    if section != "ribbed":
        web[:] = False
    foam = core & ~web
    return np.where(foam, .0025, 1.), np.where(foam, .05, 1.), foam


class Shell:
    def __init__(self, aspect, nu, section, ntheta, kind="perfect", delta=0.,
                 mode=None, load="gravity", nrad=1):
        self.h = h = 1 / aspect
        self.nu, self.section, self.load = nu, section, load
        angles = np.linspace(0, np.pi / 2, ntheta + 1)
        if section == "ribbed":
            edges = np.concatenate([np.arange(5) + offset for offset in [-.04, .04]]) * np.pi / 8
            edges = edges[(edges > 0) & (edges < np.pi / 2)]
            # Avoid slivers when a nominal mesh line falls close to a rib side.
            angles = angles[np.min(abs(angles[:, None] - edges), axis=1) > .22 / ntheta]
            angles = np.sort(np.r_[angles, edges])
        layers = [0, 1] if section == "solid" else [0, .05, .95, 1]
        radial = np.unique(np.concatenate([np.linspace(a, b, nrad+1)
                                            for a, b in zip(layers[:-1], layers[1:])]))
        mesh = MeshQuad.init_tensor(angles, h*(radial-1))
        gl, gw = leggauss(3)
        xx, yy = np.meshgrid((1+gl)/2, (1+gl)/2)
        quadrature = (np.array([xx.ravel(), yy.ravel()]), np.outer(gw, gw).ravel()/4)
        elem = ElementQuad2()
        basis = Basis(mesh, elem, quadrature=quadrature)
        skin = FacetBasis(mesh, elem, facets=mesh.facets_satisfying(lambda x: abs(x[1]) < 1e-12),
                          quadrature=(((1+gl)/2)[None, :], gw/2))
        self.n = 2*basis.N
        self.theta, self.z = basis.doflocs
        self.free = np.setdiff1d(np.arange(self.n), basis.N + np.flatnonzero(
            (self.theta == 0) | (self.theta == np.pi/2)))
        self.pole = np.flatnonzero((self.theta == 0) & (self.z == 0))[0]
        self.pole_free = np.flatnonzero(self.free == self.pole)[0]
        self.mode = mode
        def operators(space, surface=False):
            th, z = np.asarray(space.global_coordinates())
            if kind == "dimple":
                # Two equal pole dimples give exact equatorial reflection symmetry.
                width = np.sqrt(h)
                north = np.exp(-(th/width)**2)
                south = np.exp(-((np.pi-th)/width)**2)
                d, dd = -delta*h*(north+south), 2*delta*h/width**2*(th*north-(np.pi-th)*south)
            elif kind == "eigen":
                d, dd = delta*h*mode(th), delta*h*mode(th, 1)
            else:
                d, dd = 0., 0.
            r = 1 + z + d
            N = np.moveaxis(np.array([np.asarray(v[0]) for v in space.basis]), 0, -1)
            dt, dz = [np.moveaxis(np.array([v[0].grad[j] for v in space.basis]), 0, -1)
                      for j in range(2)]
            dt_r = dt - np.asarray(dd)[..., None]*dz
            # Radial/tangent components interpolate in the analytic spherical frame.
            zero = np.zeros_like(N)
            both = lambda a, b: np.concatenate([a, b], axis=-1)
            V = np.stack([both(N, zero), both(zero, N)], axis=-2)
            G = np.stack([both(dz, zero), both(zero, dz), both(dt_r, -N)/r[..., None],
                          both(N, dt_r)/r[..., None],
                          both(N, N/np.tan(th)[..., None])/r[..., None]], axis=-2)
            dofs = np.concatenate([space.element_dofs.T, space.element_dofs.T+basis.N], axis=1)
            w = space.dx
            E, rho, foam = section_profile(section, h, th, z)
            if surface:
                return dict(V=V, r=r, dofs=dofs, w=w, th=th, deriv=dt, N=N, dd=dd)
            return dict(V=V, G=G, r=r, dofs=dofs, w=w*r*r*np.sin(th), theta=th, E=E, rho=rho, foam=foam)
        self.vol, self.skin = operators(basis), operators(skin, True)
        v, s = self.vol, self.skin
        # The hemispherical area is 2pi; all integral factors omit common 2pi.
        skin_area = np.sum(s["w"] * s["r"] * np.sqrt(s["r"]**2 + s["dd"]**2) * np.sin(s["th"]))
        self.mass = np.sum(v["w"]*v["rho"])
        self.skin_mass = .1*self.mass / skin_area
        z = np.asarray(basis.global_coordinates())[1]
        weight = v["w"]/v["r"]**2
        a = np.sum(weight*v["E"])
        d = np.sum(weight*v["E"]*(z+h/2)**2)/(1-nu**2)
        self.pzoelly = 4*np.sqrt(a*d)/(1-h/2)**2
        self.scale = self.pzoelly / (1.1*self.mass) if load=="gravity" else self.pzoelly
        s["wm"] = s["w"]*s["r"]*np.sqrt(s["r"]**2+s["dd"]**2)*np.sin(s["th"])*self.skin_mass
        shear = 1/(2*(1+nu))
        lame = nu/((1+nu)*(1-2*nu))
        self.C = np.zeros((4, 4))
        self.C[:3, :3] = lame
        self.C[np.arange(3), np.arange(3)] += 2*shear
        self.C[3, 3] = shear
        self.ndof = basis.N

    def _scatter(self, local, ix):
        return np.bincount(ix.ravel(), weights=local.ravel(), minlength=self.n)

    def _matrix(self, local, ix):
        rows = np.broadcast_to(ix[:, :, None], local.shape)
        cols = np.broadcast_to(ix[:, None, :], local.shape)
        return coo_matrix((local.ravel(), (rows.ravel(), cols.ravel())),
                          shape=(self.n, self.n)).tocsr()

    @staticmethod
    def project(B, stress, tangent, weight):
        """Gauss integration with dense products confined to individual elements."""
        BT = B.transpose(0, 3, 1, 2).reshape(B.shape[0], B.shape[-1], -1)
        f = (BT @ (stress*weight[..., None]).reshape(B.shape[0], -1, 1))[..., 0]
        A = ((tangent * weight[..., None, None]) @ B).reshape(B.shape[0], -1, B.shape[-1])
        return f, BT @ A

    def assemble(self, U, q, elastic_moduli=False):
        v = self.vol
        ix, G = v["dofs"], v["G"]
        F = np.einsum("eqij,ej->eqi", G, U[ix]) + [1, 0, 0, 1, 1]
        a, b, c, d, e = np.moveaxis(F, -1, 0)
        strain = np.stack([.5*(a*a+b*b-1), .5*(c*c+d*d-1), .5*(e*e-1), a*c+b*d], axis=-1)
        S = (strain @ self.C) * v["E"][..., None]
        B = np.zeros(F.shape[:-1]+(4, 5))
        B[..., 0, :2] = F[..., :2]
        B[..., 1, 2:4] = F[..., 2:4]
        B[..., 2, 4] = e
        B[..., 3, :2] = F[..., 2:4]
        B[..., 3, 2:4] = F[..., :2]
        BT = np.swapaxes(B, -1, -2)
        P = (BT @ S[..., None])[..., 0]
        A = ((BT @ self.C) @ B)*v["E"][..., None, None]
        for j, l in enumerate([0, 0, 1, 1, 2]):
            A[..., j, j] += S[..., l]
        for i, j in [(0, 2), (1, 3), (2, 0), (3, 1)]:
            A[..., i, j] += S[..., 3]
        if elastic_moduli:
            return A
        fint, kint = self.project(G, P, A, v["w"])
        residual = self._scatter(fint, ix)
        K = self._matrix(kint, ix)
        loadvec = np.zeros(self.n)
        s = self.skin
        if self.load == "gravity":
            for dom, mass in [(v, v["w"]*v["rho"]), (s, s["wm"])]:
                ix, V = dom["dofs"], dom["V"]
                x = np.einsum("eqij,ej->eqi", V, U[ix])
                x[..., 0] += dom["r"]
                rad = np.linalg.norm(x, axis=-1)
                force = x/rad[..., None]**3
                jac = np.eye(2)/rad[..., None, None]**3 - 3*(
                    x[..., :, None]*x[..., None, :])/rad[..., None, None]**5
                f, k = self.project(V, force, jac, mass*self.scale)
                loadvec += self._scatter(f, ix)
                K += q*self._matrix(k, ix)
        else:
            # Hydrostatic pressure benchmark: exact derivative of enclosed volume.
            ix, V, N, dt = s["dofs"], s["V"], s["N"], s["deriv"]
            x = np.einsum("eqij,ej->eqi", V, U[ix])
            x[..., 0] += s["r"]
            u = np.split(U[ix], 2, axis=-1)
            dx, dy = [np.einsum("eqi,ei->eq", dt, ui) for ui in u]
            t = s["th"]
            cyl = x[..., 0]*np.sin(t) + x[..., 1]*np.cos(t)
            n = np.stack([x[..., 0]+dy, -(s["dd"]+dx-x[..., 1])], axis=-1)
            dc = np.concatenate([N*np.sin(t)[..., None], N*np.cos(t)[..., None]], axis=-1)
            dn = np.stack([np.concatenate([N, dt], axis=-1), np.concatenate([-dt, N], axis=-1)], axis=-2)
            weight = s["w"]*self.scale
            vt = V.swapaxes(-1, -2)
            f = (vt @ (n*cyl[..., None])[..., None])[..., 0]
            k = vt @ (n[..., :, None]*dc[..., None, :] + dn*cyl[..., None, None])
            loadvec = self._scatter(np.sum(f*weight[..., None], axis=1), ix)
            K += q*self._matrix(np.sum(k*weight[..., None, None], axis=1), ix)
        # Principal Cauchy stresses include the transverse and shear components.
        det = (a*d-b*c)*e
        srr, stt, spp, srt = np.moveaxis(S, -1, 0)
        rr = (a*a*srr+c*c*stt+2*a*c*srt)/det
        tt = (b*b*srr+d*d*stt+2*b*d*srt)/det
        rt = (a*b*srr+c*d*stt+(a*d+b*c)*srt)/det
        pp = e*e*spp/det
        mean = (rr+tt)/2
        diff = np.hypot((rr-tt)/2, rt)
        compression = np.maximum(0, -np.minimum(mean-diff, pp))
        vm = np.sqrt(.5*((rr-tt)**2+(tt-pp)**2+(pp-rr)**2)+3*rt**2)
        extrema = [float(np.max(val[mask], initial=0.)) for mask in [~v["foam"], v["foam"]]
                   for val in [compression, vm]]
        tension = np.maximum(0., np.maximum(mean+diff, pp))
        extrema.append(float(np.max(tension[~v["foam"]], initial=0.)))
        free = self.free
        return (residual + q*loadvec)[free], K[free][:, free].tocsc(), loadvec[free], extrema

def spherical_equilibrium(shell, q):
    """Restrict base state to its spherical solution even beyond bifurcation."""
    free = shell.free
    dofs = free[free < shell.ndof]
    _, iz = np.unique(np.round(shell.z[dofs], 12), return_inverse=True)
    T = coo_matrix((np.ones(len(dofs)), (np.searchsorted(free, dofs), iz)),
                   shape=(len(free), max(iz)+1)).tocsc()
    U = np.zeros(shell.n)
    for _ in range(12):
        r, K, _, _ = shell.assemble(U, q)
        if np.linalg.norm(T.T @ r, np.inf) < 2e-11*shell.h:
            return U, K
        U[free] -= T @ spsolve((T.T @ K @ T).tocsc(), T.T @ r)
    raise RuntimeError("Spherical base state did not converge")


def spatial_mode(shell, vec):
    from scipy.interpolate import CubicSpline
    surface = np.flatnonzero(np.isclose(shell.z, 0))
    surface = surface[np.argsort(shell.theta[surface])]
    theta, w = shell.theta[surface], vec[surface]
    w = w/np.max(np.abs(w))
    w *= -np.sign(w[0]) if abs(w[0]) > 1e-7 else -np.sign(w[np.argmax(abs(w))])
    th = np.linspace(0, np.pi/2, 900)
    model = CubicSpline(theta, w, bc_type=((1, 0), (1, 0)))
    degrees = np.arange(2, 2*len(theta)-1, 2)
    projection = [abs(np.trapezoid(model(th)*eval_legendre(l, np.cos(th))*np.sin(th), th))
                  *np.sqrt(2*l+1) for l in degrees]
    return model, int(degrees[np.argmax(projection)])


def perfect_mode(shell):
    if shell.section == "ribbed":
        # Discrete through-depth webs break spherical symmetry. Trace this perfect
        # equilibrium with the same Riks and tangent checks as an imperfect shell.
        return None, None, None
    _, k0 = spherical_equilibrium(shell, 0)
    base = np.ones(len(shell.free))
    def eigen(q):
        _, K = spherical_equilibrium(shell, q)
        value, vector = eigsh(k0-K, k=1, M=k0, which="LA", tol=3e-8, v0=base)
        return 1-value[0], vector[:, 0]
    hi = 1.5
    while eigen(hi)[0] > 0:
        hi *= 1.4
    critical = brentq(lambda q: eigen(q)[0], .01, hi, xtol=4e-8)
    _, v = eigen(critical)
    U = np.zeros(shell.n)
    U[shell.free] = v
    interp, degree = spatial_mode(shell, U)
    return critical, interp, degree


def follow(shell, step=.08):
    """Riks continuation. Arc coordinate is (outer pole deflection/t, load/q0)."""
    U, q = np.zeros(shell.n), 0.
    pole, h = shell.pole_free, shell.h
    rows, states = [], []
    direction, ds = np.array([0., 1.]), step
    p = csr_matrix(([-1/h], ([0], [pole])), shape=(1, len(shell.free)))
    r, K, f, stress = shell.assemble(U, q)
    k0 = K.copy()
    minv = LinearOperator(k0.shape, matvec=splu(k0).solve)
    stability, eigvec = 1., np.ones(len(f))
    first_negative = None
    for i in range(350):
        pole_def = -U[shell.pole]/h
        rows.append((i, pole_def, q*shell.scale, *stress, stability))
        states.append((U.copy(), q))
        if first_negative is not None and i-first_negative >= 5:
            break
        K_aug = bmat([[K, csr_matrix(f[:, None])], [direction[0]*p, csr_matrix([[direction[1]]])]],
                     format="csc")
        tangent = spsolve(K_aug, np.r_[np.zeros(len(f)), 1.])
        dplane = np.array([-tangent[pole]/h, tangent[-1]])
        tangent /= np.linalg.norm(dplane)
        direction = dplane / np.linalg.norm(dplane)
        while ds > 1e-5:
            V = U.copy()
            V[shell.free] += ds*tangent[:-1]
            Q = q + ds*tangent[-1]
            for it in range(12):
                r1, K1, f1, stress1 = shell.assemble(V, Q)
                constraint = direction @ np.array([-V[shell.pole]/h-pole_def, Q-q]) - ds
                if np.max(abs(r1)) < 3e-11*h and abs(constraint) < 2e-8:
                    break
                mat = bmat([[K1, csr_matrix(f1[:, None])],
                            [direction[0]*p, csr_matrix([[direction[1]]])]], format="csc")
                update = spsolve(mat, -np.r_[r1, constraint])
                if not np.all(np.isfinite(update)) or np.max(abs(update[:-1])) > .4:
                    break
                V[shell.free] += update[:-1]
                Q += update[-1]
            else:
                it = 12
            if it < 12 and np.max(abs(r1)) < 3e-11*h and abs(constraint) < 2e-8:
                vals, vecs = eigsh(k0-K1, M=k0, Minv=minv, which="LA", k=1,
                                   v0=eigvec, tol=2e-6)
                trial_stability = 1 - vals[0]
                if first_negative is None and trial_stability < 0:
                    # Resolve sharp imperfect bifurcations without jumping to a distant
                    # unstable equilibrium on the load-growing branch.
                    if ds > .0015:
                        ds *= .5
                        continue
                    first_negative = i+1
                stability, eigvec = trial_stability, vecs[:, 0]
                U, q, r, K, f, stress = V, Q, r1, K1, f1, stress1
                ds = min(step, ds*1.3)
                break
            ds *= .5
        else:
            raise RuntimeError(f"Continuation stalled at {q=}, {pole_def=}")
    else:
        raise RuntimeError("First fold not bracketed")
    return rows, states


def peak_load(rows):
    """Interpolate first zero of the consistent tangent along the Riks path."""
    path = np.array(rows)
    i = np.flatnonzero(path[:, -1] < 0)[0]
    a, b = path[i-1:i+1]
    return (b[2]*a[-1] - a[2]*b[-1])/(a[-1]-b[-1])


def mass_matrix(shell):
    """Consistent structural and carried outer mass in units of face density."""
    M = csr_matrix((shell.n, shell.n))
    for dom, weight in [(shell.vol, shell.vol["w"]*shell.vol["rho"]),
                        (shell.skin, shell.skin["wm"])]:
        V = dom["V"]
        mat = np.sum((V.swapaxes(-1, -2) @ V)*weight[..., None, None], axis=1)
        M += shell._matrix(mat, dom["dofs"])
    return M[shell.free][:, shell.free].tocsc()


def harmonic_spectrum(shell, qc, curvature_rigidity=0., ratios=(0., .9, 1., 1.1)):
    """Unrestricted axisymmetric spectrum of a spherical base state, including l=1.

    Use exact Legendre angular functions and the original Q2 trial functions
    through the thickness. This also represents axial rigid translation exactly.
    """
    if shell.section == "ribbed" or shell.load != "gravity":
        raise ValueError("Harmonic separation requires a spherical gravity-loaded section")
    zall = np.unique(np.round(shell.z, 12))
    radial_data = []
    for dom, weight in [(shell.vol, shell.vol["rho"]*shell.vol["w"]),
                        (shell.skin, shell.skin["wm"])]:
        local = dom["dofs"][:, :9]
        level = np.isclose(shell.z[local][..., None], zall)
        N = dom["V"][..., 0, :9] @ level
        dN = dom["G"][..., 0, :9] @ level if "G" in dom else None
        theta = dom["th"] if "th" in dom else shell.vol["theta"]
        radial_data.append((dom, weight, N, dN, theta))
    nm = 2*len(zall)
    def energy(B, A, weight):
        return np.einsum("eqij,eqik,eq->jk", B, A @ B, weight, optimize=True)
    rows = []
    for ratio in ratios:
        q = qc*ratio
        U, _ = spherical_equilibrium(shell, q)
        constitutive = shell.assemble(U, q, elastic_moduli=True)
        for l in range(1, 51):
            K, M = np.zeros((nm, nm)), np.zeros((nm, nm))
            for dom, weight, N, dN, th in radial_data:
                X = np.cos(th)
                p = eval_legendre(l, X)
                dp = l*(X*p-eval_legendre(l-1, X))/np.sin(th)
                d2p = -dp/np.tan(th)-l*(l+1)*p
                def factor(shape, fn):
                    return shape*fn[..., None]
                z = np.zeros_like(N)
                cat = lambda x,y: np.concatenate([x,y],axis=-1)
                V = np.stack([cat(factor(N,p),z), cat(z, factor(N,dp))],axis=-2)
                if dN is not None:
                    a, b = N/dom["r"][...,None], dN
                    B = np.stack([cat(factor(b,p),z), cat(z,factor(b,dp)),
                                  cat(factor(a,dp),-factor(a,dp)),
                                  cat(factor(a,p),factor(a,d2p)),
                                  cat(factor(a,p),factor(a,dp/np.tan(th)))],axis=-2)
                    K += energy(B, constitutive, dom["w"])
                rr = dom["r"] + np.einsum("eqi,ei->eq", dom["V"][...,0,:], U[dom["dofs"]])
                K += q*shell.scale*energy(V, np.diag([-2.,1.]), weight/rr**3)
                M += energy(V, np.eye(2), weight)
            outer = len(zall)-1
            K[outer,outer] += curvature_rigidity*(l*(l+1)-2)**2 / (2*l+1)
            eig = eigvalsh(K, M)
            rows.append(dict(load_over_perfect=ratio, degree=l,
                             omega2_rho_R2_over_E=eig[0]))
    return rows


def experiment(aspect, nu, section, ntheta, cases, step, load, nrad, active=False):
    shell = Shell(aspect, nu, section, ntheta, load=load, nrad=nrad)
    qc, mode, degree = perfect_mode(shell)
    key = dict(section=section, nu=nu, R_over_t=aspect, ntheta=ntheta,
               nrad_per_layer=nrad, load=load)
    if qc is None:
        rows, states = follow(shell, step=step)
        gc = peak_load(rows)
        # Tangent null vector on the unequally stiffened equilibrium branch.
        imax = np.argmin(abs(np.asarray(rows)[:, -1]))
        U, q = states[imax]
        _, K, _, _ = shell.assemble(U, q)
        _, vectors = eigsh(K, k=1, sigma=0., which="LM",v0=np.ones(K.shape[0]))
        v = np.zeros(shell.n)
        v[shell.free] = vectors[:, 0]
        mode, degree = spatial_mode(shell, v)
    else:
        gc = qc*shell.scale
    limits, paths = [], []
    for kind, delta in cases:
        model = Shell(aspect, nu, section, ntheta, kind, delta, mode, load, nrad)
        rows, _ = follow(model, step)
        peak = peak_load(rows)
        iden = dict(**key, kind=kind, delta_t=delta)
        limits.append(dict(**iden, gcrit_rho_R_over_E=peak, perfect_gcrit=gc,
                           kappa=peak/gc, mode_degree=degree,
                           classical_estimate=shell.scale, structural_mass=shell.mass))
        paths.extend(dict(**iden, step=i, pole_deflection_over_t=z,
                          g_rho_R_over_E=g, face_max_compression_over_E=sf,
                          face_max_vm_over_E=vf, core_max_compression_over_E=sc,
                          core_max_vm_over_E=vc, face_max_tension_over_E=tf, tangent_min_over_unloaded=m)
                     for i,z,g,sf,vf,sc,vc,tf,m in rows)
        print(f"{key} {kind=} {delta=} mode={degree} kappa={peak/gc:.6f}", flush=True)
    spectra = harmonic_spectrum(shell, qc) if active else []
    return limits, paths, spectra


def write_csv(path, rows):
    if rows:
        with path.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def survey(destination):
    """Build the paper tables and convergence cases with the same solver."""
    destination.mkdir(parents=True, exist_ok=True)
    ranges = [.001, .01, .1, .3, 1.]
    ends = [.001, .1, 1.]
    main_cases = [
        ("solid", 100, .10, 64, 1, [.1]), ("solid", 100, .17, 64, 1, [.1]),
        ("solid", 100, .30, 64, 1, ranges), ("solid", 100, .34, 64, 1, [.1]),
        ("sandwich", 100, .10, 64, 1, ranges), ("ribbed", 100, .10, 64, 1, ends),
        ("sandwich", 25, .10, 64, 1, ends), ("solid", 200, .30, 88, 1, ends),
    ]
    checks = [("solid", 200, .30, 88, 1, [.1]), ("solid", 100, .30, 40, 1, [.1]),
              ("solid", 100, .30, 88, 2, [.1]), ("sandwich", 100, .10, 96, 2, [.1]),
              ("sandwich", 25, .10, 128, 2, [.1]),
              ("ribbed", 100, .10, 96, 2, [.1]), ("sandwich", 25, .10, 176, 3, [.1])]
    limits, paths, spectra, checks_out = [], [], [], []
    for collection, tasks in [(limits, main_cases), (checks_out, checks)]:
        for section, aspect, nu, n, nrad, deltas in tasks:
            validate = collection is checks_out
            pressure = validate and aspect==200
            kinds = ["dimple"] if pressure or n==176 else ["dimple", "eigen"]
            res, curve, modes = experiment(aspect, nu, section, n,
                [(kind, d) for kind in kinds for d in deltas],
                .03 if validate and n==88 and nrad==2 else .06,
                "pressure" if pressure else "gravity", nrad, not validate and nu==.17)
            collection.extend(res)
            if not validate:
                paths.extend(curve)
                spectra.extend(modes)
    for key, records in [("limits", limits), ("paths", paths), ("active", spectra),
                         ("validation", checks_out)]:
        write_csv(destination / f"shell_fem_{key}.csv", records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--survey", type=Path, metavar="DIR", help="reproduce complete tables in DIR")
    p.add_argument("--aspect", type=float, default=100.)
    p.add_argument("--nu", type=float, default=.3)
    p.add_argument("--section", choices=["solid", "sandwich", "ribbed"], default="solid")
    p.add_argument("--n", type=int, default=64, help="elements per hemisphere in theta")
    p.add_argument("--nrad", type=int, default=1, help="radial Q2 elements per layer")
    p.add_argument("--load", choices=["gravity","pressure"], default="gravity")
    p.add_argument("--step", type=float, default=.06)
    p.add_argument("--deltas", type=float, nargs="+", default=[.001,.01,.1,.3,1.])
    p.add_argument("--kinds", nargs="+", choices=["dimple","eigen"], default=["dimple","eigen"])
    p.add_argument("--active", action="store_true")
    p.add_argument("--prefix", type=Path, default=Path("shell_fem"))
    args = p.parse_args()
    if args.survey is not None:
        survey(args.survey)
        return
    if args.aspect <= 1 or not -.99 < args.nu < .5 or min(args.n, args.nrad) < 1:
        p.error("Require R/t > 1, -0.99 < nu < 0.5, and positive element counts")
    if args.active and (args.section == "ribbed" or args.load != "gravity"):
        p.error("The harmonic spectrum requires an unribbed gravity-loaded shell")
    outputs = experiment(args.aspect, args.nu, args.section, args.n,
                         [(k,d) for k in args.kinds for d in args.deltas],
                         args.step, args.load, args.nrad, args.active)
    for suffix, data in zip(["limits","paths","active"], outputs):
        write_csv(Path(f"{args.prefix}_{suffix}.csv"), data)


if __name__ == "__main__":
    main()
