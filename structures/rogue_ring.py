"""Normal modes of an initially hydrostatic, homogeneous self-gravitating elastic cylinder.

Length, density, and frequency-squared units inside the cylinder solver are a,
rho and G*rho. The azimuthal index is about the cylinder axis. Run with --fluid
for the independent, local active-ballast calculation in ring_control.py.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.constants import G, Julian_year, astronomical_unit
from scipy.integrate import quad
from scipy.linalg import eigvals, eigvalsh, solve
from scipy.optimize import brentq
from scipy.special import eval_jacobi, iv, ivp, kv, kvp, roots_legendre

A = 42_361e3 / 2
B = 40.85 * astronomical_unit / 2
RHO = 1000.
STRESS = G * RHO**2 * A**2
FREQ2 = G * RHO
OMEGA_EQ = np.sqrt(np.pi * FREQ2 * (A/B)**2 * (np.log(8*B/A) - 1.25))


def radial_basis(r, power, size):
    """Values and two radial derivatives of r**p times Jacobi polynomials in r²."""
    t = 2*r*r - 1
    n = np.arange(size)
    j = eval_jacobi(n, 0, power, t)
    dj = np.zeros(size)
    ddj = np.zeros(size)
    dj[1:] = (n[1:]+power+1)/2 * eval_jacobi(n[1:]-1, 1, power+1, t)
    ddj[2:] = (n[2:]+power+1)*(n[2:]+power+2)/4 * eval_jacobi(n[2:]-2, 2, power+2, t)
    return (r**power * j, power*r**(power-1)*j + 4*r**(power+1)*dj,
            power*(power-1)*r**(power-2)*j + (8*power+4)*r**power*dj + 16*r**(power+2)*ddj)


def cylinder_pencil(x, ell, nu, size, mu):
    """Interior equations + surface traction and exact exterior vacuum matching.

    At finite nu the advected initial pressure and volume density perturbations
    couple shear and compression in the interior. At nu=.5 pressure is a
    multiplier and the analytical surface determinant below is available too.
    """
    if not (x > 0 and ell in (0, 1) and -1 < nu <= .5):
        raise ValueError("require ka > 0, ell = 0 or 1, -1 < nu <= 1/2")
    ndis = 2 + int(ell == 1)
    pressure = nu == .5
    width = (ndis + 1 + int(pressure))*size
    rows, inertia = [], []
    def add(row, mass=None):
        rows.append(row)
        inertia.append(np.zeros(width) if mass is None else mass)

    # A pressure multiplier has no traction BC of its own. Each pressure
    # equation enforces divergence at one of size distinct radial positions.
    radii = np.sqrt((1 + roots_legendre(size-1)[0])/2)
    for r in [*radii, 1.]:
        def field(group, power):
            out = np.zeros((3, width))
            out[:, group*size:(group+1)*size] = radial_basis(r, power, size)
            return out
        if ell == 1:
            plus, minus = field(0, 0), field(1, 2)
            (u, ur, urr), (v, vr, vrr) = plus + minus, plus - minus
        else:
            u, ur, urr = field(0, 1)
            v, vr, vrr = np.zeros((3, width))
        w, wr, wrr = field(ndis-1, ell)
        phi, phir, phirr = field(ndis, ell)
        # One exact regular harmonic Bessel column and size-1 independent
        # r^(ell+2) polynomials span the potential particular solution.
        pcol = ndis*size
        phi[pcol:pcol+size], phir[pcol:pcol+size], phirr[pcol:pcol+size] = np.column_stack((
            np.array([iv(ell,x*r), x*ivp(ell,x*r), x*x*ivp(ell,x*r,2)])/iv(ell,x),
            radial_basis(r, ell+2, size-1)))
        div = ur + (u-ell*v)/r - x*w
        divr = urr + (ur-ell*vr)/r - (u-ell*v)/r**2 - x*wr
        if pressure:
            # b = material pressure change with sign reversed, i.e. isotropic tensile stress
            bulk, bulkr, _ = field(ndis+1, ell)
            add(div)
        else:
            lame = mu * 2*nu/(1-2*nu)
            bulk, bulkr = lame*div, lame*divr
        if r == 1.:
            add(bulk + 2*mu*ur)
            if ell:
                add(vr-v+ell*u)
            add(wr+x*u)
            add(phir - x*kvp(ell,x)/kv(ell,x)*phi + 4*np.pi*u)
            continue
        lap = ell**2/r**2 + x*x
        lu = urr + ur/r - lap*u + (2*ell*v-u)/r**2
        lv = vrr + vr/r - lap*v + (2*ell*u-v)/r**2
        lw = wrr + wr/r - lap*w
        advected = 2*np.pi*r*u
        add(-mu*(lu+divr)-bulkr+2*np.pi*(u+r*ur-r*div)+phir, u)
        if ell:
            add(-mu*(lv+ell*div/r)-ell*(bulk-advected-phi)/r, v)
        add(-mu*(lw+x*div)-x*(bulk-advected-phi), w)
        add(phirr+phir/r-lap*phi+4*np.pi*div)
    return np.array(rows), np.array(inertia)


def real_roots(lhs, rhs):
    scale = np.maximum(np.max(abs(lhs), axis=1), np.max(abs(rhs), axis=1))
    vals = eigvals(lhs/scale[:,None], rhs/scale[:,None], homogeneous_eigvals=True)
    finite = abs(vals[1]) > 1e-11 * (1 + abs(vals[0]))
    vals = vals[0,finite]/vals[1,finite]
    return np.sort(vals.real[abs(vals.imag)<1e-7*(1+abs(vals.real))])


def eigenfrequency(x, ell, nu, mu, order):
    k, mass = cylinder_pencil(x, ell, nu, order, mu)
    vals = real_roots(k, mass)
    return vals[0]


def critical_mu(x, ell, nu, order):
    c0, _ = cylinder_pencil(x, ell, nu, order, 0.)
    c1, _ = cylinder_pencil(x, ell, nu, order, 1.)
    # The free radial traction at nu<.5 has a common mu factor. At mu=0
    # a zero root appears, which does not affect the largest positive root.
    roots = real_roots(-c0, c1-c0)
    return max(0., roots[-1])


def surface_determinant(x, ell, mu, omega2):
    """Exact incompressible surface BVP determinant, common zero-frequency factor removed."""
    c_grav = 2*np.pi*(1-2*iv(ell,x)*kv(ell,x))
    def columns(s):
        q = np.sqrt(complex(x*x-s/mu))
        if abs(q) < 1e-12:
            q = 1e-12
        def jet(l, q):
            return np.array([q**j*ivp(l,q,j) for j in range(3)])/q**l
        def traction(u, du, v, dv, w, dw, H=0.):
            return [2*mu*du+c_grav*u-s*H, mu*(dv-v+ell*u), mu*(dw+x*u)]
        h, hr, hrr = jet(ell, x)
        cols = [traction(hr, hrr, ell*h, ell*(hr-h), x*h, x*hr, h)]
        f, fr, frr = jet(ell, q)
        if ell:
            cols.append(traction(ell*f, ell*(fr-f), fr, frr, 0, 0))
        d, dr, _ = jet(ell+1, q)
        cols.append(traction(x*d, x*dr, -ell*x*d, -ell*x*dr, f, fr))
        mat = np.asarray(cols).T
        if ell == 0:
            mat = mat[[0,2],:]
        return np.linalg.det(mat)
    if omega2 == 0:
        h = 1e-10*min(1.,mu*x*x)
        return columns(1j*h).imag/h
    return columns(omega2).real/omega2


def fluid_omega2(x, ell=0):
    return 2*np.pi*x*ivp(ell,x)/iv(ell,x)*(1-2*iv(ell,x)*kv(ell,x))


def layered_shell(x, solid_density, mass_fraction):
    """Static varicose stiffness on a slipping fluid core and dense incompressible sleeve.

    Condense four exact static elastic solutions onto the two normal interface
    displacements. Eigenvalues are normalized by the elastic energy metric.
    """
    rs = solid_density/RHO
    v = mass_fraction/rs
    h = np.sqrt(1-v)
    rc = (1-mass_fraction)/(1-v)
    radii = np.array([h,1.])
    normal, shear, radial = [], [], []
    for r in radii:
        disp, tang, tract = [], [], []
        for fun, diff in [(iv,ivp),(kv,kvp)]:
            def harmonic(t):
                z = x*r
                f, fr, frr = fun(0,z), x*diff(0,z), x*x*diff(0,z,2)
                # s = rho_shell omega^2 a^2 / mu_shell
                return np.array([fr, 2*x*fr, 2*frr-t*f])
            def solenoidal(t):
                q=np.sqrt(x*x-t+0j)
                f, fr, frr = fun(0,q*r), q*diff(0,q*r), q*q*diff(0,q*r,2)
                return np.array([x*fr/q**2, fr+x*x*fr/q**2, 2*x*frr/q**2])
            # Regularize static confluence of the longitudinal and shear solutions.
            dt=1j*1e-12
            for u, t, s in [harmonic(0), (solenoidal(dt)-harmonic(dt)/x).imag/dt.imag]:
                disp.append(u)
                tang.append(t)
                tract.append(s)
        normal.append(disp)
        shear.append(tang)
        radial.append(tract)
    coefficients = solve(np.vstack([normal,shear]),np.vstack([np.eye(2),np.zeros((2,2))]))
    elastic = np.diag([-h,1.]) @ radial @ coefficients
    jumps = radii*np.array([rc-rs,rs])
    surface_g = 2*np.pi*np.array([rc*h,1.])
    kernel = iv(0,x*np.minimum.outer(radii,radii))*kv(0,x*np.maximum.outer(radii,radii))
    grav = np.diag(jumps*surface_g) - 4*np.pi*jumps[:,None]*kernel*jumps[None,:]
    modulus = eigvalsh(-grav,(elastic+elastic.T)/2)[-1]
    return max(0.,modulus), rc*RHO


def sleeve_critical_finite(x, density, fraction, nu, order=9):
    """Compressible sleeve about an incompressible fluid core at neutral stability.

    Regular harmonic potential in the fluid and the decaying exterior vacuum
    solution give two exact Robin conditions on the solid annulus.
    """
    ds = density/RHO
    h = np.sqrt(1-fraction/ds)
    dc = (1-fraction)/h**2
    j = np.arange(order)
    nvar = 3*order
    elastic, gravity = [], []
    def row(e, g):
        elastic.append(e)
        gravity.append(g)
    for t in [-1., *roots_legendre(order-2)[0], 1.]:
        r = h+(t+1)*(1-h)/2
        slope = 2/(1-h)
        basis = np.zeros((3,order))
        basis[0] = eval_jacobi(j,0,0,t)
        basis[1,1:] = slope*(j[1:]+1)/2*eval_jacobi(j[1:]-1,1,1,t)
        basis[2,2:] = slope**2*(j[2:]+1)*(j[2:]+2)/4*eval_jacobi(j[2:]-2,2,2,t)
        u, ur, urr = np.pad(basis,((0,0),(0,2*order)))
        w, wr, wrr = np.pad(basis,((0,0),(order,order)))
        phi, phir, phirr = np.pad(basis,((0,0),(2*order,0)))
        zero = np.zeros(nvar)
        d = ur + u/r - x*w
        dr = urr + ur/r-u/r**2-x*wr
        g = 2*np.pi*(ds*r+(dc-ds)*h**2/r)
        gp = 2*np.pi*(ds-(dc-ds)*h**2/r**2)
        lam = 2*nu/(1-2*nu)
        if t == -1:
            row(lam*d+2*ur,-dc*(g*u+phi))
            row(zero,wr+x*u)
            row(zero,phir-x*ivp(0,x*r)/iv(0,x*r)*phi-4*np.pi*(dc-ds)*u)
        elif t == 1:
            row(lam*d+2*ur,zero)
            row(zero,wr+x*u)
            row(zero,phir-x*kvp(0,x)/kv(0,x)*phi+4*np.pi*ds*u)
        else:
            row(urr+ur/r-(1/r**2+x*x)*u+(1+lam)*dr,
                ds*(g*d-gp*u-g*ur-phir))
            row(wrr+wr/r-x*x*w+(1+lam)*x*d,-ds*x*(g*u+phi))
            row(zero,phirr+phir/r-x*x*phi+4*np.pi*ds*d)
    roots = real_roots(-np.array(gravity),np.array(elastic))
    return max(0.,roots[-1])


def sleeve_budget(x,shear,density,nu=.5):
    max_fraction = 1.
    def required(f):
        if nu == .5:
            return layered_shell(x,density,f)[0]
        return sleeve_critical_finite(x,density,f,nu)
    def margin(f):
        return shear*1e9/STRESS-required(f)
    samples = np.linspace(.015,max_fraction,55)
    margins = [margin(f) for f in samples]
    transitions = [brentq(margin,a,b) for a,b,fa,fb in zip(
        samples,samples[1:],margins,margins[1:]) if fa*fb<0]
    stable = []
    for a,b in zip([samples[0],*transitions],[*transitions,max_fraction]):
        if margin((a+b)/2)>0:
            stable.append([float(a),float(b)])
    out = dict(stable_sleeve_mass_intervals=stable,
               required_shear_GPa_all_mass_sleeve=required(1.)*STRESS/1e9)
    if stable:
        f=stable[0][0]
        out.update(sleeve_thickness_km=A*(1-np.sqrt(1-f*RHO/density))/1e3,
                   core_density_at_onset_kg_m3=layered_shell(x,density,f)[1])
    return out


def hoop(young):
    """Euler circular ring and a gravity-coupled rotating slender-line cross-check."""
    gline = G*np.pi*RHO*(A/B)**2
    def grav_average(fn, eps):
        return 2*quad(fn,0,np.pi,args=(eps,),points=[eps,20*eps],
                      epsabs=2e-10,epsrel=2e-10,limit=200)[0]
    def radial(t, eps):
        c = 2*np.sin(t/2)**2
        return c/(2*c+eps*eps)**1.5
    eps = brentq(lambda e: gline*grav_average(radial,e)/OMEGA_EQ**2-1, .1*A/B, 3*A/B, xtol=1e-17)
    rows = []
    for n in [2,3,4,8,16,64]:
        def grav(t, eps):
            c, st = 2*np.sin(t/2)**2, np.sin(t)
            em = np.expm1(1j*n*t)
            delta = np.array([-em+(1+em)*(c+1j*st/n),
                              -1j*em/n-(1+em)*(st-1j*c/n)])
            d2 = 2*c+eps**2
            along = c*delta[0] - st*delta[1]
            return (np.vdot(delta,delta).real-3*abs(along)**2/d2)/d2**1.5
        gravity = gline*grav_average(grav,eps)/2
        euler = young*(A/B)**2*(n*n-1)/4
        for name,omega in [('claimed',2*np.pi/(70.6*Julian_year)), ('equilibrium',OMEGA_EQ)]:
            sigma = RHO*B*B*(OMEGA_EQ**2-omega**2)
            geom = -(OMEGA_EQ**2-omega**2)*(n-1/n)**2
            bending = young*A*A/(4*RHO*B**4)*(n*n-1)**2
            norm = 1+n**-2
            stiffness = (gravity + geom + bending)/norm-omega**2
            gyro = 4*n*omega/(1+n*n)
            disc = stiffness + gyro**2/4
            rows.append(dict(n=n, spin=name, compressive_stress_Pa=sigma,
                             euler_critical_Pa=euler, rotating_discriminant_s2=disc,
                             line_growth_time_yr=1/(np.sqrt(-disc)*Julian_year) if disc<0 else None))
    return eps, rows


def calculate(order):
    x=.58
    mu0=brentq(lambda m:surface_determinant(x,0,m,0), .01,10.)
    modes = []
    for k in [.025,.1,.3,x,1.,1.5]:
        for ell in (0,1):
            for nu in (.2,.3,.45,.5):
                modulus = critical_mu(k,ell,nu,order)
                # A fixed 90 GPa tangent facilitates comparisons between modes.
                mu = 90e9/STRESS
                w2 = eigenfrequency(k,ell,nu,mu,order)
                row = dict(ka=k, ell=ell, nu=nu, mucrit_GPa=modulus*STRESS/1e9,
                           mu_GPa=90., omega2_s2=w2*FREQ2)
                if nu == .5:
                    width=max(abs(w2)*.005, 1e-5)
                    check=brentq(lambda z:surface_determinant(k,ell,mu,z),w2-width,w2+width,xtol=2e-13)
                    row['surface_Bessel_omega2_s2']=check*FREQ2
                modes.append(row)
    material = {}
    # Nominal tangent moduli for the homogenized bound and resolved sleeve.
    # CNT is an optimistic parameter case, not a measured bulk laminate modulus.
    for name, shear, density, nu in [('steel',79.,7850.,.29),('SiC',180.,3210.,.17),
                                     ('CNT_optimistic',100.,1500.,.30), ('diamond',535.,3515.,.10)]:
        v = mu0*STRESS/(shear*1e9)
        mass = v*density/RHO
        material[name] = dict(shear_GPa=shear, density_kg_m3=density,
                              voigt_min_volume_fraction=v, voigt_min_mass_fraction=mass,
                              remaining_density_kg_m3=(1-mass)*RHO/(1-v) if mass<=1 else None)
        material[name]['incompressible_sleeve'] = sleeve_budget(x,shear,density)
        material[name]['compressible_sleeve'] = dict(nu=nu,**sleeve_budget(x,shear,density,nu))
    sleeve_limit=[]
    for n in (6,9,12):
        sleeve_limit.append(dict(order=n, diamond_mucrit_GPa=sleeve_critical_finite(x,3515.,.5,.1,n)*STRESS/1e9,
              nearly_incompressible_GPa=sleeve_critical_finite(x,3515.,.5,.49999,n)*STRESS/1e9))
    fluid_limit = []
    fluid_root = fluid_omega2(x)
    for shear_ratio in (.01,.001,.0001):
        root = brentq(lambda z: surface_determinant(x,0,shear_ratio,z),
                      1.3*fluid_root,.7*fluid_root)
        fluid_limit.append(dict(mu_over_G_rho2_a2=shear_ratio,
                                relative_omega2_error=root/fluid_root-1))
    eps, hoops = hoop(1e12)
    levels=[]
    for n in sorted({max(4,order-3),order,order+2}):
        levels.append(dict(order=n,mucrit_nu03_GPa=critical_mu(x,0,.3,n)*STRESS/1e9,
                           incompressible_GPa=critical_mu(x,0,.5,n)*STRESS/1e9,
                           kink_nu03_omega2_s2=eigenfrequency(x,1,.3,90e9/STRESS,n)*FREQ2))
    return dict(scale_GPa=STRESS/1e9, central_pressure_GPa=np.pi*STRESS/1e9,
                period_yr=2*np.pi/OMEGA_EQ/Julian_year, wavelength_m=2*np.pi*A/x,
                toroidal_n=x*B/A, fluid_growth_s=1/np.sqrt(-fluid_omega2(x)*FREQ2),
                exact_incompressible_critical_GPa=mu0*STRESS/1e9,
                fluid_Bessel_limit=fluid_limit,
                dispersion=modes, order_check=levels, material_bounds=material,
                sleeve_order_check=sleeve_limit, sleeve_Bessel_check_GPa=layered_shell(x,3515.,.5)[0]*STRESS/1e9,
                hoop_assumed_Young_Pa=1e12, calibrated_line_softening_over_b=eps, hoop=hoops)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--order',type=int,default=9)
    p.add_argument('--json',type=Path,help="write results to this path")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--fluid',action='store_true',help="run the separate active ballast design")
    mode.add_argument('--ka',type=float,help="solve a single solid-cylinder wavenumber")
    p.add_argument('--ell',type=int,choices=(0,1),default=0)
    p.add_argument('--nu',type=float,default=.30)
    p.add_argument('--mu-gpa',type=float,default=90.)
    args=p.parse_args()
    if args.order < 4:
        p.error("radial order must be at least 4")
    if args.fluid:
        if __package__:
            from .ring_control import calculate as active
        else:
            from ring_control import calculate as active
        data = active()
    elif args.ka is None:
        data = calculate(args.order)
    else:
        if args.ka <= 0 or args.mu_gpa <= 0 or not -1 < args.nu <= .5:
            p.error("require positive ka, shear modulus, and -1 < nu <= 0.5")
        w2 = eigenfrequency(args.ka,args.ell,args.nu,args.mu_gpa*1e9/STRESS,args.order)
        crit = critical_mu(args.ka,args.ell,args.nu,args.order)
        data = dict(ka=args.ka, ell=args.ell, nu=args.nu, mu_GPa=args.mu_gpa,
                    mucrit_GPa=crit*STRESS/1e9, omega2_s2=w2*FREQ2)
    result=json.dumps(data,indent=2,allow_nan=False)+'\n'
    if args.json:
        args.json.write_text(result)
    else:
        print(result,end='')


if __name__=='__main__':
    main()
