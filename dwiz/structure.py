"""Vertically averaged radial models. CGS internally. See structure_notes.md."""
from functools import lru_cache
from importlib.metadata import distribution
from math import asinh, exp, log, log10, log1p, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, root

G, C, K, MU = 6.67430e-8, 2.99792458e10, 1.380649e-16, 1.66053906660e-24
SIGMA, THOMSON, TE = 5.670374419e-5, 6.6524587321e-25, 5.92989658e9
MSUN_KG = 1.98847e30
EDD_KAPPA, EDD_EFF = THOMSON / MU, 0.1


def mdot_eddington(mass_kg):
    """Reference hydrogen Eddington mass flux in kg/s (fixed 10% efficiency)."""
    return 4*pi*G*mass_kg/(EDD_KAPPA*EDD_EFF*C)


def isco(spin):
    if not -1 < spin < 1:
        raise ValueError("require -1 < spin < 1")
    z1 = 1 + (1-spin**2)**(1/3)*((1+spin)**(1/3) + (1-spin)**(1/3))
    z2 = sqrt(3*spin**2 + z1*z1)
    return 3 + z2 - np.sign(spin)*sqrt((3-z1)*(3+z1+2*z2))


def kerr(x, a):
    """Prograde-coordinate orbital frequency, specific E, L and dt/dtau."""
    y = np.sqrt(x)
    d = np.sqrt(1 - 3/x + 2*a/y**3)
    return (1/(y**3+a), (1-2/x+a/y**3)/d,
            y*(1-2*a/y**3+a*a/x**2)/d, (1+a/y**3)/d)


@lru_cache(maxsize=65536)
def orbit(x, a):
    om, energy, _, ut = kerr(x, a)
    dom = -1.5*sqrt(x)*om**2
    def integrand(z):
        # Complex-step derivative of the dimensionless angular momentum.
        return kerr(z+1.e-20j, a)[2].imag / (1.e-20*kerr(z, a)[3])
    integral = quad(integrand, isco(a), x, epsabs=1.e-14, epsrel=1.e-10)[0]
    flux_factor = (-dom)*ut**2*integral/x
    shear = (-dom)*ut**2*(x*x-2*x+a*a)/x
    vertical = om*ut*sqrt(1 - 4*a/x**1.5 + 3*a*a/x**2)
    return flux_factor, shear, vertical, om*ut, energy


@lru_cache(maxsize=1)
def helm_grid():
    with np.load(Path(__file__).with_name("structure_eos.npz")) as d:
        return d['values']


def leptons(density, T):
    """HELM log-bilinear interpolation at D = rho * Ye; edge use flagged."""
    u = min(539.99999999, max(0., (log10(density)+12)*20))
    v = min(199.99999999, max(0., (log10(T)-3)*20))
    i, j = int(u), int(v)
    f, g = u-i, v-j
    t = helm_grid()
    p, eta, n = ((1-g)*((1-f)*t[:, j, i] + f*t[:, j, i+1])
                 + g*((1-f)*t[:, j+1, i] + f*t[:, j+1, i+1]))
    return 10**p, eta, 10**n


def klein_nishina(theta):
    """Total cross section on resting leptons at a representative photon energy."""
    u = 3.83*theta
    if u < 0.01:
        return 1 - 2*u + 5.2*u*u
    ell = log1p(2*u)
    return .75*((1+u)/u**3*(2*u*(1+u)/(1+2*u)-ell)
                + ell/(2*u) - (1+3*u)/(1+2*u)**2)


@lru_cache(maxsize=1)
def weak_grid():
    directory = distribution("pynucastro").locate_file("pynucastro/data/tabular/langanke")
    grids = []
    for fname in ("langanke-p-n_electroncapture.dat", "langanke-n-p_betadecay.dat"):
        table = np.loadtxt(directory / fname, comments="!")
        d, t = np.unique(table[:, 0]), np.unique(table[:, 1])
        grids.append(table[:, 6].reshape(len(d), len(t)))
    return d, t, grids


@lru_cache(maxsize=1)
def pair_grid():
    with np.load(Path(__file__).with_name("structure_neutrinos.npz")) as data:
        return data["log_pair"]


def _bilinear(table, i, j, f, g):
    return ((1-f)*((1-g)*table[i,j] + g*table[i,j+1])
            + f*((1-g)*table[i+1,j] + g*table[i+1,j+1]))


def emissivities(T, rho, ye, free):
    ld, lt = log10(rho*ye), log10(T)
    # At T > 10^11 K continue at fixed rho*Ye/T^3, the ultrarelativistic
    # degeneracy scaling. Outside-table composition feedback is flagged.
    hot = max(0., lt-11.)
    effective_d = ld-3*hot
    u = min(269.99999999, max(0., (effective_d+12)*10))
    v = min(79.99999999, max(0., (lt-7)*20))
    i, j = int(u), int(v)
    pair = 10**(_bilinear(pair_grid(), j,i,v-j,u-i) + 9*hot) if lt>=7 else 0.
    d, t, tables = weak_grid()
    i = max(0,min(len(d)-2, int(d.searchsorted(effective_d))-1))
    j = max(0,min(len(t)-2, int(t.searchsorted(lt))-1))
    f = min(1.,max(0.,(effective_d-d[i])/(d[i+1]-d[i])))
    g = min(1.,max(0.,(lt-t[j])/(t[j+1]-t[j])))
    # Undissociated matter is assumed isospin symmetric. Rates include
    # energy per escaping neutrino and are per target particle per second.
    yp = max(0.,min(free, (free+2*ye-1)/2))
    cap_p, cap_n = (10**(_bilinear(q,i,j,f,g)+6*hot) for q in tables)
    capture = (yp*cap_p + (free-yp)*cap_n)*rho/MU
    return pair, capture


def nu_transport(T, rho, H, ye, free):
    """Thermal plus charged-current emissivity with flavor-wise grey transfer."""
    pair, capture = emissivities(T, rho, ye, free)
    t11, d10 = T/1.e11, rho/1.e10
    black = (7/8)*SIGMA*T**4
    scatter = 2.7e-7*t11**2*d10*H*free
    fs, ps, depths = [], [], []
    # Itoh sums all flavors. Split by relativistic vector + axial coupling.
    for q in (.70*pair + capture, .15*pair, .15*pair):
        abs_depth = max(1.e-60, q*H/(4*black))
        tau = abs_depth + scatter
        thick = tau/2 + 1/sqrt(3)
        weight = 1/(thick+1/(3*abs_depth))
        fs.append(4/3*black*weight)
        ps.append(4/(3*C)*black*thick*weight)
        depths.append(tau)
    return sum(fs), sum(ps), max(depths), capture, pair


@lru_cache(maxsize=1)
def entropy_grid():
    with np.load(Path(__file__).with_name("structure_eos.npz")) as data:
        return data["log_entropy"]


def specific_entropy(T, rho, ye, ions, p_rad, p_nu):
    """erg/g/K, composition fixed. Boson/fermion radiation assumes zero mu."""
    u = min(539.99999999, max(0., (log10(rho*ye)+12)*20))
    v = min(199.99999999, max(0., (log10(T)-3)*20))
    i,j = int(u),int(v)
    se = ye*10**_bilinear(entropy_grid(),j,i,v-j,u-i)
    # Only entropy *differences* at constant ion abundances enter; the
    # arbitrary constant of this mean-ion ideal gas therefore cancels.
    ni = rho*ions/MU
    nq = (2*pi*(MU/ions)*K*T)**1.5/6.62607015e-27**3
    si = ions*K/MU*(2.5+log(nq/ni))
    return se+si+4*(p_rad+p_nu)/(rho*T)


def _annulus(mass_kg, mdot_edd, alpha, spin, x, ye, ion_abundance, free_nucleons, guess,
             entropy_step=None, record_entropy=False):
    rg = G*1.e3*mass_kg/C**2
    r = x*rg
    mdot = mdot_edd*mdot_eddington(mass_kg)*1.e3
    factor, shear, vertical, omega, energy = orbit(float(x), float(spin))
    F = mdot*C*C/(4*pi*rg**2)*factor
    shear *= C/rg
    vertical *= C/rg
    orbital = omega*C/rg
    # rho H^3 fixed by local heating per face, F = nu Sigma shear^2 / 2.
    rhoH3 = F/(alpha*vertical*shear**2)
    def evaluate(params, record=False):
        lnT, lnh = params
        if abs(lnT-20)>20 or abs(lnh+6)>22:
            return (lnT-20, lnh+6)
        T, h = exp(lnT), exp(lnh)
        H = h*r
        cs = H*vertical
        rho = rhoH3/H**3
        pe, eta, nl = leptons(rho*ye, T)
        col = rho*H
        kn = klein_nishina(T/TE)
        scat = THOMSON*nl*kn*H
        # Grey fully ionized free-free approximation, referenced to hydrogen.
        absorb = max(1.e-80, 6.4e22*rho*T**-3.5*col)
        tau = absorb + scat
        diffusion = tau + 2/3
        weight = 1/(diffusion+1/(3*absorb))
        F_rad = 4/3*SIGMA*T**4*weight
        p_rad = F_rad/C*diffusion
        if free_nucleons is None:
            # Proton surplus persists even in a maximally alpha-bound mixture.
            xeq = min(1., 295.5*(rho/1.e10)**-0.75*(T/1.e11)**1.125*exp(-.82e11/T))
            free = max(abs(2*ye-1), xeq)
        else:
            free = free_nucleons
        F_nu, p_nu, tau_nu, qcap, qpair = nu_transport(T, rho, H, ye, free)
        p_ion = ion_abundance*rho*K*T/MU
        pressure = p_ion + pe + p_rad + p_nu
        F_adv = mdot/(4*pi*r*r)*1.5*cs**2
        entropy = None
        if entropy_step is not None or (record and record_entropy):
            entropy = specific_entropy(T, rho, ye, ion_abundance, p_rad, p_nu)
        if entropy_step is not None:
            s_outer, delta_log_r = entropy_step
            F_adv = mdot*T/(4*pi*r*r)*(entropy-s_outer)/delta_log_r
            heat_error = asinh((F_rad+F_adv+F_nu)/F-1)
        else:
            heat_error = log((F_rad+F_adv+F_nu)/F)
        resid = (log(pressure/(rho*cs**2)), heat_error)
        if not record:
            return resid
        ur = mdot/(4*pi*r*col)
        tau_eff = sqrt(3*absorb*tau)
        flags = []
        if h > .3:
            flags.append("thick_geometry")
        if ur*sqrt(1/(1-2/x+spin**2/x**2)) > cs:
            flags.append("transonic")
        if tau_eff < 1:
            flags.append("nonLTE")
        if T < 1.e3 or T > 1.e13 or not 1.e-12 <= rho*ye <= 1.e15:
            flags.append("helm_edge")
        if T > 1.e10:
            flags.append("above_ReacLib_10GK")
        if tau_nu > 2/3:
            flags.append("nu_opaque")
        if F_nu/F > .01 and (T > 1.e11 or not 10 <= rho*ye <= 1.e11):
            flags.append("nu_emissivity_approx")
        if (eta*K*T + K*TE) > 1.293333e6*1.602176634e-12 or T > TE:
            flags.append("weak_Ye")
        # Coulomb small-angle estimate for an ion of charge +e, ln Lambda=10.
        knudsen = (K*T)**2/(4*pi*(4.80320471e-10)**4*(rho*ion_abundance/MU)*10*H)
        if knudsen > .1:
            flags.append("ion_collisionality")
        if (rho/MU)*H**3 < 1.e3:
            flags.append("few_particles")
        result = dict(x=x, T_K=T, rho_cgs=rho, tvis_s=r/ur, tdyn_s=1/orbital,
                    eta_e=eta, pressure_cgs=pressure, h_over_r=h, tau_eff=tau_eff,
                    tau_es=scat, tau_nu=tau_nu, knudsen_ii=knudsen, num_H3=rho*H**3/MU,
                    lepton_per_net=nl*MU/(rho*ye), kn_factor=kn, qcap_cgs=qcap,
                    qpair_cgs=qpair, f_adv=F_adv/F, f_nu=F_nu/F, f_rad=F_rad/F,
                    f_prad=p_rad/pressure, f_pnu=p_nu/pressure,
                    mdot_kg_s=mdot/1.e3, spin=spin, binding=1-energy,
                    residual=max(map(abs, resid)), flags="|".join(flags) or "ok")
        if record_entropy:
            result["entropy_cgs"] = entropy
        return result
    if guess is None:
        # The optically thick root is selected by starting at the gas-supported
        # low-temperature solution, then continuing inward where possible.
        teff=(F/SIGMA)**.25
        T0=min(1.e11,max(1.e4,4*teff))
        h0=sqrt((ye+ion_abundance)*K*T0/MU)/(vertical*r)
        guess = (log(T0), log(h0))
    candidates = (guess, (log(max(1.e5,(F/SIGMA)**.25)), -4.5),
                  (log(1.e10), -2.), (log(1.e10), -.8))
    for start in candidates:
        sol = root(evaluate, start, tol=3.e-10)
        if max(map(abs, evaluate(sol.x))) < 1.e-7:
            break
    else:
        # A pair-opacity fold can eliminate the thin root. Solve the
        # hydrostatic constraint first, then bracket the surviving energy root.
        def hydro(logh):
            def balance(logt):
                return evaluate((logt, logh))[0]
            return brentq(balance, log(1.e3), log(2.e13), xtol=2.e-12)

        def flux_balance(logh):
            return evaluate((hydro(logh), logh))[1]

        previous = None
        brackets = []
        for logh in np.linspace(-17., .15, 100):
            try:
                y = flux_balance(logh)
            except ValueError:
                previous = None
                continue
            if previous is not None and previous[1]*y <= 0:
                brackets.append((previous[0], logh))
            previous = (logh, y)
        if not brackets:
            raise RuntimeError(f'no closure root at {mass_kg=:g}, {mdot_edd=:g}, {alpha=}, {x=:g}')
        lo, hi = min(brackets, key=lambda pair: abs(sum(pair)/2-guess[1]))
        h = brentq(flux_balance, lo, hi, xtol=2.e-12)
        params = (hydro(h), h)
        return evaluate(params, True), params
    return evaluate(sol.x, True), sol.x


def trajectory(mass_kg, mdot_edd, alpha, spin=0., x_out=100., x_in=None, n=48,
               ye=1., ion_abundance=1., free_nucleons=None, advect_entropy=False):
    """Return ordered annuli from outer boundary to extraction, proper time in seconds."""
    if x_in is None:
        x_in = 1.15*isco(spin)
    if not isco(spin)<x_in<x_out or n<2 or min(mass_kg,mdot_edd,alpha,ye,ion_abundance)<=0:
        raise ValueError("require positive parameters and ISCO < x_in < x_out")
    if ye>1 or ion_abundance>1 or (free_nucleons is not None and not 0<=free_nucleons<=1):
        raise ValueError("invalid composition")
    rows, guess = [], None
    for x in np.geomspace(x_out,x_in,n):
        entropy_step = None
        if rows and advect_entropy:
            entropy_step = rows[-1]["entropy_cgs"], log(rows[-1]["x"]/x)
        row, guess = _annulus(mass_kg, mdot_edd, alpha, spin, x, ye, ion_abundance,
                              free_nucleons, guess, entropy_step, advect_entropy)
        row["t_s"] = 0.
        if rows:
            prev = rows[-1]
            if abs(log(row["h_over_r"]/prev["h_over_r"])) > .55:
                row["flags"] = (row["flags"]+"|branch_jump").removeprefix("ok|")
            row["t_s"] = prev["t_s"] + .5*(row["tvis_s"]+prev["tvis_s"])*log(prev["x"]/x)
        rows.append(row)
    return rows
