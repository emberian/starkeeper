"""Enclose continuous single-pass pp/pep counts in the circular-stress model."""
import csv
from math import inf, nextafter
from pathlib import Path

import numpy as np
from mpmath import iv
import pynucastro as pyna

iv.dps = 35
I = iv.mpf
ONE_THIRD = I(1)/3
MU, KB, C = map(I, ("1.66053906660e-24", "1.380649e-16", "2.99792458e10"))
G, ME, HBAR = map(I, ("6.67430e-8", "9.1093837015e-28", "1.054571817e-27"))
KAPPA, ETA = I("6.6524587321e-25")/MU, I("0.1")
# A, D have units of specific pressure. z = p_F/(m_e c), rho = RHO_Z * z^3.
A9 = KB*I("1e9")/MU
D = ME*C**2/(10*iv.sqrt(2)*MU)
RHO_Z = MU*(ME*C/HBAR)**3/(3*iv.pi**2)
MDOT_MAX, ALPHA_MIN, MASS_MIN_G = I(100), I(".001"), I("1e18")


def upper(x):
    return nextafter(float(x.b), inf)


def charge_orbit(x, a):
    B = 1 - 3/x + 2*a/x**I("1.5")
    L = iv.sqrt(x)*(1-2*a/x**I("1.5")+a**2/x**2)/iv.sqrt(B)
    return B, L


def isco(a):
    z1 = 1 + (1-a**2)**ONE_THIRD*((1+a)**ONE_THIRD+(1-a)**ONE_THIRD)
    z2 = iv.sqrt(3*a**2+z1**2)
    sign = 1 if a > 0 else -1 if a < 0 else 0
    return 3+z2-sign*iv.sqrt((3-z1)*(3+z1+2*z2))


def geometry(x0, x1, a, inner_L, bins=768):
    # Piecewise interval upper Riemann sum in d ln x. I_PT <= L-L_ISCO.
    dlog = iv.ln(I(x1)/x0)/bins
    result, max_density = I(0), I(0)
    for i in range(bins):
        x=x0*iv.exp(dlog*I([i,i+1]))
        B,L = charge_orbit(x,a)
        vertical = 1-4*a/x**I("1.5")+3*a**2/x**2
        delta = 1-2/x+a**2/x**2
        integral = L.b-inner_L.a
        Gx = I(4)/9 * integral**2 * vertical**I("1.5") * iv.sqrt(B)/(x**I("3.5")*delta**4)
        Jx = I(2)/3 * integral*vertical/(x**I("3.5")*delta**2)
        result += dlog*Gx.b
        max_density=max(max_density,Jx.b)
    return result.b, max_density


def rate_intervals(rate, temp):
    # Evaluate the coefficient objects actually loaded by pynucastro over a
    # closed interval. Opposing signed powers overestimate their combined range.
    basis=(1,1/temp,temp**(-ONE_THIRD),temp**ONE_THIRD,temp,
           temp**(5*ONE_THIRD),iv.ln(temp))
    return sum(iv.exp(sum(I(float(c))*v for c,v in zip(s.a,basis,strict=True)))
               for s in rate.sets)


def rate_bounds(bins=1024):
    library = pyna.ReacLibLibrary()
    pp,pep = sorted(library.get_rate_by_nuclei(["p","p"],["d"]), key=lambda r:r.dens_exp)
    assert (pp.dens_exp,pep.dens_exp)==(1,2) and pp.prefactor==pep.prefactor==.5
    records = []
    for i in range(bins):
        T9 = I(10)**(-2 + 3*I([i,i+1])/bins)
        pp_rate = rate_intervals(pp,T9)
        pep_rate = rate_intervals(pep,T9)
        if i%128==0:
            # Independently compare interval evaluation against the library.
            for rate,enc in ((pp,pp_rate),(pep,pep_rate)):
                t=float(T9.mid)
                assert rate.eval(float(t*1.e9)) in enc
        records.append((T9,pp_rate,pep_rate))
    return records


def helm_floor_check():
    """Enclose the cold-pressure lower bound under log-bilinear interpolation."""
    with np.load(Path(__file__).with_name("structure_eos.npz")) as table:
        logp=table['values'][0]
    # The support domain is log10(T)=7..10, including its two bordering
    # rows with a spare row for rounding of logarithmic grid coordinates.
    min_ratio=None
    for i in range(logp.shape[1]-1):
        low=I(10)**I(float(np.min(logp[79:142,i:i+2])))
        high_rho=I(10)**(-12+I(i+1)/20)
        z=(high_rho/RHO_Z)**ONE_THIRD
        floor=high_rho*D*min((z**2).b,z.b)
        ratio=(low/floor).a
        min_ratio=ratio if min_ratio is None else min(min_ratio,ratio)
    if min_ratio <= 1:
        raise RuntimeError("tabulated lepton pressure violates the analytic envelope")
    return min_ratio


def bound(x0, x1, a, L0, rates):
    geom,density_geom=geometry(x0,min(x1,1000),a,L0)
    if x1 == inf:
        # Above 1000 rg, all |spin|<=1 have L<1.01 sqrt(x), B<1,
        # V<1.001 and delta>=0.998, hence G<0.5 x^(-5/2), J<0.7 x^(-3).
        geom += I("0.2")/I(1000)**I("2.5")
        density_geom=max(density_geom,I(".7")/1000**3)
    rgmin=G*MASS_MIN_G/C**2
    density_max=MDOT_MAX*C**3*density_geom/(KAPPA*ETA*ALPHA_MIN*rgmin)
    # For z>=1, rho c_s^3 >= rho_z * D^(3/2) z^(9/2).
    zmax=max(I(1),(density_max/(RHO_Z*D**I("1.5")))**(I(2)/9))
    pp,pep_low,pep_high = I(0),I(0),I(0)
    for T9,p,q in rates:
        A = A9*T9
        pp = max(pp,(p/A**I("2.5")).b)
        # z <= 1: unconstrained maximum at z^2=3A/(2D). The second
        # upper bound follows independently from z<=1 and c_s²>=A.
        low1 = RHO_Z*(I(3)/2)**I("1.5")/(D**I("1.5")*A*(I(5)/2)**I("2.5"))
        low2 = RHO_Z/A**I("2.5")
        pep_low = max(pep_low,(q*min(low1.b,low2.b)).b)
        # z >= 1: z^3/(A+Dz)^(5/2) increases monotonically.
        hi=RHO_Z*zmax**3/(A+D*zmax)**I("2.5")
        pep_high=max(pep_high,(q*hi).b)
    prefactor = I(".5")*geom*C**4*MDOT_MAX/(ETA*KAPPA*ALPHA_MIN**2)
    return dict(geometric_integral_upper=upper(geom),fermi_z_upper=upper(zmax),
                pp_per_baryon_upper=upper(prefactor*pp),
                pep_per_baryon_upper=upper(prefactor*max(pep_low,pep_high)))


def main():
    print("Tabulated pressure/floor >",helm_floor_check(),flush=True)
    rates=rate_bounds()
    rows=[]
    for label in ("all","-0.8","0","0.8","0.9"):
        a = I([-1,1]) if label=="all" else I(label)
        xisco = None if label=="all" else isco(a)
        lower_L = I(0) if label=="all" else charge_orbit(xisco,a)[1]
        starts = [('10',I(10))]
        if xisco is not None:
            starts.append(('ISCO',xisco.a))
        for name,x0 in starts:
            for x1 in (100,1000,inf):
                rows.append(dict(spin=label,x_in=name,x_out=x1,
                                 **bound(x0,x1,a,lower_L,rates)))
    path=Path(__file__).with_name('weak_bound.csv')
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(rows[:2])


if __name__ == '__main__':
    main()
