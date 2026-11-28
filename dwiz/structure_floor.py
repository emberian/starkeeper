"""Test whether zero-temperature degeneracy support excludes a local steady root."""
from pathlib import Path
import csv
import re
from math import asinh, pi, sqrt

from structure import G, C, MU, TE, K, mdot_eddington, orbit


def exclusion_ratio(m, mdot_ratio, alpha, a, ye, x):
    rg=G*m*1.e3/C**2
    mdot=mdot_eddington(m)*1.e3*mdot_ratio
    factor,shear,vertical,*_=orbit(x,a)
    F=mdot*C*C/(4*pi*rg*rg)*factor
    # H_max corresponds to zero radiative and neutrino flux.
    cs2max=F*4*pi*(x*rg)**2/(1.5*mdot)
    omega_z=vertical*C/rg
    Hmax=sqrt(cs2max)/omega_z
    rhomin=F/(alpha*omega_z*(shear*C/rg)**2*Hmax**3)
    compton=3.8615926796e-11
    z=compton*(3*pi*pi*rhomin*ye/MU)**(1/3)
    if z<.02:
        p0=K*TE*z**5/(15*pi**2*compton**3)*(1-5*z*z/14)
    else:
        p0=K*TE/(24*pi*pi*compton**3)*(z*(2*z*z-3)*sqrt(1+z*z)+3*asinh(z))
    return x, rhomin, sqrt(cs2max)/C, p0/(rhomin*cs2max)


def main():
    dest=Path(__file__).parent
    with (dest/'structure_grid.csv').open() as f:
        rows=list(csv.DictReader(f))
    output=[]
    for r in rows:
        if r['status']=='computed':
            continue
        m,d,alpha,spin,ye=(float(r[k]) for k in ('mass_kg','mdot_edd','alpha','spin','ye'))
        x=float(re.search(r'x=([\d.+e-]+)',r['status']).group(1))
        _,rho,cs,ratio=exclusion_ratio(m,d,alpha,spin,ye,x)
        output.append(dict(mass_kg=m,mdot_edd=d,alpha=alpha,x=x,rho_min_cgs=rho,
                           cs_max_over_c=cs,pressure_floor_ratio=ratio,
                           degeneracy_excludes=int(ratio>1)))
    with (dest/'structure_floor.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['mass_kg','mdot_edd','alpha','x','rho_min_cgs',
                                       'cs_max_over_c','pressure_floor_ratio','degeneracy_excludes'],
                         lineterminator='\n')
        w.writeheader()
        w.writerows(output)
    print(len(output), sum(r['degeneracy_excludes'] for r in output))


if __name__=='__main__':
    main()
