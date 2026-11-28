"""Independent limiting cases for the closure. Writes the numerical comparisons."""
from pathlib import Path
import csv

import numpy as np
import pynucastro as pyna
from pynucastro.eos.electron_eos import ElectronEOS
from scipy.integrate import quad

from structure import isco, kerr, leptons, orbit


def main():
    rows = []
    for spin in (-.8, 0., .8):
        r0=isco(spin)
        eisco=kerr(r0,spin)[1]
        # Infinite-radius energy flux including photon redshift and angular
        # momentum transport. Newtonian leading tail is 3/(2R).
        xmax=1.e6
        def integrand(logx):
            x=np.exp(logx)
            f,*_,e=orbit(x,spin)
            return x*x*f*e
        emitted=quad(integrand,np.log(r0),np.log(xmax),epsabs=3.e-10)[0]+1.5/xmax
        rows.append(dict(check='NT_efficiency',spin=spin,model=emitted,reference=1-eisco,
                         relative_error=abs(emitted/(1-eisco)-1)))
    comp=pyna.Composition([pyna.Nucleus("p")])
    comp.set_all(1.)
    for rho,T in ((3.4,1.2e7),(1.35e5,4.73e9),(8.13e10,3.12e10),(1.8e9,1.27e8)):
        e,p=ElectronEOS().pe_state(rho,T,comp,compute_derivs=False)
        P,_,n=leptons(rho,T)
        for name,actual,ref in (('lepton_pressure',P,e.p+p.p),('lepton_count',n,e.n+p.n)):
            rows.append(dict(check=name,rho_cgs=rho,T_K=T,model=actual,reference=ref,
                             relative_error=abs(actual/ref-1)))
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with Path(__file__).with_name("structure_checks.csv").open("w", newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(rows)


if __name__ == '__main__':
    main()
