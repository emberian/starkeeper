"""Generate radial profiles and the mass/accretion-rate map using structure.py."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
import pynucastro as pyna

from structure import MSUN_KG, mdot_eddington, trajectory


def pp_initiations(rows, rates):
    # Count reaction events per incoming baryon with Xp=1 held fixed; this
    # diagnostic deliberately makes no inference about downstream reactions.
    T = np.array([r["T_K"] for r in rows])
    rho = np.array([r["rho_cgs"] for r in rows])
    times = np.array([r["t_s"] for r in rows])
    counts = []
    coverage = 0.
    for rate in rates:
        count, coverage = 0., 0.
        for i, dt in enumerate(np.diff(times)):
            # Clip the time interval at T9=10. Assume log-linear T and rho
            # in time between samples, in accord with the published mesh.
            lo, hi = 0., 1.
            if min(T[i:i+2]) >= 1.e10:
                continue
            if max(T[i:i+2]) > 1.e10:
                f = np.log(1.e10/T[i])/np.log(T[i+1]/T[i])
                if T[i]>1.e10:
                    lo=f
                else:
                    hi=f
            coverage += (hi-lo)*dt
            val=[]
            for f in (lo,(lo+hi)/2,hi):
                tf = T[i]*(T[i+1]/T[i])**f
                rf = rho[i]*(rho[i+1]/rho[i])**f
                val.append(rate.prefactor*rf**rate.dens_exp*rate.eval(tf))
            count += dt*(hi-lo)*(val[0]+4*val[1]+val[2])/6
        counts.append(count)
    return counts[0], counts[1], coverage/times[-1]


_RATES = None


def load_rates():
    global _RATES
    lib = pyna.ReacLibLibrary()
    rates = [r for r in lib.get_rates()
             if r.reactants == [pyna.Nucleus("p")]*2 and r.products == [pyna.Nucleus("d")]]
    _RATES = sorted(rates, key=lambda r:r.dens_exp)
    assert [r.dens_exp for r in _RATES] == [1,2]


def model(args):
    m, d, a, spin, ye, name, n = args
    metadata = dict(family=name,mass_kg=m,mdot_edd=d,alpha=a,spin=spin,ye=ye,
                    mdot_kg_s=d*mdot_eddington(m))
    # Sampling to 10 rg gives a common, harvestable inner boundary.
    try:
        rows = trajectory(m, d, a, spin, x_in=10., n=n, ye=ye, ion_abundance=1.,
                          free_nucleons=1.)
    except RuntimeError as e:
        return dict(**metadata, status=str(e)), []
    flags = sorted({f for r in rows for f in r['flags'].split('|') if f!='ok'})
    pp, pep, coverage=pp_initiations(rows, _RATES)
    inner = rows[-1]
    out = dict(**metadata, status="computed", x_in=inner['x'], x_out=rows[0]['x'],
               T_max_K=max(r['T_K'] for r in rows), rho_max_cgs=max(r['rho_cgs'] for r in rows),
               T_inner_K=inner['T_K'],rho_inner_cgs=inner['rho_cgs'],
               h_inner=inner['h_over_r'], tvis_inner_s=inner['tvis_s'],
               f_prad_inner=inner['f_prad'], f_nu_inner=inner['f_nu'],
               f_adv_inner=inner['f_adv'], max_f_nu=max(r['f_nu'] for r in rows),
               tau_eff_min=min(r['tau_eff'] for r in rows),pass_s=inner['t_s'],
               pp_events_per_baryon_T9le10=pp, pep_events_per_baryon_T9le10=pep,
               pp_time_coverage=coverage, max_residual=max(r['residual'] for r in rows),
               flags="|".join(flags) or "ok")
    # The pp and pep diagnostic assumes unchanging, pure hydrogen feed.
    if ye != 1.:
        out['pp_events_per_baryon_T9le10'] = out['pep_events_per_baryon_T9le10'] = ''
    keep = name != 'ordinary' or (m in (1.e15,1.e21,1.e26,1.e32) and d==1 and a==.01)
    return out, [dict(**metadata, **{k:v for k,v in r.items() if k not in metadata}) for r in rows] if keep else []


def save(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="") as f:
        writer=csv.DictWriter(f, fieldnames=keys, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main(workers):
    masses=[10.**m for m in range(15,33)]
    rates=[1.e-3,.01,.1,1.,10.,100.]
    ordinary=[(m,d,a,0.,1.,'ordinary',49)
              for m,d,a in product(masses,rates,(.001,.01,.1,.3))]
    # Same dimensionless rate across M for scaling, plus physical GRB units.
    hyper=[(m*MSUN_KG,d,.03,0.,ye,'hyper',65)
           for m,d,ye in product((1,3,10),(1.e12,1.e13,1.e14,1.e15),(.3,1.))]
    spins=[(1.e21,d,.01,s,1.,'spin',65) for d,s in product((.1,10.),(-.8,.8))]
    convergence=[(m,d,a,0.,1.,'radial_refinement',193)
                 for m,d,a in ((1.e21,1.,.01),(1.e26,.1,.01),(1.e32,10.,.1))]
    jobs=ordinary+hyper+spins+convergence
    with ProcessPoolExecutor(workers, initializer=load_rates) as exe:
        results=list(exe.map(model,jobs,chunksize=3))
    dest=Path(__file__).parent
    save(dest/'structure_grid.csv', [s for s,r in results])
    save(dest/'structure_profiles.csv', [row for s,r in results for row in r])
    print(f"{sum(s['status']=='computed' for s,r in results)}/{len(jobs)} radial profiles solved")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',default=4,type=int)
    main(ap.parse_args().workers)
