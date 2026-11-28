"""Inward implicit entropy transport compared with the algebraic advection closure."""
import csv
from pathlib import Path

from structure import MSUN_KG, trajectory


def main():
    rows=[]
    cases=[(1.e21,1.,.01,1.),(1.e26,.1,.01,1.),(1.e28,.1,.001,1.),
           (1.e32,10.,.1,1.),(3*MSUN_KG,1.e13,.03,.3),(3*MSUN_KG,1.e13,.03,1.),
           (3*MSUN_KG,1.e14,.03,.3),(3*MSUN_KG,1.e14,.03,1.),
           (3*MSUN_KG,1.e15,.03,.3),(3*MSUN_KG,1.e15,.03,1.)]
    for m,d,a,ye in cases:
        for n in (65,129,257):
            for transport in (False,True):
                meta=dict(mass_kg=m,mdot_edd=d,alpha=a,ye=ye,n=n,
                          advection='entropy' if transport else 'local')
                try:
                    profile=trajectory(m,d,a,n=n,x_in=10.,ye=ye,free_nucleons=1.,
                                       advect_entropy=transport)
                except RuntimeError as error:
                    rows.append(dict(**meta,status=str(error)))
                    continue
                last=profile[-1]
                rows.append(dict(**meta,status='computed',T10_K=last['T_K'],
                                 rho10_cgs=last['rho_cgs'], pass_s=last['t_s'],
                                 fnu_peak=max(r['f_nu'] for r in profile),
                                 fadv_min=min(r['f_adv'] for r in profile),
                                 fadv_max=max(r['f_adv'] for r in profile),
                                 residual_max=max(r['residual'] for r in profile),
                                 tau_eff_min=min(r['tau_eff'] for r in profile)))
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with Path(__file__).with_name('structure_entropy.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys,lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(sum(r['status']=='computed' for r in rows),len(rows))


if __name__=='__main__':
    main()
