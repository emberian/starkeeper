"""Strongest isolated recoverable root-orbit repair over the horizon."""
import argparse
from multiprocessing import Pool

import numpy as np

from flyby import BINS, ENV, RNG_SEED, ROOT, moments, sample_encounter, simulate, write

TAIL = [(16.,32.), (32.,64.), (64.,128.), (128.,256.), (256.,512.)]


def get_tail(job):
    env,k,n = job
    lo,hi=TAIL[k]
    rng=np.random.default_rng([RNG_SEED,887,k,list(ENV).index(env)])
    values=[]
    for _ in range(n):
        q,v,rot=sample_encounter(rng,env,lo*ROOT,hi*ROOT)
        s=simulate(ROOT,env,q,v,rot,rng)
        if s['escape_or_unresolved']:
            raise ArithmeticError('Strong event in distant-repair tail')
        values.append(s['dv_kms'])
    return (env,k),np.array(values)


def run(args):
    stored=np.load(args.kernel)
    jobs=[(env,k,args.n) for env in ENV for k in range(len(TAIL))]
    with Pool(args.workers) as pool:
        tails=dict(pool.imap_unordered(get_tail,jobs))
    rows=[]
    for env in ENV:
        values, weights = [],[]
        for k,(lo,hi) in enumerate(BINS+TAIL):
            if k<len(BINS):
                arr=stored[f'{env}_{ROOT}_{k}']
                dv=arr[arr[:,10]==0,12]
                num=len(arr)
            else:
                dv=tails[env,k-len(BINS)]
                num=len(dv)
            values.extend(dv)
            weights.extend(np.full(len(dv),sum(moments(env,lo*ROOT,hi*ROOT))/num))
        order=np.argsort(values)[::-1]
        lam=np.cumsum(np.array(weights)[order])
        for p in [.5,.9,.99]:
            # P(max recoverable impulse <= d)=exp[-Lambda(dv>d)].
            value=np.interp(-np.log(p),lam,np.array(values)[order])
            rows.append(dict(environment=env,outer_a_AU=ROOT,probability=p,
                         max_recoverable_differential_dv_kms=value,
                         each_equal_half_dv_kms=value/2, q_cut_AU=512*ROOT))
    write(args.out,rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kernel')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--n',type=int,default=192)
    p.add_argument('--out',default='flyby_repairs.csv')
    run(p.parse_args())
