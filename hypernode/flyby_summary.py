"""Reduce the stratified IAS15 scattering kernels to rates per stellar bath."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta

from flyby import (BINS, ENV, G, HORIZON, KMS, PC, RADII, RNG_SEED, ROOT,
                   moments, sample_encounter, simulate, write)
import flyby_histories as histories


def quantile(x, w, p):
    order = np.argsort(x)
    cdf = np.cumsum(w[order])
    return np.interp(p*cdf[-1], cdf, x[order])


def reduce(args):
    histories.init_kernel(args.kernel)
    kernels = histories.KERNEL
    data = []
    annuli = []
    for env in ENV:
        for a in RADII[env]:
            arr = [kernels[f'{env}_{a}_{k}'] for k in range(len(BINS))]
            w = np.array([sum(moments(env, l*a, h*a)) for l,h in BINS])
            frac_escape = np.array([np.mean(s[:,10]) for s in arr])
            frac_flag = np.array([np.mean(s[:,11]) for s in arr])
            rates = w@frac_flag
            for (lo,hi),sample,weight in zip(BINS,arr,w):
                n_draw = len(sample)
                count = int(np.sum(sample[:,11]))
                annuli.append(dict(environment=env,a_AU=a,q_lo_over_a=lo,q_hi_over_a=hi,
                                   draws=n_draw,expected_encounters=weight,margin_events=count,
                                   escaped_or_unresolved=int(np.sum(sample[:,10])),
                                   margin_fraction=count/n_draw,
                                   lo95=beta.ppf(.025,count,n_draw+1-count) if count else 0.,
                                   hi95=beta.ppf(.975,count+1,n_draw-count) if count<n_draw else 1.))
            # Correctable q<2a sample, weighted by its actual encounter flux.
            dv = np.concatenate([s[s[:,10]==0, 12] for s in arr[:3]])
            weights = np.concatenate([np.full(np.sum(s[:,10]==0), wi/len(s)) for s,wi in zip(arr[:3], w)])
            far = np.sqrt(histories.weak_moments(env, a, 4))
            n, sigma, omega, nu = ENV[env]
            omega, nu = np.array([omega,nu])*KMS/(1000*PC)
            rj = (G/(2*omega**2))**(1/3)
            q99 = brentq(lambda q: sum(moments(env,0.,q)) + np.log(.99), 1e-9, 1e5)
            data.append(dict(environment=env, a_AU=a, n_pc3=n, sigma_rel_kms=sigma, perturber_Msun=.5,
                        draws=sum(map(len,arr)), expected_q_lt_4a=sum(w[:4]), p_no_q_lt_4a=np.exp(-sum(w[:4])),
                        q99_AU=q99, expected_q_lt_16a=sum(w), rate_flag_per_yr=rates/HORIZON,
                        p_no_single_margin_event=np.exp(-rates), p_no_single_escape_or_unresolved=np.exp(-(w@frac_escape)),
                        single_flag_rate_MC_se_per_yr=np.sqrt(sum(wi**2*f*(1-f)/(len(s)-1)
                            for wi,f,s in zip(w,frac_flag,arr)))/HORIZON,
                        rms_far_q_gt_4a_e=far[1], rms_far_q_gt_4a_binding_fraction=far[0],
                        rms_far_q_gt_4a_pole_rad=far[2], jacobi_pc=rj/PC,
                        vertical_force_over_binary=nu**2*a**3/G,
                        vertical_sec_time_yr=np.sqrt(G/a**3)/nu**2,
                        repair_q_lt_2a_p50_kms=quantile(dv, weights, .5),
                        repair_q_lt_2a_p90_kms=quantile(dv, weights, .9)))
    write(args.out/'flyby_annuli.csv',annuli)
    # The principal table includes the chronological results where available.
    # Keep finite-window monitoring and the two direct-passage cutoffs distinct.
    indexed = {(r['environment'],r['a_AU']):r for r in data}
    columns = []
    preferred = {}
    for path in args.histories or []:
        with path.open() as f:
            history_rows = list(csv.DictReader(f))
        for item in history_rows:
            env, a = item['environment'], float(item['a_AU'])
            key = (env,a)
            cutoff = int(float(item['direct_q_over_a']))
            monitored = float(item.get('weak_step_rms',0))>0
            label = ('monitored' if monitored else 'endpoint')+f'_{cutoff}a'
            rank = (int(item['histories']),monitored)
            if key not in preferred or rank>preferred[key][0]:
                preferred[key] = rank,item,label
            if key not in indexed:
                n,sigma,_,_ = ENV[env]
                indexed[key] = dict(environment=env,a_AU=a,n_pc3=n,sigma_rel_kms=sigma,perturber_Msun=.5)
            for field in ('survival','lo95','hi95','histories'):
                name = f'{label}_{field}'
                indexed[key][name] = item[field]
                if name not in columns:
                    columns.append(name)
    headers = list(data[0])
    headers += [i for i in columns if i not in headers]
    write(args.out/'flyby_survival.csv',[{k:r.get(k,'') for k in headers} for key,r in sorted(indexed.items())])
    limits = []
    for env in ENV:
        result = sorted((a,float(r['survival']),float(r['lo95']),float(r['hi95']))
                        for (g,a),(_,r,_) in preferred.items() if g==env)
        above = [r for r in result if r[1]>=.99]
        below = [r for r in result if r[1]<.99]
        if not above or not below:
            continue
        left = max(above)
        right = min((r for r in below if r[0]>left[0]),default=None)
        if right is None:
            continue
        f = (left[1]-.99)/(left[1]-right[1])
        nominal = left[0]+(right[0]-left[0])*f
        n_left = preferred[env,left[0]][0][0]
        n_right = preferred[env,right[0]][0][0]
        se = (right[0]-left[0])/(left[1]-right[1])*np.sqrt(
             (1-f)**2*left[1]*(1-left[1])/n_left+f**2*right[1]*(1-right[1])/n_right)
        limits.append(dict(environment=env,survival_monitor='original outer hierarchy margin',target=.99,
                           a99_interpolated_AU=nominal,delta_method_mc_se_AU=se,
                           largest_a_individual_lo95_gt99_AU=max((r[0] for r in result if r[2]>.99),default=np.nan),
                           smallest_a_individual_hi95_lt99_AU=min((r[0] for r in result if r[3]<.99),default=np.nan),
                           GW_min_catalogue_scale_AU=2.398))
    if limits:
        write(args.out/'flyby_limits.csv',limits)
    # Matched initial conditions isolate flight-start and Galactic-tensor terms.
    matched = []
    for env in ENV:
        for i in range(5):
            rng = np.random.default_rng([RNG_SEED,35,i,list(ENV).index(env)])
            q, v, rot = sample_encounter(rng, env, .5*ROOT, 4*ROOT)
            # Shift the root's mean anomaly with its incoming time so that
            # changing the entry radius keeps the nominal periapse phase fixed.
            from flyby import approach
            phi = rng.uniform(0.,2*np.pi)
            result = []
            for extent, tide_on in [(12,False),(24,False),(24,True)]:
                _,_,t = approach(q,v,max(extent*ROOT,3*q),rot)
                class Phase:
                    def uniform(self,*_):
                        return phi-np.sqrt(G/ROOT**3)*t
                s = simulate(ROOT,env,q,v,rot,Phase(),extent=extent,galactic=tide_on)
                result.append(s)
            matched.append(dict(environment=env,i=i,q_AU=q,vinf_kms=v/KMS,
                           e_12=result[0]['ecc'],e_24=result[1]['ecc'],e_24_with_tide=result[2]['ecc'],
                           a12_AU=ROOT*result[0]['axis_ratio'],a24_AU=ROOT*result[1]['axis_ratio'],
                           a24_with_tide_AU=ROOT*result[2]['axis_ratio']))
    write(args.out/'flyby_endpoints.csv',matched)
    fig, axs = plt.subplots(1,2,figsize=(9,4),layout='constrained',sharey=True)
    for (env,ax) in zip(ENV,axs):
        rows = [r for r in data if r['environment']==env]
        x = [r['a_AU'] for r in rows]
        ax.loglog(x, [1-r['p_no_q_lt_4a'] for r in rows], '--',color='#758598',label='any passage within 4a')
        ax.loglog(x, [max(1e-8,1-r['p_no_single_margin_event']) if r['rate_flag_per_yr'] else np.nan for r in rows],
                  'o-', color='#15645c',label='isolated margin crossings')
        if args.histories:
            for j,path in enumerate(args.histories):
                with path.open() as f:
                    rows2=[r for r in csv.DictReader(f) if r['environment']==env]
                for k,r in enumerate(rows2):
                    lo, hi=1-float(r['hi95']),1-float(r['lo95'])
                    mid=1-float(r['survival'])
                    if mid>0:
                        ax.errorbar(float(r['a_AU']),mid,yerr=[[mid-lo],[hi-mid]],fmt='s',ms=4,
                                    color='#b54d27',label='chronological histories' if j==k==0 else None)
                    else:
                        ax.scatter(float(r['a_AU']),hi,marker='v',color='#b54d27')
        ax.axhline(.01, color='#333',lw=1,ls=':')
        ax.axvline(ROOT,color='#888',lw=.8)
        ax.set_ylim(1e-5,1.2)
        ax.set(xlabel='Outer semimajor axis (AU)', title=env.capitalize()+' scenario')
        ax.grid(alpha=.2,which='major')
    axs[0].set_ylabel('Probability in 10¹³ yr')
    axs[0].legend(fontsize=7)
    fig.savefig(args.out/'figures/flyby_survival.svg', metadata={'Date':None})


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kernel')
    p.add_argument('--out',type=Path,default=Path('.'))
    p.add_argument('--histories',nargs='*',type=Path)
    reduce(p.parse_args())
