#!/usr/bin/env python3
"""Extract acoustic ridges, adjacent g-mode periods, and stellar structure from MESA/GYRE."""
import argparse
import csv
import gzip
from pathlib import Path
import shutil

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import trapezoid
from scipy.interpolate import PchipInterpolator

STARS = {'kept': 'Kept, 8.5 Gyr', 'progenitor': 'Progenitor, 2 Gyr',
         'mass_twin': 'Natural, same mass and age', 'hr_twin': 'Natural, same L and Tₑff'}
COLORS = {'kept':'#123d64','progenitor':'#c36a29','mass_twin':'#36856a','hr_twin':'#aa4875'}


def write(path, rows):
    with path.open('w') as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:(f'{v:.10g}' if isinstance(v, (float, np.floating)) and np.isfinite(v)
                           else '' if isinstance(v, (float, np.floating)) else v) for k,v in row.items()})


def list_modes(d, name):
    with h5py.File(d / 'summary.h5', 'r') as f:
        nu = f['freq'][...]
        if nu.dtype.names:
            nu = nu['re'] + 1j*nu['im']
        if np.max(abs(nu.imag)) > 1e-8:
            raise ValueError('Expected real adiabatic eigenfrequencies')
        modes = [dict(star=name, l=int(l), n_pg=int(pg), n_p=int(p), n_g=int(g),
                      freq_uHz=x, E_norm=e)
                 for l,pg,p,g,x,e in zip(f['l'], f['n_pg'], f['n_p'], f['n_g'], nu.real, f['E_norm'])]
    return sorted(modes, key=lambda m: (m['l'], m['freq_uHz']))


def separations(modes):
    # Adopt GYRE's acoustic-order labels near the solar-like envelope. Inspect
    # the actual ridge frequencies to exclude avoided crossings at low n.
    p = {(m['l'], m['n_pg']):m for m in modes if m['freq_uHz'] >= 500 and m['n_g'] == 0}
    rows = []
    for (degree, n), m in sorted(p.items()):
        if degree or (0,n-1) not in p:
            continue
        f0 = m['freq_uHz']
        d0 = f0 - p[0,n-1]['freq_uHz']
        q = p.get((2,n-1))
        d_hi, d_lo = p.get((1,n)), p.get((1,n-1))
        d02 = f0-q['freq_uHz'] if q else np.nan
        d1 = d_hi['freq_uHz']-d_lo['freq_uHz'] if d_hi and d_lo else np.nan
        issues = []
        if not q:
            issues.append('no pure-p quadrupole')
        elif abs(d02) > 0.5*d0:
            d02 = np.nan
            issues.append('quadrupole outside adjacent ridge')
        if not (d_hi and d_lo):
            issues.append('incomplete pure-p dipole pair')
        elif not d_lo['freq_uHz'] < f0 < d_hi['freq_uHz']:
            d1 = np.nan
            issues.append('dipoles do not bracket radial mode')
        rows.append(dict(star=m['star'],n=n,nu_radial_uHz=f0,Delta_nu0_uHz=d0,
                         delta_nu02_uHz=d02,Delta_nu1_uHz=d1,r02=d02/d1,
                         ridge_status='; '.join(issues) or 'complete'))
    return rows


def period_pairs(modes):
    rows = []
    for l in (1,2,3):
        branch = [m for m in modes if m['l']==l]
        for a,b in zip(branch,branch[1:]):
            if max(a['n_g'],b['n_g']) == 0:
                continue
            adjacent = b['n_pg'] == a['n_pg']+1 or (l==1 and (a['n_pg'],b['n_pg'])==(-1,1))
            if not adjacent:
                continue
            ta,tb = 1e6/a['freq_uHz'], 1e6/b['freq_uHz']
            rows.append(dict(star=a['star'],l=l,n_pg_low=a['n_pg'],n_pg_high=b['n_pg'],
                             freq_low_uHz=a['freq_uHz'],freq_high_uHz=b['freq_uHz'],
                             n_p_low=a['n_p'],n_p_high=b['n_p'],n_g_low=a['n_g'],n_g_high=b['n_g'],
                             period_mean_s=(ta+tb)/2,spacing_s=ta-tb))
    return rows


def structure(d,name,modes,p,g):
    hist = np.genfromtxt(d/'LOGS/history.data',names=True,skip_header=5)
    last = hist[-1]
    z = np.genfromtxt(d/'final.data',names=True,skip_header=5)[::-1]
    x = z['radius']/z['radius'][-1]
    n2 = z['brunt_N2']
    # The inner radiative cavity ends at the base of the first persistent
    # convection zone. Solar-mass models here have radiative central regions.
    negatives = np.flatnonzero((x>0.3) & (n2<=0))
    top = negatives[0] if negatives.size else len(x)
    nr = np.sqrt(np.maximum(n2[:top],0))/x[:top]
    buoy = trapezoid(nr,x[:top]) + x[0]*nr[0]
    grad = np.gradient(z['mu'],x)
    core = (x>=.01)&(x<=.30)
    field = dict(star=name,age_Gyr=last['star_age']*1e-9,M_Msun=last['star_mass'],R_Rsun=10**last['log_R'],
                 L_Lsun=last['L_bol_obs_Lsun'],Teff_K=last['Teff_bol_obs'],Xc=last['center_h1'],
                 Tc_MK=10**(last['log_center_T']-6),rhoc_g_cm3=10**last['log_center_Rho'],
                 nu_max_scaling_uHz=last['nu_max'],MESA_delta_nu_uHz=last['delta_nu'],mu_c=z['mu'][0],mu_at_0p1R=np.interp(.1,x,z['mu']),
                 min_dmu_d_r_over_R_core=np.min(grad[core]),buoyancy_integral_rad_s=buoy,
                 asymptotic_DPi1_s=2*np.pi**2/(np.sqrt(2)*buoy),
                 median_g_DPi1_35_100uHz_s=np.median([r['spacing_s'] for r in g if r['l']==1 and r['freq_high_uHz']<=100]),
                 modes_35_500=sum(m['freq_uHz']<500 for m in modes), modes_500_4500=sum(m['freq_uHz']>=500 for m in modes),
                 both_cavity_nodes_35_500=sum(m['freq_uHz']<500 and min(m['n_p'],m['n_g'])>0 for m in modes))
    nu = last['nu_max']
    for col in ('Delta_nu0_uHz','delta_nu02_uHz','r02'):
        samples = [(r['nu_radial_uHz'],r[col]) for r in p if np.isfinite(r[col])]
        field[f'{col}_at_numax'] = float(PchipInterpolator(*zip(*samples),extrapolate=False)(nu))
    return field, [dict(star=name,x=target,mu=np.interp(target,x,z['mu']),H1=np.interp(target,x,z['h1']),
                        N2_s2=np.interp(target,x,n2),N2_comp_s2=np.interp(target,x,z['brunt_N2_composition_term']))
                   for target in np.linspace(.005,.4,80)]


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('workspace',type=Path)
    arg.add_argument('out',type=Path,help='plant_and_lifting output directory')
    arg.add_argument('--stars',nargs='+',choices=STARS,default=list(STARS))
    args = arg.parse_args()
    seis = args.out/'seismic'
    figdir = args.out/'figures'
    for d in (seis/'pulse_models',figdir):
        d.mkdir(exist_ok=True,parents=True)
    modes, ratios, gs, props, cores, coverage, convergence = [], [], [], [], [], [], []
    for star in args.stars:
        case = args.workspace/star
        # Store the four compact pulsation inputs losslessly for independent
        # GYRE runs, without requiring the complete evolutionary histories.
        with (seis/'pulse_models'/f'{star}.data.GYRE.gz').open('wb') as f:
            with gzip.GzipFile(filename='',mode='wb',fileobj=f,mtime=0) as archive:
                archive.write((case/'final.data.GYRE').read_bytes())
        if (case/'refined/comparison.csv').exists():
            with (case/'refined/comparison.csv').open() as f:
                convergence.extend(csv.DictReader(f))
        m = list_modes(case,star)
        p = separations(m)
        g = period_pairs(m)
        s,z = structure(case,star,m,p,g)
        for degree in range(4):
            branch = [u for u in m if u['l']==degree]
            orders = [u['n_pg'] for u in branch]
            # Non-Cowling dipole orders skip n_pg=0 in GYRE's Takata classification.
            missing = sorted(set(range(min(orders),max(orders)+1))-set(orders)-({0} if degree==1 else set()))
            coverage.append(dict(star=star,l=degree,number=len(orders),min_order=min(orders),max_order=max(orders),
                                 missing_orders=' '.join(map(str,missing)),duplicate_orders=len(orders)-len(set(orders))))
        modes.extend(m)
        ratios.extend(p)
        gs.extend(g)
        props.append(s)
        cores.extend(z)
    write(seis/'gyre_modes.csv',modes)
    write(seis/'gyre_coverage.csv',coverage)
    if convergence:
        write(seis/'grid_convergence.csv',convergence)
    write(args.out/'gyre_comparison.csv',ratios)
    write(seis/'gyre_periods.csv',gs)
    write(seis/'stellar_models.csv',props)
    write(seis/'stellar_cores.csv',cores)
    if (args.workspace/'shooting.csv').exists():
        shutil.copyfile(args.workspace/'shooting.csv',seis/'shooting.csv')
    common = []
    for row in ratios:
        if row['star']=='kept' and np.isfinite(row['r02']):
            common.append(dict(n=row['n'],nu_kept_uHz=row['nu_radial_uHz'],r02_kept=row['r02']))
    for star in args.stars:
        if star=='kept':
            continue
        rows = [r for r in ratios if r['star']==star and np.isfinite(r['r02'])]
        curve = PchipInterpolator([r['nu_radial_uHz'] for r in rows],[r['r02'] for r in rows],extrapolate=False)
        for row in common:
            row[f'r02_{star}'] = float(curve(row['nu_kept_uHz']))
    if common:
        write(seis/'r02_common_frequency.csv',common)
    matplotlib.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'seismic','font.size':10,'axes.spines.right':False,
                                 'axes.spines.top':False,'axes.grid':True,'grid.alpha':.2})
    fig, axes = plt.subplots(2,2,figsize=(9.4,6.5),layout='constrained')
    ax, bx, cx, dx = axes.flat
    for star in args.stars:
        c = COLORS[star]
        p = [r for r in ratios if r['star']==star]
        ax.plot([r['nu_radial_uHz']/1000 for r in p],[r['Delta_nu0_uHz'] for r in p],c=c,label=STARS[star])
        bx.plot([r['nu_radial_uHz']/1000 for r in p],[r['r02'] for r in p],c=c,marker='.',ms=2.5)
        g = [r for r in gs if r['star']==star and r['l']==1]
        cx.plot([r['period_mean_s']/1000 for r in g],[r['spacing_s'] for r in g],c=c,marker='.',ms=3)
        z = [r for r in cores if r['star']==star]
        dx.plot([r['x'] for r in z],[r['mu'] for r in z],c=c)
    ax.set(xlabel='Radial frequency (mHz)',ylabel='Radial large separation (μHz)')
    bx.set(xlabel='Radial frequency (mHz)',ylabel='Separation ratio $r_{02}$')
    cx.set(xlabel='Mean dipole period (ks)',ylabel='Adjacent period spacing (s)')
    dx.set(xlabel='Fractional radius $r/R$',ylabel='Mean molecular weight')
    fig.legend(*ax.get_legend_handles_labels(),loc='outside lower center',ncol=2,frameon=False)
    fig.savefig(figdir/'gyre_core.svg',metadata={'Date':None})
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(8.6, 7.0), sharey=True, layout='constrained')
    for ax,star in zip(axes.flat,args.stars):
        p = [r for r in ratios if r['star']==star]
        fold = np.interp(2500,[r['nu_radial_uHz'] for r in p],[r['Delta_nu0_uHz'] for r in p])
        for l,(color,marker) in enumerate(zip(('#103b61','#bd5931','#278159','#8a609d'),('o','^','s','D'))):
            nu = np.array([m['freq_uHz'] for m in modes if m['star']==star and m['l']==l and 1400<=m['freq_uHz']<=3600])
            ax.scatter(nu%fold,nu/1000,marker=marker,c=color,s=12,label=rf'$\ell={l}$')
        ax.set_title(STARS[star],loc='left',fontsize=10)
        ax.set_xlabel(f'Frequency modulo {fold:.2f} μHz (μHz)')
        ax.set_xlim(0,fold)
    for ax in list(axes.flat)[len(args.stars):]:
        ax.set_visible(False)
    for ax in axes[:,0]:
        ax.set_ylabel('Frequency (mHz)')
    fig.legend(*axes.flat[0].get_legend_handles_labels(),loc='outside lower center',ncol=4,frameon=False)
    fig.savefig(figdir/'gyre_echelle.svg',metadata={'Date':None})
    plt.close(fig)


if __name__ == '__main__':
    main()
