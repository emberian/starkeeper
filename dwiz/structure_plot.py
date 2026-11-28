"""Show the mass-dependent proper clock, pp/pep exposure and NDAF cooling."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).parent


def main():
    with (ROOT/'structure_grid.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['status']=='computed']
    fig, axes = plt.subplots(2, 2, figsize=(11,8), layout='constrained')
    colors=('#377eb8','#009e73','#be531b')
    for d,c in zip((.01,1.,100.), colors):
        s=[r for r in rows if r['family']=='ordinary' and
           float(r['alpha'])==.01 and float(r['mdot_edd'])==d]
        m=[float(r['mass_kg']) for r in s]
        coverage=[float(r['pp_time_coverage']) for r in s]
        for ax,key in ((axes[0,0],'T_inner_K'),(axes[0,1],'tvis_inner_s')):
            ax.loglog(m,[float(r[key]) for r in s],'.-',ms=5,color=c,
                      label=fr'$\dot m={d:g}$')
        for k,style in (('pp_events_per_baryon_T9le10','-'),
                        ('pep_events_per_baryon_T9le10','--')):
            valid=[(mass,float(r[k]),frac) for mass,r,frac in zip(m,s,coverage) if float(r[k])>0]
            axes[1,0].loglog([x[0] for x in valid],[x[1] for x in valid],style,color=c)
            partial=[v for v in valid if v[2]<.999999]
            axes[1,0].plot([x[0] for x in partial],[x[1] for x in partial],
                           'o',ms=4,mfc='white',mec=c)
    axes[0,0].axhline(1.e10,color='0.55',ls=':',lw=1)
    axes[0,0].legend(loc='best',frameon=False)
    axes[0,0].set_ylabel('Midplane temperature at 10 $r_g$ (K)')
    axes[0,1].set_ylabel('Proper inflow time per ln $r$ at 10 $r_g$ (s)')
    axes[1,0].set_ylabel('Initiations per baryon, 100 to 10 $r_g$')
    axes[1,0].legend(handles=[Line2D([],[],color='.2',label='pp'),
                                Line2D([],[],color='.2',ls='--',label='pep'),
                                Line2D([],[],color='.2',ls='none',marker='o',mfc='white',
                                       label='Pass includes $T>10$ GK')],frameon=False)
    ax=axes[1,1]
    for ye,color in ((.3,'#82559f'),(1.,'#705d45')):
        s=[r for r in rows if r['family']=='hyper' and float(r['ye'])==ye and
           abs(float(r['mass_kg'])/1.98847e30-3)<.01]
        ax.semilogx([float(r['mdot_kg_s'])/1.98847e30 for r in s],
                    [float(r['max_f_nu']) for r in s],'.-',ms=8,color=color,
                    label=fr'Fixed $Y_e={ye:g}$')
    ax.axhline(.5,color='0.55',ls=':',lw=1)
    ax.set(ylim=(-.03,1.03),xlabel=r'Accretion rate ($M_\odot$ s$^{-1}$)',
           ylabel='Largest neutrino fraction of heating')
    ax.legend(frameon=False)
    for ax in (axes[0,0],axes[0,1],axes[1,0]):
        ax.set_xlabel('Black-hole mass (kg)')
    for ax in axes.flat:
        ax.grid(alpha=.16)
    fig.suptitle(r'Ordinary inflow ($\alpha=0.01$) and a $3\,M_\odot$ hyperaccretor ($\alpha=0.03$)')
    plt.rcParams['svg.hashsalt']='structure'
    out=ROOT/'figures'
    out.mkdir(exist_ok=True)
    fig.savefig(out/'structure_mass_and_cooling.svg', metadata={'Date':None})


if __name__=='__main__':
    main()
