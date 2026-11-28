"""Commissioned fleet with one burner and one dormant companion in each bottom pair.

Run on a directory containing orbits.py. Uses identical barycentre orbits to the
storage catalogue. The unequal-mass leaf pairs have a different internal solution.
"""
import argparse
import math
from pathlib import Path

import numpy as np
import rebound
from scipy.spatial.distance import pdist

from orbits import A, G, MASS, NODES, PERIOD, write_csv

R_SUN_AU = 695700000 / 149597870700
LEAF_MASS = np.tile([.080, .045], 8)
# Rounded-up mature radii. Young contracting objects require a separate check.
RADII = np.tile([.13, .11], 8) * R_SUN_AU


def initial_conditions():
    assert math.isclose(sum(LEAF_MASS), 1)
    sim = rebound.Simulation()
    sim.G = G
    state = np.zeros((16, 6))
    basis = np.zeros((15, 16))
    for k, node in enumerate(NODES):
        start, stop = node["start"], node["stop"]
        mid = (start + stop) // 2
        left, right = slice(start, mid), slice(mid, stop)
        ml, mr = LEAF_MASS[left].sum(), LEAF_MASS[right].sum()
        m, a, phi = ml+mr, node["a_AU"], node["phase_rad"]
        assert math.isclose(m, MASS[k])
        v = np.sqrt(G*m/a)
        c, s = np.cos(phi), np.sin(phi)
        rel = np.array([a*c, a*s, 0., -v*s, v*c, 0.])
        state[left] -= (mr/m)*rel
        state[right] += (ml/m)*rel
        basis[k, left] = -LEAF_MASS[left]/ml
        basis[k, right] = LEAF_MASS[right]/mr
    for (x, y, z, vx, vy, vz), m, radius in zip(state, LEAF_MASS, RADII):
        sim.add(m=m, r=radius, x=x, y=y, z=z, vx=vx, vy=vy, vz=vz)
    sim.move_to_com()
    return sim, basis


def run(out, outer_periods, nsample):
    sim, basis = initial_conditions()
    sim.integrator = "ias15"
    sim.exit_min_distance = 4 * max(RADII)
    energy = sim.energy()
    state = np.empty((16, 6))
    sim.serialize_particle_data(xyzvxvyvz=state)
    cats = [dict(leaf=i, m_Msun=LEAF_MASS[i], radius_AU=RADII[i],
                 **dict(zip(("x_AU","y_AU","z_AU","vx_AU_yr","vy_AU_yr","vz_AU_yr"), pos)))
            for i, pos in enumerate(state)]
    write_csv(out/"operating_catalogue.csv", cats)
    amin, amax, emax = np.full(15,np.inf), np.zeros(15), np.zeros(15)
    minsep, de = np.inf, 0.
    for t in np.linspace(0., outer_periods*PERIOD[-1], nsample):
        sim.integrate(t)
        sim.serialize_particle_data(xyzvxvyvz=state)
        rel = basis @ state
        r, v = rel[:, :3], rel[:, 3:]
        d = np.linalg.norm(r, axis=1)
        a = 1/(2/d-np.sum(v*v,axis=1)/(G*MASS))
        e = np.linalg.norm(np.cross(v, np.cross(r,v))/(G*MASS[:, None])-r/d[:,None],axis=1)
        if min(a) <= 0 or max(e) >= 1:
            raise RuntimeError(f"unbound node at age {t} yr")
        amin, amax, emax = np.minimum(amin,a), np.maximum(amax,a), np.maximum(emax,e)
        minsep = min(minsep, pdist(state[:,:3]).min())
        de = max(de, abs(sim.energy()/energy-1))
    rows = [dict(node=node["node"], a0_AU=A[k], min_a_AU=amin[k], max_a_AU=amax[k],
                 max_e=emax[k], inner_periods=t/PERIOD[0], outer_periods=outer_periods,
                 sample_count=nsample, min_sample_separation_AU=minsep,
                 max_sample_rel_energy_error=de) for k,node in enumerate(NODES)]
    write_csv(out/"operating_extrema.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--outer-periods", type=float, default=40.)
    parser.add_argument("--samples", type=int, default=16001)
    opts = parser.parse_args()
    run(opts.out, opts.outer_periods, opts.samples)
