"""IAS15 scattering cross sections for the outer orbit of the storage tree.

Run from this directory with Python 3.12, REBOUND 5, numpy, scipy and matplotlib.
The single-pass calculation integrates three gravitating point masses. The
resolved calculation launches the same intruder against the full catalogue.
All encounters start on the inbound branch of a focused two-body hyperbola.
"""
import argparse
import csv
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import rebound
from scipy.constants import G as G_SI, astronomical_unit as AU, Julian_year, parsec
from scipy.spatial.transform import Rotation

MSUN = 1.988e30
G = G_SI * MSUN * Julian_year**2 / AU**3
KMS = 1000 * Julian_year / AU
PC = parsec / AU
HORIZON = 1e13
MSTAR = 0.5
ROOT = 4.32
# (number / pc^3, one-component RELATIVE velocity dispersion km/s,
# local flat-curve angular and vertical frequencies in km/s/kpc)
ENV = {'disk': (0.1, 35., 28., 74.), 'halo': (1e-4, 120., 15., 15.)}
RADII = {'disk': [0.5, 1., 1.5, 2., 3., ROOT, 8., 16.],
         'halo': [ROOT, 8.64, 30., 80., 160., 300., 600., 1200.]}
BINS = [(0., 0.5), (0.5, 1.), (1., 2.), (2., 4.), (4., 8.), (8., 16.)]
# Largest immediate child's semimajor axis divided by nominal root separation.
CHILD = 1.012 / 6.
RNG_SEED = 20261128


def moments(env, q0, q1):
    """Expected geometric and focused encounter COUNTS in the whole horizon."""
    n, s, _, _ = ENV[env]
    scale = HORIZON * np.pi * n / PC**3
    sigma = s * KMS
    mean_v = np.sqrt(8 / np.pi) * sigma
    mean_inv_v = np.sqrt(2 / np.pi) / sigma
    geometric = mean_v * (q1*q1 - q0*q0)
    focused = 2 * G * (1+MSTAR) * mean_inv_v * (q1-q0)
    return scale * np.array([geometric, focused])


def sample_encounter(rng, env, q0, q1):
    geom, foc = moments(env, q0, q1)
    if rng.uniform() < geom / (geom+foc):
        q = np.sqrt(rng.uniform(q0*q0, q1*q1))
        v = np.sqrt(rng.chisquare(4))
    else:
        q = rng.uniform(q0, q1)
        v = np.sqrt(rng.chisquare(2))
    return q, v * ENV[env][1] * KMS, Rotation.random(random_state=rng)


def approach(q, speed, radius, rot):
    """Relative intruder state at R and time to monopole periapsis."""
    mu = G * (1+MSTAR)
    length = mu / speed**2
    e = 1 + q / length
    h = np.sqrt(mu * q * (1 + e))
    cf = np.clip((q * (1+e) / radius - 1) / e, -1., 1.)
    sf = -np.sqrt(1 - cf*cf)
    r = rot.apply([radius * cf, radius * sf, 0])
    v = rot.apply([-mu/h * sf, mu/h * (e+cf), 0])
    hyp = np.arccosh((1 + radius/length)/e)
    duration = length / speed * (e*np.sinh(hyp) - hyp)
    return r, v, duration


def vectors(r, v, mu=G):
    radius = np.linalg.norm(r)
    h = np.cross(r, v)
    a = 1/(2/radius - np.dot(v, v)/mu)
    ecc = np.cross(v, h)/mu - r/radius
    return a, ecc, h / np.linalg.norm(h)


def fail(axis, ecc, normal, a0):
    """Equal-mass, prograde Mardling--Aarseth empirical spacing diagnostic.
    Also flag entry into the classic circular quadrupole Kozai angle window.
    Both tests define a conservative geometry-monitor event."""
    if axis <= 0 or ecc >= 1:
        return True
    inc = np.arccos(np.clip(normal[2], -1., 1.))
    limit = 2.8 * 2**0.4 * (1+ecc)**0.4/(1-ecc)**1.2 * (1-0.3*inc/np.pi)
    return bool(axis/(CHILD*a0) <= limit or normal[2] <= np.sqrt(3/5))


def repair(axis, e, nz, a0):
    """Exact two apsidal impulses then one plane change in the circular orbit.
    Sum of differential velocity impulse magnitudes (both halves together)."""
    if axis <= 0 or e >= 1:
        return np.nan
    costs = []
    for radius in [axis*(1-e), axis*(1+e)]:
        transfer = (radius+a0)/2
        v0 = np.sqrt(max(0., G*(2/radius-1/axis)))
        v1 = np.sqrt(max(0., G*(2/radius-1/transfer)))
        v2 = np.sqrt(max(0., G*(2/a0-1/transfer)))
        circ = np.sqrt(G/a0)
        costs.append(abs(v0-v1) + abs(v2-circ) + circ*np.sqrt(max(0., 2*(1-nz))))
    return min(costs)/KMS


def simulate(a0, env, q, vinf, rot, rng, extent=18., resolved=False, initial=None, galactic=False):
    """IAS15 encounter; Galactic tide is added analytically on the inter-event clock."""
    if resolved:
        from orbits import make_simulation, elements, BASIS, G as G_ORBITS
        sim = make_simulation()
        if a0 != ROOT:
            raise ValueError("resolved scattering uses the physical catalogue")
        # Distribute initial phases through a rotation relative to the intruder.
        for p in sim.particles:
            p.vx *= np.sqrt(G/G_ORBITS)
            p.vy *= np.sqrt(G/G_ORBITS)
        count = sim.N
        from orbits import BODY_RADIUS
        sim.exit_min_distance = 2*BODY_RADIUS
    elif initial is not None:
        axis, evec, pole = initial
        ecc = np.linalg.norm(evec)
        i = np.arccos(np.clip(pole[2], -1., 1.))
        node = np.arctan2(pole[0], -pole[1]) if i > 1e-14 else 0.
        line = np.array([np.cos(node), np.sin(node), 0.])
        arg = np.arctan2(evec @ np.cross(pole, line), evec @ line) if ecc > 1e-14 else 0.
        sim = rebound.Simulation()
        sim.G = G
        sim.add(m=0.5)
        sim.add(m=0.5, a=axis, e=ecc, inc=i, Omega=node, omega=arg, M=rng.uniform(0., 2*np.pi))
        sim.move_to_com()
        count = 2
    else:
        sim = rebound.Simulation()
        phi = rng.uniform(0., 2*np.pi)
        r = a0*np.array([np.cos(phi), np.sin(phi), 0])
        v = np.sqrt(G/a0)*np.array([-np.sin(phi), np.cos(phi), 0])
        for sign in [-0.5, 0.5]:
            sim.add(m=0.5, x=sign*r[0], y=sign*r[1], vx=sign*v[0], vy=sign*v[1])
        count = 2
    sim.G = G
    sim.integrator = "ias15"
    start = max(extent*a0, 3*q)
    r, v, dt = approach(q, vinf, start, rot)
    sim.add(m=MSTAR, x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
    sim.move_to_com()
    if galactic:
        # In an inertial frame co-moving with a circular Galactic orbit, a
        # flat rotation curve has radial stretching, tangential compression.
        omega, nu = np.array(ENV[env][2:]) * KMS / (1000*PC)
        def tide(pointer):
            s = pointer.contents
            cos2, sin2 = np.cos(2*omega*s.t), np.sin(2*omega*s.t)
            for p in s.particles:
                p.ax += omega**2*(cos2*p.x + sin2*p.y)
                p.ay += omega**2*(sin2*p.x - cos2*p.y)
                p.az -= nu**2*p.z
        sim.additional_forces = tide
    contact = False
    try:
        sim.integrate(2*dt)
    except rebound.Encounter:
        contact = True
    state = np.empty((count+1, 6))
    sim.serialize_particle_data(xyzvxvyvz=state)
    relative = state[count//2:count].mean(axis=0) - state[:count//2].mean(axis=0)
    axis, evec, pole = vectors(relative[:3], relative[3:])
    ecc = np.linalg.norm(evec)
    inter = state[-1] - state[:-1].mean(axis=0)
    capture = np.dot(inter[3:], inter[3:])/2 - G*(1+MSTAR)/np.linalg.norm(inter[:3]) <= 0
    unresolved = np.linalg.norm(inter[:3]) < start/2 or np.dot(inter[:3], inter[3:]) < 0 or capture
    disrupted = bool(axis <= 0 or unresolved)
    outside = fail(axis, ecc, pole, a0) or disrupted
    inner_e = np.nan
    tree_flag = outside or contact
    if resolved:
        rel = BASIS @ state[:count]
        from orbits import MASS, A
        orb = [vectors(j[:3], j[3:], G*m) for j, m in zip(rel, MASS)]
        inner_e = max(np.linalg.norm(j[1]) for j in orb[:-1])
        for parent in range(8, len(orb)):
            for child in (2*(parent-8), 2*(parent-8)+1):
                ao, ev, normal = orb[parent]
                ai, ei, inner_normal = orb[child]
                inc = np.arccos(np.clip(normal @ inner_normal, -1., 1.))
                ecc_here = np.linalg.norm(ev)
                if min(ao, ai)<=0 or ecc_here>=1 or np.linalg.norm(ei)>=1:
                    tree_flag = True
                    continue
                limit = 2.8*2**.4*(1+ecc_here)**.4/(1-ecc_here)**1.2*(1-.3*inc/np.pi)
                tree_flag |= ao/ai <= limit or np.cos(inc) <= np.sqrt(3/5)
        tree_flag |= any(aj*(1-np.linalg.norm(ej)) <= 2*BODY_RADIUS for aj,ej,_ in orb[:8])
    return dict(axis_ratio=axis/a0, ex=evec[0], ey=evec[1], ez=evec[2],
                nx=pole[0], ny=pole[1], nz=pole[2], ecc=ecc, escape_or_unresolved=int(disrupted),
                outside=int(outside), dv_kms=repair(axis, ecc, pole[2], a0),
                inner_e_max=inner_e, exit_R_over_start=np.linalg.norm(inter[:3])/start,
                tree_flag=int(tree_flag), contact=int(contact))


def write(path, rows):
    with Path(path).open('w', newline='') as f:
        out = csv.DictWriter(f, list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def sample_stratum(job):
    env, a0, k, n, extent = job
    seed = [RNG_SEED, list(ENV).index(env), round(100*a0), k]
    rng = np.random.default_rng(seed)
    lo, hi = BINS[k]
    rows = []
    for _ in range(n):
        q, v, rot = sample_encounter(rng, env, lo*a0, hi*a0)
        s = simulate(a0, env, q, v, rot, rng, extent)
        rows.append([q/a0, v/KMS, *list(s.values())])
    return env, a0, k, np.array(rows)


def single(args):
    radii = {env: getattr(args,env) if getattr(args,env) is not None else RADII[env] for env in ENV}
    jobs = [(env, a, k, args.n, args.extent)
            for env in ENV for a in radii[env] for k in range(len(BINS))]
    kernel = {}
    with Pool(args.workers) as pool:
        for env, a, k, arr in pool.imap_unordered(sample_stratum, jobs):
            kernel[f'{env}_{a}_{k}'] = arr
            print(env, a, k, flush=True)
    np.savez_compressed(args.out, **kernel)


def full(args):
    jobs = []
    for env in ENV:
        for i in range(args.n):
            rng = np.random.default_rng([RNG_SEED, 193, list(ENV).index(env), i])
            lo, hi = BINS[i % 4]
            q, v, rot = sample_encounter(rng, env, lo*ROOT, hi*ROOT)
            jobs.append((env, i, q, v, rot))
    with Pool(args.workers) as pool:
        rows = list(pool.imap_unordered(check_pair, jobs))
    write(args.out, sorted(rows, key=lambda s: (s['environment'], s['sample'])))


def check_pair(args):
    env, i, q, v, rot = args
    from orbits import NODES
    saved = []
    # Same root phase for the reduced and full calculation.
    class Fixed:
        def uniform(self, *_):
            return NODES[-1]['phase_rad']
    for full_tree in (False, True):
        out = simulate(ROOT, env, q, v, rot, Fixed(), extent=8., resolved=full_tree)
        saved.append(out)
    return dict(environment=env, sample=i, q_AU=q, v_inf_kms=v/KMS,
                e_outer_point=saved[0]['ecc'], e_outer_resolved=saved[1]['ecc'],
                a_outer_point_AU=saved[0]['axis_ratio']*ROOT, a_outer_resolved_AU=saved[1]['axis_ratio']*ROOT,
                inner_e_max=saved[1]['inner_e_max'], flag_point=saved[0]['outside'], flag_resolved=saved[1]['outside'],
                annulus=i%4, tree_flag=saved[1]['tree_flag'], contact=saved[1]['contact'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['single', 'full'])
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--n', type=int, default=256, help='draws per independent annulus or full-tree checks per environment')
    parser.add_argument('--disk',type=float,nargs='*')
    parser.add_argument('--halo',type=float,nargs='*')
    parser.add_argument('--extent', type=float, default=18.)
    parser.add_argument('--out', required=True)
    args = parser.parse_args()
    (single if args.mode == 'single' else full)(args)
