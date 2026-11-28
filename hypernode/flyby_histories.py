"""Chronological outer-binary flybys, weak stellar kicks, and averaged Galactic tide."""
import argparse
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import beta

from flyby import (BINS, CHILD, ENV, G, HORIZON, KMS, PC, RNG_SEED, ROOT, fail, moments,
                   sample_encounter, simulate, write)

# Smaller baths span a sharp disk boundary and the diffuse halo transition.
SIZES = {'disk': [0.75, 1., 1.25, ROOT], 'halo': [ROOT, 160., 300., 600.]}
Z = np.array([0., 0., 1.])
KERNEL = None


def init_kernel(path):
    global KERNEL
    with np.load(path) as z:
        KERNEL = {k: z[k] for k in z}


def tide_rhs(t, u):
    # s = nu_g^2 t / n. Galaxy- and binary-orbit-averaged Hamiltonian
    # per unit mass is a^2 nu_g^2 (j^2 - j_z^2 + 5 e_z^2)/4.
    x, y, z, p, q, r = u  # j = angular momentum / sqrt(G M a)
    return [-2.5*r*q + .5*z*y, 2.5*r*p - .5*z*x, 0.,
            .5*r*y - 2.5*r*y, -.5*r*x+2.5*r*x, .5*(q*x-p*y)]


def tide(axis, ecc, pole, dt, nu):
    s = nu*nu * dt * np.sqrt(axis**3/G)
    if s <= 0. or np.linalg.norm(ecc) < 1e-14 and np.linalg.norm(pole[:2]) < 1e-14:
        return ecc, pole
    state = np.r_[pole*np.sqrt(1-ecc@ecc), ecc]
    if s < 0.012:
        # Second-order midpoint for this secular six-vector field only.
        k = np.array(tide_rhs(0., state))
        out = state + s*np.array(tide_rhs(0., state + .5*s*k))
    else:
        sol = solve_ivp(tide_rhs, [0., s], state, method='DOP853', rtol=2e-8, atol=1e-11)
        if not sol.success:
            raise ArithmeticError(sol.message)
        out = sol.y[:, -1]
    pole = out[:3]/np.linalg.norm(out[:3])
    return out[3:] - pole*(out[3:] @ pole), pole


def weak_moments(env, a0, first):
    # Use log-nearest kernel for auxiliary radii only; their weak variance is tiny.
    radii = [float(k.split('_')[1]) for k in KERNEL if k.startswith(env+'_')]
    ref = min(radii, key=lambda a: abs(np.log(a/a0)))
    key = f'{env}_{ref}_'
    variances = np.zeros(3)
    for k in range(first, len(BINS)):
        arr = KERNEL[key+str(k)]
        w = sum(moments(env, BINS[k][0]*a0, BINS[k][1]*a0))
        variances += w*np.mean(np.stack([(1/arr[:,2]-1)**2, arr[:,9]**2,
                                        arr[:,6]**2+arr[:,7]**2], axis=1), axis=0)
    # Fast, straight-line tidal impulse envelope outside Q. Norm of the frozen
    # tidal impulse is <=2 G m a/(v b^2). Scale from velocity to e by <=2.
    # This is a first-order rms allowance, not a deterministic error bound.
    n, sigma, _, _ = ENV[env]
    Q = BINS[-1][1]*a0
    inv_v = np.sqrt(2/np.pi)/(sigma*KMS)
    impulse2 = (4*np.pi*(G*.5)**2 * n/PC**3 * HORIZON * a0**3/G * inv_v / Q**2)
    variances += np.array([4., 4., 1.])*impulse2
    return variances


def coast(axis, e, pole, t, nu, variances, rng):
    # Isotropise each in-plane vector kick. Far annuli use their IAS15 second
    # moments with a Brownian closure between close passages.
    e, pole = tide(axis, e, pole, .5*t, nu)
    z = rng.standard_normal(7)
    factor = t/HORIZON
    delta_e = z[1:4] - pole*(z[1:4] @ pole)
    delta_pole = z[4:] - pole*(z[4:] @ pole)
    e = e + np.sqrt(0.5*factor*variances[1])*delta_e
    pole = pole + np.sqrt(0.5*factor*variances[2])*delta_pole
    pole = pole/np.linalg.norm(pole)
    e -= (e@pole)*pole
    # First-order in the binding-energy increment; second-order heating is
    # uncertain for an eccentric orbit and is omitted in the weak bath.
    binding = 1 + z[0]*np.sqrt(factor*variances[0])
    if binding <= 0 or e@e >= 1:
        return -1., e, pole
    axis /= binding
    e, pole = tide(axis, e, pole, .5*t, nu)
    return axis, e, pole


def monitored_coast(axis, e, pole, t, nu, variances, rng, a0, resolution):
    if resolution<=0:
        state = coast(axis,e,pole,t,nu,variances,rng)
        return state, fail(state[0],np.linalg.norm(state[1]),state[2],a0), 1
    # j_z is constant under the averaged tide. The greatest eccentricity
    # allowed anywhere on the tidal cycle is sqrt(1-j_z²). Add an 8-rms
    # collar to the input eccentricity, tilt and binding energy to decide
    # whether a coast needs substeps for the stochastic path.
    rms = np.sqrt(t/HORIZON*variances)
    inc = np.arccos(np.clip(pole[2],-1.,1.)) + 8*rms[2]
    enlarged = min(1., np.linalg.norm(e)+8*rms[1])
    j_z = np.sqrt(1-enlarged**2)*np.cos(inc)
    e_bound = np.sqrt(max(0.,1-j_z*j_z))
    safe = (j_z > np.sqrt(3/5) and e_bound < 1 and
            axis/(1+8*rms[0])/(CHILD*a0) >
            2.8*2**.4*(1+e_bound)**.4/(1-e_bound)**1.2)
    if safe:
        parts = 1
    else:
        sec = t*nu**2*np.sqrt(axis**3/G)
        parts = max(2,int(np.ceil(sec/(3*resolution))),
                    int(np.ceil((max(rms)/resolution)**2)))
    state = (axis,e,pole)
    for k in range(parts):
        state = coast(*state,t/parts,nu,variances,rng)
        if fail(state[0],np.linalg.norm(state[1]),state[2],a0):
            return state, True, k+1
    return state, False, parts


def batch(job):
    env, a0, jobid, n, cap, resolution = job
    seed = [RNG_SEED, 357, list(ENV).index(env), round(a0*100), jobid]
    rng = np.random.default_rng(seed)
    lam = sum(moments(env, 0., cap*a0))
    var = weak_moments(env, a0, next(i for i,b in enumerate(BINS) if b[0] == cap))
    nu = ENV[env][3]*KMS/(1000*PC)
    failures = disruptions = integrated = coast_steps = 0
    for _ in range(n):
        num = rng.poisson(lam)
        times = np.r_[np.sort(rng.uniform(0., HORIZON, num)), HORIZON]
        axis, e, pole, past = a0, np.zeros(3), Z.copy(), 0.
        for j, t in enumerate(times):
            (axis,e,pole),bad,steps = monitored_coast(axis,e,pole,t-past,nu,var,rng,a0,resolution)
            coast_steps += steps
            if not bad and j<num:
                q, v, rot = sample_encounter(rng, env, 0., cap*a0)
                s = simulate(a0, env, q, v, rot, rng, extent=12., initial=(axis, e, pole))
                integrated += 1
                bad = bool(s['outside'])
                disruptions += s['escape_or_unresolved']
                axis = a0*s['axis_ratio']
                e = np.array([s['ex'], s['ey'], s['ez']])
                pole = np.array([s['nx'], s['ny'], s['nz']])
            if bad:
                failures += 1
                break
            past = t
    return (env,a0), np.array([n, failures, disruptions, integrated, coast_steps])


def run(args):
    sizes = {env: getattr(args, env) if getattr(args, env) is not None else SIZES[env] for env in ENV}
    jobs = [(env,a,i,min(args.batch,args.n-i*args.batch), args.cap,args.resolution)
            for env in ENV for a in sizes[env]
            for i in range((args.n+args.batch-1)//args.batch)]
    results = {}
    with Pool(args.workers, initializer=init_kernel, initargs=(args.kernel,)) as pool:
        for key, stats in pool.imap_unordered(batch, jobs):
            results[key] = results.get(key, np.zeros(5, dtype=int)) + stats
            if results[key][0] == args.n:
                print(*key, *results[key], flush=True)
    rows = []
    for (env,a), (n, bad, escapes, integrated,coast_steps) in sorted(results.items()):
        # Two-sided exact binomial interval conditional on the environment
        # and approximations; these are independent encounter histories.
        lower = beta.ppf(.025, n-bad, bad+1) if bad<n else 0.
        upper = beta.ppf(.975, n-bad+1, bad) if bad else 1.
        rows.append(dict(environment=env, a_AU=a, histories=n, outside=bad,
                         escape_or_unresolved_before_stop=escapes, IAS15_passages=integrated,
                         direct_q_over_a=args.cap,weak_step_rms=args.resolution,coast_substeps=coast_steps, survival=1-bad/n, lo95=lower, hi95=upper))
    write(Path(args.out), rows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('kernel')
    p.add_argument('--out', default='flyby_histories.csv')
    p.add_argument('--n', type=int, default=8000)
    p.add_argument('--batch', type=int, default=50)
    p.add_argument('--cap', type=float, default=2.)
    p.add_argument('--resolution',type=float,default=.006,help='maximum rms weak step near margins, 0 for endpoint-only')
    p.add_argument('--disk', type=float, nargs='*')
    p.add_argument('--halo', type=float, nargs='*')
    p.add_argument('--workers', type=int, default=4)
    run(p.parse_args())
