"""Construct and integrate the sixteen-body inventory in AU, yr and solar masses."""
import argparse
import csv
from math import pi, sqrt
from pathlib import Path

import numpy as np
import rebound
from scipy.spatial.distance import pdist

G = 4 * pi**2
N = 16
BODY_MASS = 1 / N
BODY_RADIUS = 0.10 * 695700000 / 149597870700
GOLDEN = (sqrt(5) - 1) / 2

# Integrator, number of shortest periods, steps per period, sampling intervals.
# For IAS15 the nominal step count only determines the requested output times.
RUNS = {
    "short80": ("whfast", 400, 80, 3200),
    "short160": ("whfast", 400, 160, 3200),
    "ias15": ("ias15", 400, 80, 3200),
    "check80": ("whfast", 30000, 80, 4711),
    "check160": ("whfast", 30000, 160, 4711),
    "check_ias15": ("ias15", 30000, 80, 4711),
    "long": ("whfast", 2400000, 80, 58001),
    "long160": ("whfast", 2400000, 160, 58001),
}


def hierarchy():
    """Nodes are contiguous half-open ranges of leaves, ordered from inside out."""
    nodes = []
    for level in range(4):
        width = 2 ** (level + 1)
        for j in range(N // width):
            i = len(nodes)
            nodes.append(dict(node=f"L{level}_{j}", level=level, j=j, start=j*width,
                              stop=(j+1)*width, m_Msun=width*BODY_MASS,
                              a_AU=0.020*6**level*(1+0.012*j),
                              phase_rad=2*pi*(((i+1)*GOLDEN) % 1)))
    return nodes


NODES = hierarchy()
A = np.array([node["a_AU"] for node in NODES])
MASS = np.array([node["m_Msun"] for node in NODES])
PERIOD = np.sqrt(A**3 / MASS)
BASIS = np.zeros((len(NODES), N))
for idx, node in enumerate(NODES):
    start, stop = node["start"], node["stop"]
    half = (stop-start)//2
    BASIS[idx, start:start+half] = -1/half
    BASIS[idx, start+half:stop] = 1/half


def make_simulation():
    """Full Cartesian initial condition. Every leaf has a material surface."""
    states = np.zeros((N, 6))
    for node in NODES:
        phi, a = node["phase_rad"], node["a_AU"]
        v = sqrt(G * node["m_Msun"] / a)
        cp, sp = np.cos(phi), np.sin(phi)
        rel = np.array([a*cp, a*sp, 0, -v*sp, v*cp, 0])
        lo, hi = node["start"], node["stop"]
        mid = (lo+hi)//2
        states[lo:mid] -= rel/2
        states[mid:hi] += rel/2
    sim = rebound.Simulation()
    sim.G = G
    for x, y, z, vx, vy, vz in states:
        sim.add(m=BODY_MASS, r=BODY_RADIUS, x=x, y=y, z=z, vx=vx, vy=vy, vz=vz)
    sim.move_to_com()
    return sim


def write_csv(path, rows):
    with Path(path).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def elements(state):
    """Osculating relative two-body elements from each pair of child centroids."""
    rel = BASIS @ state
    r, v = rel[:, :3], rel[:, 3:]
    norms = np.linalg.norm(r, axis=1)
    mu = G * MASS
    h = np.cross(r, v)
    ecc = np.linalg.norm(np.cross(v, h)/mu[:, None] - r/norms[:, None], axis=1)
    axis = 1/(2/norms - (v*v).sum(axis=1)/mu)
    return axis, ecc


def catalogue(out):
    sim = make_simulation()
    rows = []
    for i, p in enumerate(sim.particles):
        path = "/".join(node["node"] for node in NODES if node["start"] <= i < node["stop"])
        rows.append(dict(id=i, ancestry_inner_to_outer=path, m_Msun=p.m, radius_AU=p.r,
                         x_AU=p.x, y_AU=p.y, z_AU=p.z,
                         vx_AU_yr=p.vx, vy_AU_yr=p.vy, vz_AU_yr=p.vz))
    write_csv(out/"orbit_catalogue.csv", rows)
    rows = []
    for idx, node in enumerate(NODES):
        rows.append(dict(**node, period_yr=PERIOD[idx], e=0, inc_rad=0))
    write_csv(out/"orbit_nodes.csv", rows)


def run(out, integrator, inner_periods, steps_per_period, sample_count, label):
    sim = make_simulation()
    sim.integrator = integrator
    whfast = integrator == "whfast"
    if whfast:
        sim.integrator.safe_mode = 0
        sim.integrator.corrector = 11
        sim.integrator.keep_unsynchronized = 1
        sim.exact_finish_time = 0
    sim.dt = PERIOD[0] / steps_per_period
    # Check for approaches well outside physical contact on every integration step.
    sim.exit_min_distance = 4 * BODY_RADIUS
    energy0 = sim.energy()
    L0 = sim.angular_momentum().z
    nt = round(inner_periods * steps_per_period)
    indices = np.rint(np.linspace(0, nt, sample_count+1)).astype(np.int64)
    if np.any(np.diff(indices) <= 0):
        raise ValueError("sample count exceeds integration steps")
    state = np.empty((N, 6))
    lo = np.full(len(A), np.inf)
    hi = -lo
    emax = np.zeros_like(A)
    emin = np.ones_like(A)
    minsep, max_energy, max_L = np.inf, 0., 0.
    samples = []
    for i, step in enumerate(indices):
        if i:
            if whfast:
                sim.steps(int(step-indices[i-1]))
            else:
                sim.integrate(step * PERIOD[0] / steps_per_period)
        sim.synchronize()
        sim.serialize_particle_data(xyzvxvyvz=state)
        axis, ecc = elements(state)
        if np.any(axis <= 0) or not np.isfinite(ecc).all():
            raise ArithmeticError(f"Unbound or invalid node at t={sim.t:.9g}")
        lo, hi = np.minimum(lo, axis), np.maximum(hi, axis)
        emin, emax = np.minimum(emin, ecc), np.maximum(emax, ecc)
        minsep = min(minsep, float(pdist(state[:, :3]).min()))
        de = abs(sim.energy()/energy0-1)
        max_energy = max(max_energy, de)
        max_L = max(max_L, abs(sim.angular_momentum().z/L0-1))
        if i % max(1, sample_count//400) == 0 or i == sample_count:
            samples.append(dict(t_yr=sim.t, energy_rel_err=de,
                                max_ecc=ecc.max(), outer_e=ecc[-1], min_sep_AU=pdist(state[:, :3]).min()))
        if i in (sample_count//4, sample_count//2, 3*sample_count//4):
            print(f"{label} {100*i/sample_count:.0f}% at {sim.t/PERIOD[0]:.1f} shortest periods", flush=True)
    rows = [dict(node=node["node"], a0_AU=A[k], a_min_AU=lo[k], a_max_AU=hi[k],
                 e_min=emin[k], e_max=emax[k], final_a_AU=axis[k], final_e=ecc[k])
            for k, node in enumerate(NODES)]
    write_csv(out/f"orbit_extrema_{label}.csv", rows)
    write_csv(out/f"orbit_track_{label}.csv", samples)
    write_csv(out/f"orbit_summary_{label}.csv", [dict(
        method=integrator, version=rebound.__version__, safe_mode=0 if whfast else "",
        corrector=11 if whfast else "", periods_shortest=sim.t/PERIOD[0],
        periods_outer=sim.t/PERIOD[-1], years=sim.t, steps=sim.steps_done,
        synchronized_samples=len(indices), shortest_period_over_dt=steps_per_period if whfast else "",
        min_sample_sep_AU=minsep, step_guard_AU=sim.exit_min_distance,
        max_sample_rel_energy_error=max_energy, max_sample_rel_Lz_error=max_L)])
    print(label, "energy", max_energy, "min sep", minsep, "e max", emax.max(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--case", choices=list(RUNS), default="long")
    parser.add_argument("--catalogue", action="store_true")
    args = parser.parse_args()
    if args.catalogue:
        catalogue(args.out)
    else:
        run(args.out, *RUNS[args.case], args.case)
