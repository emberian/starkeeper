"""Convert catalogue and trajectory extrema into hierarchy margins and diagnostics."""
import argparse
import csv
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from orbits import A, G, N, MASS, NODES, RUNS, BODY_MASS, BODY_RADIUS, BASIS, make_simulation, write_csv


def rows(path):
    with path.open() as source:
        return list(csv.DictReader(source))


@lru_cache
def euler_saddles(mass):
    # At fixed endpoint separation, each collinear ordering has one central
    # configuration. Its minimum of I*U^2 is bounded above by the midpoint.
    best, upper = [], []
    for m in sorted(set(permutations(mass))):
        def IU2(x):
            positions = np.array([0, x, 1])
            I = np.sum(m*(positions - np.average(positions, weights=m))**2)
            U = G*(m[0]*m[1]/x + m[1]*m[2]/(1-x) + m[0]*m[2])
            return I*U**2
        result = minimize_scalar(IU2, method="bounded", bounds=(0., 1.), options={"xatol": 1e-14})
        if not result.success:
            raise ArithmeticError(result.message)
        best.append(result.fun)
        upper.append(IU2(0.5))
    return max(best), max(upper)


def stability(directory, extrema):
    sim = make_simulation()
    state = np.empty((N, 6))
    sim.serialize_particle_data(xyzvxvyvz=state)
    xyzv = BASIS @ state
    bound = {key: np.array([float(r[key]) for r in extrema]) for key in
             ("a_min_AU", "a_max_AU", "e_max")}
    amin, amax, emax = bound.values()
    rp, ra = amin * (1-emax), amax * (1+emax)
    extent = {}
    checks = []
    for p, parent in enumerate(NODES):
        children = [i for i, child in enumerate(NODES) if
                    child["level"] == parent["level"]-1 and
                    parent["start"] <= child["start"] < parent["stop"]]
        if not children:
            extent[p] = ra[p]/2 + BODY_RADIUS
            gap = rp[p] - 2*BODY_RADIUS
            checks.append(dict(parent=parent["node"], child="material_leaves",
                               MA_margin_initial="", MA_margin_samples="", hill_ratio_initial="",
                               hill_ratio_samples_lower="", surface_gap_AU=gap))
            continue
        extent[p] = ra[p]/2 + max(extent[c] for c in children)
        gap = rp[p] - sum(extent[c] for c in children)
        correction = 1+0.1*min(A[children])/max(A[children])
        for c in children:
            # Outer companion treated as a point; inner binary itself is resolved.
            m = MASS[c]/2
            bodies = np.array([m, m, 2*m])
            centers = np.array([-xyzv[c]/2, xyzv[c]/2, xyzv[p]*(1 if c == children[0] else -1)])
            centered = centers - np.average(centers, axis=0, weights=bodies)
            pos, vel = centered[:, :3], centered[:, 3:]
            E = np.sum(bodies[:, None]*vel**2)/2 - G*sum(
                bodies[i]*bodies[j]/np.linalg.norm(pos[i]-pos[j])
                for i in range(3) for j in range(i))
            J = (bodies[:, None]*np.cross(pos, vel)).sum(axis=0)
            critical, midpoint_upper = euler_saddles(tuple(bodies))
            # Jensen's inequality for the equal inner masses bounds their exact
            # potential at their common sibling above the monopole energy by
            # G M_in M_out * r_inner^2 / (8 R_outer^3).
            binding = G*m*m/(2*amax[c])+G*(2*m)**2/(2*amax[p])
            binding -= G*(2*m)**2 * ra[c]**2/(8*rp[p]**3)
            Jmin = (m/2)*np.sqrt(G*2*m*amin[c]*(1-emax[c]**2))
            Jmin += m*np.sqrt(G*4*m*amin[p]*(1-emax[p]**2))
            crit0 = 2.8*2**0.4
            crit = 2.8*(2*(1+emax[p])/np.sqrt(1-emax[p]))**0.4
            checks.append(dict(parent=parent["node"], child=NODES[c]["node"],
                               MA_margin_initial=A[p]/(A[c]*crit0*correction),
                               MA_margin_samples=rp[p]/(amax[c]*crit*1.1),
                               hill_ratio_initial=(-2*E*np.dot(J, J))/critical,
                               hill_ratio_samples_lower=2*binding*Jmin**2/midpoint_upper,
                               surface_gap_AU=gap))
    write_csv(directory/"orbit_stability.csv", [dict(run=extrema[0]["label"], **row) for row in checks])


def combine(directory, primary):
    convergence = []
    summaries = []
    for method in RUNS:
        if primary == "long" and method == "long160":
            continue
        summary, = rows(directory/f"orbit_summary_{method}.csv")
        summaries.append(dict(label=method, **summary))
        for row in rows(directory/f"orbit_extrema_{method}.csv"):
            convergence.append(dict(label=method, **row))
    write_csv(directory/"orbit_integrations.csv", summaries)
    write_csv(directory/"orbit_extrema.csv", convergence)
    fine = [r for r in convergence if r["label"] == primary]
    stability(directory, fine)
    leaves = []
    for i in range(N):
        e = fine[i//2]
        leaves.append(dict(run=primary, leaf=i, parent=e["node"],
                           a0_about_pair_COM_AU=float(e["a0_AU"])/2,
                           a_min_about_pair_COM_AU=float(e["a_min_AU"])/2,
                           a_max_about_pair_COM_AU=float(e["a_max_AU"])/2,
                           e_min=float(e["e_min"]), e_max=float(e["e_max"])))
    write_csv(directory/"orbit_leaf_extrema.csv", leaves)
    return fine


def plot(directory, fine):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "svg.fonttype": "none", "svg.hashsalt": "orbits"})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.2), layout="constrained")
    x = np.arange(len(A))
    colors = ["#256378" if n["level"] % 2 == 0 else "#b45c2b" for n in NODES]
    lo = [100*(float(r["a_min_AU"])/a-1) for r, a in zip(fine, A)]
    hi = [100*(float(r["a_max_AU"])/a-1) for r, a in zip(fine, A)]
    ecc = [float(r["e_max"]) for r in fine]
    ax1.axhline(0, color="0.5", lw=0.7)
    ax1.vlines(x, lo, hi, color=colors, lw=4)
    ax1.set_ylabel("Sampled change in relative semimajor axis (%)")
    ax2.bar(x, ecc, color=colors)
    ax2.set_ylabel("Largest sampled osculating eccentricity")
    for ax in [ax1, ax2]:
        ax.set_xticks(x, [n["node"].replace("L", "").replace("_", ".") for n in NODES], rotation=65)
        ax.set_xlabel("Binary (tier.index)")
        ax.grid(axis="y", alpha=0.18)
    steps = RUNS[fine[0]["label"]][2]
    fig.suptitle(f"Sixteen brown dwarfs over 19,200 years, {steps} steps per shortest orbit")
    (directory/"figures").mkdir(exist_ok=True)
    fig.savefig(directory/"figures"/"orbit_extrema.svg", metadata={"Date":None})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", choices=("long", "long160"), default="long160")
    args = parser.parse_args()
    path = Path(__file__).resolve().parent
    plot(path, combine(path, args.primary))
