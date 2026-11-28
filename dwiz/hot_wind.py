"""NSE/weak infall and wind freeze-out on a stellar-mass hyperaccretion profile."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pynucastro as pyna
from pynucastro.rates.tabular_rate import TabularWeakRate, TableIndex
from pynucastro.screening import NseState
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.special import logsumexp

import structure
from yields import cool_wind, load, infall, make_row, write_csv

SWITCH = 8.0e9


class HotParcel:
    """pynucastro ideal NSE abundances, with free-nucleon weak equilibration.

    At each thermodynamic point the two unknowns are variations in mu_p/kT
    and mu_n/kT. Seed weights come directly from pynucastro's NSE partition
    function. Using log proton/neutron constraints stays regular near pure H.
    """

    def __init__(self, net):
        self.Z = net.Z
        self.N = net.A - net.Z
        self.A = net.A
        self.ns = pyna.NSENetwork(inert_nuclei=["n" if n == "N" else n.lower() for n in net.names])
        self.nuc = self.ns.unique_nuclei
        assert [n.short_spec_name.capitalize() for n in self.nuc] == net.names
        self.zero = dict.fromkeys(self.nuc, 0.0)
        self.guess = np.zeros(2)
        self.weight = np.stack([self.Z, self.N])
        with np.errstate(divide="ignore"):
            self.log_fraction = np.log(self.weight / net.A)
        self.weak = [
            TabularWeakRate(name).interpolator
            for name in ("langanke-p-n_electroncapture.dat", "langanke-n-p_betadecay.dat")
        ]

    @lru_cache(maxsize=128)
    def log_reference(self, rho, temp):
        ref = self.ns._nucleon_fraction_nse([-9.0, -9.0], self.zero, NseState(temp, rho, 0.5))
        return np.log([ref[n] for n in self.nuc])

    def composition(self, rho, temp, ye):
        ye = np.clip(ye, 1.0e-13, 1.0 - 1.0e-13)
        base = self.log_reference(rho, temp)
        targets = np.log([ye, 1 - ye])

        def equations(mu):
            terms = base + mu @ self.weight + self.log_fraction
            sums = logsumexp(terms, axis=1)
            jac = np.exp(terms - sums[:, None]) @ self.weight.T
            return sums - targets, jac

        sol = root(equations, self.guess, jac=True, tol=1.0e-10)
        if np.max(abs(sol.fun)) > 2.0e-8:
            sol = root(equations, [0.0, 0.0], jac=True, tol=1.0e-10)
        if np.max(abs(sol.fun)) > 2.0e-8:
            raise RuntimeError("NSE charge constraints did not converge")
        self.guess = sol.x
        x = np.exp(base + sol.x @ self.weight)
        dy = np.linalg.solve(equations(sol.x)[1], [1 / ye, -1 / (1 - ye)])
        return x / self.A, x / self.A * (dy @ self.weight)

    def weak_evolution(self, ye, rho, temp):
        abund, slope = self.composition(rho, temp, ye)
        lh, lt = np.log10(rho * ye), np.log10(temp)
        if not (1.0 <= lh <= 11.0 and 7.0 <= lt <= 11.0):
            raise ValueError("weak NSE state outside Langanke table")
        total, derivative = 0.0, 0.0
        # The first two orderings in this network are free neutron and proton.
        for rate, i, sign in zip(self.weak, (1, 0), (-1, 1)):
            lr = rate.interpolate(lh, lt, TableIndex.RATE.value)
            dlr = rate.interpolate_dlogrhoy(lh, lt, TableIndex.RATE.value)
            lam = 10**lr
            total += sign * abund[i] * lam
            derivative += sign * lam * (slope[i] + abund[i] * dlr / ye)
        return total, derivative

    def evolve(self, start_ye, span, state):
        def ev(u, y, jac):
            rho, temp, dt = state(u)
            val, slope = self.weak_evolution(float(y[0]), rho, temp)
            return np.array([[slope * dt]]) if jac else np.array([val * dt])

        solution = solve_ivp(
            lambda u, y: ev(u, y, False),
            (0.0, span),
            [start_ye],
            method="Radau",
            jac=lambda u, y: ev(u, y, True),
            rtol=1.0e-7,
            atol=1.0e-10,
            max_step=span / 10,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        return float(solution.y[0, -1])


@lru_cache(maxsize=6)
def launch_state(build, mdot, alpha, spin, feed, x_extract, structure_ye, nr, entropy=False):
    net = load(str(build.resolve()))
    initial = net.abundance(feed)
    mass = 6.0e30
    # Use the outer injection composition on the outer leg. The separate
    # frozen-Ye choice exposes structural feedback on each hot-disc example.
    rows = structure.trajectory(
        mass,
        mdot,
        alpha,
        spin,
        x_out=650.0,
        x_in=x_extract,
        n=nr,
        ye=structure_ye,
        ion_abundance=1.0,
        advect_entropy=entropy,
    )
    switch = next(i for i, r in enumerate(rows) if r["T_K"] >= SWITCH)
    if rows[-1]["T_K"] < SWITCH or not all(p["T_K"] >= SWITCH for p in rows[switch:]):
        raise RuntimeError("hot branch cools below NSE switch before launch")
    if switch:
        # Interpolate to the switch surface in ln(r), T, rho, and tvis. The
        # strong-network and NSE segments therefore meet at the same point.
        edge, hot = rows[switch - 1], rows[switch]
        frac = np.log(SWITCH / edge["T_K"]) / np.log(hot["T_K"] / edge["T_K"])
        end = dict(hot)
        for k in ("x", "T_K", "rho_cgs", "tvis_s"):
            end[k] = np.exp((1 - frac) * np.log(edge[k]) + frac * np.log(hot[k]))
        cold = infall(net, [*rows[:switch], end], initial, 2.0e-7, "BDF")
        hot_rows = [end, *rows[switch:]]
    else:
        cold = initial
        hot_rows = rows
    parcel = HotParcel(net)
    ye0 = float(net.Z @ cold)
    logx = np.log(hot_rows[0]["x"] / np.array([p["x"] for p in hot_rows]))
    fields = np.log([[r[k] for r in hot_rows] for k in ("rho_cgs", "T_K", "tvis_s")])

    def state(u):
        return np.exp([np.interp(u, logx, f) for f in fields])

    entry = hot_rows[0]
    equilibrium, _ = parcel.composition(entry["rho_cgs"], entry["T_K"], ye0)
    mismatch = np.sum(abs(net.A * (cold - equilibrium)))
    ye = parcel.evolve(ye0, logx[-1], state) if logx[-1] else ye0
    r = rows[-1]
    launch, _ = parcel.composition(r["rho_cgs"], r["T_K"], ye)
    return net, parcel, initial, rows, ye0, ye, launch, mismatch


def process(build, mdot, alpha, spin, feed, x_extract, structure_ye, expansion, nr, entropy=False):
    net, parcel, initial, rows, ye0, ye, launch, mismatch = launch_state(
        build, mdot, alpha, spin, feed, x_extract, structure_ye, nr, entropy
    )
    r = rows[-1]
    mass = 6.0e30
    span = np.log(r["T_K"] / SWITCH)
    texp = expansion * r["tdyn_s"]

    def hot_wind(u):
        scale = np.exp(u)
        return r["rho_cgs"] / scale**3, r["T_K"] / scale, texp * scale

    ye_at_switch = parcel.evolve(ye, span, hot_wind)
    density, temp, _ = hot_wind(span)
    freeze, _ = parcel.composition(density, temp, ye_at_switch)
    # Time origin moves to the cooling crossing. Its expansion time scales as a.
    w = dict(r, T_K=SWITCH, rho_cgs=density, tdyn_s=r["tdyn_s"] * np.exp(span))
    ashes, _ = cool_wind(net, freeze, w, 2.0e-7, "BDF", expansion)
    flags = {f for p in rows for f in p["flags"].split("|") if f != "ok"}
    flags.update(("hot_NSE", "prescribed_structure_Ye", "free_nucleon_weak_only_NSE"))
    result = make_row(
        net,
        (mass, mdot, alpha, spin, feed),
        rows,
        "NSE_infall",
        0.0,
        initial,
        launch,
        ashes,
        texp,
        flags,
        2.0e-7,
    )
    return dict(
        **result,
        Ye_structure=structure_ye,
        Ye_NSE_entry=ye0,
        Ye_NSE_exit=ye_at_switch,
        NSE_entry_L1=mismatch,
        expansion_dyn=expansion,
        entropy_advection=entropy,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--output", type=Path, default=Path("hot_winds.csv"))
    parser.add_argument("--family", choices=["thin", "opaque", "entropy", "all"], default="all")
    opts = parser.parse_args()
    out = []
    grid = []
    if opts.family in ("thin", "entropy", "all"):
        grid.extend([(3.0e12, 0.01, 0.9, 57.0), (1.0e13, 0.03, 0.0, 29.0)])
    if opts.family in ("opaque", "all"):
        grid.append((1.0e14, 0.03, 0.0, 15.0))
    for mdot, alpha, spin, x in grid:
        for feed in ("H",) if opts.family == "entropy" else ("H", "He", "Jovian"):
            for expansion in (3.0,) if opts.family == "entropy" else (1.0, 3.0, 10.0):
                for sy in (0.5, 1.0) if feed == "H" and expansion == 3.0 else (0.5,):
                    try:
                        row = process(
                            opts.build,
                            mdot,
                            alpha,
                            spin,
                            feed,
                            x,
                            sy,
                            expansion,
                            55,
                            entropy=opts.family == "entropy",
                        )
                        print(
                            mdot,
                            feed,
                            sy,
                            expansion,
                            row["Ye_launch"],
                            row["X_A12_wind"],
                            flush=True,
                        )
                        out.append(row)
                        write_csv(opts.output, out)
                    except (ValueError, RuntimeError, StopIteration, OverflowError) as e:
                        print(mdot, feed, sy, expansion, type(e).__name__, e, flush=True)
