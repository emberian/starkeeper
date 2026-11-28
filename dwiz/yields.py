"""Lagrangian disc post-processing with a generated pynucastro RHS and Jacobian.

Run build_network.py once. The strong network is used up to 10 GK.
All thermodynamic quantities passed to the network are CGS.
"""

import argparse
import csv
import ctypes
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

import structure

C_SI = 299792458.0
FEEDS = {
    "H": {"H1": 1.0},
    "He": {"He4": 1.0},
    "Jovian": {"H1": 0.71, "He4": 0.27, "C12": 0.005, "N14": 0.003, "O16": 0.012},
}
GRID_FEEDS = tuple(FEEDS)
# Galileo number ratios from Mahaffy et al. (1998). Hold the total mass of
# each element fixed so the comparison isolates the two initial isotopes.
trace_h = 0.71 * (2 * 2.6e-5) / (1 + 2 * 2.6e-5)
trace_he = 0.27 * (3 * 1.66e-4) / (4 + 3 * 1.66e-4)
FEEDS["Jovian_isotopes"] = dict(
    FEEDS["Jovian"], H1=0.71 - trace_h, H2=trace_h, He4=0.27 - trace_he, He3=trace_he
)
TMAX = 1.0e10
T_FREEZE = 1.0e8


class Network:
    def __init__(self, directory):
        metadata = json.loads((directory / "species.json").read_text())
        self.names = [r["name"] for r in metadata]
        self.A = np.array([r["A"] for r in metadata])
        self.Z = np.array([r["Z"] for r in metadata])
        self.algebra = None
        if not (directory / "network.so").is_file():
            from generated_algebra import Algebra
            self.algebra = Algebra(directory)
            return
        self.lib = ctypes.CDLL(str((directory / "network.so").resolve()))
        array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        self.lib.disc_burn.argtypes = [
            ctypes.c_bool,
            ctypes.c_double,
            ctypes.c_double,
            array,
            array,
        ]
        self.lib.disc_burn.restype = None

    def abundance(self, feed):
        return np.array([FEEDS[feed].get(name, 0.0) for name in self.names]) / self.A

    def evaluate(self, jac, y, rho, temp):
        if self.algebra is not None:
            return self.algebra.evaluate(jac, y, rho, temp)
        n = len(y)
        output = np.empty((n, n) if jac else n)
        self.lib.disc_burn(jac, rho, temp, np.ascontiguousarray(y), output)
        return output

    def integrate(self, y, span, state, *, method="BDF", rtol=2.0e-7, max_step=None):
        """state(u) -> rho, T, proper seconds per unit u."""
        if not span:
            return y.copy()

        def evaluate(u, y, jac):
            rho, temp, dt = state(u)
            if temp > TMAX * (1 + 1.0e-11):
                raise ValueError("strong reaction rates exceeded 10 GK")
            # Below the supported REACLIB range evaluate a 10 MK floor.
            # The published winds stop above this floor.
            return self.evaluate(jac, y, rho, max(temp, 1.0e7)) * dt

        solution = solve_ivp(
            lambda u, y: evaluate(u, y, False),
            (0.0, span),
            y,
            jac=lambda u, y: evaluate(u, y, True),
            method=method,
            rtol=rtol,
            atol=1.0e-20 / self.A,
            max_step=max_step if max_step is not None else span / 12,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        x = self.A[:, None] * solution.y
        if np.max(abs(np.sum(x, axis=0) - 1.0)) > 2.0e-7 or np.min(x) < -2.0e-8:
            raise RuntimeError("abundance conservation or positivity failed")
        return solution.y[:, -1]


@lru_cache(maxsize=2)
def load(directory):
    return Network(Path(directory))


def wind_budget(x, spin, mass_rate, efficiency=0.1):
    """Mechanical capacity of a cold wind powered by the continuing inner stream."""
    omega, e, ell, _ = structure.kerr(x, spin)
    _, e_isco, l_isco, _ = structure.kerr(structure.isco(spin), spin)
    escape, release = 1.0 - e, e - e_isco
    f_energy = efficiency * release / (escape + efficiency * release)
    f_torque = (ell - l_isco) / (ell - l_isco + escape / omega)
    fwind = min(f_energy, f_torque)
    return dict(
        wind_fraction=fwind,
        torque_fraction_cap=f_torque,
        energy_inner_W=(1 - fwind) * mass_rate * release * C_SI**2,
        wind_power_W=fwind * mass_rate * escape * C_SI**2,
    )


def infall(net, rows, initial, rtol, method):
    if len(rows) == 1:
        return initial.copy()
    coordinate = np.log(rows[0]["x"] / np.array([r["x"] for r in rows]))
    fields = np.log([[r[key] for r in rows] for key in ("rho_cgs", "T_K", "tvis_s")])

    def state(u):
        return np.exp([np.interp(u, coordinate, f) for f in fields])

    return net.integrate(
        initial,
        coordinate[-1],
        state,
        rtol=rtol,
        method=method,
        max_step=2 * coordinate[-1] / (len(rows) - 1),
    )


def cool_wind(net, launched, row, rtol, method, expansion=3.0):
    """Homologous radiation-adiabatic parcel: a=1+t/t_exp, T~a^-1."""
    temp, rho = row["T_K"], row["rho_cgs"]
    texp = expansion * row["tdyn_s"]
    span = max(0.0, np.log(temp / T_FREEZE))

    def state(log_a):
        a = np.exp(log_a)
        return rho / a**3, temp / a, texp * a

    return net.integrate(launched, span, state, rtol=rtol, method=method), texp


def make_row(net, setup, rows, mode, boost, initial, launched, final, texp, flags, rtol):
    mass, mdot, alpha, spin, feed = setup
    r = rows[-1]
    result = dict(
        mass_kg=mass,
        mdot_edd=mdot,
        alpha=alpha,
        spin=spin,
        feed=feed,
        mode=mode,
        boost=boost,
        x_outer=rows[0]["x"],
        x_extract=r["x"],
        rho_extract_cgs=r["rho_cgs"],
        T_extract_K=r["T_K"],
        tdyn_s=r["tdyn_s"],
        tvis_s=r["tvis_s"],
        flight_s=r["t_s"],
        hold_s=boost * r["tdyn_s"],
        wind_expansion_s=texp,
        mdot_kg_s=r["mdot_kg_s"],
    )
    for key in ("h_over_r", "pressure_cgs", "f_rad", "f_nu", "tau_nu", "tau_eff"):
        result[key] = r[key]
    result["peak_f_nu"] = max(p["f_nu"] for p in rows)
    # Negative trace quantities smaller than the integration tolerance are zeroed
    # only for display. Conservation/error metrics below use the raw solver result.
    x = np.maximum(0.0, net.A * final)
    xa = np.maximum(0.0, net.A * launched)
    xi = net.A * initial
    dense = net.A >= 12
    signed = np.sum(x[dense] - xi[dense])
    floor = max(1.0e-17, 10 * rtol * np.sum(xi[dense]))
    result.update(wind_budget(r["x"], spin, r["mdot_kg_s"]))
    result.update(
        X_A12_launch=xa[dense].sum(),
        X_A12_wind=x[dense].sum(),
        delta_X_A12=signed,
        bookkeeping_floor=floor,
        resolved_delta=abs(signed) > floor,
        Ye_launch=np.dot(net.Z, launched),
        Ye_wind=np.dot(net.Z, final),
        X_Ni56_launch=xa[net.names.index("Ni56")],
        X_Fe56_after_NiCo_decay=sum(x[net.names.index(n)] for n in ("Ni56", "Co56", "Fe56")),
        mass_error=abs(np.sum(net.A * final) - 1),
        min_raw_X=np.min(net.A * final),
    )
    result["X_nonH_wind"] = x[np.array(net.names) != "H1"].sum()
    result["net_heavy_kg_s"] = signed * result["wind_fraction"] * r["mdot_kg_s"]
    result["kg_per_J"] = result["net_heavy_kg_s"] / result["energy_inner_W"]
    result["kg_per_wind_J"] = result["net_heavy_kg_s"] / result["wind_power_W"]
    if np.max([p["rho_cgs"] for p in rows]) * result["Ye_launch"] > 1.0e11:
        flags.add("weak_high_density_edge")
    if min(p["rho_cgs"] for p in rows) * result["Ye_launch"] < 10.0:
        flags.add("weak_low_density_edge")
    if min(p["T_K"] for p in rows) < 1.0e7:
        flags.add("cold_rate_floor")
    if abs(np.dot(net.Z, initial) - result["Ye_launch"]) > 0.05:
        flags.add("prescribed_EOS_Ye_shift")
    if x[np.array(net.A) == 56].sum() > 0.01:
        flags.add("network_endpoint")
    result["flags"] = "|".join(sorted(flags)) or "ok"
    result.update(zip(net.names, x))
    return result


def calculate(args):
    directory, setup, nr, method, rtol, outer = args
    net = load(directory)
    m, d, a, spin, feed = setup
    initial = net.abundance(feed)
    y_e, yi = float(np.dot(net.Z, initial)), float(initial.sum())
    x0 = outer or (1000.0 if d < 1.0e10 else 1500.0)
    last_failure = ""
    for x1 in dict.fromkeys(
        [
            12.0,
            30.0,
            100.0,
            300.0,
            700.0,
            *([x0 * k for k in (0.1, 0.3, 0.6, 0.9)] if outer else []),
        ]
    ):
        try:
            full = structure.trajectory(
                m, d, a, spin, x_out=x0, x_in=x1, n=nr, ye=y_e, ion_abundance=yi
            )
            break
        except (ValueError, FloatingPointError, RuntimeError, OverflowError) as err:
            last_failure = str(err)
    else:
        return [], [{**dict(zip(CASE_FIELDS, setup)), "reason": last_failure}]
    usable = []
    for row in full:
        if row["T_K"] >= 0.98 * TMAX:
            break
        usable.append(row)
    if len(usable) < 2:
        return [], [
            {**dict(zip(CASE_FIELDS, setup)), "reason": "injection above strong-rate window"}
        ]
    # In addition to the deepest accessible annulus, try moderate-temperature
    # recirculation. Choose an actual computed annulus, no guessed torus temperature.
    jobs = [(len(usable) - 1, [0.0])]
    if m in (1.0e21, 1.0e24, 1.0e27) and a in (0.001, 0.03) and d in (1.0, 100.0):
        index = int(np.argmin([abs(np.log(p["T_K"] / 8.0e8)) for p in usable]))
        boosts = [1.0e6, 1.0e12, 1.0e18]
        if index != len(usable) - 1:
            boosts.insert(0, 0.0)
        jobs.append((index, boosts))
    results, failures = [], []
    for index, boosts in jobs:
        rows = usable[: index + 1]
        r = rows[-1]
        flags = {f for p in rows for f in p["flags"].split("|") if f != "ok"}
        if len(usable) < len(full):
            flags.add("extracted_outside_10GK_front")
        if full[-1]["x"] > 12.00001:
            flags.add("limited_radial_root")
        try:
            delivered = infall(net, rows, initial, rtol, method)
        except (RuntimeError, ValueError) as err:
            failures.append(
                {**dict(zip(CASE_FIELDS, setup)), "reason": f"infall x={r['x']:g}: {err}"}
            )
            continue
        prior_boost, held = 0.0, delivered
        for boost in boosts:
            try:
                if boost:
                    live = (boost - prior_boost) * r["tdyn_s"]
                    held = net.integrate(
                        held,
                        1.0,
                        lambda u: (r["rho_cgs"], r["T_K"], live),
                        rtol=rtol,
                        method=method,
                    )
                    prior_boost = boost
                wind, texp = cool_wind(net, held, r, rtol, method)
                result = make_row(
                    net,
                    setup,
                    rows,
                    "torus" if boost else "infall",
                    boost,
                    initial,
                    held,
                    wind,
                    texp,
                    flags.copy(),
                    rtol,
                )
                results.append(result)
            except (RuntimeError, ValueError) as err:
                failures.append(
                    {
                        **dict(zip(CASE_FIELDS, setup)),
                        "reason": f"wind/hold x={r['x']:g} B={boost:g}: {err}",
                    }
                )
    return results, failures


CASE_FIELDS = ["mass_kg", "mdot_edd", "alpha", "spin", "feed"]


def cases():
    masses = [1.0e15, 1.0e18, 1.0e21, 1.0e24, 1.0e27, 1.0e30, 1.0e32]
    inputs = [
        (m, d, a, 0.0, feed)
        for m in masses
        for d in (0.001, 1.0, 100.0)
        for a in (0.001, 0.03, 0.3)
        for feed in GRID_FEEDS
    ]
    inputs.extend(
        (6.0e30, d, a, sp, feed)
        for d in (1.0e13, 1.0e14, 1.0e15, 1.0e16)
        for a, sp in ((0.03, 0.0), (0.01, 0.9))
        for feed in GRID_FEEDS
    )
    return inputs


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--annuli", type=int, default=48)
    parser.add_argument("--rtol", type=float, default=2.0e-7)
    parser.add_argument("--method", choices=["BDF", "Radau"], default="BDF")
    parser.add_argument("--outer", type=float, help="Injection radius in GM/c²")
    parser.add_argument("--case-list", type=Path, help="Retry input tuples in an earlier gap table")
    parser.add_argument("--case", nargs=5, metavar=("M", "MDOT", "ALPHA", "SPIN", "FEED"))
    parser.add_argument("--output", type=Path, default=Path("."))
    opts = parser.parse_args()
    grid = cases() if opts.case is None else [(*map(float, opts.case[:-1]), opts.case[-1])]
    if opts.case_list:
        with opts.case_list.open() as stream:
            grid = list(
                dict.fromkeys(
                    (*[float(r[k]) for k in CASE_FIELDS[:-1]], r["feed"])
                    for r in csv.DictReader(stream)
                )
            )
    jobs = [
        (str(opts.build.resolve()), case, opts.annuli, opts.method, opts.rtol, opts.outer)
        for case in grid
    ]
    out, failed = [], []
    with ProcessPoolExecutor(max_workers=opts.workers) as workers:
        for i, (values, errors) in enumerate(workers.map(calculate, jobs)):
            out.extend(values)
            failed.extend(errors)
            if i % 20 == 0:
                print(i + 1, len(out), len(failed), flush=True)
    opts.output.mkdir(parents=True, exist_ok=True)
    write_csv(opts.output / "yield_table.csv", out)
    write_csv(opts.output / "yield_gaps.csv", failed)
