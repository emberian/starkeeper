"""Neutron-rich network endpoint sensitivity on one matched NDAF wind."""
import argparse
from pathlib import Path

import numpy as np
import pynucastro as pyna
from pynucastro.rates import ThermoState
from pynucastro.rates.tabular_rate import TabularWeakRate
import build_network
from hot_wind import process
from yields import load, write_csv

# Fill adjacent (n,gamma)/(gamma,n) and charged-particle links around the
# original iron group, extending to Zn/Ge at electron fractions near 0.42.
BANDS = {
    "ca": (41, 48),
    "sc": (44, 50),
    "ti": (45, 53),
    "v": (48, 55),
    "cr": (49, 58),
    "mn": (52, 60),
    "fe": (53, 63),
    "co": (55, 66),
    "ni": (57, 68),
    "cu": (59, 71),
    "zn": (62, 74),
    "ga": (65, 75),
    "ge": (68, 76),
}


def check_jac(net):
    # Baryon-neutral composition and direction with nonzero dYe. This probes
    # the analytic derivative through Ye and all reaction-family density powers.
    y = 1 / (len(net.A) * net.A)
    vector = np.sin(np.arange(1, len(y) + 1)) / (len(y) * net.A)
    vector -= y * np.dot(net.A, vector)
    jac = net.evaluate(True, y, 2e7, 2.5e9)
    step = 2.0e-5
    positive = net.evaluate(False, y + step * vector, 2e7, 2.5e9)
    negative = net.evaluate(False, y - step * vector, 2e7, 2.5e9)
    slope = (positive - negative) / (2 * step)
    err = np.linalg.norm(jac @ vector - slope) / np.linalg.norm(slope)
    if err > 1e-5:
        raise ValueError(f"analytic Jacobian directional check failed: {err:g}")
    return err


def check_charge(net):
    # Only the neutron-to-proton table changes charge in this neutron/alpha
    # mixture. Strong neutron captures and He reactions must cancel exactly.
    dilute = np.zeros(len(net.A))
    dilute[net.names.index("He4")] = 0.20 / 4
    dilute[net.names.index("N")] = 0.80
    comp = pyna.Composition(["n", "p", "he4"])
    comp.set_all(0.0)
    comp["he4"], comp["n"] = 0.20, 0.80
    state = ThermoState(rho=200.0, T=3e8, comp=comp)
    decay = TabularWeakRate("langanke-n-p_betadecay.dat")
    expected = decay.eval_full_rate(state)
    ydot = net.evaluate(False, dilute, state.rho, state.T)
    err = abs(net.Z @ ydot - expected) / abs(expected)
    if err > 1e-5:
        raise ValueError(f"independent weak charge flux check failed: {err:g}")
    return err


def run(directories, prefix):
    rows, ashes = [], []
    for directory in directories:
        net = load(str(directory.resolve()))
        assert net.names[:2] == ["N", "H1"]  # hot_wind free-nucleon weak evolution
        jac_error = check_jac(net)
        charge_error = check_charge(net)
        row = process(directory, 3e12, 0.01, 0.9, "H", 57.0, 0.5, 3.0, 55)
        x = np.array([row[n] for n in net.names])
        ye_folded = float(np.sum(x * net.Z / net.A))
        assert abs(ye_folded - row["Ye_wind"]) < 1e-10 and abs(x.sum() - 1) < 2e-7
        size = len(net.names)
        edge = np.zeros(len(net.A), dtype=bool)
        for z in np.unique(net.Z[net.Z >= 20]):
            edge |= (net.Z == z) & (net.A == max(net.A[net.Z == z]))
        summary = {
            k: row[k]
            for k in (
                "mass_kg",
                "mdot_edd",
                "alpha",
                "spin",
                "feed",
                "x_extract",
                "expansion_dyn",
                "rho_extract_cgs",
                "T_extract_K",
                "tau_nu",
                "Ye_NSE_entry",
                "Ye_launch",
                "Ye_NSE_exit",
                "Ye_wind",
                "NSE_entry_L1",
                "X_A12_launch",
                "X_A12_wind",
                "Fe56",
                "Ni56",
                "N",
                "wind_fraction",
                "net_heavy_kg_s",
                "kg_per_J",
                "mass_error",
                "min_raw_X",
            )
        }
        summary.update(
            species=size,
            rates=len((directory / "reactions.txt").read_text().splitlines()),
            jac_direction_rel_error=jac_error,
            charge_source_rel_error=charge_error,
            Ye_reconstructed=ye_folded,
            X_A_gt_56=float(x[net.A > 56].sum()),
            X_Z_ge_29=float(x[net.Z >= 29].sum()),
            X_at_Z_cap=float(x[net.Z == max(net.Z)].sum()),
            X_A_eq_56=float(x[net.A == 56].sum()),
            X_at_neutron_rich_band_edge=float(x[edge].sum()),
            X_at_A_cap=float(x[net.A == max(net.A)].sum()),
        )
        rows.append(summary)
        ashes.extend(
            dict(species=size, isotope=n, A=int(a), Z=int(z), X_wind=float(xx))
            for n, a, z, xx in zip(net.names, net.A, net.Z, x)
        )
        write_csv(prefix.with_suffix(".csv"), rows)
        write_csv(prefix.with_name(prefix.name + "_isotopes.csv"), ashes)
        print(size, "X(A>=12)", x[net.A >= 12].sum(), "X(Fe56)", row["Fe56"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path)
    parser.add_argument("--compare", nargs="+", type=Path)
    parser.add_argument("--prefix", type=Path, default=Path("sensitivity"))
    args = parser.parse_args()
    if args.build:
        additions = [f"{z}{a}" for z, (lo, hi) in BANDS.items() for a in range(lo, hi + 1)]
        build_network.NUCLEI = list(dict.fromkeys([*build_network.NUCLEI, *additions]))
        build_network.build(args.build.resolve())
    if args.compare:
        run(args.compare, args.prefix)
