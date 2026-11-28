#!/usr/bin/env python3
"""Compute capture and bound sinking on a terminal MESA host profile.

Usage: python capture_sweep.py mesa_jupiter/hosts/jupiter/profile.data
Outputs go into results/ and figures/ alongside this file.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ostriker_settling import (
    C_LIGHT,
    M_CERES,
    YR_SEC,
    G,
    angular_momentum_sq,
    bound_inspiral,
    capture_ceiling,
    drag_deceleration,
    load_mesa_host_profile,
    planar_orbit,
    secular_rates,
    subsonic_core_settling_times,
)
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
MASSES = sorted([10.0**i for i in range(16, 24)] + [M_CERES])
PERICENTERS = [0.0, 0.5, 0.9, 0.99]
GRAZE, APO, CORE = 0.90, 2.0, 0.01


def write_csv(path, rows):
    with path.open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def scan_geometry(host, mass, anchors):
    """Vary pericenter at fixed seed and refine every sampled interior maximum."""
    q_grid = [
        0.0,
        0.01,
        0.025,
        0.05,
        0.1,
        0.2,
        0.3,
        0.4,
        0.5,
        0.6,
        0.7,
        0.8,
        0.9,
        0.95,
        0.99,
        0.999,
        1.0,
    ]
    speeds = dict(anchors)
    speeds[1.0] = 0.0  # tangent to the outermost gas face, zero traversed column

    def speed(q):
        if q not in speeds:
            speeds[q] = capture_ceiling(host, mass, q)
        return speeds[q]

    for q in q_grid:
        speed(q)
    for left, mid, right in zip(q_grid, q_grid[1:], q_grid[2:]):
        if speeds[mid] > speeds[left] and speeds[mid] > speeds[right]:
            optimize = minimize_scalar(
                lambda q: -speed(q),
                bounds=(left, right),
                method="bounded",
                options={"xatol": 2e-4},
            )
            if not optimize.success:
                raise RuntimeError("pericenter optimization failed")
    best = max(speeds, key=speeds.get)
    return [
        {
            "mass_kg": mass,
            "nominal_peri_R": q,
            "v_inf_max_m_s": v,
            "largest_in_scan": int(q == best),
        }
        for q, v in sorted(speeds.items())
    ]


def sampled_inspiral(host, mass, sol, order=40):
    rows = []
    for x in np.linspace(0.0, math.log(APO / CORE), 120):
        lrp, t = sol.sol(x)
        ra, rp = APO * math.exp(-x), math.exp(lrp)
        dlp, dla, period, _ = secular_rates(
            host, mass, rp * host.radius, ra * host.radius, 1.0, order
        )
        rows.append(
            {
                "mass_kg": mass,
                "elapsed_yr": t,
                "r_peri_R": rp,
                "r_apo_R": ra,
                "radial_period_hr": period / 3600,
                "frac_apo_loss_per_period": -dla * period,
                "frac_peri_loss_per_period": -dlp * period,
            }
        )
    return rows


def direct_bound(host, mass, rp, ra, n_periods):
    R = host.radius
    h2 = angular_momentum_sq(host, rp * R, ra * R)
    _dlp, dla, period, _ = secular_rates(host, mass, rp * R, ra * R, 1.0, 64)
    sol = planar_orbit(
        host,
        mass,
        [ra * R, 0.0, 0.0, math.sqrt(h2) / (ra * R)],
        (n_periods + 0.15) * period,
        dense=True,
        rtol=1e-10,
        max_step_dyn=0.025,
    )
    tau = np.linspace(0.0, sol.t[-1], int(180 * n_periods))
    x, y, vx, vy, w = sol.sol(tau)
    r = np.hypot(x, y)
    rdot = x * vx + y * vy
    peaks = [i for i in range(len(tau) - 1) if rdot[i] > 0 > rdot[i + 1]]
    i = peaks[0]

    def radial_rate(t):
        x, y, vx, vy, _ = sol.sol(t)
        return x * vx + y * vy

    t1 = brentq(radial_rate, tau[i], tau[i + 1])
    first_apo = math.hypot(*sol.sol(t1)[:2])
    actual_loss = 1 - first_apo / ra
    v0 = math.sqrt(G * host.mass / R)
    t0 = R / v0
    rows = [
        {
            "mass_kg": mass,
            "elapsed_hr": t * t0 / 3600,
            "x_R": X,
            "y_R": Y,
            "radius_R": rad,
            "dissipated_J_kg": work * v0**2,
        }
        for t, X, Y, rad, work in zip(tau, x, y, r, w)
    ]
    diag = {
        "direct_first_period_hr": t1 * t0 / 3600,
        "secular_first_period_hr": period / 3600,
        "direct_first_apo_loss_frac": actual_loss,
        "secular_first_apo_loss_frac": -dla * period,
    }
    return rows, diag


def weak_radial_limit(host):
    # Independent radial quadrature on an exactly parabolic conservative orbit.
    # Compares signs, SI normalization and event work with the dissipative ODE.
    def crossing_time(u, _):
        return [host.radius / math.sqrt(-2 * host.gravity(u * host.radius)[1])]

    transit = solve_ivp(
        crossing_time, (0.0, 1.0), [0.0], rtol=1e-9, atol=1e-9, dense_output=True
    )
    center_time = transit.y[0, -1]

    def integrand(u):
        m, rho, cs, phi = host.sample(u * host.radius)
        from_center = transit.sol(u)[0]
        return host.radius * sum(
            drag_deceleration(
                host,
                M_CERES,
                u * host.radius,
                math.sqrt(-2 * phi),
                rho,
                cs,
                enclosed=m,
                wake_age=age,
            )
            for age in (center_time - from_center, center_time + from_center)
        )

    work, _ = quad(integrand, 0.0, 1.0, epsrel=5e-5, limit=500)
    return math.sqrt(2 * work)


def figures(folder, passes, bounds, inspiral, rosette):
    plt.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "capture-orbits",
            "font.size": 10,
            "axes.spines.right": False,
            "axes.spines.top": False,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.8), layout="constrained")
    for q in PERICENTERS:
        group = [row for row in passes if row["nominal_peri_R"] == q]
        ax[0, 0].loglog(
            [r["mass_kg"] for r in group],
            [r["v_inf_max_m_s"] for r in group],
            marker=".",
            label=f"q/R = {q:g}",
        )
    ax[0, 0].set(
        xlabel="Black hole mass [kg]", ylabel="Capture speed at infinity [m/s]"
    )
    ax[0, 0].legend()
    masses = [r["mass_kg"] for r in bounds]
    for key, label in [
        ("to_embedded_yr", "2 R to R"),
        ("embedded_to_core_yr", "R to 0.01 R"),
        ("with_loading_amp_100x_yr", "Core amplitude ÷ 100"),
    ]:
        ax[0, 1].loglog(masses, [r[key] for r in bounds], marker=".", label=label)
    ax[0, 1].set(xlabel="Black hole mass [kg]", ylabel="Elapsed time [yr]")
    ax[0, 1].legend()
    for key, label in [("r_apo_R", "Apocenter"), ("r_peri_R", "Pericenter")]:
        ax[1, 0].semilogy(
            [r["elapsed_yr"] for r in inspiral], [r[key] for r in inspiral], label=label
        )
    ax[1, 0].axhline(1.0, color=".6", lw=0.8)
    ax[1, 0].set(
        xlabel="Time since bound grazing orbit [yr]",
        ylabel="Turning radius / planet radius",
        title="Ceres mass, initial turning radii 0.9 R and 2 R",
    )
    ax[1, 0].legend()
    orbit_ax = ax[1, 1]
    orbit_ax.add_patch(plt.Circle((0, 0), 1, color="#dce9f2", label="Gas envelope"))
    orbit_ax.plot(
        [r["x_R"] for r in rosette],
        [r["y_R"] for r in rosette],
        lw=0.75,
        color="#963d20",
    )
    orbit_ax.set(
        aspect="equal",
        xlabel="x / planet radius",
        ylabel="y / planet radius",
        title="Ceres mass, six radial periods",
    )
    orbit_ax.legend(loc="upper right")
    fig.savefig(folder / "capture_orbits.svg", metadata={"Date": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--output", default=HERE, type=Path)
    args = parser.parse_args()
    host = load_mesa_host_profile(args.profile)
    host.key = (
        f"mesa_model_{host.model_number}"
        if host.model_number is not None
        else "mesa_host"
    )
    results = args.output / "results"
    plots = args.output / "figures"
    results.mkdir(parents=True, exist_ok=True)
    plots.mkdir(parents=True, exist_ok=True)
    passes, bounds, geometries = [], [], []
    ceres_inspiral = None
    for mass in [M_CERES, *[m for m in MASSES if m != M_CERES]]:
        anchor_speeds = {}
        for q in PERICENTERS:
            v = capture_ceiling(host, mass, q)
            anchor_speeds[q] = v
            passes.append(
                {
                    "mass_kg": mass,
                    "nominal_peri_R": q,
                    "wake_scale": 1.0,
                    "v_inf_max_m_s": v,
                    "threshold_specific_work_J_kg": 0.5 * v * v,
                }
            )
        geometries.extend(scan_geometry(host, mass, anchor_speeds))
        sol = bound_inspiral(host, mass)
        embedded_time = sol.sol(math.log(APO))[1]
        core_time = sol.y[1, -1]
        states = sampled_inspiral(host, mass, sol)
        core = subsonic_core_settling_times(host, mass)
        last_peri = states[-1]["r_peri_R"] * host.radius
        last_h = math.sqrt(angular_momentum_sq(host, last_peri, CORE * host.radius))
        peri_mach = last_h / (last_peri * host.sample(last_peri)[2])
        bondi = 2 * G * mass / host.cs[0] ** 2
        amp_time = core["with_loading_amp_100x_yr"] / math.log(100)
        core_to_bondi_time = amp_time * math.log(CORE * host.radius / bondi)
        equal_mass_r = brentq(
            lambda r, seed=mass: host.gravity(r)[0] - seed, 0.0, host.radius
        )
        amp_ratio = CORE * host.radius / equal_mass_r
        if amp_ratio <= 1:
            equal_mass_time = sol.sol(math.log(APO * host.radius / equal_mass_r))[1]
        else:
            equal_mass_time = core_time + amp_time * math.log(amp_ratio)
        max_mass_loading = (
            4 * math.pi * G * core_time * YR_SEC / (0.08 * host.kappa_es * C_LIGHT)
        )
        bounds.append(
            dict(
                mass_kg=mass,
                initial_r_peri_R=GRAZE,
                initial_r_apo_R=APO,
                to_embedded_yr=embedded_time,
                to_apo_0p01R_yr=core_time,
                embedded_to_core_yr=core_time - embedded_time,
                final_apo_R=CORE,
                peri_mach_at_core_entry=peri_mach,
                final_peri_R=states[-1]["r_peri_R"],
                max_sampled_frac_apo_loss_per_period=max(
                    s["frac_apo_loss_per_period"] for s in states
                ),
                core_Bondi_radius_m=bondi,
                formal_core_to_Bondi_amplitude_yr=core_to_bondi_time,
                formal_grazing_to_Bondi_amplitude_yr=core_time + core_to_bondi_time,
                nominal_100x_endpoint_m=CORE * host.radius / 100,
                equal_enclosed_mass_radius_R=equal_mass_r / host.radius,
                formal_to_equal_enclosed_mass_yr=equal_mass_time,
                innermost_cell_face_R=host.r_grid[1] / host.radius,
                max_rest_mass_load_to_core_over_seed=max_mass_loading,
                **core,
            )
        )
        if mass == M_CERES:
            ceres_inspiral = states
        print(
            f"{mass:.3e} kg: q/R=0,0.5,0.9,0.99 limits {list(anchor_speeds.values())} m/s, "
            f"embedded at {embedded_time:.7g} yr, 0.01R at {core_time:.7g} yr, "
            f"core 100x {core['with_loading_amp_100x_yr']:.7g} yr",
            flush=True,
        )
    for table in (passes, bounds, geometries):
        table.sort(key=lambda row: row["mass_kg"])
    write_csv(results / "capture_pass.csv", passes)
    write_csv(results / "capture_bound.csv", bounds)
    write_csv(results / "capture_geometry.csv", geometries)
    write_csv(results / "capture_inspiral.csv", ceres_inspiral)
    rosette, _ = direct_bound(host, M_CERES, 0.45, 1.2, 6.0)
    write_csv(results / "capture_rosette.csv", rosette)

    # Numerical and physical sensitivity for the two qualitatively different
    # pieces of the workflow. The stronger seed resolves a first-orbit loss in
    # direct Cartesian coordinates above integration noise.
    _, comparison = direct_bound(host, 1e23, GRAZE, APO, 1.25)
    fine = bound_inspiral(host, M_CERES, order=80)
    shorter = bound_inspiral(host, M_CERES, wake_scale=0.25)
    shallow = bound_inspiral(host, M_CERES, peri_fraction=0.99)
    retained = bound_inspiral(host, M_CERES, retained_bhl_lambda=0.25)
    mass_gain = math.expm1(retained.y[2, -1])
    retained_event = "mass_doubled" if retained.t_events[0].size else "reached_0p01R"
    omega = 2 * math.pi / (9.925 * 3600)
    check = dict(
        profile_age_yr=host.age_yr,
        profile_model_number=host.model_number,
        host_mass_kg=host.mass,
        host_face_radius_m=host.radius,
        direct_check_mass_kg=1e23,
        direct_check_peri_R=GRAZE,
        direct_check_apo_R=APO,
        **comparison,
        ceres_radial_parabolic_work_equivalent_m_s=weak_radial_limit(host),
        ceres_radial_tight_m_s=capture_ceiling(
            host, M_CERES, 0.0, rtol=3e-11, max_step_dyn=0.015
        ),
        ceres_shallow_tight_m_s=capture_ceiling(
            host, M_CERES, 0.99, rtol=3e-10, max_step_dyn=0.015
        ),
        ceres_radial_quarter_wake_m_s=capture_ceiling(
            host, M_CERES, 0.0, wake_scale=0.25
        ),
        ceres_grazing_quarter_wake_m_s=capture_ceiling(
            host, M_CERES, 0.9, wake_scale=0.25
        ),
        retained_BHL_lambda=0.25,
        retained_event=retained_event,
        retained_event_time_yr=retained.y[1, -1],
        retained_mass_gain_over_seed=mass_gain,
        retained_event_peri_R=math.exp(retained.y[0, -1]),
        retained_event_apo_R=APO * math.exp(-retained.t[-1]),
        solid_body_spin_period_hr=9.925,
        ceres_grazing_prograde_m_s=capture_ceiling(
            host, M_CERES, GRAZE, gas_omega_rad_s=omega
        ),
        ceres_grazing_retrograde_m_s=capture_ceiling(
            host, M_CERES, GRAZE, gas_omega_rad_s=-omega
        ),
        ceres_shallow_peri_R=0.99,
        ceres_shallow_to_embedded_yr=shallow.sol(math.log(APO))[1],
        ceres_shallow_to_core_yr=shallow.y[1, -1],
        ceres_bound_double_order_yr=fine.y[1, -1],
        ceres_bound_quarter_wake_yr=shorter.y[1, -1],
    )
    write_csv(results / "capture_sensitivity.csv", [check])
    figures(plots, passes, bounds, ceres_inspiral, rosette)


if __name__ == "__main__":
    main()
