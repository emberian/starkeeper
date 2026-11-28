#!/usr/bin/env python3
"""Planar orbits and finite-wake dynamical friction inside spherical MESA hosts.

The baseline gas is at rest. Ostriker (1999, ApJ 513, 252) solves a linear wake for
uniform rectilinear motion. Applying it locally on a curved orbit requires a
wake extent and renewal prescription. All distances, masses and times are SI.
"""

from __future__ import annotations

import bisect
import itertools
import math
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G = 6.67430e-11
C_LIGHT = 299792458.0
YR_SEC = 365.25 * 86400.0
M_SUN = 1.3271244e20 / G  # r26.04.1 const_def, IAU nominal solar GM
R_SUN = 6.957e8
M_JUP = 1.89813e27
R_JUP = 6.9911e7
M_CERES = 9.38e20


@dataclass
class RadialHostProfile:
    key: str
    mass: float
    radius: float
    kappa_es: float
    r_grid: list[float]  # outer faces, including origin [m]
    m_enc: list[float]  # enclosed mass at the same faces [kg]
    rho: list[float]  # local gas properties at gas_r [SI]
    cs: list[float]
    # Accepted for compatibility with serialized profiles. The solver rebuilds
    # the potential from the enclosed mass to keep force and work consistent.
    phi: list[float] = field(default_factory=list)
    gas_r: list[float] = field(default_factory=list)
    age_yr: float | None = None
    model_number: int | None = None

    def __post_init__(self):
        if len(self.gas_r) == 0:
            self.gas_r = self.r_grid
        if any(b <= a for a, b in zip(self.r_grid, self.r_grid[1:])):
            raise ValueError("MESA cell face radii must increase outward")
        if any(b < a for a, b in zip(self.m_enc, self.m_enc[1:])):
            raise ValueError("MESA enclosed mass must increase outward")
        # Within a shell of constant mean density, m(r) = Ar^3 + B. The
        # potential below integrates this same force law exactly, including
        # the harmonic central cell and the exterior Kepler orbit.
        self.shell_a = []
        self.shell_b = []
        self.phi = [0.0] * len(self.r_grid)
        self.phi[-1] = -G * self.mass / self.radius
        for i, (a, b) in enumerate(zip(self.r_grid, self.r_grid[1:])):
            coef = (self.m_enc[i + 1] - self.m_enc[i]) / (
                (b - a) * (a * a + a * b + b * b)
            )
            self.shell_a.append(coef)
            self.shell_b.append(self.m_enc[i] - coef * a**3)
        for i in reversed(range(len(self.shell_a))):
            self.phi[i] = self.phi[i + 1] - self.potential_step(
                i, self.r_grid[i], self.r_grid[i + 1]
            )

    def potential_step(self, i, a, b):
        inv_term = self.shell_b[i] / (a * b) if a else 0.0
        return G * (b - a) * (0.5 * self.shell_a[i] * (b + a) + inv_term)

    def gravity(self, r):
        """Enclosed mass and Newtonian potential, zero at infinity."""
        if r <= 0.0:
            return 0.0, self.phi[0]
        if r >= self.radius:
            return self.mass, -G * self.mass / r
        i = bisect.bisect_right(self.r_grid, r) - 1
        a = self.r_grid[i]
        m = self.m_enc[i] + self.shell_a[i] * (r - a) * (r * r + r * a + a * a)
        return m, self.phi[i] + self.potential_step(i, a, r)

    def sample(self, r: float) -> tuple[float, float, float, float]:
        """Return enclosed mass, gas density, adiabatic sound speed and potential."""
        m, phi = self.gravity(r)
        if r >= self.radius:
            return m, 0.0, self.cs[-1], phi
        i = bisect.bisect_right(self.gas_r, r) - 1
        if i < 0:
            return m, self.rho[0], self.cs[0], phi
        if i >= len(self.gas_r) - 1:
            return m, self.rho[-1], self.cs[-1], phi
        w = (r - self.gas_r[i]) / (self.gas_r[i + 1] - self.gas_r[i])
        return (
            m,
            self.rho[i] + w * (self.rho[i + 1] - self.rho[i]),
            self.cs[i] + w * (self.cs[i + 1] - self.cs[i]),
            phi,
        )


def load_mesa_host_profile(
    profile_path: Path, key: str = "mesa_host", kappa_es: float = 0.0348
) -> RadialHostProfile:
    """Load a coreless MESA text profile, preserving the face/center distinction."""
    lines = Path(profile_path).read_text().splitlines()
    index = next(
        i
        for i, line in enumerate(lines)
        if "zone" in line.split() and "csound" in line.split()
    )
    cols = lines[index].split()

    def number(v):
        return float(v.replace("D", "E").replace("d", "e"))

    def column(name):
        j = cols.index(name)
        return [number(row[j]) for row in rows]

    rows = [line.split() for line in reversed(lines[index + 1 :]) if line.strip()]
    if "radius_cm" in cols:
        r = [v * 0.01 for v in column("radius_cm")]
    elif "radius" in cols:
        r = [v * R_SUN for v in column("radius")]
    else:
        r = [10**v * R_SUN for v in column("logR")]
    mass = (
        [v * 1e-3 for v in column("mass_grams")]
        if "mass_grams" in cols
        else [v * M_SUN for v in column("mass")]
    )
    rho = [10**v * 1.0e3 for v in column("logRho")]
    cs = [v * 0.01 for v in column("csound")]
    if "dm" in cols and not math.isclose(column("dm")[0] * 1e-3, mass[0], rel_tol=1e-4):
        raise ValueError(
            "central mass/cavity in input: an off-center capture model requires a coreless profile"
        )
    gas_r = (
        [v * R_SUN for v in column("rmid")]
        if "rmid" in cols
        else [((a**3 + b**3) / 2) ** (1 / 3) for a, b in zip([0.0] + r[:-1], r)]
    )
    metadata = {}
    for i, line in enumerate(lines[:index]):
        names = line.split()
        if "star_age" in names and "model_number" in names:
            values = lines[i + 1].split()
            metadata = {
                "age_yr": number(values[names.index("star_age")]),
                "model_number": int(values[names.index("model_number")]),
            }
            break
    return RadialHostProfile(
        key,
        mass[-1],
        r[-1],
        kappa_es,
        [0.0] + r,
        [0.0] + mass,
        rho,
        cs,
        gas_r=gas_r,
        **metadata,
    )


def build_jupiter_n1_benchmark(n_pts: int = 1200) -> RadialHostProfile:
    """Coreless n=1 polytrope with an outer sound speed floor, for comparison."""
    r = np.linspace(0.0, R_JUP, n_pts)
    xi = r * math.pi / R_JUP
    rho_c = math.pi * M_JUP / (4 * R_JUP**3)
    rho = rho_c * np.sinc(xi / math.pi)
    rho[-1] = 0.0
    mass = M_JUP / math.pi * (np.sin(xi) - xi * np.cos(xi))
    cs = np.sqrt(np.maximum(900.0**2, 4 * math.pi * G * (R_JUP / math.pi) ** 2 * rho))
    return RadialHostProfile(
        "jupiter_n1", M_JUP, R_JUP, 0.0348, list(r), list(mass), list(rho), list(cs)
    )


def ostriker_coulomb_integral(mach: float, xmin: float) -> float:
    """Eq. 13 integrated over x >= xmin = r_min/(c_s t_w), including Mach 1."""
    if xmin <= 0:
        raise ValueError("inner wake cutoff must be positive")
    if mach <= 0 or xmin >= 1 + mach:
        return 0.0
    if mach < 1 and xmin <= 1 - mach:
        if mach < 0.01:
            return mach**3 * (1 / 3 + mach * mach * (1 / 5 + mach * mach / 7))
        return math.atanh(mach) - mach
    if mach > 1 and xmin <= mach - 1:
        return math.log(mach / xmin) + 0.5 * math.log1p(-1 / mach**2)
    lo, hi = xmin, 1 + mach
    return max(
        0.0,
        0.5 * math.log(hi / lo)
        + 0.25 * (1 - mach * mach) * (1 / hi - 1 / lo)
        - 0.25 * (hi - lo),
    )


def drag_and_loading(
    host,
    m_bh,
    r,
    speed,
    rho,
    cs,
    wake_scale=1.0,
    *,
    enclosed=None,
    wake_age=None,
    retained_bhl_lambda=None,
):
    """Return drag magnitude [m/s²] and fractional rest-mass supply [1/s].

    Default momentum loading uses Eddington-capped BHL supply (lambda=1).
    Passing a BHL lambda models unthrottled retention and its momentum drag.

    The front's reach (V+c_s)t_w is bounded by wake_scale*min(R,c_s^2/g).
    On first passage its age is also bounded by time elapsed since gas entry.
    """
    if rho <= 0:
        return 0.0, 0.0
    v2 = cs * cs + speed * speed
    r_min = max(2 * G * m_bh / C_LIGHT**2, 2 * G * m_bh / v2)
    m = host.gravity(r)[0] if enclosed is None else enclosed
    length = wake_scale * min(
        host.radius, cs * cs * r * r / (G * m) if m else host.radius
    )
    mach = speed / cs
    if wake_age is not None:
        length = min(length, (speed + cs) * wake_age)
    wake = (
        ostriker_coulomb_integral(mach, r_min * (1 + mach) / length)
        if length > 0
        else 0.0
    )
    coeff = 4 * math.pi * G**2 * m_bh * rho
    # Eddington limit for supplied rest mass at epsilon = 0.08; this small
    # kinematic term uses a fixed scattering opacity, independent of core feedback.
    bhl = coeff / v2**1.5
    if retained_bhl_lambda is None:
        supply = min(bhl, 4 * math.pi * G / (0.08 * host.kappa_es * C_LIGHT))
    else:
        supply = retained_bhl_lambda * bhl
    wake_accel = coeff * wake / speed**2 if speed else 0.0
    return wake_accel + supply * speed, supply


def drag_deceleration(host, m_bh, r, speed, rho, cs, wake_scale=1.0, **options):
    """Magnitude of wake and momentum drag [m/s²]."""
    return drag_and_loading(host, m_bh, r, speed, rho, cs, wake_scale, **options)[0]


def subsonic_core_settling_times(host, m_bh=M_CERES):
    """Weak-damping harmonic core limit; a finite wake may weaken after renewal."""
    _, rho, cs, _ = host.sample(0.0)
    gamma = 4 * math.pi * G**2 * m_bh * rho / (3 * cs**3)
    acc = min(3 * gamma, 4 * math.pi * G / (0.08 * host.kappa_es * C_LIGHT))
    return {
        "host": host.key,
        "rho_c_kg_m3": rho,
        "cs_c_m_s": cs,
        "t_vel_efold_yr": 1 / (gamma * YR_SEC),
        "core_uncapped_BHL_mass_time_yr": 1 / (3 * gamma * YR_SEC),
        "core_capped_rest_mass_time_yr": 1 / (acc * YR_SEC),
        "core_BHL_over_capped_supply": 3 * gamma / acc,
        "t_amp_efold_yr": 2 / (gamma * YR_SEC),
        "t_amp_100x_yr": 2 * math.log(100) / (gamma * YR_SEC),
        "with_loading_amp_100x_yr": 2 * math.log(100) / ((gamma + acc) * YR_SEC),
    }


def planar_orbit(
    host,
    m_bh,
    initial_state,
    end_s,
    *,
    wake_scale=1.0,
    exit_surface=False,
    gas_omega_rad_s=0.0,
    rtol=3e-7,
    max_step_dyn=0.045,
    dense=False,
):
    """Integrate (x,y,vx,vy,specific drag work) in planetary dynamical units.

    A separate work state starts at zero to resolve captures where v_inf^2 is
    many orders smaller than the surface kinetic or potential energy.
    A signed gas angular velocity allows equatorial solid-body rotation while
    retaining the spherical density and gravity of the input model.
    """
    R = host.radius
    v0 = math.sqrt(G * host.mass / R)
    t0 = R / v0
    omega = gas_omega_rad_s * t0

    def rhs(t, y):
        x, z, vx, vz, _work = y
        rel_x, rel_z = vx + omega * z, vz - omega * x
        radius, speed = math.hypot(x, z), math.hypot(rel_x, rel_z)
        m, rho, cs, _ = host.sample(radius * R)
        drag = (
            drag_deceleration(
                host,
                m_bh,
                radius * R,
                speed * v0,
                rho,
                cs,
                wake_scale,
                enclosed=m,
                wake_age=t * t0 if exit_surface else None,
            )
            * t0
            / v0
        )
        gravity = (m / host.mass) / radius**3 if radius else 0.0
        damping = drag / speed if speed else 0.0
        return (
            vx,
            vz,
            -gravity * x - damping * rel_x,
            -gravity * z - damping * rel_z,
            damping * (vx * rel_x + vz * rel_z),
        )

    def outbound(t, y):
        return math.hypot(y[0], y[1]) - 1.0

    outbound.terminal, outbound.direction = True, 1.0
    state = np.append(np.asarray(initial_state) / [R, R, v0, v0], 0.0)
    # Work is O(m/M); its absolute tolerance must scale even for tiny seeds.
    atol = [rtol * 0.02] * 4 + [rtol * 0.001 * m_bh / host.mass]
    sol = solve_ivp(
        rhs,
        (0.0, end_s / t0),
        state,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        max_step=max_step_dyn,
        events=outbound if exit_surface else None,
        dense_output=dense,
    )
    if not sol.success or (exit_surface and not sol.t_events[0].size):
        raise RuntimeError(f"orbit did not finish at requested event: {sol.message}")
    return sol


def pass_exit(host, m_bh, peri_fraction, vinf, **options):
    """Return positive specific drag work [J/kg] and exit specific angular momentum [m²/s].

    The incoming orbit is indexed by its conservative pericenter q/R.
    """
    if not 0 <= peri_fraction < 1 or vinf < 0:
        raise ValueError("require 0 <= q/R < 1 and v_inf >= 0")
    R = host.radius
    vsq = G * host.mass / R
    q = peri_fraction * R
    ell = q * math.sqrt(vinf**2 - 2 * host.gravity(q)[1])
    vt = ell / R
    vr = -math.sqrt(vinf**2 + 2 * vsq - vt * vt)
    sol = planar_orbit(
        host,
        m_bh,
        [R, 0, vr, vt],
        12 * R / math.sqrt(vsq),
        exit_surface=True,
        **options,
    )
    x, y, vx, vy, work = sol.y[:, -1]
    return work * vsq, (x * vy - y * vx) * R * math.sqrt(vsq)


def single_pass(host, m_bh, peri_fraction, vinf, **options):
    """Dissipated specific energy for a surface-to-surface encounter [J/kg]."""
    return pass_exit(host, m_bh, peri_fraction, vinf, **options)[0]


def capture_ceiling(host, m_bh, peri_fraction, **options):
    """Solve v_inf^2/2 = integral a_drag V dt on the dissipative trajectory."""

    initial_loss = single_pass(host, m_bh, peri_fraction, 0.0, **options)
    if initial_loss == 0:
        return 0.0

    @lru_cache(maxsize=32)
    def margin(energy_ratio):
        if energy_ratio == 0:
            return -1.0
        speed = math.sqrt(2 * energy_ratio * initial_loss)
        return (
            energy_ratio
            - single_pass(host, m_bh, peri_fraction, speed, **options) / initial_loss
        )

    hi = 2.0
    while margin(hi) < 0:
        hi *= 2
    root = brentq(margin, 0.0, hi, xtol=1e-8, rtol=1e-8)
    return math.sqrt(2 * initial_loss * root)


def angular_momentum_sq(host, rp, ra):
    return 2 * (host.gravity(ra)[1] - host.gravity(rp)[1]) / (1 / rp**2 - 1 / ra**2)


@lru_cache(maxsize=8)
def quadrature(order):
    return np.polynomial.legendre.leggauss(order)


def secular_rates(host, m_bh, rp, ra, wake_scale, order, retained_bhl_lambda=None):
    """Average energy and angular momentum losses over a conservative rosette.

    At turning point b, dr_b/dt = <(v_b^2-v^2) a/v>/(g_b-h^2/b^3).
    The cosine radial substitution resolves both square-root endpoints.
    """
    gp = G * host.gravity(rp)[0] / rp**2
    ga = G * host.gravity(ra)[0] / ra**2
    if rp >= 0.999 * ra:
        # Near-circular limit from d(r v_c)/dt = -r a.
        i = min(bisect.bisect_right(host.r_grid, ra) - 1, len(host.shell_a) - 1)
        dm_dr = 3 * host.shell_a[i] * ra**2 if ra < host.radius else 0.0
        mass, rho, cs, _ = host.sample(ra)
        vc = math.sqrt(ga * ra)
        accel, supply = drag_and_loading(
            host,
            m_bh,
            ra,
            vc,
            rho,
            cs,
            wake_scale,
            enclosed=mass,
            retained_bhl_lambda=retained_bhl_lambda,
        )
        dln = -2 * accel / (vc * (1 + ra * dm_dr / mass))
        radial_period = 2 * math.pi * math.sqrt(ra**3 / (G * (mass + ra * dm_dr)))
        return dln, dln, radial_period, supply

    h2 = angular_momentum_sq(host, rp, ra)
    phip, phia = host.gravity(rp)[1], host.gravity(ra)[1]
    va2 = h2 / ra**2

    def radius(th):
        return rp + (ra - rp) * math.sin(0.5 * th) ** 2

    def sonic(th):
        _, _, cs, phi = host.sample(radius(th))
        return va2 + 2 * (phia - phi) - cs**2

    # Split quadrature at the gas surface and at any transonic resonance.
    end_gas = (
        math.acos(1 - 2 * (host.radius - rp) / (ra - rp))
        if rp < host.radius < ra
        else math.pi
    )
    probes = np.linspace(0.0, end_gas, 13)
    cuts = [0.0]
    values = [sonic(th) for th in probes]
    for a, b, sa, sb in zip(probes, probes[1:], values, values[1:]):
        if sa * sb < 0:
            cuts.append(brentq(sonic, a, b))
    cuts.append(end_gas)
    if end_gas < math.pi:
        cuts.append(math.pi)
    nodes, weights = quadrature(order)
    time, at_peri, at_apo, fractional_supply = 0.0, 0.0, 0.0, 0.0
    for a, b in itertools.pairwise(cuts):
        for node, weight in zip(nodes, weights):
            th = 0.5 * ((b - a) * node + b + a)
            r = radius(th)
            m, rho, cs, phi = host.sample(r)
            v2 = va2 + 2 * (phia - phi)
            vr2 = v2 - h2 / r**2
            if vr2 <= 0:
                raise ArithmeticError(
                    f"radial quadrature lost precision at {rp / host.radius:g}, {ra / host.radius:g}"
                )
            dt = 0.25 * (b - a) * (ra - rp) * weight * math.sin(th) / math.sqrt(vr2)
            v = math.sqrt(v2)
            accel, supply = drag_and_loading(
                host,
                m_bh,
                r,
                v,
                rho,
                cs,
                wake_scale,
                enclosed=m,
                retained_bhl_lambda=retained_bhl_lambda,
            )
            drag = accel / v
            fractional_supply += supply * dt
            time += dt
            at_peri += 2 * (phi - phip) * drag * dt
            at_apo += 2 * (phi - phia) * drag * dt
    return (
        at_peri / (rp * time * (gp - h2 / rp**3)),
        at_apo / (ra * time * (ga - h2 / ra**3)),
        2 * time,
        fractional_supply / time,
    )


def bound_inspiral(
    host,
    m_bh,
    peri_fraction=0.90,
    apo_fraction=2.0,
    *,
    final_apo=0.01,
    wake_scale=1.0,
    order=40,
    retained_bhl_lambda=None,
):
    """Evolve the two turning radii using logarithmic apocenter as the clock.

    If retained_bhl_lambda is set, evolve seed mass from the BHL supply, with
    the same momentum loading, and terminate at the first doubling. This
    sensitivity holds the hydrostatic host fixed and ignores radiative feedback.
    """
    if (
        not 0 < peri_fraction < min(1.0, apo_fraction)
        or not 0 < final_apo < apo_fraction
    ):
        raise ValueError(
            "bound orbit must penetrate the gas and shrink to a positive radius"
        )

    def rhs(x, state):
        rp = math.exp(state[0]) * host.radius
        ra = apo_fraction * math.exp(-x) * host.radius
        mass = m_bh if retained_bhl_lambda is None else m_bh * math.exp(state[2])
        dlp, dla, _, supply = secular_rates(
            host, mass, rp, ra, wake_scale, order, retained_bhl_lambda
        )
        if dla >= 0:
            raise RuntimeError("apocenter did not decay")
        rates = [-dlp / dla, -1 / (dla * YR_SEC)]
        if retained_bhl_lambda is not None:
            rates.append(-supply / dla)
        return rates

    def doubled(x, state):
        return state[2] - math.log(2)

    doubled.terminal, doubled.direction = True, 1.0
    initial = [math.log(peri_fraction), 0.0]
    tolerances = [5e-7, 1e-10]
    if retained_bhl_lambda is not None:
        if retained_bhl_lambda <= 0:
            raise ValueError("retained BHL lambda must be positive")
        initial.append(0.0)
        tolerances.append(5e-7)

    sol = solve_ivp(
        rhs,
        (0.0, math.log(apo_fraction / final_apo)),
        initial,
        rtol=1e-4,
        atol=tolerances,
        events=doubled if retained_bhl_lambda is not None else None,
        max_step=0.10,
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "profile", type=Path, nargs="?", help="MESA profile; defaults to n=1 comparison"
    )
    args = parser.parse_args()
    host = (
        load_mesa_host_profile(args.profile)
        if args.profile
        else build_jupiter_n1_benchmark()
    )
    for key, value in subsonic_core_settling_times(host).items():
        print(f"{key}: {value}")
