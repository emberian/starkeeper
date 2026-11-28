#!/usr/bin/env python3
"""
ostriker_settling.py — Mach-Dependent Gaseous Dynamical Friction & BHL Capture Inside Stellar/Planetary Hosts

Implements Ostriker (1999, ApJ 513, 252, Eqs. 12-15) exact finite-cutoff acoustic wake drag
across subsonic, transonic (|M - 1| < r_min / r_max), and supersonic regimes, combined with
Eddington-capped Bondi-Hoyle-Lyttleton momentum drag, over radial host profiles (either loaded
from a MESA profile.data file or an exact n = 1 Jovian polytrope benchmark).
"""

from __future__ import annotations

import bisect
import math
import pathlib
from dataclasses import dataclass
from typing import List, Tuple

G = 6.67430e-11
C_LIGHT = 2.99792458e8
YR_SEC = 365.25 * 86400.0

M_SUN = 1.98847e30
R_SUN = 6.957e8
M_JUP = 1.89813e27
R_JUP = 6.9911e7
M_CERES = 9.38e20


@dataclass
class RadialHostProfile:
    key: str
    mass: float
    radius: float
    kappa_es: float          # m^2 kg^-1
    r_grid: List[float]      # strictly increasing [m], 0..R
    m_enc: List[float]       # [kg]
    rho: List[float]         # [kg m^-3]
    cs: List[float]          # [m s^-1]
    phi: List[float]         # [J kg^-1], phi(R) = -G M / R

    def sample(self, r: float) -> Tuple[float, float, float, float]:
        """Return (M_enc, rho, c_s, Phi) at radius r >= 0."""
        if r <= 0.0:
            return 0.0, self.rho[0], self.cs[0], self.phi[0]
        if r >= self.radius:
            return self.mass, 0.0, self.cs[-1], -G * self.mass / r
        r1 = self.r_grid[1]
        if r <= r1 and r1 > 0.0:
            rho_c = self.rho[0]
            m_r = (4.0 / 3.0) * math.pi * rho_c * (r ** 3)
            phi_r = self.phi[0] + (2.0 / 3.0) * math.pi * G * rho_c * (r * r)
            u = (r / r1) ** 2
            return m_r, rho_c + u * (self.rho[1] - rho_c), self.cs[0] + u * (self.cs[1] - self.cs[0]), phi_r
        idx = min(max(0, bisect.bisect_right(self.r_grid, r) - 1), len(self.r_grid) - 2)
        ra, rb = self.r_grid[idx], self.r_grid[idx + 1]
        w = (r - ra) / max(rb - ra, 1.0e-30)
        return (
            self.m_enc[idx] + w * (self.m_enc[idx + 1] - self.m_enc[idx]),
            self.rho[idx] + w * (self.rho[idx + 1] - self.rho[idx]),
            self.cs[idx] + w * (self.cs[idx + 1] - self.cs[idx]),
            self.phi[idx] + w * (self.phi[idx + 1] - self.phi[idx]),
        )


def _potential_from_enclosed_mass(r_grid: List[float], m_enc: List[float], mass: float, radius: float) -> List[float]:
    n = len(r_grid)
    phi = [0.0] * n
    phi[-1] = -G * mass / radius
    for i in range(n - 2, -1, -1):
        ra, rb = r_grid[i], r_grid[i + 1]
        gb = G * m_enc[i + 1] / (rb * rb) if rb > 0.0 else 0.0
        ga = G * m_enc[i] / (ra * ra) if ra > 0.0 else 0.0
        phi[i] = phi[i + 1] - 0.5 * (ga + gb) * (rb - ra)
    return phi


def load_mesa_host_profile(profile_path: pathlib.Path, key: str = "mesa_host", kappa_es: float = 0.0348) -> RadialHostProfile:
    """Load a MESA profile.data file (outer-to-inner zones) into SI RadialHostProfile."""
    lines = profile_path.read_text().splitlines()
    col_names = lines[5].split()
    rows = []
    for ln in lines[6:]:
        parts = ln.split()
        if parts:
            rows.append({k: float(v.replace("D", "E")) for k, v in zip(col_names, parts)})
    rows.reverse()  # inner to outer

    r_grid = [0.0]
    m_enc = [0.0]
    rho = [10.0 ** rows[0]["logRho"] * 1.0e3]
    cs = [rows[0]["csound"] * 1.0e-2]
    for r in rows:
        rad_m = (10.0 ** r["logR"]) * R_SUN if "logR" in r else r["radius"] * R_SUN
        mass_kg = r["mass"] * M_SUN
        rho_si = (10.0 ** r["logRho"]) * 1.0e3
        cs_si = r["csound"] * 1.0e-2
        if rad_m > r_grid[-1]:
            r_grid.append(rad_m)
            m_enc.append(mass_kg)
            rho.append(rho_si)
            cs.append(cs_si)
    phi = _potential_from_enclosed_mass(r_grid, m_enc, m_enc[-1], r_grid[-1])
    return RadialHostProfile(key=key, mass=m_enc[-1], radius=r_grid[-1], kappa_es=kappa_es, r_grid=r_grid, m_enc=m_enc, rho=rho, cs=cs, phi=phi)


def build_jupiter_n1_benchmark(n_pts: int = 1200) -> RadialHostProfile:
    """Analytic n = 1 polytrope benchmark for Jupiter: theta(xi) = sin(xi)/xi."""
    mean_rho = 3.0 * M_JUP / (4.0 * math.pi * (R_JUP ** 3))
    rho_c = (math.pi ** 2 / 3.0) * mean_rho
    a_len = R_JUP / math.pi
    k_poly = 2.0 * math.pi * G * (a_len ** 2)
    r_grid, m_enc, rho, cs = [], [], [], []
    for i in range(n_pts):
        u = i / (n_pts - 1)
        r = R_JUP * u
        xi = math.pi * u
        if xi < 1.0e-7:
            theta = 1.0 - (xi * xi) / 6.0
            m_r = (4.0 / 3.0) * math.pi * rho_c * (r ** 3)
        elif i == n_pts - 1:
            theta, m_r = 0.0, M_JUP
        else:
            theta = math.sin(xi) / xi
            m_r = 4.0 * math.pi * rho_c * (a_len ** 3) * (math.sin(xi) - xi * math.cos(xi))
        rho_r = max(0.0, rho_c * theta)
        cs_r = math.sqrt(max(900.0 ** 2, 2.0 * k_poly * rho_r))
        r_grid.append(r)
        m_enc.append(m_r)
        rho.append(rho_r)
        cs.append(cs_r)
    phi = _potential_from_enclosed_mass(r_grid, m_enc, M_JUP, R_JUP)
    return RadialHostProfile("jupiter_n1", M_JUP, R_JUP, 0.0348, r_grid, m_enc, rho, cs, phi)


def ostriker_coulomb_integral(mach: float, xmin: float) -> float:
    """Exact Ostriker (1999, Eq. 13) wake integral I(M, xmin = r_min / r_max)."""
    if mach <= 0.0:
        return 0.0
    xmin_c = max(1.0e-15, min(0.5, xmin))
    if mach < 1.0e-3 and (1.0 - mach) > xmin_c:
        m2 = mach * mach
        return (mach * m2) * (1.0 / 3.0 + m2 * (0.2 + m2 / 7.0))
    if mach <= 1.0:
        x1 = max(xmin_c, 1.0 - mach)
        x2 = 1.0 + mach
        if x2 <= x1:
            return 0.0
        if x1 == 1.0 - mach:
            return 0.5 * math.log((1.0 + mach) / (1.0 - mach)) - mach
        return max(0.0, 0.5 * math.log(x2 / x1) + 0.25 * (1.0 - mach * mach) * (1.0 / x2 - 1.0 / x1) - 0.25 * (x2 - x1))
    if xmin_c <= mach - 1.0:
        return max(0.0, 0.5 * math.log(1.0 - 1.0 / (mach * mach)) + math.log(mach / xmin_c))
    x_cone = math.sqrt(mach * mach - 1.0)
    val = math.log(x_cone / xmin_c) if xmin_c < x_cone else 0.0
    xa, xb = max(xmin_c, mach - 1.0), max(xmin_c, x_cone)
    if xb > xa:
        val += -0.5 * math.log(xb / xa) + 0.25 * (1.0 - mach * mach) * (1.0 / xb - 1.0 / xa) - 0.25 * (xb - xa)
    xc, xd = max(xmin_c, x_cone), max(xmin_c, mach + 1.0)
    if xd > xc:
        val += 0.5 * math.log(xd / xc) + 0.25 * (1.0 - mach * mach) * (1.0 / xd - 1.0 / xc) - 0.25 * (xd - xc)
    return max(0.0, val)


def drag_deceleration(host: RadialHostProfile, m_bh: float, r: float, speed: float, rho: float, cs: float) -> float:
    """Return |a_df + a_acc| [m s^-2] at radius r and relative speed."""
    if rho <= 0.0 or speed <= 1.0e-12:
        return 0.0
    v_eff2 = cs * cs + speed * speed
    r_min = max(2.0 * G * m_bh / (C_LIGHT * C_LIGHT), 2.0 * G * m_bh / v_eff2)
    r_max = max(10.0 * r_min, min(host.radius, max(0.35 * host.radius, r)))
    i_ost = ostriker_coulomb_integral(speed / cs, r_min / r_max)
    a_df = 4.0 * math.pi * (G ** 2) * m_bh * rho * i_ost / (speed * speed)
    mdot_bhl = 4.0 * math.pi * (G ** 2) * (m_bh ** 2) * rho / (v_eff2 ** 1.5)
    mdot_edd = (4.0 * math.pi * G * m_bh * C_LIGHT / host.kappa_es) / (0.08 * C_LIGHT * C_LIGHT)
    return a_df + (min(mdot_bhl, mdot_edd) / m_bh) * speed


def subsonic_core_settling_times(host: RadialHostProfile, m_bh: float = M_CERES) -> dict:
    """Return velocity damping time t_v, harmonic amplitude e-folding time 2*t_v, and 100x damping time."""
    _, rho_c, cs_c, _ = host.sample(0.0)
    t_vel_s = 3.0 * (cs_c ** 3) / (4.0 * math.pi * (G ** 2) * m_bh * rho_c)
    t_amp_efold_yr = (2.0 * t_vel_s) / YR_SEC
    return {
        "host": host.key,
        "rho_c_kg_m3": rho_c,
        "cs_c_m_s": cs_c,
        "t_vel_efold_yr": t_vel_s / YR_SEC,
        "t_amp_efold_yr": t_amp_efold_yr,
        "t_amp_100x_yr": math.log(100.0) * t_amp_efold_yr,
    }


if __name__ == "__main__":
    jup = build_jupiter_n1_benchmark()
    info = subsonic_core_settling_times(jup, M_CERES)
    for k, v in info.items():
        print(f"{k}: {v}")
