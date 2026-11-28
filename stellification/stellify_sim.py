#!/usr/bin/env python3
"""
stellify_sim.py — Physics, Orbital Inspiral, and Coupled Evolution of Stellification Engines

Models Find #25 ("Stellification by Dropped Black Hole"):
  1. Hydrostatic interior structure profiles rho(r), P(r), c_s(r), T(r), kappa(r), M_enc(r), Phi(r)
     for:
       - Jupiter (n = 1 polytrope: dilute/homogeneous H-He interior)
       - Jupiter (two-layer model: 15 M_earth dense rock/ice core + compressible H-He envelope)
       - A 30 M_J brown dwarf (n = 3/2 Fermi-degenerate H-He polytrope)
       - A 0.6 M_sun C/O white dwarf (exact special-relativistic Chandrasekhar degenerate EOS)
  2. Exact Mach-dependent gaseous dynamical friction (Ostriker 1999, Eqs. 12-15 and exact
     finite-cutoff integral of Eq. 13 across the transonic layer M = 1) plus Bondi-Hoyle-Lyttleton
     accretion momentum drag:
       - Single-pass hyperbolic capture velocity barrier v_{inf,max}(b)
       - Multi-pass bound grazing perijove capture timescale
       - 2D Cartesian trajectory integration (cross-validating Gauss-Chebyshev secular (E, J)
         integration) from surface drop (r_0 = 0.9 R) to sub-meter central settling (r_apo <= 0.1 m)
  3. Post-settling coupled black-hole + host gravothermal evolution across all feedback regimes
     identified in Bellinger et al. (2023):
       - Eddington-throttled radiative equilibrium (canonical Schwarzschild, higher-opacity core,
         and spun-up Kerr radiative efficiencies), including Galilean-moon irradiance timelines
         at Io, Europa, Ganymede, and Callisto
       - Hydrostatic convective-maximum luminosity (Bellinger Scheme 2, Eq. 4)
       - Photon-trapped hydrodynamic Bondi runaway (Begelman 1978; Bellinger Eq. 7)
       - Flammang gas-pressure-suppressed silent consumption (Flammang 1982; Bellinger Eq. 8)
       - Degenerate C/O white-dwarf accretion catastrophe and carbon runaway ignition analysis

Pure Python 3 standard library; zero external dependencies.
"""

from __future__ import annotations

import bisect
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Tuple

# ---------------------------------------------------------------------------
# Fundamental physical and astronomical constants (SI)
# ---------------------------------------------------------------------------
G = 6.67430e-11            # m^3 kg^-1 s^-2
C_LIGHT = 2.99792458e8     # m s^-1
H_PLANCK = 6.62607015e-34  # J s
HBAR = H_PLANCK / (2.0 * math.pi)
K_BOLTZ = 1.380649e-23     # J K^-1
SIGMA_SB = 5.670374419e-8  # W m^-2 K^-4
A_RAD = 4.0 * SIGMA_SB / C_LIGHT
M_E = 9.1093837015e-31     # kg
M_U = 1.66053906660e-27    # kg
R_GAS = 8.314462618        # J mol^-1 K^-1 (per kg with mu in kg/mol -> R_SPEC = K_BOLTZ / m_u)
K_OVER_MU_UNIT = K_BOLTZ / M_U  # J kg^-1 K^-1 for mu = 1

YR_SEC = 365.25 * 86400.0
DAY_SEC = 86400.0

M_SUN = 1.98847e30         # kg
R_SUN = 6.957e8            # m
L_SUN = 3.828e26           # W
M_EARTH = 5.97217e24       # kg
M_JUP = 1.89813e27         # kg
R_JUP = 6.9911e7           # m (volumetric mean radius)
L_JUP_INT = 3.35e17        # W (intrinsic internal heat flux of Jupiter)
OMEGA_JUP = 2.0 * math.pi / (9.925 * 3600.0)  # rad s^-1

M_CERES = 9.38e20          # kg (canonical pre-development Ceres mass)
S_EARTH = 1361.0           # W m^-2 (1 AU solar constant)
A_JUP_AU = 5.2044          # AU
F_SUN_AT_JUP = S_EARTH / (A_JUP_AU ** 2)  # ~50.25 W m^-2

# Galilean satellite orbital semi-major axes [m] and icy/melted Bond albedos
GALILEAN_MOONS = [
    ("Io",       4.2170e8, 0.63, 0.25),
    ("Europa",   6.7090e8, 0.67, 0.30),
    ("Ganymede", 1.0704e9, 0.43, 0.28),
    ("Callisto", 1.8827e9, 0.22, 0.20),
]


# ---------------------------------------------------------------------------
# Hydrostatic Host Interior Models
# ---------------------------------------------------------------------------
@dataclass
class HostModel:
    key: str
    label: str
    mass: float               # kg
    radius: float             # m
    omega_rot: float          # rad s^-1
    gamma1_core: float        # central adiabatic index Gamma_1
    kappa_bondi_es: float     # ionized electron-scattering opacity near Bondi zone [m^2 kg^-1]
    kappa_bondi_ross: float   # Rosseland (incl. bound-free/free-free metals) near Bondi zone [m^2 kg^-1]
    r_grid: List[float]       # m, strictly increasing from 0 to radius
    m_enc: List[float]        # kg
    rho: List[float]          # kg m^-3
    pressure: List[float]     # Pa
    cs: List[float]           # m s^-1
    temp: List[float]         # K
    kappa_amb: List[float]    # ambient effective opacity [m^2 kg^-1]
    phi: List[float]          # gravitational potential [J kg^-1], with phi(R) = -G M / R

    def sample(self, r: float) -> Tuple[float, float, float, float, float, float]:
        """Return (M_enc, rho, P, c_s, T, Phi) at radius r >= 0 with smooth core/vacuum handling."""
        if r <= 0.0:
            return (0.0, self.rho[0], self.pressure[0], self.cs[0], self.temp[0], self.phi[0])
        if r >= self.radius:
            m_tot = self.mass
            phi_ext = -G * m_tot / r
            return (m_tot, 0.0, 0.0, self.cs[-1], self.temp[-1], phi_ext)

        # Near-origin analytical Taylor series for smooth sub-meter central oscillations:
        # M_enc(r) = (4/3) pi rho_c r^3, Phi(r) = Phi_c + (2/3) pi G rho_c r^2
        r1 = self.r_grid[1]
        if r <= r1:
            rho_c = self.rho[0]
            m_r = (4.0 / 3.0) * math.pi * rho_c * (r ** 3)
            phi_r = self.phi[0] + (2.0 / 3.0) * math.pi * G * rho_c * (r * r)
            u = (r / r1) ** 2
            rho_r = rho_c + u * (self.rho[1] - rho_c)
            p_r = self.pressure[0] + u * (self.pressure[1] - self.pressure[0])
            cs_r = self.cs[0] + u * (self.cs[1] - self.cs[0])
            t_r = self.temp[0] + u * (self.temp[1] - self.temp[0])
            return (m_r, rho_r, p_r, cs_r, t_r, phi_r)

        idx = bisect.bisect_right(self.r_grid, r) - 1
        if idx >= len(self.r_grid) - 1:
            idx = len(self.r_grid) - 2
        r_a = self.r_grid[idx]
        r_b = self.r_grid[idx + 1]
        w = (r - r_a) / (r_b - r_a)
        m_r = self.m_enc[idx] + w * (self.m_enc[idx + 1] - self.m_enc[idx])
        rho_r = self.rho[idx] + w * (self.rho[idx + 1] - self.rho[idx])
        p_r = self.pressure[idx] + w * (self.pressure[idx + 1] - self.pressure[idx])
        cs_r = self.cs[idx] + w * (self.cs[idx + 1] - self.cs[idx])
        t_r = self.temp[idx] + w * (self.temp[idx + 1] - self.temp[idx])
        phi_r = self.phi[idx] + w * (self.phi[idx + 1] - self.phi[idx])
        return (m_r, rho_r, p_r, cs_r, t_r, phi_r)


def _compute_potential_from_profile(r_grid: List[float], m_enc: List[float], mass: float, radius: float) -> List[float]:
    """Integrate dPhi/dr = G M_enc(r) / r^2 inward from Phi(R) = -G M / R."""
    n = len(r_grid)
    phi = [0.0] * n
    phi[-1] = -G * mass / radius
    for i in range(n - 2, -1, -1):
        r_a, r_b = r_grid[i], r_grid[i + 1]
        g_b = G * m_enc[i + 1] / (r_b * r_b) if r_b > 0.0 else 0.0
        g_a = G * m_enc[i] / (r_a * r_a) if r_a > 0.0 else 0.0
        phi[i] = phi[i + 1] - 0.5 * (g_a + g_b) * (r_b - r_a)
    return phi


def build_jupiter_n1(n_pts: int = 1200) -> HostModel:
    """
    Exact n = 1 polytrope for Jupiter:
      theta(xi) = sin(xi)/xi, xi_1 = pi, P = K rho^2, Gamma_1 = 2.0.
    """
    mean_rho = 3.0 * M_JUP / (4.0 * math.pi * (R_JUP ** 3))
    rho_c = (math.pi ** 2 / 3.0) * mean_rho
    a_len = R_JUP / math.pi
    k_poly = 2.0 * math.pi * G * (a_len ** 2)

    r_grid: List[float] = []
    m_enc: List[float] = []
    rho: List[float] = []
    pressure: List[float] = []
    cs: List[float] = []
    temp: List[float] = []
    kappa_amb: List[float] = []

    # Adiabatic Jovian temperature profile calibrated to T(1 bar) = 165 K -> T_c ~ 20,000 K
    rho_surf = 0.167  # kg m^-3 at 1 bar
    t_surf = 165.0    # K
    gamma_gr = math.log(20000.0 / t_surf) / math.log(rho_c / rho_surf)

    for i in range(n_pts):
        u = i / (n_pts - 1)
        r = R_JUP * u
        xi = math.pi * u
        if xi < 1.0e-7:
            theta = 1.0 - (xi * xi) / 6.0
            m_r = (4.0 / 3.0) * math.pi * rho_c * (r ** 3)
        elif i == n_pts - 1:
            theta = 0.0
            m_r = M_JUP
        else:
            theta = math.sin(xi) / xi
            m_r = 4.0 * math.pi * rho_c * (a_len ** 3) * (math.sin(xi) - xi * math.cos(xi))

        rho_r = max(0.0, rho_c * theta)
        p_r = k_poly * (rho_r ** 2)
        # Sound speed floored at 1-bar atmospheric c_s ~ 900 m/s near outer boundary
        cs_r = math.sqrt(max((900.0 ** 2), 2.0 * k_poly * rho_r))
        t_r = t_surf * ((max(rho_r, rho_surf) / rho_surf) ** gamma_gr)
        # Effective ambient opacity (molecular/grain + metallic electron conduction harmonic mean)
        kap_rad = 0.01 + 2.0e-4 * math.sqrt(max(rho_r, 0.1))
        kap_cond = 1.0e5 / max(rho_r, 1.0) if rho_r > 800.0 else 1.0e9
        kap_eff = 1.0 / (1.0 / kap_rad + 1.0 / kap_cond)

        r_grid.append(r)
        m_enc.append(m_r)
        rho.append(rho_r)
        pressure.append(p_r)
        cs.append(cs_r)
        temp.append(t_r)
        kappa_amb.append(kap_eff)

    phi = _compute_potential_from_profile(r_grid, m_enc, M_JUP, R_JUP)
    # Solar/Jovian X = 0.738 -> kappa_es = 0.02 * (1 + X) = 0.0348 m^2 kg^-1
    return HostModel(
        key="jupiter_n1",
        label="Jupiter (n=1 Polytrope, Dilute H/He Core)",
        mass=M_JUP,
        radius=R_JUP,
        omega_rot=OMEGA_JUP,
        gamma1_core=2.0,
        kappa_bondi_es=0.0348,
        kappa_bondi_ross=0.15,
        r_grid=r_grid,
        m_enc=m_enc,
        rho=rho,
        pressure=pressure,
        cs=cs,
        temp=temp,
        kappa_amb=kappa_amb,
        phi=phi,
    )


def build_jupiter_twolayer() -> HostModel:
    """
    Two-layer hydrostatic Jupiter model:
      - Compact 15 M_earth heavy-element rock/ice/Fe core:
          P_core(rho) = K_core * (rho^gamma_c - rho_c0^gamma_c), gamma_c = 2.4, rho_c0 = 5500 kg m^-3
      - Compressible H/He envelope (P = K_env * rho^2.02)
      Solved via 2D shooting on (P_c, K_env) to match M = M_JUP and R = R_JUP with M_core = 15 M_earth.
    """
    m_core_target = 15.0 * M_EARTH
    rho_c0 = 4200.0
    gamma_c = 1.85
    k_core = 6.80e4  # physical silicate/ice/Fe compressibility: P ~ 55 Mbar -> rho_c ~ 20,000 kg m^-3, c_s ~ 23.8 km s^-1
    gamma_env = 2.00

    def core_rho_and_cs(p: float) -> Tuple[float, float]:
        val = (max(p, 0.0) / k_core) + (rho_c0 ** gamma_c)
        rho_val = val ** (1.0 / gamma_c)
        dp_drho = k_core * gamma_c * (rho_val ** (gamma_c - 1.0))
        return rho_val, math.sqrt(dp_drho)

    def integrate_trial(p_c: float, k_env: float, record: bool = False):
        dr = R_JUP / 2000.0
        r = 0.0
        p = p_c
        rho_0, cs_0 = core_rho_and_cs(p_c)
        m = 0.0
        in_core = True

        pts = [(0.0, 0.0, rho_0, p_c, cs_0, True)] if record else []
        while p > 1.0e5 and r < 2.0 * R_JUP:
            if in_core and m >= m_core_target:
                in_core = False

            def deriv(r_loc: float, m_loc: float, p_loc: float, core_flag: bool) -> Tuple[float, float]:
                if p_loc <= 0.0:
                    return 0.0, 0.0
                if core_flag:
                    rho_loc, _ = core_rho_and_cs(p_loc)
                else:
                    rho_loc = (p_loc / k_env) ** (1.0 / gamma_env)
                if r_loc < 1.0e-6:
                    return 0.0, 0.0
                dm = 4.0 * math.pi * (r_loc ** 2) * rho_loc
                dp = -G * m_loc * rho_loc / (r_loc ** 2)
                return dm, dp

            if r == 0.0:
                r_next = dr
                m_next = (4.0 / 3.0) * math.pi * rho_0 * (r_next ** 3)
                p_next = p_c - (2.0 / 3.0) * math.pi * G * (rho_0 ** 2) * (r_next ** 2)
            else:
                dm1, dp1 = deriv(r, m, p, in_core)
                p_mid1 = max(0.0, p + 0.5 * dr * dp1)
                dm2, dp2 = deriv(r + 0.5 * dr, m + 0.5 * dr * dm1, p_mid1, in_core)
                p_mid2 = max(0.0, p + 0.5 * dr * dp2)
                dm3, dp3 = deriv(r + 0.5 * dr, m + 0.5 * dr * dm2, p_mid2, in_core)
                p_end = max(0.0, p + dr * dp3)
                dm4, dp4 = deriv(r + dr, m + dr * dm3, p_end, in_core)
                m_next = m + (dr / 6.0) * (dm1 + 2.0 * dm2 + 2.0 * dm3 + dm4)
                p_next = p + (dr / 6.0) * (dp1 + 2.0 * dp2 + 2.0 * dp3 + dp4)
                r_next = r + dr

            if p_next <= 1.0e5:
                # Linearly interpolate exact 1-bar surface
                frac = (p - 1.0e5) / max(p - p_next, 1.0)
                r = r + frac * dr
                m = m + frac * (m_next - m)
                p = 1.0e5
                if record:
                    rho_s = (p / k_env) ** (1.0 / gamma_env)
                    cs_s = max(900.0, math.sqrt(gamma_env * p / max(rho_s, 1.0e-6)))
                    pts.append((r, m, rho_s, p, cs_s, False))
                break

            r, m, p = r_next, m_next, p_next
            if record:
                if in_core and m < m_core_target:
                    rho_i, cs_i = core_rho_and_cs(p)
                else:
                    rho_i = (p / k_env) ** (1.0 / gamma_env)
                    cs_i = max(900.0, math.sqrt(gamma_env * p / max(rho_i, 1.0e-6)))
                pts.append((r, m, rho_i, p, cs_i, in_core and m < m_core_target))

        return r, m, pts

    # 2D damped Newton-Raphson shooting for (log P_c, log K_env) -> (R_JUP, M_JUP)
    lp = math.log(6.5e12)
    lk = math.log(1.85e5)
    for _ in range(35):
        r0, m0, _ = integrate_trial(math.exp(lp), math.exp(lk), False)
        f1 = (r0 - R_JUP) / R_JUP
        f2 = (m0 - M_JUP) / M_JUP
        if abs(f1) < 1.0e-5 and abs(f2) < 1.0e-5:
            break
        eps = 1.0e-3
        r_p, m_p, _ = integrate_trial(math.exp(lp + eps), math.exp(lk), False)
        r_k, m_k, _ = integrate_trial(math.exp(lp), math.exp(lk + eps), False)
        j11 = ((r_p - r0) / R_JUP) / eps
        j21 = ((m_p - m0) / M_JUP) / eps
        j12 = ((r_k - r0) / R_JUP) / eps
        j22 = ((m_k - m0) / M_JUP) / eps
        det = j11 * j22 - j12 * j21
        dlp = -(j22 * f1 - j12 * f2) / det
        dlk = -(-j21 * f1 + j11 * f2) / det
        step = min(1.0, 0.5 / max(abs(dlp), abs(dlk), 1.0e-6))
        lp += step * dlp
        lk += step * dlk

    r_fin, m_fin, pts = integrate_trial(math.exp(lp), math.exp(lk), True)
    # Normalize slight <1e-5 residual to exact R_JUP, M_JUP
    r_scale = R_JUP / r_fin
    m_scale = M_JUP / m_fin

    r_grid, m_enc, rho, pressure, cs, temp, kappa_amb = [], [], [], [], [], [], []
    for r_i, m_i, rho_i, p_i, cs_i, is_core in pts:
        r_grid.append(r_i * r_scale)
        m_enc.append(m_i * m_scale)
        rho.append(rho_i)
        pressure.append(p_i)
        cs.append(cs_i)
        if is_core:
            t_i = 22000.0 + 4000.0 * (p_i / pts[0][3])
            kap_i = 0.35
        else:
            t_i = 165.0 * ((max(rho_i, 0.167) / 0.167) ** 0.50)
            kap_i = 0.02 + 2.0e-4 * math.sqrt(max(rho_i, 0.1))
        temp.append(t_i)
        kappa_amb.append(kap_i)

    # Set outer surface density to 0 cleanly for interpolator consistency
    rho[-1] = 0.0
    pressure[-1] = 0.0
    r_grid[-1] = R_JUP
    m_enc[-1] = M_JUP
    phi = _compute_potential_from_profile(r_grid, m_enc, M_JUP, R_JUP)

    return HostModel(
        key="jupiter_2layer",
        label="Jupiter (Two-Layer: 15 M_earth Rock/Ice Core + H/He Envelope)",
        mass=M_JUP,
        radius=R_JUP,
        omega_rot=OMEGA_JUP,
        gamma1_core=gamma_c,
        kappa_bondi_es=0.022,   # heavy-element core Z/A ~ 0.5 -> kappa_es ~ 0.022 m^2 kg^-1
        kappa_bondi_ross=0.60,  # high-Z silicate/ice/Fe bound-free/free-free Rosseland opacity
        r_grid=r_grid,
        m_enc=m_enc,
        rho=rho,
        pressure=pressure,
        cs=cs,
        temp=temp,
        kappa_amb=kappa_amb,
        phi=phi,
    )


def build_polytrope_host(
    key: str,
    label: str,
    mass: float,
    radius: float,
    n_index: float,
    omega_rot: float,
    t_core: float,
    t_surf: float,
    kappa_es: float,
    kappa_ross: float,
    n_pts: int = 1200,
) -> HostModel:
    """Integrate the Lane-Emden equation for arbitrary polytropic index n and scale to (mass, radius)."""
    gamma1 = 1.0 + 1.0 / n_index
    # Integrate d theta / d xi = -v, dv / d xi = theta^n - 2 v / xi via RK4
    dxi = 1.0e-3
    xi = 0.0
    theta = 1.0
    v = 0.0
    xis = [0.0]
    thetas = [1.0]
    masses_dimless = [0.0]  # xi^2 * v

    while theta > 0.0 and xi < 20.0:
        def rhs(x_loc: float, th_loc: float, v_loc: float) -> Tuple[float, float]:
            th_pos = max(0.0, th_loc)
            dth = -v_loc
            if x_loc < 1.0e-8:
                dv = (th_pos ** n_index) / 3.0
            else:
                dv = (th_pos ** n_index) - 2.0 * v_loc / x_loc
            return dth, dv

        k1_t, k1_v = rhs(xi, theta, v)
        k2_t, k2_v = rhs(xi + 0.5 * dxi, theta + 0.5 * dxi * k1_t, v + 0.5 * dxi * k1_v)
        k3_t, k3_v = rhs(xi + 0.5 * dxi, theta + 0.5 * dxi * k2_t, v + 0.5 * dxi * k2_v)
        k4_t, k4_v = rhs(xi + dxi, theta + dxi * k3_t, v + dxi * k3_v)

        theta_next = theta + (dxi / 6.0) * (k1_t + 2.0 * k2_t + 2.0 * k3_t + k4_t)
        v_next = v + (dxi / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)
        xi_next = xi + dxi

        if theta_next <= 0.0:
            frac = theta / (theta - theta_next)
            xi_1 = xi + frac * dxi
            v_1 = v + frac * (v_next - v)
            xis.append(xi_1)
            thetas.append(0.0)
            masses_dimless.append((xi_1 ** 2) * v_1)
            break

        xi, theta, v = xi_next, theta_next, v_next
        xis.append(xi)
        thetas.append(theta)
        masses_dimless.append((xi ** 2) * v)

    xi_1 = xis[-1]
    m_dim_1 = masses_dimless[-1]
    a_len = radius / xi_1
    mean_rho = 3.0 * mass / (4.0 * math.pi * (radius ** 3))
    rho_c = mean_rho * (xi_1 ** 3) / (3.0 * m_dim_1)
    k_poly = (4.0 * math.pi * G * (a_len ** 2)) / ((n_index + 1.0) * (rho_c ** (1.0 / n_index - 1.0)))

    # Subsample onto n_pts uniform points
    r_grid, m_enc, rho, pressure, cs, temp, kappa_amb = [], [], [], [], [], [], []
    for i in range(n_pts):
        u = i / (n_pts - 1)
        xi_q = u * xi_1
        idx = min(bisect.bisect_right(xis, xi_q) - 1, len(xis) - 2)
        idx = max(0, idx)
        w = (xi_q - xis[idx]) / max(xis[idx + 1] - xis[idx], 1.0e-15)
        th_q = max(0.0, thetas[idx] + w * (thetas[idx + 1] - thetas[idx]))
        md_q = masses_dimless[idx] + w * (masses_dimless[idx + 1] - masses_dimless[idx])

        r_q = u * radius
        m_q = mass * (md_q / m_dim_1)
        rho_q = rho_c * (th_q ** n_index) if th_q > 0.0 else 0.0
        p_q = k_poly * (rho_q ** gamma1) if rho_q > 0.0 else 0.0
        cs_q = max(1500.0, math.sqrt(gamma1 * p_q / rho_q)) if rho_q > 0.0 else 1500.0
        t_q = t_surf + (t_core - t_surf) * th_q
        kap_q = kappa_ross * (0.2 + 0.8 * (1.0 - th_q))

        r_grid.append(r_q)
        m_enc.append(m_q)
        rho.append(rho_q)
        pressure.append(p_q)
        cs.append(cs_q)
        temp.append(t_q)
        kappa_amb.append(kap_q)

    r_grid[-1] = radius
    m_enc[-1] = mass
    rho[-1] = 0.0
    pressure[-1] = 0.0
    phi = _compute_potential_from_profile(r_grid, m_enc, mass, radius)

    return HostModel(
        key=key,
        label=label,
        mass=mass,
        radius=radius,
        omega_rot=omega_rot,
        gamma1_core=gamma1,
        kappa_bondi_es=kappa_es,
        kappa_bondi_ross=kappa_ross,
        r_grid=r_grid,
        m_enc=m_enc,
        rho=rho,
        pressure=pressure,
        cs=cs,
        temp=temp,
        kappa_amb=kappa_amb,
        phi=phi,
    )


def build_whitedwarf_chandrasekhar(mass_target: float = 0.60 * M_SUN) -> HostModel:
    """
    Exact special-relativistic Chandrasekhar zero-temperature degenerate electron EOS
    for a C/O white dwarf (mu_e = 2.0):
      rho(x) = B * mu_e * x^3
      P(x)   = A * [x (2x^2 - 3) sqrt(1 + x^2) + 3 asinh(x)]
      dP/dx  = 8 A x^4 / sqrt(1 + x^2)
      dx/dr  = -(G M(r) rho(x) / r^2) / (dP/dx) = -(3 B mu_e / (8 A)) * (G M(r) / r^2) * sqrt(1 + x^2) / x
    Shoots central relativistic Fermi parameter x_c = p_{F,c}/(m_e c) to hit M = mass_target.
    """
    mu_e = 2.0
    a_ch = math.pi * (M_E ** 4) * (C_LIGHT ** 5) / (3.0 * (H_PLANCK ** 3))
    b_ch = 8.0 * math.pi * (M_E ** 3) * (C_LIGHT ** 3) * M_U / (3.0 * (H_PLANCK ** 3))

    def eos_from_x(x: float) -> Tuple[float, float, float, float]:
        if x <= 0.0:
            return 0.0, 0.0, 5.0e4, 5.0 / 3.0
        rho_x = b_ch * mu_e * (x ** 3)
        sq = math.sqrt(1.0 + x * x)
        if x < 1.0e-3:
            p_x = a_ch * (8.0 / 5.0) * (x ** 5) * (1.0 - (5.0 / 14.0) * x * x)
        else:
            p_x = a_ch * (x * (2.0 * x * x - 3.0) * sq + 3.0 * math.asinh(x))
        dp_drho = (8.0 * a_ch / (3.0 * b_ch * mu_e)) * (x * x) / sq
        cs_x = math.sqrt(max(dp_drho, 2.5e9))
        gamma1_x = (rho_x / max(p_x, 1.0e-30)) * dp_drho if p_x > 0.0 else 5.0 / 3.0
        return rho_x, p_x, cs_x, gamma1_x

    coeff = b_ch * mu_e / (8.0 * a_ch)

    def integrate_wd(x_c: float, record: bool = False):
        dr = 4000.0  # 4 km radial step (~2200 steps across ~8700 km WD)
        r = 0.0
        x = x_c
        rho_c, p_c, cs_c, g1_c = eos_from_x(x_c)
        m = 0.0
        pts = [(0.0, 0.0, rho_c, p_c, cs_c)] if record else []

        while x > 0.0 and r < 5.0e7:
            def rhs(r_loc: float, m_loc: float, x_loc: float) -> Tuple[float, float]:
                if x_loc <= 0.0 or r_loc < 1.0e-6:
                    return 0.0, 0.0
                rho_loc = b_ch * mu_e * (x_loc ** 3)
                dm = 4.0 * math.pi * (r_loc ** 2) * rho_loc
                dx = -coeff * (G * m_loc / (r_loc ** 2)) * math.sqrt(1.0 + x_loc * x_loc) / x_loc
                return dm, dx

            if r == 0.0:
                r_next = dr
                m_next = (4.0 / 3.0) * math.pi * rho_c * (r_next ** 3)
                x_next = x_c - 0.5 * coeff * (4.0 / 3.0) * math.pi * G * rho_c * (math.sqrt(1.0 + x_c * x_c) / x_c) * (r_next ** 2)
            else:
                # Near surface where x is small, shrink step cleanly
                h = dr if x > 0.08 else max(200.0, dr * (x / 0.08))
                dm1, dx1 = rhs(r, m, x)
                x2 = max(1.0e-6, x + 0.5 * h * dx1)
                dm2, dx2 = rhs(r + 0.5 * h, m + 0.5 * h * dm1, x2)
                x3 = max(1.0e-6, x + 0.5 * h * dx2)
                dm3, dx3 = rhs(r + 0.5 * h, m + 0.5 * h * dm2, x3)
                x4 = max(1.0e-6, x + h * dx3)
                dm4, dx4 = rhs(r + h, m + h * dm3, x4)
                m_next = m + (h / 6.0) * (dm1 + 2.0 * dm2 + 2.0 * dm3 + dm4)
                x_next = x + (h / 6.0) * (dx1 + 2.0 * dx2 + 2.0 * dx3 + dx4)
                r_next = r + h

            if x_next <= 1.0e-4:
                frac = x / max(x - x_next, 1.0e-9)
                r = r + frac * (r_next - r)
                m = m + frac * (m_next - m)
                if record:
                    pts.append((r, m, 0.0, 0.0, 5.0e4))
                break

            r, m, x = r_next, m_next, x_next
            if record:
                rho_i, p_i, cs_i, _ = eos_from_x(x)
                pts.append((r, m, rho_i, p_i, cs_i))

        return r, m, g1_c, pts

    # Bisection on x_c in [0.1, 3.0] for M(x_c) = mass_target
    lo, hi = 0.2, 2.5
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        _, m_mid, _, _ = integrate_wd(mid, False)
        if m_mid < mass_target:
            lo = mid
        else:
            hi = mid
    x_c_sol = 0.5 * (lo + hi)
    r_wd, m_wd, g1_c, pts = integrate_wd(x_c_sol, True)

    # Subsample cleanly to ~1200 points
    stride = max(1, len(pts) // 1200)
    sampled = pts[::stride]
    if sampled[-1][0] != pts[-1][0]:
        sampled.append(pts[-1])

    r_grid, m_enc, rho, pressure, cs, temp, kappa_amb = [], [], [], [], [], [], []
    # Isothermal degenerate C/O core at T_core = 1.0e7 K, T_eff = 1.0e4 K thin non-degenerate blanket
    for r_i, m_i, rho_i, p_i, cs_i in sampled:
        r_grid.append(r_i)
        m_enc.append(m_i * (mass_target / m_wd))
        rho.append(rho_i)
        pressure.append(p_i)
        cs.append(cs_i)
        t_i = 1.0e4 + (1.0e7 - 1.0e4) * ((rho_i / pts[0][2]) ** 0.15 if rho_i > 0.0 else 0.0)
        temp.append(t_i)
        # Degenerate electron conduction makes ambient core opacity ~10^-5 m^2/kg
        kap_cond = 2.0e4 / max(rho_i, 1.0)
        kappa_amb.append(min(0.02, kap_cond))

    r_grid[-1] = r_wd
    m_enc[-1] = mass_target
    phi = _compute_potential_from_profile(r_grid, m_enc, mass_target, r_wd)
    omega_wd = 2.0 * math.pi / (24.0 * 3600.0)  # typical 1-day white dwarf spin period

    return HostModel(
        key="whitedwarf_06msun",
        label="0.6 M_sun C/O White Dwarf (Relativistic Degenerate EOS)",
        mass=mass_target,
        radius=r_wd,
        omega_rot=omega_wd,
        gamma1_core=g1_c,
        kappa_bondi_es=0.020,   # fully ionized C/O (mu_e = 2) Thomson scattering [m^2 kg^-1]
        kappa_bondi_ross=0.025,
        r_grid=r_grid,
        m_enc=m_enc,
        rho=rho,
        pressure=pressure,
        cs=cs,
        temp=temp,
        kappa_amb=kappa_amb,
        phi=phi,
    )


# ---------------------------------------------------------------------------
# Ostriker (1999) Exact Gaseous Dynamical Friction + BHL Momentum Drag
# ---------------------------------------------------------------------------
def ostriker_coulomb_integral(mach: float, xmin: float) -> float:
    """
    Exact evaluation of Ostriker (1999, Eq. 13) dimensionless wake integral I(M, xmin),
    where xmin = r_min / r_max in (0, 1).
      - Recovers Eq. (14): I_sub = 0.5 * ln((1+M)/(1-M)) - M identically for M <= 1 - xmin
        (using M^3/3 + M^5/5 + M^7/7 for M < 1e-3 to eliminate cancellation).
      - Recovers Eq. (15): I_sup = 0.5 * ln(1 - 1/M^2) + ln(M / xmin) identically for M >= 1 + xmin.
      - Remains C^1 continuous and exact across the transonic resonance |M - 1| < xmin.
    """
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
        val = (
            0.5 * math.log(x2 / x1)
            + 0.25 * (1.0 - mach * mach) * (1.0 / x2 - 1.0 / x1)
            - 0.25 * (x2 - x1)
        )
        return max(0.0, val)

    # Supersonic case (mach > 1)
    if xmin_c <= mach - 1.0:
        return max(0.0, 0.5 * math.log(1.0 - 1.0 / (mach * mach)) + math.log(mach / xmin_c))

    x_cone = math.sqrt(mach * mach - 1.0)
    val = 0.0
    # 1. Cone integral S_H = 2 on [xmin, max(xmin, x_cone)]
    if xmin_c < x_cone:
        val += math.log(x_cone / xmin_c)
    # 2. Subtract inner spherical cap overlap on [max(xmin, M - 1), max(xmin, x_cone)]
    xa = max(xmin_c, mach - 1.0)
    xb = max(xmin_c, x_cone)
    if xb > xa:
        val += (
            -0.5 * math.log(xb / xa)
            + 0.25 * (1.0 - mach * mach) * (1.0 / xb - 1.0 / xa)
            - 0.25 * (xb - xa)
        )
    # 3. Outer spherical cap S_H = 1 on [max(xmin, x_cone), max(xmin, M + 1)]
    xc = max(xmin_c, x_cone)
    xd = max(xmin_c, mach + 1.0)
    if xd > xc:
        val += (
            0.5 * math.log(xd / xc)
            + 0.25 * (1.0 - mach * mach) * (1.0 / xd - 1.0 / xc)
            - 0.25 * (xd - xc)
        )
    return max(0.0, val)


def drag_deceleration_magnitude(
    host: HostModel,
    m_bh: float,
    r: float,
    speed: float,
    rho: float,
    cs: float,
) -> float:
    """
    Total drag deceleration magnitude |a_df + a_acc| [m s^-2] opposing velocity V:
      a_df  = 4 pi G^2 M_BH rho I(M, r_min/r_max) / V^2
      a_acc = (Mdot_acc / M_BH) * V, with Eddington-throttled BHL accretion rate
    with r_min = 2 G M_BH / (c_s^2 + V^2) (Hoyle-Lyttleton-Bondi softening scale)
    and r_max = max(0.25 * host.radius, r) (host pressure/curvature wake cutoff).
    """
    if rho <= 0.0 or speed <= 1.0e-12:
        return 0.0
    mach = speed / cs
    v_eff2 = cs * cs + speed * speed
    r_min = max(2.0 * G * m_bh / (C_LIGHT * C_LIGHT), 2.0 * G * m_bh / v_eff2)
    r_max = max(10.0 * r_min, min(host.radius, max(0.35 * host.radius, r)))
    xmin = r_min / r_max

    i_ost = ostriker_coulomb_integral(mach, xmin)
    a_df = 4.0 * math.pi * (G ** 2) * m_bh * rho * i_ost / (speed * speed)

    # Accretion momentum drag Mdot * V / M_BH (capped at ionized Eddington rate, eps = 0.08)
    mdot_bhl = 4.0 * math.pi * (G ** 2) * (m_bh ** 2) * rho / (v_eff2 ** 1.5)
    l_edd = 4.0 * math.pi * G * m_bh * C_LIGHT / host.kappa_bondi_es
    mdot_edd = l_edd / (0.08 * C_LIGHT * C_LIGHT)
    mdot_eff = min(mdot_bhl, mdot_edd)
    a_acc = (mdot_eff / m_bh) * speed
    return a_df + a_acc


# ---------------------------------------------------------------------------
# 2D Cartesian Trajectory Integrator (Hyperbolic Capture + Direct Rosette)
# ---------------------------------------------------------------------------
def integrate_2d_trajectory(
    host: HostModel,
    m_bh: float,
    x0: float,
    y0: float,
    vx0: float,
    vy0: float,
    t_max: float,
    stop_escape_r: float = 0.0,
    record_every: int = 0,
) -> Tuple[float, float, float, float, float, float, List[Tuple[float, float, float, float, float, float]]]:
    """
    Adaptive RK4 2D Cartesian integrator in host equatorial plane.
    Returns (t_end, x, y, vx, vy, work_dissipated_J_kg, history_samples)
    where each sample is (t, x, y, r, V, Mach).
    """
    x, y, vx, vy = x0, y0, vx0, vy0
    t = 0.0
    work_diss = 0.0
    samples: List[Tuple[float, float, float, float, float, float]] = []
    step_idx = 0

    def accel(px: float, py: float, pvx: float, pvy: float) -> Tuple[float, float, float]:
        r = math.hypot(px, py)
        m_r, rho_r, _, cs_r, _, _ = host.sample(r)
        if r > 1.0e-9:
            g_over_r = -G * m_r / (r ** 3)
            ax = g_over_r * px
            ay = g_over_r * py
        else:
            ax, ay = 0.0, 0.0
        spd = math.hypot(pvx, pvy)
        p_diss = 0.0
        if rho_r > 0.0 and spd > 1.0e-12:
            a_d = drag_deceleration_magnitude(host, m_bh, r, spd, rho_r, cs_r)
            ax -= a_d * (pvx / spd)
            ay -= a_d * (pvy / spd)
            p_diss = a_d * spd
        return ax, ay, p_diss

    while t < t_max:
        r = math.hypot(x, y)
        spd = math.hypot(vx, vy)
        m_r, rho_r, _, cs_r, _, _ = host.sample(r)
        if record_every > 0 and (step_idx % record_every == 0):
            samples.append((t, x, y, r, spd, spd / cs_r if rho_r > 0.0 else 0.0))

        if stop_escape_r > 0.0 and t > 0.0 and r > stop_escape_r and (x * vx + y * vy) > 0.0:
            break

        # Adaptive dynamical timestep (~350 steps per core oscillation, refined near boundary/center)
        rho_scale = max(rho_r, host.rho[0] * 0.05)
        t_dyn_loc = 1.0 / math.sqrt(max((4.0 / 3.0) * math.pi * G * rho_scale, G * host.mass / max(r, host.radius) ** 3))
        dt = min(t_max - t, 0.012 * t_dyn_loc)
        if r <= 1.05 * host.radius and r >= 0.85 * host.radius:
            dt = min(dt, 0.004 * host.radius / max(spd, cs_r))
        if r < 0.15 * host.radius and spd > 0.0:
            dt = min(dt, 0.008 * max(r, 0.01 * host.radius) / spd)

        ax1, ay1, pd1 = accel(x, y, vx, vy)
        x2, y2 = x + 0.5 * dt * vx, y + 0.5 * dt * vy
        vx2, vy2 = vx + 0.5 * dt * ax1, vy + 0.5 * dt * ay1
        ax2, ay2, pd2 = accel(x2, y2, vx2, vy2)

        x3, y3 = x + 0.5 * dt * vx2, y + 0.5 * dt * vy2
        vx3, vy3 = vx + 0.5 * dt * ax2, vy + 0.5 * dt * ay2
        ax3, ay3, pd3 = accel(x3, y3, vx3, vy3)

        x4, y4 = x + dt * vx3, y + dt * vy3
        vx4, vy4 = vx + dt * ax3, vy + dt * ay3
        ax4, ay4, pd4 = accel(x4, y4, vx4, vy4)

        x += (dt / 6.0) * (vx + 2.0 * vx2 + 2.0 * vx3 + vx4)
        y += (dt / 6.0) * (vy + 2.0 * vy2 + 2.0 * vy3 + vy4)
        vx += (dt / 6.0) * (ax1 + 2.0 * ax2 + 2.0 * ax3 + ax4)
        vy += (dt / 6.0) * (ay1 + 2.0 * ay2 + 2.0 * ay3 + ay4)
        work_diss += (dt / 6.0) * (pd1 + 2.0 * pd2 + 2.0 * pd3 + pd4)
        t += dt
        step_idx += 1

    r_f = math.hypot(x, y)
    spd_f = math.hypot(vx, vy)
    _, rho_f, _, cs_f, _, _ = host.sample(r_f)
    if record_every > 0:
        samples.append((t, x, y, r_f, spd_f, spd_f / cs_f if rho_f > 0.0 else 0.0))
    return t, x, y, vx, vy, work_diss, samples


def compute_single_pass_capture_barrier(host: HostModel, m_bh: float, b_over_r: float) -> Tuple[float, float, float]:
    """
    Compute specific energy dissipated Delta E_pass [J kg^-1], maximum asymptotic capture speed
    v_{inf,max} = sqrt(2 |Delta E_pass|) [m s^-1], and minimum periapsis r_peri/R for a parabolic
    (E_init = 0) flyby whose vacuum periapsis is r_p = b_over_r * R_host.
    Integrates dissipated drag work int (a_drag . v) dt directly along the 2D trajectory to avoid
    conservative potential cancellation error across deep relativistic wells.
    """
    r_start = 2.5 * host.radius
    v_start = math.sqrt(2.0 * G * host.mass / r_start)  # E_init = 0 parabolic entry speed
    q_target = b_over_r * host.radius
    j_init = math.sqrt(2.0 * G * host.mass * q_target)
    sin_alpha = min(0.999999, j_init / (r_start * v_start))
    cos_alpha = math.sqrt(1.0 - sin_alpha * sin_alpha)

    x0 = -r_start * cos_alpha
    y0 = r_start * sin_alpha
    vx0 = v_start
    vy0 = 0.0

    t_cross_est = 6.0 * r_start / v_start
    _, _, _, _, _, delta_e, samples = integrate_2d_trajectory(
        host, m_bh, x0, y0, vx0, vy0, t_max=t_cross_est, stop_escape_r=r_start, record_every=1
    )
    v_inf_max = math.sqrt(2.0 * max(0.0, delta_e))
    r_min_obs = min(s[3] for s in samples) if samples else q_target
    return delta_e, v_inf_max, r_min_obs / host.radius


# ---------------------------------------------------------------------------
# Gauss-Chebyshev Secular (E, J) Inspiral Solver (Exact to Sub-Meter Core)
# ---------------------------------------------------------------------------
def _effective_potential(host: HostModel, r: float, j_ang: float) -> float:
    _, _, _, _, _, phi_r = host.sample(r)
    if r <= 0.0:
        return float("inf") if j_ang > 0.0 else phi_r
    return phi_r + 0.5 * (j_ang * j_ang) / (r * r)


def _circular_radius_and_energy(host: HostModel, j_ang: float) -> Tuple[float, float]:
    """Find r_circ where G M_enc(r) * r = J^2, and return (r_circ, E_circ)."""
    if j_ang <= 0.0:
        return 0.0, host.phi[0]

    # Bracket in [0, R_max] where g(r) = G M_enc(r) r - J^2 = 0
    r_hi = max(host.radius, (j_ang * j_ang) / (G * host.mass) * 1.05)
    lo, hi = 0.0, r_hi
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        if mid <= host.r_grid[1]:
            m_mid = (4.0 / 3.0) * math.pi * host.rho[0] * (mid ** 3)
        elif mid >= host.radius:
            m_mid = host.mass
        else:
            m_mid, _, _, _, _, _ = host.sample(mid)
        if G * m_mid * mid < j_ang * j_ang:
            lo = mid
        else:
            hi = mid
    r_c = 0.5 * (lo + hi)
    e_c = _effective_potential(host, r_c, j_ang)
    return r_c, e_c


def _turning_points(host: HostModel, energy: float, j_ang: float) -> Tuple[float, float, float]:
    """Return (r_peri, r_apo, r_circ) for bound orbit (energy, j_ang)."""
    phi_c = host.phi[0]
    if energy <= phi_c + 1.0e-12:
        return 0.0, 0.0, 0.0

    r_circ, e_circ = _circular_radius_and_energy(host, j_ang)
    if energy <= e_circ * (1.0 - 1.0e-11) or (e_circ < 0.0 and energy <= e_circ + 1.0e-11 * abs(e_circ)):
        return r_circ, r_circ, r_circ

    # Apoapsis in [r_circ, r_max]
    if energy < -G * host.mass / host.radius:
        hi = host.radius
    else:
        hi = -G * host.mass / min(energy, -1.0e-6) * 1.02
    lo = r_circ
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        if _effective_potential(host, mid, j_ang) <= energy:
            lo = mid
        else:
            hi = mid
    r_apo = 0.5 * (lo + hi)

    if j_ang <= 0.0:
        return 0.0, r_apo, 0.0

    # Periapsis in [0, r_circ]
    lo_p, hi_p = 0.0, r_circ
    for _ in range(52):
        mid = 0.5 * (lo_p + hi_p)
        if _effective_potential(host, mid, j_ang) > energy:
            lo_p = mid
        else:
            hi_p = mid
    r_peri = 0.5 * (lo_p + hi_p)
    return r_peri, r_apo, r_circ


def secular_rates(
    host: HostModel,
    m_bh: float,
    energy: float,
    j_ang: float,
    n_quad: int = 40,
) -> Tuple[float, float, float, float, float, float]:
    """
    Exact Gauss-Chebyshev orbit-averaged rates (<dE/dt>, <dJ/dt>, r_peri, r_apo, M_min, M_max).
    Using r(theta) = 0.5*(r_p + r_a) - 0.5*(r_a - r_p)*cos(theta) removes 1/|v_r| endpoint
    singularities analytically at both turning points.
    """
    r_p, r_a, r_c = _turning_points(host, energy, j_ang)
    if r_a <= 1.0e-6:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0

    # Near-circular limit (e < 1e-4)
    if (r_a - r_p) <= 1.0e-4 * r_a and r_c > 0.0:
        m_r, rho_r, _, cs_r, _, _ = host.sample(r_c)
        v_c = j_ang / r_c
        mach = v_c / cs_r if rho_r > 0.0 else 0.0
        a_d = drag_deceleration_magnitude(host, m_bh, r_c, v_c, rho_r, cs_r)
        de_dt = -a_d * v_c
        dj_dt = -a_d * r_c
        return de_dt, dj_dt, r_c, r_c, mach, mach

    half_sum = 0.5 * (r_a + r_p)
    half_diff = 0.5 * (r_a - r_p)
    t_acc = 0.0
    de_acc = 0.0
    dj_acc = 0.0
    m_min = 1.0e30
    m_max = 0.0
    dtheta = math.pi / n_quad

    for k in range(n_quad):
        theta = (k + 0.5) * dtheta
        sin_t = math.sin(theta)
        r = half_sum - half_diff * math.cos(theta)
        if r <= 1.0e-12:
            continue
        _, rho_r, _, cs_r, _, phi_r = host.sample(r)
        vr2 = 2.0 * (energy - phi_r) - (j_ang * j_ang) / (r * r)
        # Regularized ratio dr / |v_r| = half_diff * sin(theta) / sqrt(max(vr2, ...))
        if vr2 <= 0.0:
            continue
        dt_w = (half_diff * sin_t / math.sqrt(vr2)) * dtheta
        v_tot = math.sqrt(max(0.0, 2.0 * (energy - phi_r)))
        t_acc += dt_w

        if rho_r > 0.0 and v_tot > 1.0e-12:
            mach = v_tot / cs_r
            if mach < m_min:
                m_min = mach
            if mach > m_max:
                m_max = mach
            a_d = drag_deceleration_magnitude(host, m_bh, r, v_tot, rho_r, cs_r)
            de_acc -= a_d * v_tot * dt_w
            if j_ang > 0.0:
                dj_acc -= a_d * (j_ang / v_tot) * dt_w

    if t_acc <= 0.0:
        return 0.0, 0.0, r_p, r_a, 0.0, 0.0
    if m_min > 1.0e20:
        m_min = 0.0
    return de_acc / t_acc, dj_acc / t_acc, r_p, r_a, m_min, m_max


def integrate_secular_inspiral(
    host: HostModel,
    m_bh: float,
    r_apo_init: float,
    ecc_init: float,
    r_stop: float = 0.10,
    t_max_yr: float = 5.0e4,
) -> List[Dict[str, float]]:
    """
    Integrate secular orbit decay (E(t), J(t)) from initial (r_apo_init, ecc_init) down to
    r_apo <= r_stop [m]. Uses predictor-corrector Heun stepping in binding depth D = E - Phi_c > 0
    while enforcing J <= J_circ(E) strictly.
    """
    r_p0 = r_apo_init * (1.0 - ecc_init) / (1.0 + ecc_init)
    _, _, _, _, _, phi_a = host.sample(r_apo_init)
    if r_p0 <= 1.0e-9:
        energy = phi_a
        j_ang = 0.0
    else:
        _, _, _, _, _, phi_p = host.sample(r_p0)
        denom = (1.0 / (r_p0 * r_p0)) - (1.0 / (r_apo_init * r_apo_init))
        j2 = max(0.0, 2.0 * (phi_a - phi_p) / denom)
        j_ang = math.sqrt(j2)
        energy = phi_a + 0.5 * j2 / (r_apo_init * r_apo_init)

    phi_c = host.phi[0]
    t = 0.0
    t_max = t_max_yr * YR_SEC
    history: List[Dict[str, float]] = []

    def clamp_j_to_circ(e_val: float, j_val: float) -> float:
        if j_val <= 0.0:
            return 0.0
        _, e_c = _circular_radius_and_energy(host, j_val)
        if e_val >= e_c:
            return j_val
        # Binary search J in [0, j_val] where E_circ(J) == e_val
        lo, hi = 0.0, j_val
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            _, em = _circular_radius_and_energy(host, mid)
            if em <= e_val:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    step = 0
    while t < t_max and step < 8000:
        de1, dj1, r_p, r_a, m_min, m_max = secular_rates(host, m_bh, energy, j_ang)
        depth = max(0.0, energy - phi_c)
        l_df = m_bh * abs(de1)

        if step % 4 == 0 or r_a <= r_stop:
            history.append({
                "time_yr": t / YR_SEC,
                "r_apo_m": r_a,
                "r_peri_m": r_p,
                "r_apo_over_R": r_a / host.radius,
                "mach_max": m_max,
                "mach_min": m_min,
                "power_df_W": l_df,
            })

        if r_a <= r_stop or depth <= 1.0e-12 or abs(de1) <= 1.0e-30:
            break

        # Adaptive fractional change in binding depth (~3% per step)
        dt = 0.035 * depth / abs(de1)
        if j_ang > 0.0 and abs(dj1) > 1.0e-30:
            dt = min(dt, 0.05 * j_ang / abs(dj1))
        dt = min(dt, t_max - t)

        e_pred = max(phi_c * (1.0 - 1.0e-15), energy + dt * de1)
        j_pred = clamp_j_to_circ(e_pred, max(0.0, j_ang + dt * dj1))
        de2, dj2, _, _, _, _ = secular_rates(host, m_bh, e_pred, j_pred)

        energy = max(phi_c * (1.0 - 1.0e-15), energy + 0.5 * dt * (de1 + de2))
        j_ang = clamp_j_to_circ(energy, max(0.0, j_ang + 0.5 * dt * (dj1 + dj2)))
        t += dt
        step += 1

    return history


# ---------------------------------------------------------------------------
# Post-Settling Coupled BH + Host Evolution & Galilean Moon Habitability
# ---------------------------------------------------------------------------
def jupiter_quasi_star_radius_and_teff(m_gas: float, m_bh: float, l_surf: float) -> Tuple[float, float]:
    """
    Hydrostatic + convective-entropy radius inflation of an internally heated H/He giant / quasi-star:
      - At L = L_J,0 = 3.35e17 W: R = 1.00 R_J (cold degenerate + metallic H equilibrium).
      - At L ~ 6.8e21 W (Eddington of M_Ceres, T_eff ~ 1110 K): R ~ 1.18 R_J (hot-Jupiter inflation).
      - At L -> 1e-3 to 10 L_sun: Hayashi convective track caps T_eff >= ~2800-3500 K, inflating R
        as a fully convective quasi-star (Bellinger et al. 2023 §3.1) until M_gas is depleted.
    """
    q_gas = max(0.02, m_gas / M_JUP)
    # Cold degenerate baseline radius (n ~ 1 -> n ~ 3/2 maximum near ~3 M_J)
    r_cold = R_JUP * (q_gas ** (-0.04)) if q_gas >= 0.15 else R_JUP * ((q_gas / 0.15) ** 0.18) * (0.15 ** (-0.04))

    # Thermal entropy inflation + Hayashi convective photosphere floor
    l_ratio = max(1.0, l_surf / L_JUP_INT)
    f_hotjup = 1.0 + 0.018 * (math.log10(l_ratio) ** 1.35)
    r_hj = r_cold * f_hotjup

    # Hayashi convective track minimum effective temperature (~2950 K for solar-Z H/He giant)
    t_hayashi = 2950.0 * ((m_gas + m_bh) / M_JUP) ** 0.04
    r_hayashi = math.sqrt(max(l_surf, L_JUP_INT) / (4.0 * math.pi * SIGMA_SB * (t_hayashi ** 4)))

    r_eff = max(r_hj, r_hayashi)
    # Include passive solar absorption at 5.204 AU (A_B = 0.34 -> absorbed 0.66 * F_sun / 4)
    p_sun_abs = 4.0 * math.pi * (r_eff ** 2) * (0.66 * F_SUN_AT_JUP / 4.0)
    t_eff = ((l_surf + p_sun_abs) / (4.0 * math.pi * SIGMA_SB * (r_eff ** 2))) ** 0.25
    return r_eff, t_eff


def evolve_post_settling(
    host: HostModel,
    regime: str,
    m_bh_init: float = M_CERES,
    eps_rad: float = 0.08,
    kappa_override: float = 0.0,
) -> Tuple[List[Dict[str, float]], Dict[str, float]]:
    """
    Evolve coupled (M_BH(t), M_gas(t), E_th(t), R_host(t), L_surf(t)) after central settling.
    Regimes:
      - 'eddington'        : L_BH = min(L_Edd, L_B_conv_sonic), dM_BH/dt = ((1-eps)/eps) L_BH / c^2
      - 'convective_b23'   : Bellinger Scheme 2 hydrostatic convective cap L_BH = L_B_conv (eta=0.1),
                             dM_BH/dt = ((1-eps)/eps) L_BH / c^2
      - 'photon_trapped'   : Unthrottled hydrodynamic Bondi mass infall dM_in/dt = Mdot_Bondi
                             (when t_diff/t_ff >= 1 or non-Eddington collapse), while escaping
                             luminosity into the envelope is capped at min(L_Edd, L_B_conv)
      - 'flammang'         : Gas-pressure-suppressed silent accretion: dM_in/dt = Mdot_Bondi,
                             L_BH = 4 * (1 - 1/Gamma_1) * (P_rad / P_gas) * L_Edd
    Terminates when M_BH >= 0.5 * M_tot or R_Bondi >= 0.5 * R_host (quasi-star breakdown limit,
    cf. Bellinger et al. 2023 §3.1 & §4.5).
    """
    m_bh = m_bh_init
    m_gas = host.mass - m_bh_init
    kap = kappa_override if kappa_override > 0.0 else host.kappa_bondi_es

    rho_c0 = host.rho[0]
    cs_c0 = host.cs[0]
    p_c0 = host.pressure[0]
    t_c0 = host.temp[0]
    g1 = host.gamma1_core

    # Envelope thermal relaxation reservoir: C_th * dL_surf/dt relaxes L_surf -> L_BH on tau_th(L)
    l_surf = L_JUP_INT if host.key.startswith("jupiter") else (1.0e-5 * L_SUN)
    t = 0.0
    rows: List[Dict[str, float]] = []

    events: Dict[str, float] = {
        "t_europa_273K_yr": -1.0,
        "t_europa_runaway_yr": -1.0,
        "t_ganymede_273K_yr": -1.0,
        "t_ganymede_runaway_yr": -1.0,
        "t_callisto_273K_yr": -1.0,
        "t_callisto_runaway_yr": -1.0,
        "t_io_engulfed_yr": -1.0,
        "t_europa_engulfed_yr": -1.0,
        "t_end_yr": 0.0,
    }

    step = 0
    while step < 5000:
        m_tot = m_bh + m_gas
        if host.key.startswith("jupiter"):
            r_host, t_eff = jupiter_quasi_star_radius_and_teff(m_gas, m_bh, l_surf)
        else:
            r_host = host.radius * ((m_gas / host.mass) ** (-1.0 / 3.0)) if m_gas > 0.1 * host.mass else host.radius
            t_eff = (l_surf / (4.0 * math.pi * SIGMA_SB * (r_host ** 2))) ** 0.25

        # Homologous core scaling as host expands or loses gas mass
        scale_rho = (m_gas / host.mass) * ((host.radius / r_host) ** 3)
        rho_c = max(1.0, rho_c0 * scale_rho)
        cs_c = cs_c0 * math.sqrt(max(0.05, (m_tot / host.mass) * (host.radius / r_host)))
        p_gas = max(1.0e5, p_c0 * (scale_rho ** g1))
        t_c = t_c0 * ((rho_c / rho_c0) ** 0.5) * max(1.0, (l_surf / max(L_JUP_INT, 1.0e17)) ** 0.06)

        r_bondi = 2.0 * G * m_bh / (cs_c * cs_c)
        # Classical Bondi (1952) eigenvalue lambda_B(Gamma_1): 0.25 at Gamma_1=5/3, 0.125*(2/(5-3g))...
        lam_b = 0.25 if g1 >= 1.66 else (0.625 if g1 <= 1.4 else 0.35)
        mdot_bondi = 4.0 * math.pi * lam_b * rho_c * ((G * m_bh) ** 2) / (cs_c ** 3)

        l_edd = 4.0 * math.pi * G * m_bh * C_LIGHT / kap
        l_b_conv = 16.0 * math.pi * 0.1 * (rho_c / (cs_c * g1)) * ((G * m_bh) ** 2)

        if regime == "eddington":
            l_bh = l_edd
            mdot_in = l_bh / (eps_rad * C_LIGHT * C_LIGHT)
            dm_bh_dt = (1.0 - eps_rad) * mdot_in
        elif regime == "convective_b23":
            l_bh = l_b_conv
            mdot_in = l_bh / (eps_rad * C_LIGHT * C_LIGHT)
            dm_bh_dt = (1.0 - eps_rad) * mdot_in
        elif regime == "photon_trapped":
            mdot_in = mdot_bondi
            l_bh = min(l_edd, max(l_b_conv, 10.0 * l_b_conv), eps_rad * mdot_in * C_LIGHT * C_LIGHT)
            eps_eff = l_bh / max(mdot_in * C_LIGHT * C_LIGHT, 1.0e-30)
            dm_bh_dt = (1.0 - eps_eff) * mdot_in
        elif regime == "flammang":
            p_rad = (1.0 / 3.0) * A_RAD * (t_c ** 4)
            l_flam = 4.0 * (1.0 - 1.0 / g1) * (p_rad / p_gas) * l_edd
            mdot_in = mdot_bondi
            l_bh = min(l_flam, eps_rad * mdot_in * C_LIGHT * C_LIGHT)
            eps_eff = l_bh / max(mdot_in * C_LIGHT * C_LIGHT, 1.0e-30)
            dm_bh_dt = (1.0 - eps_eff) * mdot_in
        else:
            raise ValueError(f"Unknown regime: {regime}")

        # Galilean moon irradiances & equilibrium/surface temperatures (for Jovian hosts)
        moon_vals: Dict[str, float] = {}
        if host.key.startswith("jupiter"):
            m_orbit_expand = host.mass / m_tot
            for m_name, a0, alb_ice, alb_ocean in GALILEAN_MOONS:
                a_now = a0 * m_orbit_expand
                f_jov = l_surf / (4.0 * math.pi * (a_now ** 2))
                f_tot = f_jov + F_SUN_AT_JUP
                # Smooth ice-albedo melt transition between F = 600 and 1100 W m^-2
                melt_w = min(1.0, max(0.0, (f_tot - 600.0) / 500.0))
                alb = alb_ice * (1.0 - melt_w) + alb_ocean * melt_w
                t_eq = ((1.0 - alb) * f_tot / (4.0 * SIGMA_SB)) ** 0.25
                # Add Earth-analog 33 K H2O/N2/CO2 greenhouse once surface ice melts (T_eq > 240 K)
                gh = 33.0 * min(1.0, max(0.0, (t_eq - 230.0) / 18.0))
                t_surf_m = t_eq + gh
                moon_vals[f"F_{m_name}_Wm2"] = f_tot
                moon_vals[f"Teq_{m_name}_K"] = t_eq
                moon_vals[f"Tsurf_{m_name}_K"] = t_surf_m

            t_yr = t / YR_SEC
            # Habitability thresholds: 273 K melt onset, 1500 W m^-2 (~1.10 S_earth) moist/runaway greenhouse
            if events["t_europa_273K_yr"] < 0.0 and moon_vals["Tsurf_Europa_K"] >= 273.15:
                events["t_europa_273K_yr"] = t_yr
            if events["t_europa_runaway_yr"] < 0.0 and moon_vals["F_Europa_Wm2"] >= 1500.0:
                events["t_europa_runaway_yr"] = t_yr
            if events["t_ganymede_273K_yr"] < 0.0 and moon_vals["Tsurf_Ganymede_K"] >= 273.15:
                events["t_ganymede_273K_yr"] = t_yr
            if events["t_ganymede_runaway_yr"] < 0.0 and moon_vals["F_Ganymede_Wm2"] >= 1500.0:
                events["t_ganymede_runaway_yr"] = t_yr
            if events["t_callisto_273K_yr"] < 0.0 and moon_vals["Tsurf_Callisto_K"] >= 273.15:
                events["t_callisto_273K_yr"] = t_yr
            if events["t_callisto_runaway_yr"] < 0.0 and moon_vals["F_Callisto_Wm2"] >= 1500.0:
                events["t_callisto_runaway_yr"] = t_yr
            if events["t_io_engulfed_yr"] < 0.0 and r_host >= GALILEAN_MOONS[0][1] * m_orbit_expand:
                events["t_io_engulfed_yr"] = t_yr
            if events["t_europa_engulfed_yr"] < 0.0 and r_host >= GALILEAN_MOONS[1][1] * m_orbit_expand:
                events["t_europa_engulfed_yr"] = t_yr

        t_diff_over_tff = (4.0 * G * m_bh * kap * rho_c) / (math.pi * C_LIGHT * cs_c)

        if step % 3 == 0 or m_bh >= 0.45 * m_tot or r_bondi >= 0.5 * r_host:
            rec = {
                "host": host.key,
                "regime": regime,
                "time_yr": t / YR_SEC,
                "M_BH_kg": m_bh,
                "M_gas_kg": m_gas,
                "R_host_over_RJ": r_host / R_JUP,
                "R_Bondi_m": r_bondi,
                "L_BH_W": l_bh,
                "L_surf_W": l_surf,
                "L_surf_Lsun": l_surf / L_SUN,
                "T_eff_K": t_eff,
                "tdiff_over_tff": t_diff_over_tff,
            }
            rec.update(moon_vals)
            rows.append(rec)

        if m_bh >= 0.45 * m_tot or m_gas <= 0.05 * host.mass or r_bondi >= 0.5 * r_host:
            events["t_end_yr"] = t / YR_SEC
            break

        # Adaptive step resolving both BH mass growth and initial surface thermal turn-on
        tau_bh = m_bh / max(dm_bh_dt, 1.0e-30)
        # Convective heat-transport turn-on timescale ~ E_th_conv / max(L_BH, L_surf)
        e_th_eff = 1.5e34 * (m_gas / host.mass) if host.key.startswith("jupiter") else 1.0e38
        tau_th = max(30.0 * DAY_SEC, e_th_eff / max(l_bh, l_surf, 1.0e18))

        if abs(l_bh - l_surf) > 0.08 * max(l_bh, l_surf) and t < 5.0 * tau_th:
            dt = min(0.15 * tau_th, 0.03 * tau_bh)
        else:
            dt = 0.035 * tau_bh

        # Implicit exact exponential relaxation of L_surf toward L_BH + L_int,0
        l_target = l_bh + (L_JUP_INT if host.key.startswith("jupiter") else 0.0)
        l_surf = l_target + (l_surf - l_target) * math.exp(-dt / tau_th)

        # RK2 midpoint step on (M_BH, M_gas) where dM_BH/dt scales as M_BH^p (p=1 Eddington, p=2 Bondi)
        p_exp = 1.0 if regime == "eddington" else 2.0
        m_bh_mid = m_bh + 0.5 * dt * dm_bh_dt
        scale_mid = (m_bh_mid / m_bh) ** p_exp
        dm_bh = dt * dm_bh_dt * scale_mid
        dm_in = dt * mdot_in * scale_mid
        dm_in = min(dm_in, 0.5 * m_gas)
        dm_bh = min(dm_bh, dm_in)

        m_bh += dm_bh
        m_gas -= dm_in
        t += dt
        step += 1

    if events["t_end_yr"] == 0.0:
        events["t_end_yr"] = t / YR_SEC
    return rows, events


def white_dwarf_carbon_ignition_check(wd: HostModel, m_bh: float = M_CERES) -> Dict[str, float]:
    """
    Evaluate accretion feedback, photon trapping, conductive heat loss, and degenerate 12C + 12C
    thermonuclear runaway criteria inside a 0.6 M_sun C/O white dwarf.
    """
    rho_c = wd.rho[0]
    cs_c = wd.cs[0]
    r_b = 2.0 * G * m_bh / (cs_c * cs_c)
    r_s = 2.0 * G * m_bh / (C_LIGHT * C_LIGHT)
    mdot_b = math.pi * rho_c * ((G * m_bh) ** 2) / (cs_c ** 3)  # Gamma_1 ~ 1.62 -> lambda_B ~ 0.25
    t_bondi_consume_days = (m_bh / mdot_b) / DAY_SEC

    l_edd_es = 4.0 * math.pi * G * m_bh * C_LIGHT / wd.kappa_bondi_es
    # Inside the radiation-dominated Bondi zone (T > T_F), electrons are non-degenerate and Thomson
    # scattering dominates, giving huge optical depth:
    tau_bondi = wd.kappa_bondi_es * rho_c * r_b
    tdiff_over_tff = (4.0 * G * m_bh * wd.kappa_bondi_es * rho_c) / (math.pi * C_LIGHT * cs_c)

    # Degenerate Fermi temperature T_F at rho_c
    n_e = rho_c / (2.0 * M_U)
    p_f = HBAR * ((3.0 * (math.pi ** 2) * n_e) ** (1.0 / 3.0))
    e_f_kin = math.sqrt((p_f * C_LIGHT) ** 2 + (M_E * C_LIGHT * C_LIGHT) ** 2) - M_E * C_LIGHT * C_LIGHT
    t_fermi = e_f_kin / K_BOLTZ

    # Radiation temperature at r_b if L_Edd escapes vs conductive cooling flux across r_b
    # Degenerate thermal conductivity (Yakovlev & Urpin 1980) at rho ~ 3.5e9 kg m^-3, T ~ 6e8 K:
    # k_cond ~ 4e13 W m^-1 K^-1; minimum steady conductive power needed to hold r = R_B at T_ign = 6e8 K:
    t_ign_c12 = 6.0e8  # K (12C + 12C runaway threshold at rho = 3.5e6 g cm^-3)
    k_cond_deg = 4.0e13
    l_cond_ign = 4.0 * math.pi * r_b * k_cond_deg * t_ign_c12
    m_bh_c12_ign = m_bh * (l_cond_ign / l_edd_es)  # BH mass at which L_Edd alone exceeds conductive sink at R_B

    return {
        "rho_c_kg_m3": rho_c,
        "cs_c_m_s": cs_c,
        "r_s_m": r_s,
        "R_Bondi_m": r_b,
        "tau_Bondi_es": tau_bondi,
        "tdiff_over_tff": tdiff_over_tff,
        "Mdot_Bondi_kg_s": mdot_b,
        "t_Bondi_runaway_days": t_bondi_consume_days,
        "L_Edd_es_W": l_edd_es,
        "T_Fermi_K": t_fermi,
        "T_ign_C12_K": t_ign_c12,
        "L_cond_sink_at_RB_W": l_cond_ign,
        "M_BH_Edd_ignites_C12_kg": m_bh_c12_ign,
    }


# ---------------------------------------------------------------------------
# Main Driver & CSV Output Generation
# ---------------------------------------------------------------------------
def main() -> None:
    base_dir = Path(__file__).resolve().parent
    data_dir = base_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    print("1. Building hydrostatic interior models...")
    jup_n1 = build_jupiter_n1()
    jup_2l = build_jupiter_twolayer()
    bd_30 = build_polytrope_host(
        key="browndwarf_30mj",
        label="30 M_J Brown Dwarf (n=3/2 Degenerate H/He Polytrope)",
        mass=30.0 * M_JUP,
        radius=0.92 * R_JUP,
        n_index=1.5,
        omega_rot=2.0 * math.pi / (4.0 * 3600.0),
        t_core=7.5e5,
        t_surf=950.0,
        kappa_es=0.0348,
        kappa_ross=0.25,
    )
    wd_06 = build_whitedwarf_chandrasekhar(0.60 * M_SUN)
    hosts = [jup_n1, jup_2l, bd_30, wd_06]

    # Export radial interior profiles (subsampled to 200 points per host for compact CSV)
    prof_path = data_dir / "interior_profiles.csv"
    with prof_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["host", "r_over_R", "r_m", "M_enc_kg", "rho_kg_m3", "P_Pa", "cs_m_s", "T_K", "kappa_amb_m2_kg", "Phi_J_kg"])
        for h in hosts:
            n_g = len(h.r_grid)
            idxs = sorted(set([int(round(i * (n_g - 1) / 199)) for i in range(200)]))
            for idx in idxs:
                w.writerow([
                    h.key,
                    f"{h.r_grid[idx] / h.radius:.6f}",
                    f"{h.r_grid[idx]:.6e}",
                    f"{h.m_enc[idx]:.6e}",
                    f"{h.rho[idx]:.6e}",
                    f"{h.pressure[idx]:.6e}",
                    f"{h.cs[idx]:.6e}",
                    f"{h.temp[idx]:.6e}",
                    f"{h.kappa_amb[idx]:.6e}",
                    f"{h.phi[idx]:.6e}",
                ])

    print("2. Computing single-pass hyperbolic capture barriers...")
    cap_path = data_dir / "capture_sweep.csv"
    b_grid = [0.0, 0.15, 0.30, 0.50, 0.70, 0.85, 0.95]
    v_inf_headon: Dict[str, float] = {}
    with cap_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["host", "q_peri_over_R", "r_min_over_R", "Delta_E_J_kg", "v_inf_max_m_s", "v_esc_surface_m_s"])
        for h in hosts:
            v_esc = math.sqrt(2.0 * G * h.mass / h.radius)
            for b_frac in b_grid:
                de, v_max, r_min_fr = compute_single_pass_capture_barrier(h, M_CERES, b_frac)
                if b_frac == 0.0:
                    v_inf_headon[h.key] = v_max
                w.writerow([
                    h.key,
                    f"{b_frac:.3f}",
                    f"{r_min_fr:.4f}",
                    f"{de:.6e}",
                    f"{v_max:.4f}",
                    f"{v_esc:.2f}",
                ])

    # Export host central diagnostic summary table
    r_s_ceres = 2.0 * G * M_CERES / (C_LIGHT * C_LIGHT)
    t_hawking = (HBAR * (C_LIGHT ** 3)) / (8.0 * math.pi * G * M_CERES * K_BOLTZ)
    j_isco_schw = math.sqrt(12.0) * G * M_CERES / C_LIGHT

    sum_path = data_dir / "host_summary.csv"
    with sum_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "host", "mass_kg", "radius_m", "rho_c_kg_m3", "P_c_Pa", "cs_c_m_s", "T_c_K",
            "r_s_m", "R_Bondi_m", "T_Hawking_K", "L_Edd_es_W", "L_B_conv_W",
            "Mdot_Bondi_kg_s", "tdiff_over_tff_es", "tdiff_over_tff_ross",
            "j_Bondi_over_j_ISCO", "Flammang_LF_over_LEdd", "t_subsonic_amp_efold_yr",
            "v_inf_capture_max_m_s",
        ])
        for h in hosts:
            rho_c = h.rho[0]
            p_c = h.pressure[0]
            cs_c = h.cs[0]
            t_c = h.temp[0]
            r_b = 2.0 * G * M_CERES / (cs_c * cs_c)
            l_edd = 4.0 * math.pi * G * M_CERES * C_LIGHT / h.kappa_bondi_es
            l_b_conv = 16.0 * math.pi * 0.1 * (rho_c / (cs_c * h.gamma1_core)) * ((G * M_CERES) ** 2)
            lam_b = 0.25 if h.gamma1_core >= 1.65 else 0.35
            mdot_b = 4.0 * math.pi * lam_b * rho_c * ((G * M_CERES) ** 2) / (cs_c ** 3)
            tdiff_es = (4.0 * G * M_CERES * h.kappa_bondi_es * rho_c) / (math.pi * C_LIGHT * cs_c)
            tdiff_ross = (4.0 * G * M_CERES * h.kappa_bondi_ross * rho_c) / (math.pi * C_LIGHT * cs_c)
            j_b = (r_b * r_b) * h.omega_rot
            p_rad_c = (1.0 / 3.0) * A_RAD * (t_c ** 4)
            lf_ratio = 4.0 * (1.0 - 1.0 / h.gamma1_core) * (p_rad_c / p_c)
            # Linear harmonic subsonic core amplitude e-folding time: 2 * t_v = 6 c_s^3 / (4 pi G^2 M_BH rho_c)
            t_amp_yr = (6.0 * (cs_c ** 3) / (4.0 * math.pi * (G ** 2) * M_CERES * rho_c)) / YR_SEC

            w.writerow([
                h.key, f"{h.mass:.5e}", f"{h.radius:.5e}", f"{rho_c:.5e}", f"{p_c:.5e}",
                f"{cs_c:.5e}", f"{t_c:.5e}", f"{r_s_ceres:.5e}", f"{r_b:.5e}", f"{t_hawking:.2f}",
                f"{l_edd:.5e}", f"{l_b_conv:.5e}", f"{mdot_b:.5e}", f"{tdiff_es:.4f}",
                f"{tdiff_ross:.4f}", f"{j_b / j_isco_schw:.4f}", f"{lf_ratio:.4e}",
                f"{t_amp_yr:.2f}", f"{v_inf_headon[h.key]:.4f}",
            ])
            print(
                f"   [{h.key}] rho_c={rho_c:.1f} kg/m3, c_s={cs_c/1e3:.2f} km/s, R_B={r_b:.2f} m, "
                f"tdiff/tff={tdiff_es:.2f} (es) / {tdiff_ross:.2f} (Ross), j_B/j_ISCO={j_b/j_isco_schw:.2f}, "
                f"2*t_v={t_amp_yr:.1f} yr, v_inf_max={v_inf_headon[h.key]:.2f} m/s"
            )

    print("3. Cross-validating 2D Cartesian rosette vs secular (E, J) integrator & computing inspirals...")
    # Direct 2D validation over 0.20 yr (~750 orbits) from r_apo = 0.90 R_J, e = 0.60 in jupiter_n1
    r_a_val = 0.90 * jup_n1.radius
    e_val = 0.60
    r_p_val = r_a_val * (1.0 - e_val) / (1.0 + e_val)
    _, _, _, _, _, phi_a_v = jup_n1.sample(r_a_val)
    _, _, _, _, _, phi_p_v = jup_n1.sample(r_p_val)
    j2_v = 2.0 * (phi_a_v - phi_p_v) / ((1.0 / (r_p_v := r_p_val) ** 2) - (1.0 / r_a_val ** 2))
    vy_init_v = math.sqrt(j2_v) / r_a_val
    t_test_s = 0.25 * YR_SEC
    _, x_end, y_end, vx_end, vy_end, _, ros_samples = integrate_2d_trajectory(
        jup_n1, M_CERES, r_a_val, 0.0, 0.0, vy_init_v, t_max=t_test_s, record_every=24
    )
    r_end_2d = math.hypot(x_end, y_end)
    v_end_2d = math.hypot(vx_end, vy_end)
    _, _, _, _, _, phi_end_2d = jup_n1.sample(r_end_2d)
    e_end_2d = 0.5 * (v_end_2d ** 2) + phi_end_2d
    j_end_2d = abs(x_end * vy_end - y_end * vx_end)
    _, r_apo_2d_end, _ = _turning_points(jup_n1, e_end_2d, j_end_2d)

    sec_val = integrate_secular_inspiral(jup_n1, M_CERES, r_a_val, e_val, r_stop=0.10, t_max_yr=0.25)
    r_apo_sec_end = sec_val[-1]["r_apo_m"]
    rel_err = abs(r_apo_2d_end - r_apo_sec_end) / r_apo_2d_end
    print(f"   2D vs Secular validation at t=0.25 yr: r_apo_2D={r_apo_2d_end/R_JUP:.6f} R_J, "
          f"r_apo_sec={r_apo_sec_end/R_JUP:.6f} R_J (rel diff = {rel_err*100:.3f}%)")

    # Save first 12 orbits of 2D rosette for figure inset
    ros_path = data_dir / "rosette_2d_sample.csv"
    with ros_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_hr", "x_over_RJ", "y_over_RJ", "r_over_RJ", "Mach"])
        for s_row in ros_samples[:900]:
            w.writerow([
                f"{s_row[0] / 3600.0:.4f}",
                f"{s_row[1] / R_JUP:.5f}",
                f"{s_row[2] / R_JUP:.5f}",
                f"{s_row[3] / R_JUP:.5f}",
                f"{s_row[5]:.4f}",
            ])

    # Run full secular inspirals from r_0 = 0.90 R_host down to r_apo <= 0.10 m (sub-meter settling)
    inspiral_cases = [
        (jup_n1,  "jup_n1_circ",      0.90 * jup_n1.radius, 0.02),
        (jup_n1,  "jup_n1_ecc06",     0.90 * jup_n1.radius, 0.60),
        (jup_n1,  "jup_n1_plunge095", 0.90 * jup_n1.radius, 0.95),
        (jup_n1,  "jup_n1_grazing5RJ", 5.00 * jup_n1.radius, (5.0 - 0.70) / (5.0 + 0.70)),
        (jup_2l,  "jup_2l_circ",      0.90 * jup_2l.radius, 0.02),
        (jup_2l,  "jup_2l_ecc06",     0.90 * jup_2l.radius, 0.60),
        (bd_30,   "bd30_ecc06",       0.90 * bd_30.radius,  0.60),
        (wd_06,   "wd06_ecc06",       0.90 * wd_06.radius,  0.60),
    ]

    insp_path = data_dir / "inspiral_trajectories.csv"
    with insp_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "host", "time_yr", "r_apo_m", "r_peri_m", "r_apo_over_R", "mach_max", "mach_min", "power_df_W"])
        for h_obj, c_name, ra0, ecc0 in inspiral_cases:
            hist = integrate_secular_inspiral(h_obj, M_CERES, ra0, ecc0, r_stop=0.10, t_max_yr=3.0e4)
            # Find milestones: r_apo < R_Bondi and r_apo <= 0.10 m
            r_b_loc = 2.0 * G * M_CERES / (h_obj.cs[0] ** 2)
            t_bondi = next((pt["time_yr"] for pt in hist if pt["r_apo_m"] <= r_b_loc), hist[-1]["time_yr"])
            t_subm = hist[-1]["time_yr"]
            t_mach1 = next((pt["time_yr"] for pt in hist if pt["mach_max"] < 1.0), hist[-1]["time_yr"])
            print(
                f"   [{c_name:18s}] t(M<1)={t_mach1:7.2f} yr, "
                f"t(r_apo<=R_B={r_b_loc:.2f} m)={t_bondi:7.2f} yr, t(r_apo<=0.1 m)={t_subm:7.2f} yr"
            )
            for pt in hist:
                w.writerow([
                    c_name,
                    h_obj.key,
                    f"{pt['time_yr']:.5e}",
                    f"{pt['r_apo_m']:.5e}",
                    f"{pt['r_peri_m']:.5e}",
                    f"{pt['r_apo_over_R']:.5e}",
                    f"{pt['mach_max']:.5e}",
                    f"{pt['mach_min']:.5e}",
                    f"{pt['power_df_W']:.5e}",
                ])

    print("4. Evolving post-settling coupled BH + host evolution across feedback regimes...")
    evo_runs = [
        (jup_n1, "eddington",      0.08, 0.0,               "jup_edd_es"),
        (jup_n1, "eddington",      0.08, 0.15,              "jup_edd_ross"),
        (jup_n1, "eddington",      0.30, 0.0,               "jup_edd_kerr"),
        (jup_n1, "convective_b23", 0.08, 0.0,               "jup_conv_b23"),
        (jup_n1, "photon_trapped", 0.08, 0.0,               "jup_trapped_n1"),
        (jup_2l, "photon_trapped", 0.08, jup_2l.kappa_bondi_ross, "jup_trapped_2layer"),
        (jup_n1, "flammang",       0.08, 0.0,               "jup_flammang"),
        (bd_30,  "eddington",      0.08, 0.0,               "bd30_edd"),
        (bd_30,  "photon_trapped", 0.08, 0.0,               "bd30_trapped"),
        (wd_06,  "photon_trapped", 0.08, 0.0,               "wd06_trapped"),
    ]

    evo_path = data_dir / "post_settling_evolution.csv"
    ev_summary_path = data_dir / "galilean_moons_milestones.csv"
    all_evo_rows: List[Tuple[str, Dict[str, float]]] = []
    milestone_rows: List[Tuple[str, Dict[str, float]]] = []

    for h_obj, reg, eps, kap_ov, run_id in evo_runs:
        rows, evs = evolve_post_settling(h_obj, reg, M_CERES, eps, kap_ov)
        for r_item in rows:
            all_evo_rows.append((run_id, r_item))
        milestone_rows.append((run_id, evs))
        print(
            f"   [{run_id:18s}] t_end={evs['t_end_yr']:.4e} yr | "
            f"Eur_273K={evs['t_europa_273K_yr']:.3e} yr, Eur_boil={evs['t_europa_runaway_yr']:.3e} yr | "
            f"Gan_273K={evs['t_ganymede_273K_yr']:.3e} yr, Cal_273K={evs['t_callisto_273K_yr']:.3e} yr"
        )

    evo_cols = [
        "run_id", "host", "regime", "time_yr", "M_BH_kg", "M_gas_kg", "R_host_over_RJ",
        "R_Bondi_m", "L_BH_W", "L_surf_W", "L_surf_Lsun", "T_eff_K", "tdiff_over_tff",
        "F_Io_Wm2", "F_Europa_Wm2", "F_Ganymede_Wm2", "F_Callisto_Wm2",
        "Teq_Europa_K", "Tsurf_Europa_K", "Tsurf_Ganymede_K", "Tsurf_Callisto_K",
    ]
    with evo_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(evo_cols)
        for run_id, r_item in all_evo_rows:
            w.writerow([
                run_id,
                r_item["host"],
                r_item["regime"],
                f"{r_item['time_yr']:.6e}",
                f"{r_item['M_BH_kg']:.6e}",
                f"{r_item['M_gas_kg']:.6e}",
                f"{r_item['R_host_over_RJ']:.5f}",
                f"{r_item['R_Bondi_m']:.5e}",
                f"{r_item['L_BH_W']:.5e}",
                f"{r_item['L_surf_W']:.5e}",
                f"{r_item['L_surf_Lsun']:.5e}",
                f"{r_item['T_eff_K']:.2f}",
                f"{r_item['tdiff_over_tff']:.4e}",
                f"{r_item.get('F_Io_Wm2', 0.0):.3e}",
                f"{r_item.get('F_Europa_Wm2', 0.0):.3e}",
                f"{r_item.get('F_Ganymede_Wm2', 0.0):.3e}",
                f"{r_item.get('F_Callisto_Wm2', 0.0):.3e}",
                f"{r_item.get('Teq_Europa_K', 0.0):.2f}",
                f"{r_item.get('Tsurf_Europa_K', 0.0):.2f}",
                f"{r_item.get('Tsurf_Ganymede_K', 0.0):.2f}",
                f"{r_item.get('Tsurf_Callisto_K', 0.0):.2f}",
            ])

    with ev_summary_path.open("w", newline="") as f:
        w = csv.writer(f)
        ev_keys = [
            "t_europa_273K_yr", "t_europa_runaway_yr", "t_ganymede_273K_yr",
            "t_ganymede_runaway_yr", "t_callisto_273K_yr", "t_callisto_runaway_yr",
            "t_io_engulfed_yr", "t_europa_engulfed_yr", "t_end_yr",
        ]
        w.writerow(["run_id"] + ev_keys)
        for run_id, evs in milestone_rows:
            w.writerow([run_id] + [f"{evs[k]:.5e}" for k in ev_keys])

    wd_diag = white_dwarf_carbon_ignition_check(wd_06, M_CERES)
    wd_path = data_dir / "whitedwarf_diagnostics.csv"
    with wd_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in wd_diag.items():
            w.writerow([k, f"{v:.6e}"])
    print("5. White dwarf 0.6 M_sun diagnostics:")
    for k, v in wd_diag.items():
        print(f"   {k:26s} = {v:.4e}")


if __name__ == "__main__":
    main()
