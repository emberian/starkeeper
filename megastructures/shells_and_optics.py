#!/usr/bin/env python3
"""
Concise Quantitative Engineering Modules for Finds #27, #67, and #35:
- Find #27 (Hawking's Not Here): Imperfection-sensitive Zoelly-Koiter monolithic
  vs foam-core sandwich diamondoid spherical shell buckling + active tendon/ring
  stabilization across D = 10 to 2,000 km at 1 g.
- Find #67 (Daidarabotchi Megadyson): Planck LambdaCDM distances at z = 0.69,
  radius-temperature inversion, and multi-wavelength contrast spectrum Delta I_nu
  proving UV/optical silhouette vs +8.90 mK positive microwave excess against CMB.
- Find #35 (Argus Array): Collecting area reconciliation, Fresnel near-field
  wavefront sagitta & depth-of-focus tomography, exoplanet & M31 SNR integration
  times, and subluminal baseband VLBI recording/clock budgets across 1,000 ly.

Outputs:
- megastructures/shells_dysons_argus.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path

# Constants (SI)
G = 6.67430e-11
C_LIGHT = 2.99792458e8
H_PLANCK = 6.62607015e-34
K_BOLTZ = 1.380649e-23
SIGMA_SB = 5.670374419e-8

M_SUN = 1.98841e30
L_SUN = 3.82800e26
M_EARTH = 5.97217e24
G0 = 9.80665
AU = 1.495978707e11
LY = 9.4607304725808e15
PC = 3.0856775814913673e16
MPC = 1.0e6 * PC
YEAR = 365.25 * 86400.0
JY = 1.0e-26  # W m^-2 Hz^-1


# ---------------------------------------------------------------------------
# Find #27 — Hawking's Not Here: Shellworld Buckling & Active Support
# ---------------------------------------------------------------------------
def solve_shellworld_buckling() -> dict:
    """
    Compare passive monolithic diamondoid, passive sandwich foam-core diamondoid,
    and active buckling-suppressed (yield-limited) diamondoid shells across D = 5..2500 km.
    """
    # Polycrystalline CVD / fullerite diamondoid properties
    e_mod = 1.05e12       # 1.05 TPa Young's modulus
    nu = 0.10             # Poisson's ratio
    rho_d = 3515.0        # kg/m^3 solid diamondoid
    sigma_y = 60.0e9      # 60 GPa compressive design strength (conservative flaw-tolerant)
    safety = 2.5          # structural safety factor S
    kappa_imp = 0.15      # Koiter / NASA SP-8007 imperfection knockdown for thin spheres
    p_dead = 5.0e5        # 500 kPa (~50 ton/m^2 soil, water, biosphere, machinery dead load)

    c_zoelly = 2.0 / math.sqrt(3.0 * (1.0 - nu * nu))  # 1.1605

    # Exact verification of OA's Hawking's Not Here canonical point:
    r_hilltop = 5200.0
    r_shell = 5000.0
    m_bh_hnh = G0 * (r_hilltop**2) / G
    v_esc_5200 = math.sqrt(2.0 * G * m_bh_hnh / r_hilltop)
    v_esc_5000 = math.sqrt(2.0 * G * m_bh_hnh / r_shell)
    r_schwarz_hnh = 2.0 * G * m_bh_hnh / (C_LIGHT**2)
    t_hawking_hnh = (H_PLANCK * (C_LIGHT**3)) / (16.0 * (math.pi**2) * G * m_bh_hnh * K_BOLTZ)

    # Check Miller's 200 m sandwich shell (two 10 m solid faces + 180 m 3%-density foam core):
    tf_oa = 10.0
    hc_oa = 180.0
    rho_foam_rel = 0.03
    areal_mass_oa = 2.0 * tf_oa * rho_d + hc_oa * (rho_foam_rel * rho_d)
    p_total_oa = p_dead + areal_mass_oa * G0
    # Equivalent bending stiffness D_sand = E * tf * (hc + tf)^2 / (2 * (1 - nu^2))
    # Equivalent membrane stiffness B_sand = 2 * E * tf / (1 - nu^2)
    # Classical spherical sandwich buckling load (Plantema / Allen):
    # p_cr,bend = kappa_imp * (4 / R^2) * sqrt(D_sand * B_sand * (1 - nu^2))
    #           = kappa_imp * (4 E tf (hc + tf)) / (sqrt(2 * (1 - nu^2)) * R^2)
    # and shear crimping ceiling p_cr,shear = 2 * G_core * hc / R, where G_core ~ 0.35 * rho_rel^1.5 * E
    g_core_oa = 0.35 * (rho_foam_rel**1.5) * e_mod
    p_cr_bend_oa = kappa_imp * (4.0 * e_mod * tf_oa * (hc_oa + tf_oa)) / (math.sqrt(2.0 * (1.0 - nu * nu)) * (r_shell**2))
    p_cr_shear_oa = 2.0 * g_core_oa * hc_oa / r_shell
    p_cr_oa = min(p_cr_bend_oa, p_cr_shear_oa)
    sigma_face_oa = (p_total_oa * r_shell) / (4.0 * tf_oa)

    # Diameter sweep D = 4 km to 2,600 km
    diameters_km = [
        4.0, 6.0, 10.0, 15.0, 25.0, 40.0, 60.0, 80.0, 100.0, 140.0,
        200.0, 300.0, 450.0, 650.0, 900.0, 1200.0, 1600.0, 2000.0, 2400.0,
    ]
    curves = []
    for d_km in diameters_km:
        r = 0.5 * d_km * 1.0e3
        m_bh = G0 * (r**2) / G
        v_esc = math.sqrt(2.0 * G0 * r)

        # 1. Monolithic solid diamondoid shell:
        # S * (p_dead + rho_d * g * t) = kappa_imp * c_zoelly * E * (t / R)^2
        # Let A_q = kappa_imp * c_zoelly * E / R^2, B_q = S * rho_d * G0, C_q = S * p_dead:
        # A_q * t^2 - B_q * t - C_q = 0
        aq = kappa_imp * c_zoelly * e_mod / (r * r)
        bq = safety * rho_d * G0
        cq = safety * p_dead
        t_mono_buck = (bq + math.sqrt(bq * bq + 4.0 * aq * cq)) / (2.0 * aq)

        # Also check compressive hoop yield: S * (p_dead + rho_d * g * t) * R / (2 t) <= sigma_y
        denom_yield = 2.0 * sigma_y - safety * rho_d * G0 * r
        t_yield = (safety * p_dead * r / denom_yield) if denom_yield > 0.0 else None

        t_mono = max(t_mono_buck, t_yield) if t_yield is not None else None
        if t_mono is not None and t_mono > 0.25 * r:
            t_mono = None  # exceeds thick-walled shell feasibility

        # 2. Optimal foam-core sandwich shell (rho_rel = 0.03, face sheets sized for yield + global buckling):
        t_sand_total = None
        t_sand_solid_eq = None
        if denom_yield > 0.0:
            # Minimum face thickness for compressive strength including core weight (~eta_c):
            # Iterate (tf, hc) to satisfy both face yield and sandwich buckling + shear crimping
            tf = max(0.05, 0.5 * (t_yield or 0.1))
            feasible_sand = True
            for _ in range(25):
                # Required hc from bending buckling:
                # S * p_tot <= kappa_imp * 4 E tf hc / (sqrt(2(1-nu^2)) R^2)
                p_est = p_dead + 2.0 * tf * rho_d * G0
                hc_req = (safety * p_est * math.sqrt(2.0 * (1.0 - nu * nu)) * (r * r)) / (
                    kappa_imp * 4.0 * e_mod * tf
                )
                # Also check shear crimping: S * p_tot <= 2 * G_core * hc / R
                hc_shear = (safety * p_est * r) / (2.0 * g_core_oa)
                hc = max(hc_req, hc_shear)
                p_tot_new = p_dead + (2.0 * tf + rho_foam_rel * hc) * rho_d * G0
                # Update tf from yield limit sigma_face = S * p_tot_new * R / (4 tf) <= sigma_y:
                tf_new = max(tf, (safety * p_tot_new * r) / (4.0 * sigma_y))
                if hc > 0.25 * r:
                    feasible_sand = False
                    break
                if abs(tf_new - tf) <= 1.0e-4 * tf and abs(p_tot_new - p_est) <= 1.0e-4 * p_est:
                    tf = tf_new
                    break
                tf = 0.5 * (tf + tf_new)
            if feasible_sand:
                t_sand_total = 2.0 * tf + hc
                t_sand_solid_eq = 2.0 * tf + rho_foam_rel * hc

        # 3. Active buckling-mode feedback shell (piezo/electromagnetic tendons suppress buckling down to pure compressive yield!):
        t_active = t_yield if (t_yield is not None and t_yield <= 0.20 * r) else None

        curves.append({
            "D_km": d_km,
            "M_BH_kg": m_bh,
            "v_esc_m_s": round(v_esc, 2),
            "retains_N2_O2_unroofed": v_esc >= 3000.0,
            "t_monolithic_m": round(t_mono, 3) if t_mono is not None else None,
            "t_sandwich_total_depth_m": round(t_sand_total, 3) if t_sand_total is not None else None,
            "t_sandwich_solid_equiv_m": round(t_sand_solid_eq, 3) if t_sand_solid_eq is not None else None,
            "t_active_yield_limited_m": round(t_active, 3) if t_active is not None else None,
        })

    # Theoretical asymptotic compressive-yield ceiling D_max,yield = 4 * sigma_y / (S * rho_d * g0)
    d_max_yield_km = (4.0 * sigma_y / (safety * rho_d * G0)) / 1.0e3

    return {
        "hnh_canonical_10km": {
            "M_BH_kg": m_bh_hnh,
            "schwarzschild_radius_nm": r_schwarz_hnh * 1.0e9,
            "hawking_temp_K": t_hawking_hnh,
            "v_esc_5200m_m_s": v_esc_5200,
            "v_esc_5000m_m_s": v_esc_5000,
            "oa_200m_sandwich_safety_margin_buckling": p_cr_oa / p_total_oa,
            "oa_200m_sandwich_face_stress_GPa": sigma_face_oa / 1.0e9,
        },
        "max_yield_limited_diameter_diamondoid_km": d_max_yield_km,
        "curves": curves,
    }


# ---------------------------------------------------------------------------
# Find #67 — Daidarabotchi Megadyson: Cosmology & Multi-Wavelength Contrast
# ---------------------------------------------------------------------------
def solve_daidarabotchi_signature() -> dict:
    """
    Planck 2018 LambdaCDM distances at z = 0.69, radius/temperature inversion,
    and observer-frame spectral intensity contrast Delta I_nu_obs across UV to radio.
    """
    z = 0.69
    h0_s = 67.4e3 / MPC
    om_m = 0.315
    om_l = 0.685

    # Simpson integration for comoving distance & lookback time
    n_int = 1000
    dz = z / n_int
    dc_sum = 0.0
    tlb_sum = 0.0
    for i in range(n_int + 1):
        zi = i * dz
        ez = math.sqrt(om_m * ((1.0 + zi) ** 3) + om_l)
        w = 1.0 if (i == 0 or i == n_int) else (4.0 if i % 2 == 1 else 2.0)
        dc_sum += w / ez
        tlb_sum += w / ((1.0 + zi) * ez)
    d_comoving_m = (C_LIGHT / h0_s) * (dz / 3.0) * dc_sum
    t_lookback_yr = ((1.0 / h0_s) * (dz / 3.0) * tlb_sum) / YEAR
    d_ang_m = d_comoving_m / (1.0 + z)
    d_lum_m = d_comoving_m * (1.0 + z)

    # Thermal balance at z = 0.69
    t_cmb_z = 2.7255 * (1.0 + z)     # 4.6061 K
    p_net_w = 19000.0 * L_SUN        # 7.2732e30 W

    # Case A: Delta T = 0.015 K exactly
    t_shell_dt015 = t_cmb_z + 0.015
    f_net_dt015 = SIGMA_SB * (t_shell_dt015**4 - t_cmb_z**4)
    r_dt015_m = math.sqrt(p_net_w / (4.0 * math.pi * f_net_dt015))

    # Case B: NexusEye canonical diameter D = 282.6 ly
    r_oa_m = 0.5 * 282.6 * LY
    f_net_oa = p_net_w / (4.0 * math.pi * (r_oa_m**2))
    t_shell_oa = (t_cmb_z**4 + f_net_oa / SIGMA_SB) ** 0.25
    dt_rest_oa = t_shell_oa - t_cmb_z
    dt_obs_oa = dt_rest_oa / (1.0 + z)  # +8.61 mK (+8.88 mK for Delta T = 0.015 K)

    theta_arcsec = math.degrees((2.0 * r_oa_m) / d_ang_m) * 3600.0
    solid_angle_sr = math.pi * ((r_oa_m / d_ang_m) ** 2)

    def planck_bnu(nu_hz: float, temp_k: float) -> float:
        x = (H_PLANCK * nu_hz) / (K_BOLTZ * temp_k)
        if x > 700.0:
            return 0.0
        if x < 1.0e-5:
            return (2.0 * nu_hz * nu_hz * K_BOLTZ * temp_k) / (C_LIGHT**2)
        return (2.0 * H_PLANCK * (nu_hz**3) / (C_LIGHT**2)) / math.expm1(x)

    def extragalactic_bg_inu(nu_obs_hz: float) -> float:
        """
        Smooth analytic representation of the Cosmic Optical + Cosmic Infrared Background
        (COB + CIB, Dole et al. 2006 / Driver et al. 2016) originating behind z = 0.69 (~55% of EBL):
        - COB peak ~ 15 nW m^-2 sr^-1 around lambda = 1.0 um
        - CIB dust peak ~ 14 nW m^-2 sr^-1 around lambda = 160 um
        Converted from nu I_nu to I_nu [W m^-2 Hz^-1 sr^-1].
        """
        lam_um = (C_LIGHT / nu_obs_hz) * 1.0e6
        nu_inu_cob = 12.0e-9 * math.exp(-((math.log10(lam_um / 1.1)) ** 2) / (2.0 * 0.42**2))
        nu_inu_cib = 11.0e-9 * math.exp(-((math.log10(lam_um / 160.0)) ** 2) / (2.0 * 0.38**2))
        return (nu_inu_cob + nu_inu_cib) / nu_obs_hz

    # Multi-wavelength observer-frame contrast spectrum from lambda_obs = 0.15 um to 30,000 um (3 cm)
    spectrum = []
    for i in range(85):
        lam_um = 0.15 * ((30000.0 / 0.15) ** (i / 84.0))
        nu_obs = C_LIGHT / (lam_um * 1.0e-6)
        # By Liouville invariance I_nu / nu^3 = const, a redshifted blackbody at T_rest/(1+z)
        # has exact observer-frame intensity B_nu(nu_obs, T_rest / (1 + z))!
        t_cmb_obs = 2.7255
        t_shell_obs = t_shell_oa / (1.0 + z)
        i_shell_cmb = planck_bnu(nu_obs, t_shell_obs)
        i_cmb = planck_bnu(nu_obs, t_cmb_obs)
        i_ebl_behind = extragalactic_bg_inu(nu_obs)

        # Opaque (>99.9% carbon, tau >> 1) Daidarabotchi blocks BOTH background CMB and background EBL,
        # replacing them with its own thermal emission B_nu(T_shell_obs):
        delta_i_total = i_shell_cmb - (i_cmb + i_ebl_behind)
        delta_i_cmb_only = i_shell_cmb - i_cmb
        flux_diff_ujy = (delta_i_total * solid_angle_sr) / JY * 1.0e6

        spectrum.append({
            "lambda_obs_um": round(lam_um, 5),
            "nu_obs_GHz": nu_obs / 1.0e9,
            "delta_I_CMB_only_Jy_sr": delta_i_cmb_only / JY,
            "delta_I_total_Jy_sr": delta_i_total / JY,
            "integrated_flux_diff_uJy": flux_diff_ujy,
        })

    # Specific ALMA Band 4/6 benchmark at nu_obs = 150 GHz (2.0 mm):
    nu_150 = 150.0e9
    di_150_mjy_sr = (planck_bnu(nu_150, t_shell_oa / (1.0 + z)) - planck_bnu(nu_150, 2.7255)) / JY / 1.0e6
    df_150_ujy = (di_150_mjy_sr * 1.0e6 * solid_angle_sr) * 1.0e6

    return {
        "redshift": z,
        "comoving_distance_Gly": d_comoving_m / LY / 1.0e9,
        "angular_diameter_distance_Gly": d_ang_m / LY / 1.0e9,
        "luminosity_distance_Gly": d_lum_m / LY / 1.0e9,
        "lookback_time_Gyr": t_lookback_yr / 1.0e9,
        "T_CMB_at_z_K": t_cmb_z,
        "diameter_at_dT_0p015K_ly": (2.0 * r_dt015_m) / LY,
        "dT_rest_at_282p6ly_K": dt_rest_oa,
        "dT_obs_thermodynamic_mK": dt_obs_oa * 1.0e3,
        "dT_obs_for_0p015K_rest_mK": (0.015 / (1.0 + z)) * 1.0e3,
        "angular_diameter_mas": theta_arcsec * 1.0e3,
        "solid_angle_sr": solid_angle_sr,
        "contrast_150GHz_MJy_sr": di_150_mjy_sr,
        "integrated_flux_150GHz_uJy": df_150_ujy,
        "spectrum": spectrum,
    }


# ---------------------------------------------------------------------------
# Find #35 — Argus Array: Fresnel Refocusing, SNR, & Subluminal VLBI Budget
# ---------------------------------------------------------------------------
def solve_argus_array() -> dict:
    """
    Optics, Fresnel near-field wavefront curvature, photon-noise exposure benchmarks,
    and subluminal baseband VLBI data/clock requirements for 8,000 x 20 AU spheres.
    """
    n_elem = 8000
    d_elem = 20.0 * AU                  # 2.99196e12 m
    b_array = 1000.0 * LY               # 9.46073e18 m
    lam_opt = 500.0e-9                  # 500 nm

    a_single = 0.25 * math.pi * (d_elem**2)
    a_geom_total = n_elem * a_single
    a_oa_quoted = 1.0e27
    throughput_implied = a_oa_quoted / a_geom_total

    # Density & areal mass bound ("massing less than a terrestrial planet"):
    vol_single = (math.pi / 6.0) * (d_elem**3)
    rho_max_single = M_EARTH / vol_single
    areal_shell_max_kg_m2 = M_EARTH / (math.pi * (d_elem**2))

    # Fraunhofer far-field distance D^2 / lambda compared to Hubble radius c / H0 (~1.37e26 m):
    r_fraunhofer_single = (d_elem**2) / lam_opt
    r_hubble = 1.37e26

    # Target benchmarks across distance
    targets = [
        ("Alpha_Centauri_4p37ly", 4.37 * LY),
        ("Exoplanet_100ly", 100.0 * LY),
        ("Exoplanet_1000ly", 1000.0 * LY),
        ("Galactic_Center_26kly", 26000.0 * LY),
        ("M31_Andromeda_0p78Mpc", 0.78 * MPC),
        ("Cosmological_1Gpc", 1000.0 * MPC),
    ]
    target_rows = []
    # Solar illumination reflected off albedo A = 0.30 Lambertian patch of area L_patch^2:
    # Reflected specific luminosity in visible band (~40% of 1361 W/m^2 = 544 W/m^2 incident):
    f_vis_refl_w_m2 = 0.30 * 544.0  # 163.2 W/m^2 (~300 W/m^2 bolometric sunlit normal)
    e_photon_500nm = H_PLANCK * C_LIGHT / lam_opt

    for name, dist_m in targets:
        res_single_m = (1.22 * lam_opt / d_elem) * dist_m
        res_array_m = (lam_opt / (2.0 * b_array)) * dist_m
        fresnel_num_single = (d_elem**2) / (4.0 * lam_opt * dist_m)
        sagitta_single_km = ((d_elem**2) / (8.0 * dist_m)) / 1.0e3
        dof_single_km = (8.0 * lam_opt * ((dist_m / d_elem) ** 2)) / 1.0e3

        # Photon arrival rate at A_eff = 10^27 m^2 (OA core cross-section) from:
        # (a) 100 km x 100 km continent (10^10 m^2), (b) 1 m x 1 m patch
        # Lambertian normal radiance L_rad = F_refl / pi -> flux at d is (F_refl * Area) / (pi * d^2)
        # Wait: let's also report isotropic 300 W / (4 pi d^2) alongside Lambertian F / (pi d^2)!
        rate_1m2_s = ((300.0 / (4.0 * math.pi * (dist_m**2))) * a_oa_quoted) / e_photon_500nm
        rate_100km_s = rate_1m2_s * 1.0e10
        t_snr10_continent_s = 100.0 / rate_100km_s  # 100 photons for shot-noise SNR = 10
        t_snr10_1m2_s = 100.0 / rate_1m2_s

        target_rows.append({
            "target": name,
            "distance_ly": dist_m / LY,
            "single_20AU_Rayleigh_res_m": res_single_m,
            "full_1000ly_array_res_m": res_array_m,
            "Fresnel_number_single_20AU": fresnel_num_single,
            "wavefront_sagitta_single_km": sagitta_single_km,
            "depth_of_focus_single_km": dof_single_km,
            "photon_rate_1m2_at_1e27m2_s": rate_1m2_s,
            "t_SNR10_100km_continent_s": t_snr10_continent_s,
            "t_SNR10_1m2_patch_s": t_snr10_1m2_s,
        })

    # Check OA's M31 benchmarks (3 yr for 1 m sunlit object; 10 s for 10 km sunlit object):
    d_m31 = 0.78 * MPC
    rate_1m2_m31 = ((300.0 / (4.0 * math.pi * (d_m31**2))) * a_oa_quoted) / e_photon_500nm
    photons_1m2_3yr_m31 = rate_1m2_m31 * (3.0 * YEAR)
    photons_10km_10s_m31 = (rate_1m2_m31 * 1.0e8) * 10.0
    baseline_for_1m_at_M31_ly = ((lam_opt * d_m31) / 1.0) / LY

    # Subluminal VLBI recording, metrology, & data-volume budget (without wormholes)
    light_delay_yr = 1000.0
    astro_pos_tol_nm = (0.1 * lam_opt) * 1.0e9  # lambda/10 = 50 nm!
    timing_sync_fs = (0.1 * lam_opt / C_LIGHT) * 1.0e15

    # 1. Radio/mm 8 GHz dual-pol 2-bit Nyquist baseband VLBI:
    bw_radio = 8.0e9
    rate_radio_station_bps = 2 * (2.0 * bw_radio) * 2  # 2 pol * 2 B Nyquist * 2 bits = 64 Gbps
    vol_radio_array_yr_bytes = (n_elem * rate_radio_station_bps * YEAR) / 8.0

    # 2. Optical heterodyne / channelized baseband across 450-550 nm (Delta nu = 1.21e14 Hz):
    bw_opt = C_LIGHT * (1.0 / 450.0e-9 - 1.0 / 550.0e-9)
    rate_opt_station_bps = 2 * (2.0 * bw_opt) * 2
    vol_opt_array_yr_bytes = (n_elem * rate_opt_station_bps * YEAR) / 8.0
    vol_opt_1000yr_buffer_bytes = vol_opt_array_yr_bytes * 1000.0
    # Mass of diamondoid atomic-vacancy memory (~1 bit per 100 carbon atoms = 2.0e-24 kg/bit) for 1000-yr buffer:
    storage_mass_1000yr_kg = (vol_opt_1000yr_bytes := vol_opt_1000yr_buffer_bytes) * 8.0 * 2.0e-24

    # 3. Photon-tagged sparse recording (timestamp + channel per detected photon! Much smarter for faint targets!):
    # Suppose observing a G2V star + exoplanet system at 1000 ly: host star (L_sun) delivers how many photons/s?
    # Even WITH starlight coronagraphic nulling (10^-8 suppression inside each 20 AU telescope!),
    # un-nulled star delivers ~1.1e18 photons/s across 10^27 m^2; nulled at 10^-8 delivers ~1.1e10 photons/s!
    # Tagging 128 bits per photon (fs timestamp + spectral bin) at 1.1e10 phot/s across array = 1.4e12 bps = 5.6e18 B/yr!
    vol_photon_tag_nulled_yr_bytes = (1.1e10 * 128.0 * YEAR) / 8.0

    return {
        "geometry_and_mass": {
            "n_elements": n_elem,
            "element_diameter_AU": 20.0,
            "single_element_area_m2": a_single,
            "total_geometric_area_m2": a_geom_total,
            "oa_quoted_area_m2": a_oa_quoted,
            "area_ratio_geom_to_oa": a_geom_total / a_oa_quoted,
            "implied_efficiency_if_reconciled": throughput_implied,
            "max_mean_density_kg_m3": rho_max_single,
            "max_shell_areal_density_kg_m2": areal_shell_max_kg_m2,
            "fraunhofer_distance_single_m": r_fraunhofer_single,
            "fraunhofer_over_hubble_radius": r_fraunhofer_single / r_hubble,
        },
        "m31_benchmarks": {
            "baseline_for_1m_resolution_ly": baseline_for_1m_at_M31_ly,
            "photon_rate_1m2_patch_s": rate_1m2_m31,
            "photons_1m2_in_3yr": photons_1m2_3yr_m31,
            "photons_10km_in_10s": photons_10km_10s_m31,
        },
        "subluminal_vlbi_budget": {
            "array_light_crossing_yr": light_delay_yr,
            "optical_path_metrology_nm": astro_pos_tol_nm,
            "clock_sync_tolerance_fs": timing_sync_fs,
            "radio_8GHz_station_Gbps": rate_radio_station_bps / 1.0e9,
            "radio_8GHz_array_bytes_per_yr": vol_radio_array_yr_bytes,
            "optical_100nm_station_Tbps": rate_opt_station_bps / 1.0e12,
            "optical_100nm_array_bytes_per_yr": vol_opt_array_yr_bytes,
            "optical_1000yr_buffer_bytes": vol_opt_1000yr_bytes,
            "atomic_memory_mass_for_1000yr_buffer_kg": storage_mass_1000yr_kg,
            "coronagraphic_quantum_photon_tagged_bytes_per_yr": vol_photon_tag_nulled_yr_bytes,
        },
        "targets": target_rows,
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    shells = solve_shellworld_buckling()
    dyson = solve_daidarabotchi_signature()
    argus = solve_argus_array()

    out_path = out_dir / "shells_dysons_argus.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(
            {
                "find_27_shellworld_buckling": shells,
                "find_67_daidarabotchi_megadyson": dyson,
                "find_35_argus_array": argus,
            },
            f,
            indent=2,
        )

    print("=== Finds #27, #67, #35 Summary ===")
    hnh = shells["hnh_canonical_10km"]
    print(f"#27 HNH (10 km): v_esc(5000m) = {hnh['v_esc_5000m_m_s']:.2f} m/s, 200m sandwich buckling margin = {hnh['oa_200m_sandwich_safety_margin_buckling']:.2f}x, max active diamondoid D = {shells['max_yield_limited_diameter_diamondoid_km']:.0f} km")
    print(f"#67 Daidarabotchi (z=0.69): D_C = {dyson['comoving_distance_Gly']:.2f} Gly, D_L = {dyson['luminosity_distance_Gly']:.2f} Gly, theta = {dyson['angular_diameter_mas']:.2f} mas, CMB excess = +{dyson['dT_obs_for_0p015K_rest_mK']:.2f} mK (+{dyson['contrast_150GHz_MJy_sr']:.2f} MJy/sr at 150 GHz)")
    print(f"#35 Argus Array: A_geom = {argus['geometry_and_mass']['total_geometric_area_m2']:.3e} m^2 ({argus['geometry_and_mass']['area_ratio_geom_to_oa']:.1f}x OA), optical VLBI = {argus['subluminal_vlbi_budget']['optical_100nm_array_bytes_per_yr']:.2e} B/yr (vs photon-tagged {argus['subluminal_vlbi_budget']['coronagraphic_quantum_photon_tagged_bytes_per_yr']:.2e} B/yr)")


if __name__ == "__main__":
    main()
