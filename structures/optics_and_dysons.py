"""Observed blackbody contrast and geometric delay budgets for two Orion's Arm finds.

Run with Python, SciPy, NumPy, and Astropy. All internal quantities are SI.
The default output is JSON on stdout.
"""
import json
from math import atan, exp, expm1, hypot, log, pi, sqrt

from astropy import units as u
from astropy.constants import L_sun
from astropy.cosmology import Planck18
from scipy.constants import Boltzmann as k_B
from scipy.constants import Planck as h
from scipy.constants import Stefan_Boltzmann as sigma
from scipy.constants import c
from scipy.integrate import quad


LY = u.lyr.to(u.m)
YEAR = u.yr.to(u.s)
JY = u.Jy.to(u.W / u.m**2 / u.Hz)


def planck(nu, temperature):
    """Specific intensity of a blackbody, including the Wien tail."""
    x = h * nu / (k_B * temperature)
    occupation = exp(-x) / -expm1(-x)
    return 2 * h * nu**3 / c**2 * occupation


def megadyson():
    z = 0.69
    diameter = 282.6 * LY
    area = pi * diameter**2
    luminosity = 19000 * L_sun.value
    t0 = Planck18.Tcmb0.to_value(u.K)
    t_cmb = (1 + z) * t0
    t_shell = (t_cmb**4 + luminosity / (area * sigma))**0.25
    da = Planck18.angular_diameter_distance(z).to_value(u.m)
    dl = Planck18.luminosity_distance(z).to_value(u.m)
    solid_angle = pi * (diameter / (2 * da))**2  # small apparent disk

    def contrast(nu):
        return planck(nu, t_shell / (1 + z)) - planck(nu, t0)

    # Integrate uniform-response observer bands in frequency, retaining Jy/sr.
    bands = []
    for center in (30, 100, 150, 217, 353, 545, 857):
        freq = center * 1e9
        mean = quad(lambda x: contrast(x * freq) / JY, 0.9, 1.1)[0] / 0.2
        bands.append(dict(center_GHz=center, mean_MJy_sr=mean / 1e6,
                          disk_nJy=mean * solid_angle * 1e9))
    # Illustrative *behind-shell*, observer-frame starlight nu I_nu in 450-550 nm.
    lo, hi = c / 550e-9, c / 450e-9
    optical_mean = -10e-9 * log(hi / lo) / (hi - lo) / JY
    # Spectrum integral over log frequency versus independent L/(4 pi D_L^2).
    flux = solid_angle * quad(lambda y: exp(y) * contrast(exp(y)),
                              log(1e6), log(1e14), epsabs=1e-22)[0]
    expected = luminosity / (4 * pi * dl**2)
    assert abs(flux / expected - 1) < 1e-7
    emitted_check = ((planck(169e9, t_shell) - planck(169e9, t_cmb))
                     / (1 + z)**3)
    assert abs(emitted_check / contrast(100e9) - 1) < 1e-10
    return dict(z=z, diameter_ly=diameter / LY, cmb_source_K=t_cmb, shell_K=t_shell,
                diameter_from_4p620K_ly=sqrt(luminosity / (pi * sigma * (4.620**4 - t_cmb**4))) / LY,
                excess_observer_mK=(t_shell / (1 + z) - t0) * 1000,
                angular_diameter_arcsec=diameter / da * u.rad.to(u.arcsec),
                diameter_if_at_1kpc_deg=2 * atan(diameter / (2 * u.kpc.to(u.m))) * u.rad.to(u.deg),
                luminosity_distance_Gly=dl / LY / 1e9, angular_diameter_distance_Gly=da / LY / 1e9,
                comoving_distance_Gly=Planck18.comoving_distance(z).to_value(u.Glyr),
                lookback_Gyr=Planck18.lookback_time(z).to_value(u.Gyr),
                bolometric_excess_W_m2=flux, centermonochromatic_100GHz_MJy_sr=contrast(100e9) / JY / 1e6,
                microwave_bands=bands, optical_mean_Jy_sr=optical_mean,
                optical_disk_nJy=optical_mean * solid_angle * 1e9)


def focus(label, diameter, distance, wavelength):
    """One filled aperture, or a phase reference at centre and a station at B/2."""
    r = diameter / 2
    # Differential path sqrt(d^2+r^2)-d. Direct subtraction loses many digits.
    sag = r**2 / (hypot(distance, r) + distance)
    tol = 0.1 * wavelength
    # d=(r^2-sag^2)/(2 sag). Invert for the more distant target at sag-tol.
    range_tol = tol / 2 * (1 + r**2 / (sag * (sag - tol)))
    h1, h2 = hypot(distance, r), hypot(distance + range_tol, r)
    recovered = (r**2 * range_tol * (1 + (2 * distance + range_tol) / (h1 + h2))
                 / ((h1 + distance) * (h2 + distance + range_tol)))
    assert abs(recovered / tol - 1) < 1e-12
    return dict(case=label, baseline_m=diameter, range_m=distance, center_edge_path_m=sag,
                center_edge_delay_s=sag / c, range_tolerance_m=range_tol,
                angle_tolerance_rad=tol / diameter, fringe_spacing_on_target_m=wavelength * distance / diameter)


def argus():
    stations, pol, bits = 8000, 2, 2
    element = 20 * u.au.to(u.m)
    wavelength = 500e-9
    m31 = 0.78 * u.Mpc.to(u.m)
    array = 1000 * LY
    geo = stations * pi * (element / 2)**2
    effective = 1e27
    baselines = stations * (stations - 1) // 2
    recording = []
    for label, bandwidth in (("radio", 8e9), ("optical 450-550 nm", c / 450e-9 - c / 550e-9)):
        rate = 2 * bits * pol * bandwidth
        annual = rate / 8 * stations * YEAR
        recording.append(dict(band=label, bandwidth_Hz=bandwidth, station_bit_s=rate,
                              array_bytes_year=annual, rolling_1000yr_bytes=annual * array / (c * YEAR),
                              full_polarization_complex_MAC_s=pol**2 * bandwidth * baselines))

    def photons(area, distance, collector):
        # Isotropic-equivalent luminosity 300 W/m^2 of projected, sunlit target.
        return (300 * area * collector / (4 * pi * distance**2)) / (h * c / wavelength)

    n1 = photons(1, m31, effective)
    # One filled element with the whole array's mean throughput. The continent
    # is an unresolved flux sum here. It spans many independent 1.93-m beams.
    n_continent = photons((1e6)**2, 1000 * LY, effective / stations)
    n_pixel = photons((1.22 * wavelength * 1000 * LY / element)**2,
                      1000 * LY, effective / stations)
    cases = [focus("20 AU at 1000 ly", element, 1000 * LY, wavelength),
             focus("one-metre fringe at M31", wavelength * m31 / 1.0, m31, wavelength),
             focus("1000 ly at M31", array, m31, wavelength)]
    return dict(effective_m2=effective, geometric_m2=geo, implied_efficiency=effective / geo,
                fraunhofer_scale_one_element_m=element**2 / wavelength,
                focus=cases, OPD_tolerance_m=0.1 * wavelength, clock_tolerance_s=0.1 * wavelength / c,
                m31_1m2_photons_s=n1, m31_1m2_counts_3yr=3 * YEAR * n1,
                m31_10km_square_counts_10s=1e8 * 10 * n1,
                one_element_continent_SNR10_source_only_s=100 / n_continent,
                one_element_rayleigh_pixel_SNR10_source_only_s=100 / n_pixel,
                baselines=baselines, max_geometric_delay_year=array / c / YEAR,
                recording=recording)


if __name__ == "__main__":
    print(json.dumps({"megadyson": megadyson(), "argus": argus()}, indent=2, allow_nan=False))
