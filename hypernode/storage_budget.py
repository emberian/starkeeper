"""Energy conservation, cryostat sizing, and exposed para-H2 recession in SI units."""
from math import exp, pi, sqrt, log1p
from pathlib import Path
import csv

from scipy import constants as c
from scipy.integrate import quad
from scipy.optimize import brentq

MS = 1.988e30
LS = 3.828e26
YR = 31557600.
T_END = 1.e13*YR
M_H2 = 2.01588*c.atomic_mass
T_BG = 2.7255
RHO_ICE = 86.
L_SUB = 91.5*c.k/M_H2  # Walker & Wardle Eq. 5
H0 = 67.4e3/(1e6*c.parsec)
OL = 0.685
H_LAMBDA = H0*sqrt(OL)
F_CR = pi*2.63e-6  # Walker & Wardle Appendix C: fully absorbed hemispheric flux


def thermal_flux(temperature):
    """Hertz–Knudsen impingement on a planar surface at saturation, kg/m2/s."""
    p_sat = (c.k*temperature*(2*pi*M_H2*c.k*temperature)**1.5
             / c.h**3 * exp(-91.5/temperature))
    return p_sat*sqrt(M_H2/(2*pi*c.k*temperature))


def depth_loss(cr_fraction, emissivity):
    """Upper escape rate at unit accommodation, zero back pressure and gravity.

    time is integrated in log(scale factor); stopping at log(a)=35 changes
    the CMB-dependent part by less than 1e-56 of its initial heat flux.
    The remaining interval is integrated analytically at the asymptotic rate.
    """
    def recession(log_a):
        t_bg = T_BG*exp(-log_a)
        heating = emissivity*c.sigma*t_bg**4 + cr_fraction*F_CR
        if heating < 1e-50:
            return 0.
        def residual(t_s):
            return emissivity*c.sigma*t_s**4 + L_SUB*thermal_flux(t_s) - heating
        t_s = brentq(residual, 1.e-15, max(1., (heating/(emissivity*c.sigma))**0.25)*1.001)
        return thermal_flux(t_s)/RHO_ICE

    def dt_dloga(x):
        return 1/(H0*sqrt(OL + (1-OL)*exp(-3*x)))

    t_early = quad(dt_dloga, 0, 35)[0]
    delta_r = quad(lambda x: recession(x)*dt_dloga(x), 0, 35, epsabs=1.e-8)[0]
    return delta_r + (T_END-t_early)*recession(35)


def write_budget():
    rows = []
    def emit(name, value, unit):
        rows.append((name, f"{value:.9g}", unit))
    for name, efficiency in [('pure_H', 0.007), ('X070', 0.0049),
                             ('Schwarzschild', 1-sqrt(8/9)), ('Thorne', 0.30),
                             ('conversion', 1.0)]:
        emit(name+'_10Tyr_ceiling', efficiency*MS*c.c**2/T_END/LS, 'Lsun')
        emit(name+'_Lsun_feed', LS/(efficiency*c.c**2), 'kg/s')
        emit(name+'_Lsun_duration', efficiency*MS*c.c**2/LS/YR, 'yr')
    emit('Lsun_required_efficiency', LS*T_END/(MS*c.c**2), '1')
    emit('OA_fuel_Lsun_required_efficiency', LS*T_END/(1.9e30*c.c**2), '1')
    for name, power in [('solar',LS),('fleet',0.003*LS)]:
        for temp in [5,10,30,300]:
            area = power/(c.sigma*(temp**4-T_BG**4))
            emit(f'{name}_radiator_{temp}K', sqrt(area/(4*pi))/c.au, 'AU')
    emit('max_live_100W_chips_per_Lsun', LS/100, 'chips')
    emit('chip_mass_inventory_live_fraction', LS/100*0.352e-3/2e28, '1')
    emit('free_vacuum_cmb_ice_recession', thermal_flux(T_BG)*YR/RHO_ICE, 'm/yr')
    emit('cmb_only_energy_bound', c.sigma*T_BG**4/(4*H_LAMBDA*L_SUB*RHO_ICE), 'm')
    for frac in [0, 0.01, 1]:
        for eps in [0.01, 1]:
            emit(f'ice_recession_cr{frac:g}_eps{eps:g}', depth_loss(frac,eps), 'm')
    temp, radius, specific_strength = 20., 1e5, 1.e7
    emit('H2_wall_mass_ratio', 3*c.k*temp/(2*M_H2*specific_strength), '1')
    emit('H2_hole_fraction_99pct', -log1p(-.01)*radius/
         (3*T_END*sqrt(c.k*temp/(2*pi*M_H2))), '1')
    pair_mass = MS/16
    r_bd = .10*6.957e8
    emit('pair_hardening_energy', c.G*pair_mass**2*(1/(4*r_bd)-1/(2*.020*c.au)), 'J')
    emit('brown_dwarf_surface_potential', c.G*pair_mass/r_bd, 'J/kg')
    emit('Jupiter_surface_potential', c.G*1.898e27/6.9911e7, 'J/kg')
    with Path('storage_budget.csv').open('w',newline='') as file:
        writer = csv.writer(file)
        writer.writerow(('quantity','value','unit'))
        writer.writerows(rows)


if __name__ == '__main__':
    write_budget()
