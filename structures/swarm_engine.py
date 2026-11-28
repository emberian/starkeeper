"""Axial momentum delivered to a solar-mass star by wind deflectors and a nozzle.

All values are SI unless a field carries another unit. Run with --output DIR to
regenerate the tables. The trajectory experiment lives in swarm_formation.py.
"""
import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.constants import G, astronomical_unit as AU, c, elementary_charge, k as k_B, m_p, mu_0
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.stats import rice

GM = 1.3271244e20
M = GM / G
L = 3.828e26
R = 6.957e8
YEAR = 365.25 * 86400
LY = c * YEAR
VES = np.sqrt(2 * GM / R)
SIGMA_LIGHT = 2 * L / (4 * np.pi * c * GM)
NATURAL_MDOT = 2e-14 * M / YEAR
ALPHA = np.radians(3.0)
Q = np.cos(ALPHA)
FILL = 0.20
HALF_WIDTH_U = 0.004
ISOTROPIC_MOMENTUM = 1e18  # lifted feed, mdot*v_infinity in N
RADII = (0.4, 0.65, 1.0)
ETAS = (0.1, 0.2, 0.32)


def wind_profile(u, polar):
    """Normalized mass flux per steradian relative to isotropic mean."""
    return (1 + polar * u**2) / (1 + polar / 3)


def terminal_direction(position, velocity):
    """Outgoing Kepler hyperbola asymptote and periapse, using energy and LRL vector."""
    r = np.linalg.norm(position)
    h = np.cross(position, velocity)
    hnorm = np.linalg.norm(h)
    ecc_vector = np.cross(velocity, h) / GM - position / r
    ecc = np.linalg.norm(ecc_vector)
    if ecc <= 1 or hnorm == 0:
        raise ValueError('Escaping nonradial streamline required')
    peri = hnorm**2 / (GM * (1 + ecc))
    ehat = ecc_vector / ecc
    nhat = -ehat / ecc + np.sqrt(1 - ecc**-2) * np.cross(h / hnorm, ehat)
    return nhat, peri


def wind_geometry(r, u, v_inf):
    cylindrical = np.sqrt(1 - u**2)
    incoming = np.array([cylindrical, 0., u])
    local_speed = np.sqrt(v_inf**2 + 2 * GM / r)
    pos = incoming * r
    terminal_z, bend, periapses, voltage, rigidity = [], [], [], [], []
    for sign in (-1, 1):
        direction = np.array([sign * np.sin(ALPHA), 0., -Q])
        terminal, peri = terminal_direction(pos, local_speed * direction)
        terminal_z.append(terminal[2])
        periapses.append(peri if pos @ direction < 0 else r)
        bend.append(np.degrees(np.arccos(np.clip(-terminal[2], -1, 1))))
        turn = np.arccos(incoming @ direction)
        voltage.append(m_p * local_speed**2 * np.sin(turn / 2)**2 / (2 * elementary_charge))
        rigidity.append(m_p * local_speed * turn / elementary_charge)
    return dict(local_wind_m_s=local_speed, terminal_out_z=np.mean(terminal_z),
                max_terminal_angle_deg=max(bend), closest_gas_Rsun=min(periapses) / R,
                proton_mirror_V=max(voltage), sector_field_integral_T_m=max(rigidity))


def station(r_au, eta, beta, a, v_inf, wind_momentum, polar=0., statite=False):
    """Size the actuators and mass that fit a prescribed disjoint angular patch."""
    r = r_au * AU
    gravity = GM / r**2
    u = (eta * Q - a / gravity) / (1 - eta)
    if abs(u) >= 1:
        raise ValueError('Wind load exceeds axial holding gravity')
    s = np.sqrt(1 - u**2)
    if statite:
        beta = (1 - eta) / s
    omega2 = gravity / r * (1 - eta - beta * s)
    if omega2 < -1e-13 * gravity / r:
        raise ValueError('No inward radial force for a circular orbit')
    rays = wind_geometry(r, u, v_inf)
    vs = rays['local_wind_m_s']
    mdot = wind_momentum / v_inf
    profile = wind_profile(u, polar)
    incident_pressure = mdot * vs * profile / (4 * np.pi * r**2)
    wind_area_per_kg = eta * gravity / incident_pressure
    sail_area_per_kg = beta / SIGMA_LIGHT
    if wind_area_per_kg < s * sail_area_per_kg * (1 - 1e-12):
        raise ValueError('Projected sail must fit inside its upstream ion-deflecting aperture')
    # The sum is conservative even if both projected apertures are co-located.
    footprint_per_kg = wind_area_per_kg + s * sail_area_per_kg
    mass = 4 * np.pi * r**2 * HALF_WIDTH_U * FILL / footprint_per_kg
    capture = mass * wind_area_per_kg * profile / (4 * np.pi * r**2)
    wind_rate = capture * mdot
    local_axial = wind_rate * vs * (u + Q)
    terminal_axial = wind_rate * v_inf * (u - rays['terminal_out_z'])
    pull = mass * gravity * u
    wake = terminal_axial - local_axial
    thrust = pull + wake
    # A cylindrical specular normal preserves photon p_z. Check that the
    # reflected chief ray clears the stellar disk. Tables reef near the equator.
    reflected = np.array([-s, 0., u])
    radial = np.array([s, 0., u])
    closest_photon = r * np.linalg.norm(np.cross(radial, reflected)) if radial @ reflected < 0 else r
    if beta > 0 and closest_photon < 2 * R:
        raise ValueError('Finite-source back-illumination would require a radiation return term')
    if abs((thrust - (terminal_axial - mass * a)) / max(abs(local_axial), 1)) > 5e-13:
        raise ArithmeticError('Star/stream momentum did not close')
    return dict(radius_AU=r_au, eta=eta, beta=beta, sin_lat=u,
                period_years=2*np.pi / np.sqrt(omega2) / YEAR if not statite else None,
                swarm_kg=mass, captured_mdot_fraction=capture, captured_kg_s=wind_rate,
                sail_m2_kg=sail_area_per_kg, wind_m2_kg=wind_area_per_kg,
                ram_pressure_Pa=incident_pressure, magnetic_pressure_field_T=np.sqrt(2*mu_0*incident_pressure),
                local_wind_thrust_N=local_axial, gravity_pull_N=pull, gas_gravity_delta_N=wake,
                terminal_wind_delta_N=terminal_axial, wind_stellar_thrust_N=thrust,
                wind_stellar_N_kg=thrust / mass, closest_photon_Rsun=closest_photon/R if beta else None,
                **rays)


def mission(a, statite=False):
    loads = (.30, .33, .36) if statite else ETAS
    rows = [station(r, eta, 0.1, a, VES, ISOTROPIC_MOMENTUM, statite=statite)
            for r, eta in zip(RADII, loads)]
    mass = sum(row['swarm_kg'] for row in rows)
    stellar_wind = sum(row['wind_stellar_thrust_N'] for row in rows)
    direct = M * a - stellar_wind
    nozzle_mdot = direct / VES  # axial nozzle v_infinity, no spread
    lifted = ISOTROPIC_MOMENTUM / VES + nozzle_mdot
    power = lifted * (VES**2 / 2 + GM / R)
    duration = np.sqrt(2 * LY / a)
    summary = dict(a_m_s2=a, geometry='statite' if statite else 'orbit', swarm_kg=mass,
                   star_thrust_N=M*a, wind_stellar_N=stellar_wind,
                   wind_stellar_fraction=stellar_wind / (M * a), wind_stellar_N_kg=stellar_wind / mass,
                   total_star_N_per_collimator_kg=M*a/mass,
                   direct_nozzle_N=direct, direct_nozzle_fraction=direct / (M*a),
                   total_lift_kg_s=lifted, minimum_lift_power_W=power, minimum_Lsun=power/L,
                   years_to_1ly_from_rest=duration/YEAR,
                   fixed_epoch_mass_loss_fraction_over_trip=lifted*duration/M)
    # Example mission-level mass denominator: an assumed all-in conversion plant
    # rated in watts of delivered lift power per kg. This includes its energy
    # source, thermal rejection and delivery train; hardware data do not fix it.
    summary['net_N_per_all_installed_kg_at_1kW_per_kg'] = M*a/(mass + power/1e3)
    summary['net_N_per_all_installed_kg_at_100kW_per_kg'] = M*a/(mass + power/1e5)
    return rows, summary


@dataclass(frozen=True)
class Hardware:
    name: str
    sail_kg_m2: float
    deflector_kg_m2: float  # per projected effective radial aperture
    wind_area_per_sail_area: float
    bus_mass_fraction: float = 0.20

    @property
    def total_kg_per_sail_m2(self):
        return (self.sail_kg_m2 + self.wind_area_per_sail_area*self.deflector_kg_m2) / (1-self.bus_mass_fraction)


HARDWARE = (Hardware('solid ion-reflector panels', .02, .020, 1),
            Hardware('magnetic sector array', .005, .0005, 10),
            Hardware('electrostatic grid', .010, .0001, 50))


def technology(hardware, v_inf, momentum, polar):
    """Single populated belt at 0.65 AU. All stellar thrust is wind-coupled."""
    r_au = 0.65
    r = r_au * AU
    gravity = GM/r**2
    speed_ratio = np.sqrt(1 + 2 * GM / (r*v_inf**2))
    sigma = hardware.total_kg_per_sail_m2
    area_per_kg = hardware.wind_area_per_sail_area / sigma
    eta_unthrottled = momentum * speed_ratio * area_per_kg / (4*np.pi*GM)
    def equilibrium(a):
        def eta_at(u):
            return min(0.32, eta_unthrottled * wind_profile(u, polar))
        def balance(u):
            eta = eta_at(u)
            return (1-eta)*u - eta*Q + a/gravity
        u = brentq(balance, -.001, .6, xtol=1e-16)
        eta = eta_at(u)
        # Near the equator a cylindrical mirror would shine back on the Sun.
        # Spin the specular sail edge-on there (all installed mass is retained).
        beta = SIGMA_LIGHT / sigma if 2*abs(u)*np.sqrt(1-u**2)*r > 2*R else 0.
        # Use *installed* collector/deflector envelope to set fleet capacity,
        # including reefed or throttled apertures and support mass.
        row = station(r_au, eta, beta, a, v_inf, momentum, polar)
        installed = area_per_kg + np.sqrt(1-u**2) / sigma
        active = row['wind_m2_kg'] + np.sqrt(1-u**2)*row['sail_m2_kg']
        scale = active / installed
        for name in ('swarm_kg', 'captured_mdot_fraction', 'captured_kg_s', 'local_wind_thrust_N',
                     'gravity_pull_N', 'gas_gravity_delta_N', 'terminal_wind_delta_N', 'wind_stellar_thrust_N'):
            row[name] *= scale
        return row
    # Equate the star's force to M*a even for the wind-only example.
    a = brentq(lambda a: equilibrium(a)['wind_stellar_thrust_N']/M - a, 0, 1e-10, xtol=1e-30)
    row = equilibrium(a)
    return dict(hardware=hardware.name, sigma_optical_kg_m2=hardware.sail_kg_m2,
                sigma_wind_kg_m2=hardware.deflector_kg_m2, installed_Awind_over_Asail=hardware.wind_area_per_sail_area,
                all_up_kg_per_optical_m2=sigma, polar_alpha=polar, wind_terminal_momentum_N=momentum,
                a_m_s2=a, active_wind_area_fraction=row['wind_m2_kg']/area_per_kg, **row)


def broad_belt(a):
    """Fully populated ideal 0.65 AU belt, independently loaded rings, no direct nozzle."""
    r = .65 * AU
    g = GM/r**2
    u_min, u_max = .15, .80
    vr = np.sqrt(1 + 2*GM/(r*VES**2))
    # Distribution normalized to all the incoming isotropic terminal momentum W.
    mass_per_N = quad(lambda u: .5 * vr*(u + Q)/(g*u+a), u_min, u_max)[0]
    far_per_N = quad(lambda u: .5*(u - wind_geometry(r,u,VES)['terminal_out_z']),
                     u_min, u_max)[0]
    coupled = far_per_N - a*mass_per_N
    wind_feed = M*a/coupled
    # Keep each optical collector to 1% of the effective wind area per kg.
    # This also checks that the transverse circular frequency stays real.
    min_radial_margin = 1.
    for u in np.linspace(u_min, u_max, 128):
        eta = (u+a/g)/(u+Q)
        mass_per_area = wind_feed * vr / (4*np.pi*GM*eta)
        beta = .01 * SIGMA_LIGHT / mass_per_area
        min_radial_margin = min(min_radial_margin, 1 - eta - beta*np.sqrt(1-u**2))
    if min_radial_margin <= 0:
        raise ArithmeticError('Unbound broad-belt ring')
    return dict(a_m_s2=a, radius_AU=.65, u_min=u_min, u_max=u_max,
                solid_angle_fraction=.5*(u_max-u_min), angular_thrust_efficiency=coupled,
                all_up_ring_kg=wind_feed*mass_per_N,
                wind_stellar_N_per_kg=coupled/mass_per_N, direct_nozzle_fraction=0.,
                isotropic_lift_kg_s=wind_feed/VES, minimum_Lsun=wind_feed*VES/L,
                min_omega2_over_Kepler2=min_radial_margin)


def streamline_check():
    """Finite-distance velocity from direct ballistic integration vs conic asymptote."""
    r = .4*AU
    u = station(.4, .1, .1, 2e-8, VES, ISOTROPIC_MOMENTUM)['sin_lat']
    initial_r = np.array([np.sqrt(1-u**2), 0., u])
    initial_n = np.array([-np.sin(ALPHA), 0., -Q])
    mu = GM/(r*VES**2)
    initial_v = np.sqrt(1+2*mu)*initial_n
    def rhs(t, state):
        x = state[:3]
        return np.r_[state[3:], -mu*x/np.linalg.norm(x)**3]
    sol = solve_ivp(rhs, (0., 2e3), np.r_[initial_r, initial_v],
                    method='DOP853', rtol=2e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    end = sol.y[:, -1]
    numer = end[3:]/np.linalg.norm(end[3:])
    analytic, _ = terminal_direction(initial_r*r, initial_v*VES)
    difference = np.arctan2(np.linalg.norm(np.cross(analytic, numer)), np.dot(analytic, numer))
    return dict(finite_radius_AU=np.linalg.norm(end[:3])*r/AU,
                finite_to_asymptotic_angle_rad=difference)


def warm_wind(v_inf):
    """Cone throughput with *unfiltered* Gaussian transverse proton velocities."""
    rms_angle = np.sqrt(k_B*1e5/m_p)/v_inf
    return dict(terminal_m_s=v_inf, proton_temperature_K=1e5, one_axis_rms_deg=np.degrees(rms_angle),
                fraction_in_3deg_for_on_axis_beam=rice.cdf(ALPHA, 0., scale=rms_angle),
                fraction_in_3deg_for_3deg_fan=rice.cdf(ALPHA, ALPHA/rms_angle, scale=rms_angle))


def write_csv(path, rows):
    with path.open('w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='write reproducible CSV and JSON results')
    parser.add_argument('--formation', type=int, nargs='?', const=2010, metavar='OUTER_ORBITS',
                        help='also integrate both physical formation cases (default 2010 outer orbits)')
    args = parser.parse_args()
    if args.formation is not None and args.formation < 1:
        parser.error("formation orbit count must be positive")
    rows, missions = [], []
    for statite in (False, True):
        for a in (3e-10, 2e-8):
            stations, summary = mission(a, statite)
            rows.extend(dict(a_m_s2=a, geometry=summary['geometry'], **st) for st in stations)
            missions.append(summary)
    tech = [technology(hw, v, flux, polar) for v, flux in
            [(4e5, NATURAL_MDOT*4e5), (VES, ISOTROPIC_MOMENTUM)]
            for polar in (0., 3.) for hw in HARDWARE]
    a_nat = NATURAL_MDOT*4e5 / M
    data = dict(ballistic_check=streamline_check(), warm_wind=[warm_wind(v) for v in (4e5, VES)],
                natural_all_wind_ceiling_N=M*a_nat, natural_all_wind_ceiling_m_s2=a_nat,
                natural_1ly_ceiling_years=np.sqrt(2*LY/a_nat)/YEAR, solar_power_max_nozzle_N=L/VES,
                exhaust_optimum_m_s=VES, missions=missions, broad_belts=[broad_belt(a) for a in (3e-10, 2e-8)])
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        write_csv(args.output/'swarm_balance_rings.csv', rows)
        write_csv(args.output/'swarm_balance_technologies.csv', tech)
        (args.output/'swarm_balance.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    if args.formation is not None:
        if __package__:
            from .swarm_formation import run
        else:
            from swarm_formation import run
        formation = run(orbit_count=args.formation)
        if args.output:
            (args.output/'swarm_formation.json').write_text(json.dumps(formation, indent=2, allow_nan=False)+'\n')
        else:
            data['formation'] = formation
    print(json.dumps(data, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
