"""Direct controlled wind-deflector orbits in a translating stellar frame.

Run with Python, NumPy, SciPy, REBOUND 5 and a C compiler. The C callback only
evaluates physical forces. The direct integrator is REBOUND IAS15. Both the
feedback gains and the independently averaged orbits use SciPy linear algebra.
"""

import argparse
import ctypes
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import rebound
from scipy.constants import astronomical_unit as AU
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import eigvals, expm, solve, solve_continuous_are

if __package__:
    from . import swarm_engine as engine
else:
    import swarm_engine as engine

GM = engine.GM
T0 = (AU**3 / GM)**0.5
G0 = GM / AU**2
V0 = AU / T0
VINF = engine.VES
ESC = 2 * GM / (VINF**2 * AU)
CONE = engine.ALPHA
Q = engine.Q
BETA = 0.10
RADII = np.array(engine.RADII)
ETA = np.array(engine.ETAS)
BAND_DU = engine.HALF_WIDTH_U
SECTORS = 64
GUST = .01
SIGMA_POSITION = 10.                # m per cylindrical Cartesian channel
SIGMA_DOPPLER = 1e-5                # m/s per channel
SIGMA_ACCEL = 2e-10                 # m/s^2 per axial proper-acceleration sample
ACCEL_BIAS = 2e-12                  # common m/s^2 bias
SENSOR_SEED = 71


def natural(R, z, radius, eta):
    """Nominal, nonrotating radial and axial accelerations, in code units."""
    r = (R**2 + z**2)**.5
    wind = eta / r**2 * ((1 + ESC/r) / (1 + ESC/radius))**.5
    radial = -R/r**3 + wind*R/r + BETA/r**2*(R/r)**2
    axial = -z/r**3 + wind*(z/r+Q)
    return np.array([radial, axial])


def latitude(radius, eta, a):
    return (eta*Q - a*radius**2) / (1-eta)


def orbit(radius, eta, a=0.):
    u = latitude(radius, eta, a)
    R, z = radius*np.sqrt(1-u**2), radius*u
    n = np.sqrt((1-eta-BETA*np.sqrt(1-u**2))/radius**3)
    return R, z, n


def field_jacobian(radius, eta):
    R, z, n = orbit(radius, eta)
    eps = 1e-25
    # Complex-step derivative at (R,z) avoids differencing nearly balanced forces.
    J = np.column_stack((natural(R+1j*eps, z, radius, eta).imag/eps,
                         natural(R, z+1j*eps, radius, eta).imag/eps))
    return R, z, n, J


def design(radius, eta, dt):
    """LQR in a frame rotating at n; x/r and v/(nr) condition the ARE."""
    R, z, n, J = field_jacobian(radius, eta)
    A = np.zeros((6, 6))
    A[:3, 3:] = np.eye(3)
    A[3, [0, 2]] = (J[0]+[n*n, 0])/n**2
    A[5, [0, 2]] = J[1]/n**2
    A[3, 4], A[4, 3] = 2., -2.
    B = np.vstack((np.zeros((3, 3)), np.eye(3)))
    P = solve_continuous_are(A, B, np.diag([4., 4., 4., 1., 1., 1.]), np.eye(3))
    gain = B.T @ P
    augmented = np.zeros((9, 9))
    augmented[:6, :6], augmented[:6, 6:] = A, B
    hold = expm(augmented*n*dt)
    closed = hold[:6, :6] - hold[:6, 6:] @ gain
    poles = np.abs(eigvals(closed))
    # At fixed angular momentum h=R^2*n, d(h^2/R^3)/dR=-3 n^2.
    J[0, 0] -= 3*n*n
    return gain, float(max(poles)), J


def initialize(force_library, a_si, weather, perturbed, epsilon):
    radius = np.repeat(RADII, 2)
    eta = np.repeat(ETA, 2)
    phase = np.tile([0., np.pi], 3) + np.repeat([0., .3, .7], 2)
    R, z, n = orbit(radius, eta)
    sim = rebound.Simulation()
    sim.G = 1.
    sim.integrator = 'ias15'
    sim.integrator.epsilon = epsilon
    sim.add(m=1.)
    for index in range(len(radius)):
        direction = (-1)**index
        R0 = R[index] + (25e3/AU*direction if perturbed else 0.)
        z0 = z[index] + (8e3/AU*direction if perturbed else 0.)
        vr = .002/V0*direction if perturbed else 0.
        c, s = np.cos(phase[index]), np.sin(phase[index])
        sim.add(x=R0*c, y=R0*s, z=z0,
                vx=vr*c-n[index]*R[index]*s, vy=vr*s+n[index]*R[index]*c)
    # No mutual point-gravity among tracers, which represent distinct sectors.
    sim.N_active = 1
    sail = np.tile([BETA, 1., 0., 0.], (len(radius), 1))
    ptr = ctypes.POINTER(ctypes.c_double)
    force_library.formation_setup.argtypes = [ptr]*3 + [ctypes.c_double]*4
    force_library.formation_setup(radius.ctypes.data_as(ptr), eta.ctypes.data_as(ptr),
                                 sail.ctypes.data_as(ptr), a_si/G0, Q, ESC, weather)
    sim.additional_forces = ctypes.cast(force_library.formation_force, ctypes.c_void_p).value
    return sim, radius, eta, phase, R, z, n, sail


def read(sim, buffer, phase, n):
    sim.serialize_particle_data(xyzvxvyvz=buffer)
    x, y, z, vx, vy, vz = buffer[1:].T
    c, s = np.cos(phase+n*sim.t), np.sin(phase+n*sim.t)
    X, Y = x*c + y*s, y*c - x*s
    # Measurement axes rotate with the reference ephemeris.
    return np.array([X, Y, z, vx*c+vy*s+n*Y, vy*c-vx*s-n*X, vz]).T


def axial_inertial(truth, measured, radius, eta, sail, t, weather):
    """Synthetic true proper force plus gravity inferred from a noisy position."""
    R, z = np.hypot(truth[:, 0], truth[:, 1]), truth[:, 2]
    r = np.hypot(R, z)
    norm_wind = eta/r**2 * np.sqrt((1+ESC/r)/(1+ESC/radius))
    gust = 1 + weather*np.sin(1.73*t+.8*radius)
    incidence = (R*sail[:, 1]+z*sail[:, 3])/r
    ranged_gravity = -measured[:, 2]/np.linalg.norm(measured[:, :3], axis=1)**3
    return (ranged_gravity + norm_wind*gust*(z/r+Q)
            + sail[:, 0]*np.maximum(incidence, 0.)**2*sail[:, 3]/r**2)


def steer(controls, measured, radius, eta, n, gain, a_hat):
    X, Y, z = measured[:, :3].T
    R = np.hypot(X, Y)
    r = np.hypot(R, z)
    Rref, zref, nref = orbit(radius, eta, a_hat)
    error = measured.copy()
    error[:, 0] -= Rref
    error[:, 2] -= zref
    error[:, :3] /= radius[:, None]
    error[:, 3:] /= (n*radius)[:, None]
    trim = -np.einsum('ijk,ik->ij', gain, error)*(n*n*radius)[:, None]
    # Keep the published clock phase as the estimated displaced latitude moves.
    trim[:, 0] += (nref*nref-n*n)*Rref
    target = np.column_stack(((X*trim[:, 0]+Y*trim[:, 1])/R,
                              (X*trim[:, 1]-Y*trim[:, 0])/R, trim[:, 2]))
    target[:, 0] += BETA/r**2*(R/r)**2
    magnitude = np.linalg.norm(target, axis=1)
    normal = target / magnitude[:, None]
    tilt = np.arccos(np.clip(normal[:, 0], -1, 1))
    incidence = normal[:, 0]*R/r + normal[:, 2]*z/r
    aperture = magnitude*r**2/np.maximum(1e-6, incidence)**2
    # Hardware has twofold nominal area and a +/-10 degree tilt stop.
    if np.any(tilt > np.deg2rad(10)) or np.any(aperture > 2*BETA):
        raise RuntimeError('requested sail vector lies outside installed authority')
    controls[:, 0] = aperture
    controls[:, 1:] = normal
    return np.linalg.norm(trim, axis=1), tilt, aperture/BETA


def run_control(lib, a_si, turns, samples, epsilon):
    sim, radius, eta, phase, R, z, n, controls = initialize(lib, a_si, GUST, True, epsilon)
    period = 2*np.pi/n
    ticks = int(np.ceil(turns*max(period) / (min(period)/samples)))
    dt = turns*max(period)/ticks
    designs = [design(r, e, dt) for r, e in zip(RADII, ETA)]
    gain = np.repeat([d[0] for d in designs], 2, axis=0)
    rng = np.random.default_rng(SENSOR_SEED)
    buffer = np.empty((sim.N, 6))
    old_v = old_acc = a_hat = 0.
    alpha = -np.expm1(-dt/(0.6*min(period)))
    error2 = np.zeros(3)
    counts = 0
    max_position = max_speed_error = max_trim = max_tilt = 0.
    min_aperture, max_aperture, accel_sum = 1., 1., 0.
    impulse = 0.
    captures = {}
    nozzle_angle = np.pi
    # All three rings have two antipodal instrumented tracers.
    true_R, true_z, _ = orbit(radius, eta, a_si/G0)
    for k in range(ticks+1):
        if k:
            sim.integrate((k-.5)*dt)
            midpoint = read(sim, buffer, phase, n)
            mid_measure = midpoint.copy()
            mid_measure[:, :3] += rng.normal(0., SIGMA_POSITION/AU, (6, 3))
            mid_noise = (rng.normal(0., SIGMA_ACCEL, 6)+ACCEL_BIAS)/G0
            acc_middle = axial_inertial(midpoint, mid_measure, radius, eta, controls, sim.t, GUST)+mid_noise
            sim.integrate(k*dt)
        truth = read(sim, buffer, phase, n)
        err = truth[:, :3] - np.column_stack((true_R, 0.*true_R, true_z))
        speed_error = np.linalg.norm(truth[:, 3:], axis=1)
        max_position = max(max_position, np.max(np.linalg.norm(err, axis=1)))
        max_speed_error = max(max_speed_error, np.max(speed_error))
        nozzle_angle = min(nozzle_angle, np.min(np.arctan2(np.hypot(truth[:,0],truth[:,1]), -truth[:,2])))
        measured = truth.copy()
        measured[:, :3] += rng.normal(0., SIGMA_POSITION/AU, (6, 3))
        measured[:, 3:] += rng.normal(0., SIGMA_DOPPLER/V0, (6, 3))
        # At a command boundary the accelerometer is read on each side of the
        # sail switch. The previous command drove the entire preceding interval.
        read_noise = (rng.normal(0., SIGMA_ACCEL, 6)+ACCEL_BIAS)/G0
        acc_before = axial_inertial(truth, measured, radius, eta, controls, sim.t, GUST)+read_noise
        v = measured[:, 5]
        available = a_hat  # prior packet has had a full tick to reach all sectors
        if k:
            sample = np.mean((old_acc + 4*acc_middle + acc_before)/6-(v-old_v)/dt)
            a_hat += alpha*(sample-a_hat)
        applied, tilt, aperture = steer(controls, measured, radius, eta, n, gain, available)
        old_acc = axial_inertial(truth, measured, radius, eta, controls, sim.t, GUST)+read_noise
        old_v = v.copy()
        max_trim = max(max_trim, max(applied))
        max_tilt = max(max_tilt, max(tilt))
        min_aperture = min(min_aperture, min(aperture))
        max_aperture = max(max_aperture, max(aperture))
        if k < ticks:
            impulse += np.mean(applied)*dt
        if sim.t >= 10*max(period):
            error2 += np.mean(err**2, axis=0)
            accel_sum += (a_hat*G0-a_si)**2
            counts += 1
        if k in (0, min(ticks, samples), min(ticks, 5*samples), ticks):
            captures[str(k)] = a_hat*G0
    # Conservative sample-to-sample enclosure. A path with |relative x''|<=A
    # differs from its endpoint chord by at most A*dt^2/8. Use inertial
    # position relative to the CIRCULAR reference. Closing a 0.02-AU tube
    # bounds gravity, wind, full-aperture photons and reference centripetal
    # curvature everywhere within that tube (first-exit argument).
    tube_trial = .02
    lower_r = RADII - tube_trial
    acc_bound = ((1+2*(1+GUST)*ETA*np.sqrt((1+ESC/lower_r)/(1+ESC/RADII))+2*BETA)
                 / lower_r**2 + a_si/G0 + n[::2]**2*RADII)
    initial_v_bound = max_speed_error + n[::2]*max_position
    forward_bound = max_position + initial_v_bound*dt + acc_bound*dt**2/2
    if max(forward_bound) >= tube_trial:
        raise RuntimeError('failed one-sided first-exit bound on acceleration')
    tube = max_position + acc_bound*dt**2/8
    vstop = max_speed_error + n[::2]*max_position + acc_bound*dt/2
    clear = plume_geometry(true_R[::2], true_z[::2], n[::2], tube, vstop)
    return dict(a_star_m_s2=a_si, duration_years=sim.t*T0/(365.25*86400),
                revolutions_by_ring=(sim.t/period[::2]).tolist(), ticks=ticks,
                sample_interval_hours=dt*T0/3600, sail_tilt_max_deg=np.rad2deg(max_tilt),
                sail_aperture_ratio_range=[min_aperture,max_aperture],
                trim_peak_m_s2=max_trim*G0, mean_trim_delta_v_m_s_per_year=impulse*V0/(sim.t*T0/(365.25*86400)),
                max_sample_tracking_error_m=max_position*AU, max_rotating_speed_m_s=max_speed_error*V0,
                rms_steady_cartesian_m=(np.sqrt(error2/counts)*AU).tolist() if counts else None,
                steady_accel_estimate_rmse_m_s2=np.sqrt(accel_sum/counts) if counts else None,
                estimated_acceleration_m_s2_at_ticks=captures,
                min_sample_angle_from_minus_z_deg=np.rad2deg(nozzle_angle),
                sampled_closed_loop_spectral_radii=[d[1] for d in designs],
                intersample_tube_AU=tube.tolist(), plume=clear)


def plume_geometry(R, z, n, tube, vstop):
    # A 5° envelope allows 2° of solar bending, verified separately below.
    # The radial/height intervals include full ±du bands at fixed launch r.
    u = z/RADII
    rlo = RADII*np.sqrt(1-(u+BAND_DU)**2) - tube
    rhi = RADII*np.sqrt(1-(u-BAND_DU)**2) + tube
    zlo, zhi = z - BAND_DU*RADII - tube, z + BAND_DU*RADII + tube
    margin = []
    for j in range(len(R)):
        for i in range(len(R)):
            if i == j or zlo[i] > zhi[j]:
                continue
            spread = (zhi[j]-zlo[i])*np.tan(np.deg2rad(5.))
            gap = max(rlo[i]-rhi[j], rlo[j]-rhi[i], 0.) - spread
            margin.append(gap)
    # Populate one azimuthal row of 64 equal longitude sectors per ring.
    # Each sector occupies at most 20% of one pitch in azimuth. Its aperture
    # fills the latitude band. Motion during the longest same-ring beam flight
    # is included along with both source and receiver tracking envelopes.
    dz = zhi-zlo
    flight = dz / ((VINF/V0)*np.cos(np.deg2rad(5.)))
    free_angle = (2*np.pi/SECTORS*(1-engine.FILL) - n*flight
                  - 2*np.arcsin(np.minimum(1., tube/rlo)))
    same_ring = 2*rlo*np.sin(free_angle/2) - dz*np.tan(np.deg2rad(5.))
    # Minimum angle from the south axis, including finite bands.
    central = np.min(np.arctan2(rhi, -zlo))
    # The two meridional streams leave the starward face of a thin spherical
    # outlet. They travel inward throughout the latitude band faster than a
    # moving source surface can overtake them. The azimuthal reference orbital
    # motion has zero spherical-radial component on the reference sphere.
    maxR = rhi + dz*np.tan(np.deg2rad(5.))
    min_lat = np.arctan2(zlo, maxR)
    cone_with_bend = CONE + np.deg2rad(ray_deflection_bound(u))
    # Inertial velocity of a tracking error plus radial projection of
    # nominal tangential velocity when the actual radius vector is displaced.
    closing = VINF*np.sin(min_lat-cone_with_bend) - (vstop+n*R*tube/(RADII-tube))*V0
    if min(margin)<=0 or central<=CONE or min(same_ring)<=0 or min(closing)<=0:
        raise ValueError('failed finite-plume clearance enclosure')
    return dict(own_outlet_radial_clearance_rate_lower_m_s=closing.tolist(),
                min_nozzle_cone_margin_deg=float(np.rad2deg(central)-3.),
                distinct_ring_plume_gap_AU=float(min(margin)),
                same_ring_neighbor_gap_AU=same_ring.tolist(),
                representative_sector_layout=SECTORS,
                exposed_operating_elements_fraction=0.)


def coupling(case):
    """Bound the constant-nozzle approximation under the measured excursions."""
    a = case['a_star_m_s2']
    R, z, _ = orbit(RADII, ETA, a/G0)
    u = z/RADII
    tube = np.array(case['intersample_tube_AU'])
    band_angle = np.maximum(np.arcsin(u+BAND_DU)-np.arcsin(u),
                            np.arcsin(u)-np.arcsin(u-BAND_DU))
    displacement = (tube + 2*RADII*np.sin(band_angle/2))*AU
    radius = RADII*AU
    rmin = radius-displacement
    rows = [engine.station(r,e,BETA,a,VINF,engine.ISOTROPIC_MOMENTUM)
            for r,e in zip(RADII, ETA)]
    mass = np.array([row['swarm_kg'] for row in rows])
    # Spectral norm of the monopole gravity gradient is 2 GM/r^3.
    gravity_delta = 2*mass*GM*displacement/rmin**3
    rhi = RADII*np.sqrt(1-(u-BAND_DU)**2)+tube
    zlo, zhi = z-RADII*BAND_DU-tube, z+RADII*BAND_DU+tube
    min_lat = np.arctan2(zlo, rhi)
    tilt = np.deg2rad(case['sail_tilt_max_deg'])
    star_angle = np.arcsin(engine.R/rmin)
    # Two angular stellar radii account for the field of incident directions
    # and the extended disk the reflected ray could hit on its return.
    photon_disk_margin = 2*(min_lat-tilt-star_angle)
    if min(photon_disk_margin) <= 0:
        raise ValueError('finite-source photon return requires additional star force')
    aperture = case['sail_aperture_ratio_range'][1]*BETA
    photon_axial = mass*aperture*GM/rmin**2*np.sin(tilt)
    nominal_area = mass*np.array([row['sail_m2_kg'] for row in rows])
    power0 = np.sum(engine.L/(4*np.pi*radius**2)*nominal_area*np.sqrt(1-u**2))
    power_upper = np.sum(engine.L/(4*np.pi*rmin**2)*nominal_area*aperture/BETA)

    # Bound gravity from the difference between outgoing redirected parcels and
    # the hypothetical undisturbed radial gas. Bound each age separately so
    # an arbitrary time-dependent source rate below mdot_upper is admissible.
    upper_u = (zhi*AU)/rmin
    hmin = rmin*VINF*(np.sqrt(1-upper_u**2)*Q-upper_u*np.sin(CONE))
    peri = hmin**2/(GM+np.sqrt(GM**2+hmin**2*VINF**2))
    vzmin = VINF*np.cos(np.deg2rad(5.))
    redirected_dv = GM/vzmin*(zhi*AU/peri**2+2/peri)
    original_dv = GM/(rmin*VINF)
    mdot_upper = np.array([row['captured_kg_s'] for row in rows])*(1+GUST)*(radius/rmin)**2
    wake_delta = mdot_upper*(redirected_dv+original_dv) + np.abs(
        [row['gas_gravity_delta_N'] for row in rows])
    nozzle_trim = float(sum(gravity_delta+wake_delta))
    return dict(stellar_gravity_change_bound_N=float(sum(gravity_delta)),
                stellar_gas_wake_change_bound_N=float(sum(wake_delta)),
                nozzle_trim_bound_N=nozzle_trim,
                nozzle_trim_as_fraction_of_target=nozzle_trim/(engine.M*a),
                acceleration_change_bound_m_s2=nozzle_trim/engine.M,
                escaped_photon_axial_change_bound_N=float(sum(photon_axial)),
                nominal_incident_sail_power_W=power0,
                illuminated_sail_power_upper_W=power_upper,
                illuminated_sail_power_upper_Lsun=power_upper/engine.L,
                min_reflected_photon_stellar_limb_margin_deg=float(np.rad2deg(min(photon_disk_margin))))


def mass_evolution(case):
    """Adiabatic reference and azimuthal torque for the slowly losing star."""
    acceleration = case['a_star_m_s2']
    duration = case['duration_years']*engine.YEAR
    _, mission = engine.mission(acceleration)
    gamma = acceleration/VINF
    extra = (engine.ISOTROPIC_MOMENTUM-mission['wind_stellar_N'])/(VINF*engine.M)
    t = np.linspace(0., duration, 33)
    # d(M/M0)/dt = -gamma*(M/M0) - extra. The wind contributes a tiny
    # near-constant fraction of target thrust. Use its nominal value here.
    if gamma:
        mass_fraction = 1. + (1.+extra/gamma)*np.expm1(-gamma*t)
    else:
        mass_fraction = 1.-extra*t
    if min(mass_fraction) <= 0:
        raise ValueError('requested mission exhausts the modeled stellar mass')
    radius = RADII*AU
    gravity0 = GM/radius**2
    local_speed0 = np.sqrt(VINF**2+2*GM/radius)
    gravity = mass_fraction[:,None]*gravity0
    speed = np.sqrt(VINF**2+2*GM*mass_fraction[:,None]/radius)
    wind = ETA*gravity0*speed/local_speed0
    # Hold the physical photon aperture, luminosity, terminal mass flux and
    # terminal speed fixed. Both dimensionless loading ratios then evolve.
    u = (wind*Q-acceleration)/(gravity-wind)
    s = np.sqrt(1-u**2)
    n = np.sqrt((gravity-wind-BETA*gravity0*s)/radius)
    R, z = radius*s, radius*u
    h = R**2*n
    tangent = CubicSpline(t,h,axis=0)(t,1)/R
    radial = CubicSpline(t,R,axis=0)(t,2)
    axial = CubicSpline(t,z,axis=0)(t,2)
    trim = np.sqrt(tangent**2 + radial**2 + axial**2)
    return dict(stellar_mass_fraction_lost=1-mass_fraction[-1],
                final_latitude_change_deg=np.rad2deg(np.arcsin(u[-1])-np.arcsin(u[0])).tolist(),
                final_period_fractional_change=(n[0]/n[-1]-1).tolist(),
                phase_slip_relative_to_initial_circles_turns=(
                    simpson(n-n[0], x=t, axis=0)/(2*np.pi)).tolist(),
                max_reference_slew_acceleration_m_s2=trim.max(axis=0).tolist(),
                integrated_reference_slew_m_s=simpson(trim, x=t, axis=0).tolist())


def run_secular(lib, a_si, epsilon, turns=120):
    sim, radius, eta, phase, R, z, n, controls = initialize(lib, a_si, 0., False, epsilon)
    dt = min(2*np.pi/n)/16
    steps = int(np.ceil(turns*max(2*np.pi/n)/dt))
    buf = np.empty((sim.N, 6))
    mean = np.zeros((3, 2))
    for k in range(1, steps+1):
        sim.integrate(k*dt)
        sim.serialize_particle_data(xyzvxvyvz=buf)
        xyz = buf[1::2, :3]
        mean += np.array([np.hypot(xyz[:, 0],xyz[:, 1])-R[::2],xyz[:, 2]-z[::2]]).T/steps
    rows = []
    for i, (r, eta_i) in enumerate(zip(RADII, ETA)):
        _, _, J = design(r, eta_i, dt)
        predicted = solve(J, [0., a_si/G0])
        modes = np.sqrt(-eigvals(J))
        rows.append(dict(radius_AU=r, mean_R_z_direct_m=(mean[i]*AU).tolist(),
                         mean_R_z_linear_m=(predicted*AU).tolist(),
                         relative_vector_error=np.linalg.norm(mean[i]-predicted)/np.linalg.norm(predicted),
                         epicyclic_frequency_over_spin=(modes.real/n[2*i]).tolist(),
                         epicyclic_frequency_imag_over_spin=(modes.imag/n[2*i]).tolist()))
    return rows


def ray_deflection_bound(design_u=None):
    # Along a hyperbolic Kepler orbit the remaining integrated curvature
    # is no greater than the full incoming-to-outgoing Rutherford angle.
    # Bound angular momentum from below using a ray at the outer fan edge:
    # h >= r*v*(cylindrical_fraction*cos(alpha)-|u|*sin(alpha)).
    # Enlarge the latitude and radius intervals by the 0.02 AU bootstrap tube.
    absolute_u = np.abs(latitude(RADII, ETA, 0.))
    if design_u is not None:
        absolute_u = np.maximum(absolute_u, np.abs(design_u))
    rows = []
    for r, u in zip(RADII, absolute_u):
        umax = (r*(u+BAND_DU)+.02)/(r-.02)
        if umax >= 1:
            raise ValueError('trial belt cannot bound the projected wind impact parameter')
        impact = (r-.02)*AU*(np.sqrt(1-umax**2)*np.cos(CONE)-umax*np.sin(CONE))
        angle = 2*np.arctan(GM/(impact*VINF**2))
        rows.append(float(np.rad2deg(angle)))
    if max(rows) >= 2.:
        raise ValueError('ballistic plume exceeds angular allowance')
    return rows


def run(orbit_count=2010, samples=48, accelerations=(3e-10, 2e-8), epsilon=1e-9):
    if not np.isfinite(orbit_count) or orbit_count <= 0 or samples < 1:
        raise ValueError('provide a positive orbit count and sampling cadence')
    if not np.isfinite(epsilon) or epsilon <= 0:
        raise ValueError('IAS15 precision parameter must be positive')
    for a in accelerations:
        if not np.isfinite(a) or np.any(abs(latitude(RADII, ETA, a/G0)) >= 1):
            raise ValueError('stellar acceleration admits no orbit in the design belt')
    header_dir = Path(rebound.__file__).resolve().parent.parent/'src'
    with tempfile.TemporaryDirectory() as temp:
        libfile = Path(temp)/'formation.so'
        subprocess.run(['cc','-std=c99','-D_GNU_SOURCE','-O3','-fPIC','-shared',
                        '-I', str(header_dir), str(Path(__file__).with_name('swarm_formation_force.c')),
                        '-o', str(libfile), '-lm'], check=True)
        lib = ctypes.CDLL(str(libfile))
        controls = [run_control(lib, a, orbit_count, samples, epsilon) for a in accelerations]
        for case in controls:
            case['coupling'] = coupling(case)
            case['adiabatic_mass_evolution'] = mass_evolution(case)
        secular = [dict(a_star_m_s2=a, rings=run_secular(lib,a,epsilon)) for a in accelerations]
    return dict(integrator='REBOUND IAS15', ias15_epsilon=epsilon, frozen_mass_GM_m3_s2=GM,
                radii_AU=RADII.tolist(), eta=ETA.tolist(), beta=BETA,
                half_cone_deg=float(np.rad2deg(CONE)), wind_modulation_fraction=GUST,
                full_ballistic_bending_bound_deg=ray_deflection_bound(np.max(
                    [np.abs(latitude(RADII, ETA, a/G0)) for a in accelerations], axis=0)),
                controlled=controls, secular=secular)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--orbits', type=float, default=2010)
    p.add_argument('--samples', type=int, default=48, help='control samples per innermost orbit')
    p.add_argument('--acceleration', type=float, action='append', help='stellar acceleration in m/s²')
    p.add_argument('--ias15-epsilon', type=float, default=1e-9)
    p.add_argument('--output', type=Path)
    args = p.parse_args()
    result = json.dumps(run(args.orbits, args.samples, args.acceleration or (3e-10, 2e-8), args.ias15_epsilon), indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(result+'\n')
    else:
        print(result)
