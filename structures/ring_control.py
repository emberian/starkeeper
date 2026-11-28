"""Local counterstream stress control of a slender incompressible fluid ring (SI)."""
import argparse
import json

import numpy as np
from numpy.polynomial import polynomial as poly
from scipy import constants, linalg, optimize, special


if __package__:
    from .ring_geometry import A, B, RHO, matched_softening, planar_stiffness
else:
    from ring_geometry import A, B, RHO, matched_softening, planar_stiffness

LINE_MASS = RHO * np.pi * A**2
MASS = LINE_MASS * (2 * np.pi * B)
TIME = 1 / np.sqrt(4 * np.pi * constants.G * RHO)
HEAD = A / TIME**2  # specific pressure per metre of surface displacement
L_SUN = 3.828e26
X_FAST_NOMINAL = 0.58
CELLS = round(256 * B * X_FAST_NOMINAL / A)
DS = 2 * np.pi * B / CELLS
V0 = 1.e5
DELAY = 0.77 + DS / V0
SERVO = 2.
WEATHER_T = 600.
TURN_LOSS = 1.e-5
DRIVE_LOSS_S = 0.1
IDLE_W = 1.e4
# Per-area micrometeor stream. All momentum is taken as radial, a conservative projection.
IMPACT_MASS, IMPACT_SPEED, IMPACT_MASS_FLUX = 1.e-6, 2.e4, 1.e-15
CELL_SURFACE = 2 * np.pi * A * DS
IMPACT_RATE = CELL_SURFACE * IMPACT_MASS_FLUX / IMPACT_MASS
IMPULSE_HEAD = IMPACT_MASS * IMPACT_SPEED / (CELL_SURFACE * RHO)
EFFECTIVE_NU = 1.  # m2/s, nominal kinematic viscosity


def cylinder(x):
    adm = x * special.ive(1, x) / special.ive(0, x)
    growth = adm * (special.ive(0, x) * special.kve(0, x) - 0.5)
    return adm, growth


def link_admittance(x):
    # Difference of link tractions, uniformly spread over one axial cell.
    return cylinder(x)[0] * np.sinc(x * DS / (2*np.pi*A))**2


def stencil(x):
    # Two passes of N consecutive cells (triangular FIR) and a weak direct tap.
    n = round(A / DS)
    angle = x * DS / A
    window = np.sinc(n * angle / (2*np.pi)) / np.sinc(angle / (2*np.pi))
    return 0.005 + 0.995 * window**2


def design(penalty, sensor_sigma):
    # Control input is specific ram pressure / HEAD; time unit TIME.
    _, growth = cylinder(X_FAST_NOMINAL)
    drift = np.array([[0., 1.], [growth, 0.]])
    control = np.array([[0.], [-link_admittance(X_FAST_NOMINAL) * stencil(X_FAST_NOMINAL)]])
    riccati = linalg.solve_continuous_are(drift, control, np.diag([penalty**2, 1.]), [[1.]])
    gain = -(control.T @ riccati).ravel()
    # Local constant-velocity predictor with unknown acceleration. Its measurement
    # is circumferential strain * A. Independent noise per section, 1 s average.
    drift[1, 0] = 0.
    measure = np.array([[1., 0.]])
    meas_psd = (sensor_sigma * A)**2 / TIME
    # Acceleration prior for the observer (m2 per dimensionless time cubed).
    prior_psd = (0.04 * TIME)**4 * (1.e-9 * A)**2 / TIME
    kalman = linalg.solve_continuous_are(drift.T, measure.T, np.diag([0., prior_psd]), [[meas_psd]])
    return gain, (kalman @ measure.T).ravel() / meas_psd


def resistance(x):
    return 4 * EFFECTIVE_NU * (x / A)**2 * TIME


def drift_noise(x, gain, observer, order, weather_pa, sensor_sigma):
    # [height, rate, estimated height, estimated rate, ram head, OU weather, delay ...].
    adm, growth = cylinder(x)
    dim_delay = DELAY / TIME
    n = 6 + order
    mat = np.zeros((n, n))
    noise = np.zeros((n, 3))
    mat[0, 1] = 1.
    mat[1, [0, 1, 4, 5]] = [growth, -resistance(x), -link_admittance(x), -adm]
    mat[2, [0, 2, 3]] = [observer[0], -observer[0], 1.]
    mat[3, [0, 2]] = [observer[1], -observer[1]]
    command = np.zeros(n)
    command[2:4] = gain * stencil(x)
    delayed = command.copy()
    if order == 1:
        mat[6] = 2 * command / dim_delay
        mat[6, 6] = -2 / dim_delay
        delayed = -command
        delayed[6] = 2.
    if order == 2:
        freq = np.sqrt(12.) / dim_delay
        mat[6, 7] = freq
        mat[7] = freq * command
        mat[7, 6:8] = [-freq, -6 / dim_delay]
        delayed[7] = -np.sqrt(12.)
    mat[4] = delayed * TIME / SERVO
    mat[4, 4] = -TIME / SERVO
    mat[5, 5] = -TIME / WEATHER_T
    # AR(1) spatial PSD normalized to unit at a point (correlation length A).
    angle = x * DS / A
    r = np.exp(-DS / A)
    spectrum = (1-r*r) / ((1-r)**2 + 4*r*np.sin(angle/2)**2)
    noise[5, 0] = (weather_pa / (RHO * HEAD)) * np.sqrt(2*TIME/WEATHER_T * spectrum)
    noise[2:4, 1] = observer * A * sensor_sigma / np.sqrt(TIME)
    noise[1, 2] = adm * IMPULSE_HEAD * np.sqrt(IMPACT_RATE / TIME) / HEAD
    return mat, noise


def modal_variances(x, gain, observer, order, weather_pa, sensor_sigma, impact_only):
    mat, noise = drift_noise(x, gain, observer, order, weather_pa, sensor_sigma)
    if max(linalg.eigvals(mat).real) >= 0:
        raise ValueError("unstable spatial mode")
    if impact_only:
        noise = noise[:, 2:]
    balanced, transform = linalg.matrix_balance(mat, permute=False)
    scale = np.diag(transform)
    forcing = noise / scale[:, None]
    cov = linalg.solve_continuous_lyapunov(balanced, -(forcing @ forcing.T))
    cov *= np.outer(scale, scale)
    pressure_rate = mat[4] * HEAD / TIME
    # h, dh/dt, head, d(head)/dt, signed bulk line flux (continuity), in SI
    return np.array([cov[0, 0], cov[1, 1]/TIME**2, HEAD**2*cov[4, 4],
                     pressure_rate @ cov @ pressure_rate,
                     (2 * LINE_MASS / (x*TIME))**2 * cov[1, 1]])


def spatial_integral(gain, observer, order, weather_pa, sensor_sigma, points, impact_only=False):
    # Gauss quadrature in bands resolves both cylinder modes and FIR sidelobes.
    xmin, xmax = A/B, np.pi*A/DS
    edges = np.unique(np.r_[xmin, .001, .01, .1, .4, 1., 2., np.arange(3., xmax, 2.), xmax])
    nodes, weights = special.roots_legendre(points)
    total = np.zeros(5)
    for left, right in zip(edges[:-1], edges[1:]):
        half = (right-left)/2
        for node, weight in zip(nodes, weights):
            x = (left+right)/2 + node*half
            total += half * weight * modal_variances(
                x, gain, observer, order, weather_pa, sensor_sigma, impact_only)
    if np.any(total < 0):
        raise ArithmeticError("Negative covariance integral")
    return np.sqrt(total * (DS / (np.pi*A)))


def magnitude_squared(coeff):
    # |polynomial(i w)|^2 as a polynomial in w^2 (real coefficients, ascending).
    coeff = np.asarray(coeff)
    even = coeff[::2] * (-1.)**np.arange(len(coeff[::2]))
    odd = coeff[1::2] * (-1.)**np.arange(len(coeff[1::2]))
    return poly.polyadd(poly.polymul(even, even), np.r_[0., poly.polymul(odd, odd)])


def margin(x, gain, observer):
    _, growth = cylinder(x)
    # Characteristic equation P(s) + Q(s) exp(-s delay) = 0.
    p = poly.polymul(poly.polymul([-growth, resistance(x), 1.], [1., SERVO/TIME]),
                     [observer[1], observer[0], 1.])
    q = link_admittance(x) * stencil(x) * np.array([gain[0]*observer[1], gain @ observer])
    if np.max(poly.polyroots(poly.polyadd(p, q)).real) >= 0:
        return 0.
    roots = poly.polyroots(poly.polysub(magnitude_squared(p), magnitude_squared(q)))
    margins = []
    for root in roots:
        if root.real <= 0 or abs(root.imag) > 1.e-8 * root.real:
            continue
        omega = np.sqrt(root.real)
        ratio = -poly.polyval(1j*omega, p) / poly.polyval(1j*omega, q)
        margins.append(((-np.angle(ratio)) % (2*np.pi)) * TIME / omega)
    return min(margins, default=np.inf)


def energy(variances, fraction):
    _, _, head, head_rate, _ = variances
    dv = head / (2*fraction*V0)
    dvdt = head_rate / (2*fraction*V0)
    turn = TURN_LOSS * MASS*fraction * (V0**3 + 1.5*V0*dv**2) / (2*DS)
    drive = DRIVE_LOSS_S * MASS*fraction * dvdt**2
    return turn, drive, IDLE_W*CELLS


def operating_point(variances):
    height, rate, head, _, _ = variances
    # 12 sigma at <= 10% of bias speed; retains a linearized pressure actuator.
    fmin = max(1.e-12, 12 * head / (0.19 * V0**2))
    if fmin > 0.01:
        return None
    result = optimize.minimize_scalar(lambda logf: sum(energy(variances, np.exp(logf))),
                                      bounds=(np.log(fmin), np.log(.01)), method="bounded")
    fraction = min([fmin, np.exp(result.x), .01], key=lambda f: sum(energy(variances, f)))
    # Rice bound for the Gaussian weather/sensor model, both signs, all stations in one year.
    if height == 0:
        return None
    expected_crossings = CELLS * (special.erfc(1/(np.sqrt(2)*height))
                                  + constants.Julian_year*rate/(np.pi*height)*np.exp(-.5/height**2))
    if 8*height >= 1. or expected_crossings > 1.e-4:
        return None
    return fraction, sum(energy(variances, fraction))


def gaussian_log_bound(amplitude, rms, speed_rms):
    return np.log(CELLS) + np.logaddexp(
        np.log(2.) + special.log_ndtr(-amplitude/rms),
        np.log(constants.Julian_year*speed_rms/(np.pi*rms)) - .5*(amplitude/rms)**2)


def impulse_bound(amplitude, rms, speed_rms):
    # E[sup X²] <= E[X(0)²]+2 T E[|XX'|]; covers a centered compound Poisson input.
    return CELLS*(rms**2 + 2*constants.Julian_year*rms*speed_rms)/amplitude**2


def calculate(weather_pa=1.e3, sensor_sigma=1.e-9):
    xfast = optimize.minimize_scalar(lambda x: -cylinder(x)[1], bounds=(.1, 1.), method="bounded").x
    xmin, xmax = A/B, np.pi*A/DS
    def candidate(penalty, points=5, order=1):
        gain, observer = design(penalty, sensor_sigma)
        # Static long-wave gain floor. Stencil is essentially 1 at the fundamental.
        adm, growth = cylinder(xmin)
        if adm*stencil(xmin)*gain[0] <= growth:
            return None
        try:
            rms = spatial_integral(gain, observer, order, weather_pa, sensor_sigma, points)
        except ValueError:
            return None
        point = operating_point(rms)
        if point is None:
            return None
        return point[1], point[0], rms, gain, observer

    # Local constant-coefficient gain family from LQR, then constrained H2
    # disturbance/actuation sizing. The lower bound leaves 20% DC authority.
    *_, oval_gain = planar_stiffness(2, matched_softening(), stencil(2*A/B))
    min_gain = max(1.10*oval_gain/HEAD, 1.2*cylinder(xmin)[1]/(link_admittance(xmin)*stencil(xmin)))
    penalty_min = optimize.brentq(lambda q: design(q, sensor_sigma)[0][0]-min_gain, .01, 100.)
    penalties = np.geomspace(penalty_min, max(100., penalty_min*4), 16)
    costs = []
    for penalty in penalties:
        sol = candidate(penalty)
        costs.append(np.inf if sol is None else sol[0])
    i = int(np.argmin(costs))
    if not np.isfinite(costs[i]):
        raise ValueError("No feasible gain for these spectra and hardware limits")
    left, right = penalties[max(0, i-1)], penalties[min(i+1, len(penalties)-1)]
    def objective(q):
        sol = candidate(q)
        return np.inf if sol is None else sol[0]
    optimum = optimize.minimize_scalar(objective, bounds=(left, right), method="bounded")
    penalty = min([penalties[i], optimum.x], key=objective)
    refined = [candidate(penalty, points=points, order=order)
               for points, order in [(16, 2), (8, 2), (16, 1)]]
    if any(point is None for point in refined):
        raise ValueError("Selected design fails refined stability or sizing checks")
    _, fraction, rms, gain, observer = refined[0]
    coarse, pade1 = refined[1][2], refined[2][2]
    # Stationary second moments for an unstable Padé approximant are rejected above.
    # Locate each exact pure-delay imaginary-axis crossing on a dense wavenumber mesh.
    checks = np.unique(np.r_[np.geomspace(xmin, 1., 180), np.linspace(.1, xmax, 700)])
    margins = np.array([margin(x, gain, observer) for x in checks])
    i = np.argmin(margins)
    opt = optimize.minimize_scalar(lambda x: margin(x, gain, observer),
                                   bounds=(checks[max(0,i-1)], checks[min(i+1,len(checks)-1)]), method="bounded")
    delay_margin = min(margins[i], opt.fun)
    if delay_margin <= DELAY:
        raise ValueError("Operating delay exceeds exact-delay stability margin")
    turn, drive, idle = energy(rms, fraction)
    ptotal = turn+drive+idle
    shot = spatial_integral(gain, observer, 2, weather_pa, sensor_sigma, 16, impact_only=True)
    # Reserve 10% of excursion for non-Gaussian individual impacts.
    # Bernstein inequality for a bandlimited trigonometric polynomial:
    # on a 16x oversampled grid, max_grid >= (1-pi/32) max_continuous.
    spatial_factor = 1 - np.pi/32
    log_rice = np.log(16.) + gaussian_log_bound(.9*spatial_factor, rms[0], rms[1])
    head_limit = .19 * fraction * V0**2
    log_saturation = gaussian_log_bound(.9*head_limit, rms[2], rms[3])
    # Pressure derivatives of the impact process exist because the servo smooths the input.
    impact_ripple = 16*impulse_bound(.1*spatial_factor, shot[0], shot[1])
    impact_saturation = impulse_bound(.1*head_limit, shot[2], shot[3])
    fluid_work_bound = 2*MASS*rms[2]*rms[1]/A
    gravity_response = 2*xfast*special.ive(0,xfast)*special.kve(1,xfast)-1
    return dict(fast_ka=xfast, growth_time_s=TIME/np.sqrt(cylinder(xfast)[1]),
                wavelength_fast_m=2*np.pi*A/xfast, fastest_mode=B*xfast/A,
                neutral_ka=optimize.brentq(lambda x: cylinder(x)[1], .5, 2.),
                cells=CELLS, spacing_m=DS, stencil_radius_m=(round(A/DS)-1)*DS,
                specified_delay_s=DELAY, exact_delay_margin_sampled_s=delay_margin,
                margin_ka=checks[i] if margins[i] <= opt.fun else opt.x,
                gravity_fractional_sigma_equivalent_at_fast_1s=abs(gravity_response)*sensor_sigma,
                sensor_fractional_sigma_at_1s=sensor_sigma, weather_pressure_rms_Pa=weather_pa,
                impact_events_per_cell_s=IMPACT_RATE, shot_pressure_PSD_Pa2_s=(
                    RHO*IMPULSE_HEAD)**2*IMPACT_RATE, selected_lqr_weight_sqrt=penalty,
                gain_pressure_head_per_m=gain[0]*HEAD, gain_pressure_head_per_m_s=gain[1]*HEAD*TIME,
                kalman_position_gain_s_inv=observer[0]/TIME, kalman_rate_gain_s_inv2=observer[1]/TIME**2,
                ballast_mass_fraction=fraction, ballast_kg=fraction*MASS, speed_bias_m_s=V0,
                ballast_speed_rms_perturbation_m_s=rms[2]/(2*fraction*V0),
                gross_ballast_flux_per_section_kg_s=LINE_MASS*fraction*V0,
                rms_gross_flux_modulation_per_section_kg_s=LINE_MASS*rms[2]/(2*V0),
                rms_signed_bulk_flux_per_section_kg_s=rms[4], surface_ripple_rms_m=rms[0],
                radial_velocity_rms_m_s=rms[1], log10_annual_gaussian_0p9m_exceedance_bound=log_rice/np.log(10),
                impact_ripple_rms_m=shot[0], annual_impact_0p1m_exceedance_bound=impact_ripple,
                annual_ballast_linear_range_exceedance_bound=np.exp(log_saturation)+impact_saturation,
                rms_pressure_head_m2_s2=rms[2], rms_pressure_head_rate_m2_s3=rms[3],
                DC_tie_stress_equivalent_Pa=RHO*fraction*V0**2,
                power_turnaround_W=turn, power_ac_drive_W=drive, power_standby_W=idle,
                max_abs_mean_mechanical_work_on_fluid_W=fluid_work_bound,
                power_total_W=ptotal,
                heat_flux_if_dissipated_at_free_surface_W_m2=ptotal/(4*np.pi**2*A*B),
                bias_force_per_link_N=LINE_MASS*fraction*V0**2,
                minimum_DC_tie_mass_fraction_at_1e7_J_kg=fraction*V0**2/1.e7,
                power_Lsun=ptotal/L_SUN,
                pade_order_relative_rms_change=max(abs(pade1/rms-1)),
                quadrature_relative_rms_change=max(abs(coarse/rms-1)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weather-pa", type=float, default=1.e3)
    parser.add_argument("--sensor-sigma", type=float, default=1.e-9)
    args = parser.parse_args(argv)
    if (not np.isfinite(args.weather_pa) or not np.isfinite(args.sensor_sigma)
            or args.weather_pa < 0 or args.sensor_sigma <= 0):
        parser.error("weather RMS must be nonnegative and sensor RMS positive")
    print(json.dumps(calculate(args.weather_pa, args.sensor_sigma), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
