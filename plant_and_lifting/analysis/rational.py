"""Fit low-order continuous-time plants in Myr and evaluate independent step histories."""

from dataclasses import dataclass
from itertools import combinations_with_replacement

import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.signal import tf2ss


@dataclass(frozen=True)
class Family:
    channel: str
    npoles: int
    zeros: tuple
    resonant: bool = False

    @property
    def integrates(self):
        return self.channel == "lift"

    @property
    def label(self):
        poles = ["conjugate_poles"] if self.resonant else ["pole"] * self.npoles
        terms = (["mass_integrator"] if self.integrates else []) + poles
        terms += ["LHPzero" if z == 1 else "RHPzero" for z in self.zeros]
        return "+".join(terms) or "constant"

    def polynomials(self, log_parameters):
        gain, *times = 10.0 ** np.asarray(log_parameters)
        num = np.array([-gain if self.integrates else gain])
        den = np.array([1.0, 0.0]) if self.integrates else np.array([1.0])
        if self.resonant:
            tau, damping = times[:2]
            den = np.polymul(den, [tau * tau, 2 * damping * tau, 1.0])
        else:
            for tau in times[: self.npoles]:
                den = np.polymul(den, [tau, 1.0])
        for z, tau in zip(self.zeros, times[self.npoles :]):
            num = np.polymul(num, [z * tau, 1.0])
        return num, den

    def gain(self, log_parameters, s):
        gain, *times = 10.0 ** np.asarray(log_parameters)
        result = -gain / s if self.integrates else gain * np.ones_like(s)
        if self.resonant:
            st, damping = s * times[0], times[1]
            result = result / (1 + 2 * damping * st + st * st)
        else:
            for tau in times[: self.npoles]:
                result = result / (1 + s * tau)
        for z, tau in zip(self.zeros, times[self.npoles :]):
            result = result * (1 + s * z * tau)
        return result


def families(channel):
    # A direct response is admitted at high frequency when numerator and
    # denominator degrees agree. A mass integrator follows from dM/dt = -u.
    for npoles in range(3):
        for nz in range(min(npoles + int(channel == "lift"), 2) + 1):
            for zeros in combinations_with_replacement([-1, 1], nz):
                yield Family(channel, npoles, zeros)
                if npoles == 2:
                    yield Family(channel, npoles, zeros, resonant=True)


def fit(family, period, response, initial=None):
    s = 2j * np.pi * 1e6 / period  # inverse Myr
    response = response / (1e6 if family.integrates else 1.0)
    dc = abs(response[-1] * (s[-1] if family.integrates else 1.0))
    gain = np.clip(np.log10(dc), -7.0, 7.0)

    def residual(p):
        error = (family.gain(p, s) - response) / abs(response)
        return np.r_[error.real, error.imag]

    def jacobian(p):
        # Log-parameter derivatives of the partial-fraction factors.
        h = np.log(10) * family.gain(p, s) / abs(response)
        columns = [h]
        t = 10.0 ** p[1:]
        if family.resonant:
            st, damping = s * t[0], t[1]
            den = 1 + 2 * damping * st + st * st
            columns += [-h * 2 * st * (damping + st) / den, -h * 2 * damping * st / den]
        else:
            for tau in t[: family.npoles]:
                columns.append(-h * (s * tau) / (1 + s * tau))
        for z, tau in zip(family.zeros, t[family.npoles :]):
            columns.append(h * (s * z * tau) / (1 + s * z * tau))
        jac = np.column_stack(columns)
        return np.vstack([jac.real, jac.imag])

    n = family.npoles + len(family.zeros)
    seeds = []
    if initial is not None:
        seeds.append(initial)
    for t in [-2.0, 0.0, 1.5] if initial is None else [0.0]:
        poles = np.linspace(t, t + 1.5, family.npoles)
        if family.resonant:
            poles[1] = -0.3
        zeros = np.linspace(t - 0.4, t + 0.8, len(family.zeros))
        seeds.append(np.r_[gain, poles, zeros])
    lower = [-8.0] + [-6.0] * n
    upper = [8.0] + [4.0] * n
    if family.resonant:
        lower[2], upper[2] = -2.0, 0.0
    fits = [
        least_squares(residual, seed, jac=jacobian, bounds=(lower, upper), max_nfev=500)
        for seed in seeds
    ]
    result = min(fits, key=lambda f: f.cost)
    return result.x, np.sqrt(2 * result.cost / len(period))


def leave_one_out(family, period, response, initial):
    expected = response / (1e6 if family.integrates else 1.0)
    errors, estimates = [], []
    for i, observed in enumerate(expected):
        mask = np.arange(len(period)) != i
        p, _ = fit(family, period[mask], response[mask], initial)
        predicted = family.gain(p, 2j * np.pi * 1e6 / period[i])
        errors.append(abs(predicted / observed - 1))
        estimates.append(p)
    return float(np.sqrt(np.mean(np.square(errors)))), np.array(estimates)


def step_history(family, parameters, t, u):
    """Exact state advance for a piecewise-constant command on each accepted interval."""
    num, den = family.polynomials(parameters)
    u = u * (1e6 if family.integrates else 1.0)
    if len(den) == 1:
        return u * num[0] / den[0]
    a, b, c, d = tf2ss(num, den)
    size = len(a)
    augmented = np.zeros((size + 1, size + 1))
    augmented[:size, :size] = a
    augmented[:size, -1:] = b
    state = np.zeros(size + 1)
    output = []
    propagators = {}
    for dt, ui in zip(np.diff(t, prepend=0) * 1e-6, u):
        state[-1] = ui
        if dt not in propagators:
            propagators[dt] = expm(augmented * dt)
        state = propagators[dt] @ state
        output.append((c @ state[:-1]).item() + d.item() * ui)
    return np.asarray(output)


def feedback_poles(family, parameters, tau_yr, mass, luminosity, dt_yr):
    """Linearized surface P law; input in solar masses per Myr, output in solar luminosities."""
    num, den = family.polynomials(parameters)
    kp = 1e6 * mass / (4.5 * tau_yr * luminosity)
    continuous = np.roots(np.polyadd(den, -kp * num))
    a, b, c, d = tf2ss(num, den)
    n = len(a)
    augmented = np.zeros((n + 1, n + 1))
    augmented[:n, :n], augmented[:n, n:] = a, b
    zoh = expm(augmented * dt_yr / 1e6)
    # u[k+1] = kp y[k]. y[k+1] uses the advanced state and held u[k+1].
    ad, bd = zoh[:n, :n], zoh[:n, n:]
    sampled = np.block([[ad, bd * kp], [c @ ad, (c @ bd + d) * kp]])
    z = np.linalg.eigvals(sampled).astype(complex)
    return continuous, z


def imaginary_axis_crossings(family, parameters, mass, luminosity):
    """P-gain candidates with a pure imaginary pole or singular direct feedback."""
    num, den = family.polynomials(parameters)
    # H(iw) is real at roots of Im[N(iw) conj(D(iw))]. Positive H admits
    # a positive surface-controller gain; the mass integrator excludes w=0.
    n_iw = num * 1j ** np.arange(len(num) - 1, -1, -1)
    d_conj = den * (-1j) ** np.arange(len(den) - 1, -1, -1)
    equation = np.trim_zeros(np.polymul(n_iw, d_conj).imag, "f")
    crossings = []
    for root in np.roots(equation):
        if root.real <= 0 or abs(root.imag) > 1e-6 * root.real:
            continue
        h = family.gain(parameters, 1j * root.real)
        if h.real > 0 and abs(h.imag) < 1e-6 * h.real:
            tau = 1e6 * mass * h.real / (4.5 * luminosity)
            crossings.append((tau, 2 * np.pi * 1e6 / root.real))
    if len(num) == len(den) and num[0] / den[0] > 0:
        crossings.append((1e6 * mass * num[0] / den[0] / (4.5 * luminosity), 0.0))
    return sorted(crossings, reverse=True)
