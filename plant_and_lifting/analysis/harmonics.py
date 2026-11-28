"""Complex response at the drive frequency from accepted MESA timesteps."""

import numpy as np
from scipy.linalg import lstsq


def on_window(t, values, lo, hi):
    """Include exact window endpoints; reject incomplete or undersampled cycles."""
    if lo < t[0] or hi > t[-1]:
        raise ValueError(f"track [{t[0]}, {t[-1]}] does not cover [{lo}, {hi}]")
    inside = (t > lo) & (t < hi)
    grid = np.r_[lo, t[inside], hi]
    if len(grid) < 12:
        raise ValueError("insufficient accepted steps in harmonic window")
    return grid, np.column_stack([np.interp(grid, t, v) for v in values.T])


def project(t, values, period, lo, hi):
    """Time-weighted joint regression of input and outputs, including linear/quadratic drift."""
    t, values = on_window(t, values, lo, hi)
    x = (t - (hi + lo) / 2) / (hi - lo)
    theta = 2 * np.pi * np.remainder(t / period, 1)
    design = np.column_stack(
        [
            np.ones_like(x),
            x,
            x * x,
            np.sin(theta),
            np.cos(theta),
            np.sin(2 * theta),
            np.cos(2 * theta),
        ]
    )
    # Trapezoidal quadrature weights suppress oversampling when MESA retries.
    w = np.diff(t, prepend=t[0]) + np.diff(t, append=t[-1])
    root_w = np.sqrt(w / w.sum())
    values = values - values[0]
    coef = lstsq(design * root_w[:, None], values * root_w[:, None])[0]
    residual = values - design @ coef
    return (
        coef[3] + 1j * coef[4],
        coef[5] + 1j * coef[6],
        np.sqrt(np.average(residual**2, weights=w, axis=0)),
    )


def measure(t, values, period, last_cycle, ncycles=3):
    """Signed phase is positive for an output lead, with e^(+i omega t) convention."""
    lo, hi = (last_cycle - ncycles) * period, last_cycle * period
    fundamental, overtone, residual = project(t, values, period, lo, hi)
    if abs(fundamental[0]) == 0:
        raise ValueError("zero measured forcing harmonic")
    response = fundamental[1:] / fundamental[0]
    cycles = []
    for k in range(last_cycle - ncycles, last_cycle):
        f = project(t, values, period, k * period, (k + 1) * period)[0]
        cycles.append(f[1:] / f[0])
    # Absolute complex differences include both phase drift and amplitude drift.
    spread = np.max(abs(np.asarray(cycles) - response), axis=0)
    return {
        "input_amplitude": abs(fundamental[0]),
        "input_phase_deg": np.angle(fundamental[0], deg=True),
        "output_amplitude": abs(fundamental[1:]),
        "response": response,
        "cycle_spread": spread,
        "second_to_fundamental": abs(overtone[1:]) / np.maximum(abs(fundamental[1:]), 1e-300),
        "rms_residual": residual[1:],
    }
