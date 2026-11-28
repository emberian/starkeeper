"""Long-wave match of fluid ballast control to a compressible *line* of fixed-density fluid.

Compression of line elements changes their area. Material has zero shear. The
gravitational Hessian is integrated around the actual hoop. The axial modulus
matches the small-ka continuum limit and the circular background matches H&P.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.constants import G, Julian_year
from scipy.integrate import quad_vec
from scipy.linalg import eigvals
from scipy.optimize import root

if __package__:
    from .ring_control import SERVO, WEATHER_T, stencil
    from .rogue_ring import A, B, RHO, OMEGA_EQ
else:
    from ring_control import SERVO, WEATHER_T, stencil
    from rogue_ring import A, B, RHO, OMEGA_EQ


def gravity(n, soft):
    """Dimensionless Hessian of -1/sqrt(separation^2+soft^2) in a rotating frame."""
    def pair(t):
        st = np.sin(t)
        omc = 2 * np.sin(t / 2)**2
        em = np.expm1(1j*n*t)
        diag = omc - (1 - omc)*em
        off = (1+em)*st
        delta = np.array([[diag, off], [-off, diag]])
        chord = np.array([omc, -st])
        d2 = 2*omc + soft**2
        projected = chord @ delta
        return (delta.conj().T @ delta - 3*np.outer(projected.conj(), projected)/d2)/d2**1.5

    # The other semicircle gives the same diagonal and imaginary cross terms.
    half = quad_vec(pair, 0, np.pi, points=[soft, 20*soft], epsrel=1e-10)[0]
    hessian = np.diag(np.real(np.diag(half))) + 1j*half.imag
    if n == 1 and np.linalg.norm(hessian @ np.array([1., 1j])) > 1e-8:
        raise ArithmeticError("a translation changed the self-gravitational energy")
    return hessian


def global_mode(n, soft, data):
    scale = OMEGA_EQ
    unit = G*np.pi*RHO*(A/B)**2 / scale**2
    strain = np.array([1., 1j*n])
    projector = np.outer(strain.conj(), strain)
    intrinsic = 1 - 2*np.log(soft*B/A)
    passive = unit*(gravity(n, soft) + intrinsic*projector) - np.eye(2)
    gyro = np.array([[0., -2.], [2., 0.]])
    z = np.zeros((2, 2))
    lowpass = stencil(n*A/B)
    amp = A/(2*B**2*scale**2)*lowpass
    # det(H + P E*E) is affine in proportional gain. Its zero is the
    # stationary bifurcation of the rotating system (where trace is positive).
    d0 = np.linalg.det(passive).real
    slope = (np.linalg.det(passive+projector).real - d0)*amp
    static_gain = -d0/slope if abs(slope) > 1e-10 else None
    kp = amp * data["gain_pressure_head_per_m"]
    kd = amp * data["gain_pressure_head_per_m_s"] * scale
    filt1 = data["kalman_position_gain_s_inv"] / scale
    filt2 = data["kalman_rate_gain_s_inv2"] / scale**2
    lag, delay = SERVO*scale, scale*data["specified_delay_s"]

    def feedback(s):
        observer = (kp*(filt1*s+filt2)+kd*filt2*s)/(s*s+filt1*s+filt2)
        return observer*np.exp(-s*delay)/(1+s*lag)

    def matrix(s):
        return s*s*np.eye(2)+s*gyro+passive+feedback(s)*projector

    def closed(s):
        return np.linalg.det(matrix(s))

    poles = eigvals(np.block([[z, np.eye(2)], [-passive-kp*projector, -gyro-kd*projector]]))
    roots = []
    for initial in poles:
        def parts(x):
            val = closed(complex(*x))
            return [val.real, val.imag]
        sol = root(parts, [initial.real, initial.imag], tol=1e-11)
        value = complex(*sol.x)
        if abs(closed(value)) > 1e-6 * (1+abs(value))**4:
            raise ArithmeticError("slow-pole continuation failed")
        roots.append(value)

    # For n=0 there is a change of angular phase/angular momentum. For n=1
    # the inertially uniform centre-of-mass drift is a double pole at -/+ i.
    # Exclude these symmetries when reporting the internal damping/growth.
    if n >= 2 and min(abs(a-b) for i,a in enumerate(roots) for b in roots[:i]) < 1e-6:
        raise ArithmeticError("slow-pole continuation returned a duplicate root")
    internal = [v for v in roots if (n != 0 or abs(v) > .001)
                and (n != 1 or min(abs(v-1j), abs(v+1j)) > .001)]
    fast = max(internal, key=lambda v: v.real)
    # Resolved slow-pole contribution to the single-point stationary ripple.
    # The exact observer, servo and delay enter the residues. The high-Q
    # approximation uses each forcing PSD at its pole frequency.
    r_space = np.exp(-data["spacing_m"]/A)
    spectrum = (1-r_space**2)/((1-r_space)**2+4*r_space*np.sin(n*data["spacing_m"]/(2*B))**2)
    weight = (1 if n==0 else 2)/data["cells"]
    var = 0.
    separation = 0.
    for v in internal:
        if v.real >= 0:
            var = None
            break
        sep = min(abs(v.imag-w.imag) for w in roots if abs(v-w) > 1e-5)
        separation = max(separation, abs(v.real)/sep, abs(v.real)*WEATHER_T*scale)
        step = 1e-5*(1+abs(v))
        detprime = (closed(v+step)-closed(v-step))/(2*step)
        m = matrix(v)
        adj = np.array([[m[1,1],-m[0,1]],[-m[1,0],m[0,0]]])
        residue = (-A/2) * strain @ adj/detprime
        weather = residue @ np.array([0., -1j*n])/(B*B*scale**2)
        sensing = residue @ strain.conj() * feedback(v)*2/A
        psd_w = (2*(data["weather_pressure_rms_Pa"]/RHO)**2*WEATHER_T*scale
                 * spectrum/(1+(v.imag*WEATHER_T*scale)**2))
        psd_s = (data["sensor_fractional_sigma_at_1s"]*A)**2*scale
        psd_w += data["shot_pressure_PSD_Pa2_s"] / RHO**2 * scale
        var += weight*(abs(weather)**2*psd_w + abs(sensing)**2*psd_s)/(-2*v.real)
    return dict(n=n, stationary_head_gain=static_gain, resonant_ripple_variance_m2=var,
                linewidth_over_separation_or_weather_corner=separation, max_rate_per_year=fast.real*scale*Julian_year,
                oscillation_rad_per_year=abs(fast.imag)*scale*Julian_year,
                damping_or_growth_yr=1/(abs(fast.real)*scale*Julian_year) if fast.real else None,
                min_rotating_static_omega2=float(min(np.linalg.eigvalsh(passive+kp*projector)))*scale**2,
                slow_poles_units_Omega=[[v.real, v.imag] for v in sorted(roots,key=lambda v:v.imag)])


def calculate(control, solid):
    soft = solid["calibrated_line_softening_over_b"]
    rows = [global_mode(n, soft, control) for n in range(129)]
    return dict(max_n=rows[-1]["n"], max_ka=rows[-1]["n"]*A/B,
                resonant_ripple_rms_m=np.sqrt(sum(r["resonant_ripple_variance_m2"] for r in rows)),
                max_linewidth_ratio=max(r["linewidth_over_separation_or_weather_corner"] for r in rows),
                minimum_n_ge_2_stiffness_gain=max(r["stationary_head_gain"] for r in rows[2:]),
                modes=[r for r in rows if r["n"] in (0,1,2,3,4,8,16,32,64,128)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--control", type=Path, default=Path(__file__).with_name("ring_control.json"))
    p.add_argument("--solid", type=Path, default=Path(__file__).with_name("ring_solid.json"))
    args = p.parse_args()
    rows = calculate(json.loads(args.control.read_text()), json.loads(args.solid.read_text()))
    print(json.dumps(rows, indent=2, allow_nan=False))
