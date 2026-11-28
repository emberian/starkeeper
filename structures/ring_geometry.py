"""Dimensions and slender-line gravity shared by the solid and fluid ring models."""
import numpy as np
from scipy.constants import G, astronomical_unit
from scipy.integrate import quad, quad_vec
from scipy.optimize import brentq

A = 42_361e3 / 2
B = 40.85 * astronomical_unit / 2
RHO = 1000.
OMEGA_EQ = np.sqrt(np.pi * (G*RHO) * (A/B)**2 * (np.log(8*B/A) - 1.25))


def grav_average(fn, eps):
    return 2*quad(fn, 0, np.pi, args=(eps,), points=[eps, 20*eps],
                  epsabs=2e-10, epsrel=2e-10, limit=200)[0]


def matched_softening():
    """Match the inward line force to the hydrostatic equilibrium rotation."""
    gline = G*np.pi*RHO*(A/B)**2
    def radial(t, eps):
        c = 2*np.sin(t/2)**2
        return c/(2*c+eps*eps)**1.5
    return brentq(lambda e: gline*grav_average(radial,e)/OMEGA_EQ**2-1, .1*A/B, 3*A/B, xtol=1e-17)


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


def planar_stiffness(n, soft, lowpass):
    """Passive pencil, strain projection and pressure gain for a fluid centreline."""
    scale = OMEGA_EQ
    unit = G*np.pi*RHO*(A/B)**2 / scale**2
    strain = np.array([1., 1j*n])
    projector = np.outer(strain.conj(), strain)
    intrinsic = 1 - 2*np.log(soft*B/A)
    passive = unit*(gravity(n, soft) + intrinsic*projector) - np.eye(2)
    amp = A/(2*B**2*scale**2)*lowpass
    # det(H + P E*E) is affine in proportional gain. Its zero is the
    # stationary bifurcation of the rotating system (where trace is positive).
    d0 = np.linalg.det(passive).real
    slope = (np.linalg.det(passive+projector).real - d0)*amp
    static_gain = -d0/slope if abs(slope) > 1e-10 else None
    return strain, projector, passive, amp, static_gain
