"""Vertical global modes of a rotating slender, self-gravitating circular rod."""
import json
from math import pi, sin, sqrt

from scipy.constants import G, Julian_year
from scipy.integrate import quad

if __package__:
    from .ring_geometry import A, B, OMEGA_EQ, RHO
else:
    from ring_geometry import A, B, OMEGA_EQ, RHO


def mode(n, omega, young=1e12):
    """Vertical frequency squared in material coordinates (n integer, n*a/b << 1)."""
    # Combine the perturbed vertical gravity and equilibrium hoop compression
    # before quadrature. Their individually cutoff-dependent logarithms cancel.
    def residual(angle):
        chord = 2 * sin(angle / 2)
        harmonic_chord = 2 * sin(n * angle / 2)
        return (harmonic_chord**2 - n**2 * chord**2) / (2 * chord**3)

    gline = G * pi * RHO * (A / B)**2
    gravity = gline * 2 * quad(residual, 0, pi, epsabs=1e-10)[0]
    bending = young * A**2 / (4 * RHO * B**4) * n**2 * (n**2 - 1)
    omega2 = n**2 * omega**2 + gravity + bending
    return dict(n=n, residual_gravity_s2=gravity, spin_s2=n**2 * omega**2,
                bending_s2=bending, omega2_s2=omega2,
                growth_years=1 / (sqrt(-omega2) * Julian_year) if omega2 < 0 else None)


def vertical_branches():
    claimed = 2 * pi / (70.6 * Julian_year)
    # A constant vertical displacement is a translation. The n=1 tilt of any
    # orbit is stationary in inertial space and oscillates in material coordinates.
    assert mode(0, claimed)["omega2_s2"] == 0
    assert mode(1, claimed)["omega2_s2"] == claimed**2
    gline = G * pi * RHO * (A / B)**2
    assert abs(mode(2, claimed)["residual_gravity_s2"] / gline + 4) < 1e-12
    return {name: [mode(n, spin) for n in (0, 1, 2, 3, 4, 8, 16, 64)]
            for name, spin in (("claimed", claimed), ("equilibrium", OMEGA_EQ))}


if __name__ == "__main__":
    print(json.dumps(vertical_branches(), indent=2, allow_nan=False))
