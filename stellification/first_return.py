#!/usr/bin/env python3
"""First exterior orbit after one parabolic passage through a MESA planet.

Compare the osculating two-body apocenter with the circular-orbit solar Hill
scale. The Sun and the satellites are absent from the integration.
"""
import argparse
import csv
import math
from pathlib import Path

from scipy.optimize import brentq

from ostriker_settling import G, M_CERES, M_SUN, YR_SEC, load_mesa_host_profile, pass_exit

AU = 149597870700.
A_JUP = 5.202887 * AU  # JPL approximate elements, J2000


def exterior_arc(gm, radius, binding_energy, angular_momentum):
    """Apocenter and exit-to-reentry time of the exterior elliptic arc."""
    a = gm / (2 * binding_energy)
    e = math.sqrt(1 - angular_momentum**2 / (gm * a))
    anomaly = math.acos(max(-1., min(1., (1 - radius/a) / e)))
    mean_anomaly = anomaly - e * math.sin(anomaly)
    return a * (1 + e), 2 * (math.pi - mean_anomaly) * math.sqrt(a**3 / gm)


def retention(host, mass, peri, hill):
    gm = G * host.mass
    work, h = pass_exit(host, mass, peri, 0.)
    apo, duration = exterior_arc(gm, host.radius, work, h)
    vmax = None
    if apo < hill:
        def margin(speed):
            loss, ell = pass_exit(host, mass, peri, speed)
            return speed**2 / 2 - loss + gm / hill - ell**2 / (2 * hill**2)
        upper = 2 * math.sqrt(2 * work)
        while margin(upper) < 0:
            upper *= 2
        vmax = brentq(margin, 0., upper, xtol=1e-7)
    return dict(seed_kg=mass, conservative_peri_over_R=peri,
                parabolic_loss_J_kg=work, parabolic_exit_h_m2_s=h,
                two_body_apocenter_over_R=apo/host.radius,
                Hill_radius_m=hill, two_body_apocenter_over_Hill=apo/hill,
                two_body_exterior_flight_yr=duration/YR_SEC,
                below_Hill_vinf_ceiling_m_s=vmax)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('profile', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    host = load_mesa_host_profile(args.profile)
    hill = A_JUP * (host.mass / (3 * M_SUN))**(1/3)
    with args.output.open('w', newline='') as f:
        fieldnames = None
        for mass in sorted([10.**i for i in range(16, 24)] + [M_CERES]):
            for peri in (0., 0.5, 0.9, 0.99):
                row = retention(host, mass, peri, hill)
                if fieldnames is None:
                    fieldnames = list(row)
                    writer = csv.DictWriter(f, fieldnames=fieldnames, lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)


if __name__ == '__main__':
    main()
