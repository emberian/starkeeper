"""Evaluate equilibrium-tide power from the full Newtonian forcing on each leaf."""
from pathlib import Path
import numpy as np
from orbits import N, PERIOD, A, BODY_MASS, BODY_RADIUS, G, make_simulation, write_csv

YEAR_S = 31557600.
MSUN_KG = 1.98847e30
AU_M = 149597870700.
ROT = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 0.]])


def heating_coefficients(state):
    """Quadratic coefficients of ||dE/dt - Omega [Jz,E]||^2 for each body."""
    r = state[None, :, :3] - state[:, None, :3]
    v = state[None, :, 3:] - state[:, None, 3:]
    d = np.linalg.norm(r, axis=2)
    np.fill_diagonal(d, np.inf)
    unit = r / d[:, :, None]
    u = (unit*v).sum(axis=2) / d
    n_dot = v / d[:, :, None] - u[:, :, None] * unit
    dyad = unit[..., :, None] * unit[..., None, :]
    tidal = 3 * dyad - np.eye(3)
    prefactor = (G * BODY_MASS / d**3)[..., None, None]
    dshape = 3 * (n_dot[..., :, None]*unit[..., None, :] + unit[..., :, None]*n_dot[..., None, :])
    edot = (prefactor * (dshape - 3 * u[..., None, None] * tidal)).sum(axis=1)
    E = (prefactor * tidal).sum(axis=1)
    spin = ROT @ E - E @ ROT
    return np.stack([(edot*edot).sum(axis=(1, 2)), (spin*edot).sum(axis=(1, 2)),
                     (spin*spin).sum(axis=(1, 2))], axis=1)


def run(out):
    sim = make_simulation()
    sim.integrator = "ias15"
    state = np.empty((N, 6))
    averages = np.zeros((2, N, 3))
    count = 20480
    for i in range(count):
        # Midpoint quadrature resolves the shortest binary and its harmonics.
        sim.integrate((i + 0.5) * PERIOD[0] / 16)
        sim.serialize_particle_data(xyzvxvyvz=state)
        averages[i//(count//2)] += heating_coefficients(state) / (count//2)
    omega = averages.mean(axis=0)[:, 1] / averages.mean(axis=0)[:, 2]
    mean_square = averages[:, :, 0] - 2*omega*averages[:, :, 1] + omega**2*averages[:, :, 2]
    # Input E and time are yr^-2 and yr; report watts for k2 * Delta t = 1 second.
    power = (BODY_RADIUS**5 / (6*G) * mean_square * MSUN_KG * AU_M**2 / YEAR_S**4)
    rows = []
    for k in range(N):
        node = k // 2
        pair_watt = power[:, [2*node, 2*node+1]].sum(axis=1).mean()
        binding_joule = G*BODY_MASS**2/(2*A[node]) * MSUN_KG*AU_M**2 / YEAR_S**2
        rows.append(dict(leaf=k, omega_minheat_over_n=omega[k]*PERIOD[node]/(2*np.pi),
                         W_at_k2lag_1s=power[:, k].mean(),
                         first_half_W=power[0, k], second_half_W=power[1, k],
                         pair_E_over_P_yr_at_k2lag_1s=binding_joule / (pair_watt*YEAR_S),
                         pair_k2lag_s_for_E_over_P_1e13yr=binding_joule / (pair_watt*YEAR_S*1e13)))
    write_csv(out/"orbit_tides.csv", rows)


if __name__ == "__main__":
    run(Path(__file__).resolve().parent)
