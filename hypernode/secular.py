"""Secular modes, angular-momentum enclosures and physical clearances of the binary tree."""
import csv
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy.linalg import eigh

from orbits import BODY_MASS, BODY_RADIUS, G, NODES
from secular_multipoles import matrices, remainder

HERE = Path(__file__).resolve().parent
iv.dps = 55


@dataclass(frozen=True)
class Binary:
    name: str
    left: tuple
    right: tuple
    axis: str

    @property
    def leaves(self):
        return self.left + self.right


def read_catalogue():
    nodes = []
    for node in NODES:
        start, stop = node["start"], node["stop"]
        half = (start + stop) // 2
        nodes.append(Binary(node["node"], tuple(range(start, half)),
                            tuple(range(half, stop)), str(node["a_AU"])))
    return nodes, str(BODY_MASS), G, iv.mpf(math.nextafter(BODY_RADIUS, math.inf))


def write_csv(name, rows):
    with (HERE / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def path_offsets(nodes, nleaf):
    """Leaf position relative to the tree barycentre, as coefficients of right-minus-left orbits."""
    b = np.zeros((nleaf, len(nodes)))
    for k, node in enumerate(nodes):
        assert len(node.left) == len(node.right)
        b[list(node.left), k] = -0.5
        b[list(node.right), k] = 0.5
    return b


def linear_modes(nodes, mass, grav):
    n = len(nodes)
    axes = np.array([float(k.axis) for k in nodes])
    masses = np.array([len(k.leaves) * mass for k in nodes])
    actions = masses / 4 * np.sqrt(grav * masses * axes)
    weights = np.sqrt(actions[:, None] * actions[None, :])
    b = path_offsets(nodes, len(nodes[-1].leaves))
    apsidal = np.zeros((n, n))
    nodal = np.zeros_like(apsidal)
    third = np.zeros_like(apsidal)
    moments = []
    for k, node in enumerate(nodes):
        # Each physical leaf pair belongs to exactly its lowest common binary.
        paths = np.stack([b[r] - b[l] for l in node.left for r in node.right])
        assert np.all(paths[:, k] == 1)
        paths[:, k] = 0
        second = np.sum(paths**2, axis=0)
        single_third = np.sum(paths**3, axis=0)
        assert np.all(single_third == 0)  # exact dyadic moments of equal components
        mixed = (paths**2).T @ paths
        for i in np.flatnonzero(second):
            weight = 3/4 * grav * mass**2 * second[i] * axes[i]**2 / axes[k]**3
            for s in (i, k):
                apsidal[s, s] += weight
                nodal[s, s] -= weight
            nodal[i, k] += weight
            nodal[k, i] += weight
        for i, u in zip(*np.nonzero(mixed)):
            # Signed mass moment of r_i^2 r_u. Include nonadjacent descendants.
            assert set(nodes[i].leaves) < set(nodes[u].leaves) < set(node.leaves)
            weight = (9/8 * grav * mass**2 * mixed[i, u] * axes[i]**2 *
                      axes[u] / axes[k]**4)
            third[u, k] += weight
            third[k, u] += weight
            moments.append(dict(inner=nodes[i].name, middle=nodes[u].name, outer=node.name,
                                signed_mass_moment_Msun2=mass**2 * mixed[i, u],
                                g_middle_outer_rad_yr=weight / weights[u, k]))
    write_csv("secular_octupoles.csv", moments)
    modes = []
    models = [("quadrupole_apsidal", apsidal), ("through_octupole_apsidal", apsidal + third),
              ("through_octupole_nodal", nodal)]
    for order in (3, 10, 16):
        aps_k, nodal_k = matrices(nodes, b, axes, mass, grav, order)
        if order == 3:
            assert np.allclose(aps_k, apsidal + third, rtol=1e-12, atol=1e-14)
            assert np.allclose(nodal_k, nodal, rtol=1e-12, atol=1e-14)
        else:
            models.extend([(f"order_{order}_apsidal", aps_k), (f"order_{order}_nodal", nodal_k)])
    for name, matrix in models:
        dynamical = matrix / weights
        frequencies, vectors = eigh(dynamical)
        if name.endswith("nodal"):
            assert np.linalg.norm(dynamical @ np.sqrt(actions)) < 1e-12
            # Rigid-tilt symmetry of the isolated Hamiltonian gives an exact null mode.
            assert abs(frequencies[-1]) < 1e-12
            frequencies[-1] = 0
        for idx, (freq, vector) in enumerate(zip(frequencies, vectors.T)):
            modes.append(dict(model=name, mode=idx, rad_per_year=freq,
                              period_year="" if freq == 0 else 2*math.pi/abs(freq),
                              largest_action_component=nodes[np.argmax(abs(vector))].name))
    write_csv("secular_modes.csv", modes)
    tail_g, tail_s = remainder(nodes, b, mass, 16)
    print("Order 16 apsidal and nodal spectral truncation bounds (rad/yr):",
          upper(tail_g), upper(tail_s))
    print("Largest net octupole coupling / (rad/yr)", np.max(abs(third / weights)))


def upper(interval):
    return math.nextafter(float(interval.b), math.inf)


def lower(interval):
    return math.nextafter(float(interval.a), -math.inf)


def max_iv(values):
    """The greatest upper endpoint bounds a maximum of uncertain positive distances."""
    return max(v.b for v in values)


def enclosures(nodes, mass, body_radius):
    # All ratios below are independent of G. Decimal inputs interpreted exactly
    # by outward rounding in mpmath.iv.
    mass = iv.mpf(mass)
    radii = [iv.mpf(k.axis) for k in nodes]
    actions = []
    for k, a in zip(nodes, radii):
        m = len(k.leaves) * mass
        actions.append(m / 4 * iv.sqrt(m * a))
    result = []
    for case, e_max, inc_max, da_max in (("mean_initial_box", "0.001", "0.001", "0"),
                                ("mean_planar_kick_box", "0.05", "0", "0"),
                                ("osculating_action_condition", "0", "0", "0.001")):
        e0, i0, drift = (iv.mpf(x) for x in (e_max, inc_max, da_max))
        amd = sum(actions) * (iv.sqrt(1 + drift) - iv.sqrt(1-e0**2) * iv.cos(i0))
        extent = {(leaf,): body_radius for leaf in nodes[-1].leaves}
        for node, axis, action in zip(nodes, radii, actions):
            d = amd / (action * iv.sqrt(1-drift))
            assert d.b < 1
            # Both endpoints of d are positive and 2d - d^2 is increasing.
            ecc = iv.sqrt(d * (2-d))
            peri = axis * (1-drift) * (1-ecc)
            apo = axis * (1+drift) * (1+ecc)
            child_extent = (extent[node.left], extent[node.right])
            # offsets from the parent barycentre equal half the relative separation.
            extent[node.leaves] = apo / 2 + max_iv(child_extent)
            gap = peri - sum(child_extent)
            assert gap.a > 0
            # Every individual leaf-pair perturbation obeys |delta|/R <= q.
            # Subtract the two surface radii to recover the centre offsets.
            q = (sum(child_extent) - 2*body_radius) / peri
            assert q.b < 1
            tail = q**4 / (1-q)
            result.append(dict(condition=case, binary=node.name, e_initial_max=e_max,
                               i_initial_max_rad=inc_max, assumed_abs_delta_a_over_a=da_max,
                               e_max_upper=upper(ecc), subtree_surface_gap_AU_lower=lower(gap),
                               offset_ratio_upper=upper(q) if len(node.leaves) > 2 else 0,
                               neglected_potential_over_monopole_upper=upper(tail) if len(node.leaves) > 2 else 0))
    write_csv("secular_bounds.csv", result)


if __name__ == "__main__":
    nodes, mass, grav, body_radius = read_catalogue()
    linear_modes(nodes, float(mass), grav)
    enclosures(nodes, mass, body_radius)
