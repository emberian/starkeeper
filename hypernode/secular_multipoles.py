"""Hessians of the mean Newtonian potential about coplanar circular Kepler rings.

Each leaf pair is expanded about the Kepler separation of its two enclosing
subsystems. All pair, triplet and higher cross terms enter one generating
product of independent mean-anomaly moments. See secular_notes.md.
"""
from math import factorial

import numpy as np
from scipy.special import binom


def pair_hessians(outer, active, offsets, order):
    """Yield Hessian terms of -a_outer U/(G m^2), with sign folded into g,s."""
    n = order//2
    ell = np.arange(n+1)
    fac = np.array([float(factorial(i)) for i in ell])
    circ = [(x**(2*ell) / fac**2) for x in offsets]
    harmonic = [x * f / (ell+1) for x, f in zip(offsets, circ)]
    weight_same = (binom(-0.5, ell)*fac)**2
    weight_adj = 2*binom(-0.5, ell+1)*binom(-0.5, ell)*(ell+1)*fac**2*ell
    node_same = (binom(-1.5, ell)*fac)**2
    node_adj = binom(-1.5, ell+1)*binom(-1.5, ell)*(ell+1)*fac**2
    diag_moment = (2*ell)*(2*ell+1)/4
    # Product of the low-degree polynomial moments, truncated by hierarchy order.
    def multiply(factors):
        p = np.ones(1)
        for f in factors:
            p = np.convolve(p, f)[:n+1]
        return np.pad(p, (0,n+1-len(p)))

    def weighted(p, weights, count):
        return np.dot(p[:count], weights[:count])

    yield "apsidal", outer, outer, 2*np.dot(multiply(circ)*diag_moment, weight_same)
    for i, idx in enumerate(active):
        others = [f for j,f in enumerate(circ) if j != i]
        yield ("apsidal", idx, idx,
               2*np.dot(multiply([circ[i]*diag_moment, *others]), weight_same))
        linear = -(2*ell+3)/2 * harmonic[i]
        yield ("apsidal", idx, outer,
               weighted(multiply([linear, *others]), weight_adj, (order+1)//2))
        # Common inclination is a rigid rotation. Each coupling contributes a
        # signed graph Laplacian for (I_i-I_j)^2.
        yield ("tilt", idx, outer, offsets[i]/2 *
               weighted(multiply([harmonic[i], *others]), node_adj, n))
        for j in range(i):
            base = [f for k,f in enumerate(circ) if k not in (i, j)]
            rhs = -(2*ell+3)/2 * harmonic[j]
            p = multiply([linear, rhs, *base])
            yield "apsidal", idx, active[j], 2*weighted(p, weight_same[1:], n)
            p = multiply([harmonic[i], harmonic[j], *base])
            yield ("tilt", idx, active[j], offsets[i]*offsets[j]/2 *
                   weighted(p, node_same[1:], max(0,n-1)))


def matrices(nodes, paths, axes, mass, grav, order):
    aps = np.zeros((len(nodes), len(nodes)))
    nodal = np.zeros_like(aps)
    for k, node in enumerate(nodes):
        for left in node.left:
            for right in node.right:
                delta = paths[right] - paths[left]
                delta[k] = 0
                active = np.flatnonzero(delta)
                offsets = delta[active]*axes[active]/axes[k]
                weight = grav*mass**2/axes[k]
                for kind, i, j, value in pair_hessians(k, active, offsets, order):
                    value *= weight
                    if kind == "tilt":
                        nodal[i,i] += value
                        nodal[j,j] += value
                        nodal[i,j] -= value
                        nodal[j,i] -= value
                    else:
                        aps[i,j] += value
                        if i != j:
                            aps[j,i] += value
    return aps, nodal


def remainder(nodes, paths, mass, order):
    """Enclose secular Hessian tail in normalized spectral norm, in rad/yr."""
    from mpmath import iv
    grav = 4*iv.pi**2
    m0 = iv.mpf(str(mass))
    axes = [iv.mpf(node.axis) for node in nodes]
    masses = [len(node.leaves)*m0 for node in nodes]
    actions = [m/4*iv.sqrt(grav*m*a) for m,a in zip(masses, axes)]
    zero = iv.mpf(0)
    row_aps = [zero for _ in nodes]
    row_tilt = [zero for _ in nodes]
    for k, node in enumerate(nodes):
        for left in node.left:
            for right in node.right:
                delta = paths[right] - paths[left]
                delta[k] = 0
                idx = list(np.flatnonzero(delta))
                if not idx:
                    continue
                x = {i:abs(delta[i])*axes[i]/axes[k] for i in idx}
                rho = sum(x.values())
                assert rho.b < 1
                def tail(n):
                    # Sum (s+2)^2 rho^s for s >= n.
                    r = 1-rho
                    return rho**n*((n+2)**2/r + 2*(n+2)*rho/r**2 + rho*(1+rho)/r**3)
                bound = grav*m0**2 / axes[k]
                aps = bound*tail(order+1)
                x[k] = iv.mpf(1)
                idx.append(k)
                for i in idx:
                    for j in idx:
                        norm = iv.sqrt(actions[i]*actions[j])
                        row_aps[i] += aps/norm
                        if i == j:
                            continue
                        count = int(i != k) + int(j != k)
                        tilt = bound*x[i]*x[j]/2*tail(order-count+1)
                        row_tilt[i] += tilt*(1/actions[i] + 1/norm)
    return max(z.b for z in row_aps), max(z.b for z in row_tilt)
