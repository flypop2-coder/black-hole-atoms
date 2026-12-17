# SPDX-License-Identifier: Apache-2.0
"""All-target lattice calculation using the original relay Green function.

This computation works at finite lattice distances. It does not use the
continuum response to set the sign or to compute the equilibrium observable.
"""
from __future__ import annotations

from functools import lru_cache
from math import pi, sqrt, fsum, isfinite, dist, exp
from pathlib import Path
import sys
from typing import NamedTuple

import simplex

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"relics"))
try:
    from lattice import ORIGIN, green, kernel, probability, site, sub
finally:
    sys.path.pop(0)


def inverse(matrix):
    n = len(matrix)
    rows = [list(r)+[float(i == j) for j in range(n)] for i, r in enumerate(matrix)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        d = rows[i][i]
        if not d:
            raise ArithmeticError("singular renewal system")
        rows[i] = [x/d for x in rows[i]]
        for j in range(n):
            if i != j:
                f = rows[j][i]
                rows[j] = [x-f*y for x, y in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


@lru_cache(8192)
def visit(x, survival, order):
    return green(x, survival, order), kernel(x, survival, order)


class Moments(NamedTuple):
    # [i][j] is the first successful receiver j after emission by i.
    hits: list
    directions: list


def moments(points, kappas, survival=1., order=64):
    positions = [site(p) for p in points]
    n = len(positions)
    if n != len(kappas) or len(set(positions)) != n or n < 2:
        raise ValueError("one effective receptivity per distinct site required")
    g = green(ORIGIN, survival, order)
    if not all(0 < k <= 1/g for k in kappas):
        raise ValueError("effective receptivity outside (0,1/G(0)]")
    idx = range(n)
    # a contains the unrestricted visits with the initial emission removed.
    a = [[0.]*n for _ in idx]
    f = [[ORIGIN]*n for _ in idx]
    for i in idx:
        a[i][i] = g-1.
        for j in range(i+1, n):
            v, vec = visit(sub(positions[j], positions[i]), survival, order)
            a[i][j] = a[j][i] = v
            f[i][j] = vec
            f[j][i] = tuple(-x for x in vec)
    b = inverse([[a[i][j] if i != j else 1/kappas[i] for j in idx] for i in idx])
    p = [[fsum(a[i][k]*b[k][j] for k in idx) for j in idx] for i in idx]
    d = [[tuple(fsum(f[i][k][c]*b[k][j] for k in idx)
                for c in range(3)) for j in idx] for i in idx]
    return Moments(p, d)


def response(data, masses, kept):
    """Expected acceleration per body for unit launch per record and unit mark."""
    probability(kept)
    if len(data.hits) != len(masses) or any(not isfinite(m) or m <= 0 for m in masses):
        raise ValueError("one positive inertia per site required")
    d = data.directions
    idx = range(len(masses))
    return [tuple(fsum((1-kept)*d[i][j][c]+kept*masses[j]/masses[i]*d[j][i][c]
                       for j in idx) for c in range(3)) for i in idx]


def arrangement(n, side):
    if n not in simplex.POINTS or type(side) is not int or side < 2:
        raise ValueError("N=2,3,4 and integer dilation >=2 required")
    return [ORIGIN]+[tuple(side*v for v in p) for p in simplex.POINTS[n]]


def receptors(masses, kappa, survival, order):
    """Keep the microscopic probability b_i fixed as path survival changes."""
    g = green(ORIGIN, 1., order)
    shift = green(ORIGIN, survival, order)-g
    if not all(0 < kappa*m <= 1/g for m in masses):
        raise ValueError("unphysical zero-loss capture probability")
    return [kappa*m/(1+kappa*m*shift) for m in masses]


def tune(points, masses, kappa=.25, order=64, survival=1.):
    """Tune the direction fraction by cancelling the first radial component."""
    ks = receptors(masses, kappa, survival, order)
    data = moments(points, ks, survival, order)
    a, b = [simplex.dot(response(data, masses, q)[1], points[1]) for q in (0, 1)]
    eta = -a/(b-a)
    if not 0 < eta < .5:
        raise ArithmeticError("no admissible tuning in this experiment")
    return eta, data


def finite_matrix(points, masses, kept, kappa=.25, order=64, survival=1.):
    """Central differences at the six adjacent sites, in the continuum units."""
    n = len(points)-1
    d = dist(points[1], ORIGIN)
    factor = 2*pi*d**3/(kappa*(1-2*kept))
    ks = receptors(masses, kappa, survival, order)

    def moved(pos):
        data = moments(pos, ks, survival, order)
        a = response(data, masses, kept)
        return simplex.flat(sub(y, a[0]) for y in a[1:])

    columns = []
    for i in range(1, n+1):
        for axis in simplex.axes(3):
            plus, minus = list(points), list(points)
            plus[i] = tuple(a+b for a, b in zip(points[i], axis))
            minus[i] = sub(points[i], axis)
            columns.append(tuple((a-b)*factor/2 for a, b in zip(moved(plus), moved(minus))))
    return list(zip(*columns))


class Check(NamedTuple):
    neighbors: int
    ratio: float
    dilation: int
    loss: float
    kept: float
    scaled_radius: float
    limiting_radius: float
    max_matrix_error: float
    max_balance_error: float
    hit_one: float
    first_step_bias: float


def compare(n, mu, side, kappa=.25, order=64, loss=0.):
    points = arrangement(n, side)
    masses = [mu]+[1.]*n
    d = dist(points[1], ORIGIN)
    survival = exp(-(loss/d)**2/6)
    eta, data = tune(points, masses, kappa, order, survival)
    radius = (1-2*eta)*d/(3*kappa/(2*pi))
    net = response(data, masses, eta)
    scale = kappa*(1-2*eta)/(2*pi*d**2)
    max_residual = max(abs(x) for x in simplex.flat(net))/scale
    fd = finite_matrix(points, masses, eta, kappa, order, survival)
    u, v, mat = simplex.linearization(n, mu, sqrt((n-1)/(2*n)), loss)
    err = max(abs(a-b/u) for a, b in zip(simplex.flat(fd), simplex.flat(mat)))
    p = data.hits[0][1]
    bias = dist(ORIGIN, data.directions[0][1])/p
    return Check(n, mu, side, loss, eta, radius, u/v, err, max_residual, p, bias)
