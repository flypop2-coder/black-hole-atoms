# SPDX-License-Identifier: Apache-2.0
"""Geometry, continuum recoil and shape perturbations. Python standard library.

Coordinates in linearization() are p_i=sqrt(length2)*n_i. Physical positions
relative to the central object are R*p_i/sqrt(length2). The derivative is
scaled by R**3, so all its sign tests are unchanged. No central object is
pinned. The routine also works over a quadratic number field (exact.py).
"""
from __future__ import annotations

from fractions import Fraction as Q
from math import sqrt, isfinite, dist, exp
from typing import NamedTuple

ZERO = (0, 0, 0)
# Chosen so that all sites are also valid integer lattice positions.
POINTS = {
    2: ((0, 0, 1), (0, 0, -1)),
    3: ((1, -1, 0), (0, 1, -1), (-1, 0, 1)),
    4: ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)),
}


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def flat(v):
    return tuple(q for point in v for q in point)


def axes(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def geometry(n, mu, w, loss=0):
    """Equilibrium R=U/V. w is radius/edge. loss = screening rate times R.

    Zero loss keeps arithmetic exact for Fraction and quadratic field inputs.
    """
    if not loss:
        a = n*w**3
        v = mu+a
        u = (w*v+n*mu+a*(mu+2*a))/2
        return u, v
    if not isfinite(loss) or loss < 0:
        raise ValueError("finite nonnegative screening length ratio required")
    h = exp(-loss)
    b = w*exp(-loss/w)
    f = (1+loss)*h
    a = n*w**3*(1+loss/w)*exp(-loss/w)
    v = mu*f+a
    u = (b*v+n*mu*f*h+a*(mu*h+(n-1)*b)+loss*mu*(1-mu)*f)/2
    if not (u > 0 and v > 0):
        raise ValueError("no positive equilibrium at these parameters")
    return u, v


def radius(n, mu, loss=0):
    if n not in POINTS or not isfinite(mu) or mu <= 0:
        raise ValueError("N in {2,3,4} and positive inertia ratio required")
    u, v = geometry(n, mu, sqrt((n-1)/(2*n)), loss)
    return u/v


def regular(n, mu, loss=0):
    r = radius(n, mu, loss)
    p = POINTS[n]
    return [ZERO]+[tuple(a*r/sqrt(dot(p[0], p[0])) for a in q) for q in p]


def acceleration(x, masses, sigma=0):
    """Direct leading continuum formula. Works for any number of sites."""
    n = len(x)
    if len(masses) != n or n < 2 or any(not isfinite(m) or m <= 0 for m in masses):
        raise ValueError("positive masses and one mass per site required")
    if any(len(p) != 3 or not all(isfinite(t) for t in p) for p in x):
        raise ValueError("finite three-dimensional sites required")
    if not isfinite(sigma) or sigma < 0:
        raise ValueError("finite nonnegative screening rate required")
    w = [[0.]*n for _ in range(n)]
    e = [[ZERO]*n for _ in range(n)]
    for i in range(n):
        w[i][i] = -sigma*masses[i]
        for j in range(n):
            if i != j:
                d = dist(x[i], x[j])
                if not d:
                    raise ValueError("coincident sites")
                w[i][j] = exp(-sigma*d)*masses[j]/d
                factor = (1+sigma*d)*w[i][j]/d**2
                e[i][j] = tuple(t*factor for t in sub(x[j], x[i]))
    degree = list(map(sum, w))
    direct = [tuple(map(sum, zip(*row))) for row in e]
    result = []
    for i in range(n):
        result.append(tuple(direct[i][k] + .5*sum(
            w[i][j]*direct[j][k] - e[i][j][k]*degree[j] for j in range(n))
            for k in range(3)))
    return result


def relative(x, mu, sigma=0):
    v = acceleration([ZERO]+list(x), [mu]+[1]*len(x), sigma)
    return [sub(q, v[0]) for q in v[1:]]


def linearization(n, mu, w, loss=0):
    """Return U, V and K=U*R^3*d(a_i-a_0)/d(x_j-x_0) at R=U/V.

    At zero loss entries of K are polynomials of degree at most 3 in mu.
    Differentiation is in each coordinate direction at fixed sigma=loss/R.
    """
    p = (ZERO,)+POINTS[n]
    m = (mu,)+(1,)*n
    l2 = dot(p[1], p[1])
    u, v = geometry(n, mu, w, loss)
    index = range(n+1)
    rows = [[(j, sub(p[j], p[i]), w if i*j else 1) for j in index if i != j]
            for i in index]
    # With unit radius, store mass-weighted inverse lengths and first moments.
    h = [[0]*(n+1) for _ in index]
    e = [[ZERO]*(n+1) for _ in index]
    factor = [[0]*(n+1) for _ in index]
    for i in index:
        h[i][i] = -loss*m[i]
        for j, d, t in rows[i]:
            arg = loss/t if loss else 0
            h[i][j] = m[j]*t*(exp(-arg) if loss else 1)
            factor[i][j] = h[i][j]*t**2*(1+arg)
            e[i][j] = tuple(factor[i][j]*q for q in d)
    degree = list(map(sum, h))
    first = [tuple(map(sum, zip(*row))) for row in e]

    def change(direction):
        y = (ZERO,)+tuple(direction[k:k+3] for k in range(0, 3*n, 3))
        dh = [[0]*(n+1) for _ in index]
        de = [[ZERO]*(n+1) for _ in index]
        for i in index:
            for j, d, t in rows[i]:
                z = sub(y[j], y[i])
                # g is the logarithmic derivative of the edge length.
                g = Q(dot(d, z), l2)*t**2
                arg = loss/t if loss else 0
                dh[i][j] = -(1+arg)*g*h[i][j]
                power = 3+arg**2/(1+arg) if loss else 3
                de[i][j] = tuple(factor[i][j]*(b-power*g*a) for a, b in zip(d, z))
        dd = list(map(sum, dh))
        df = [tuple(map(sum, zip(*row))) for row in de]
        out = []
        for i in index:
            out.append(tuple(u*df[i][k]+v*sum(
                dh[i][j]*first[j][k]+h[i][j]*df[j][k]
                -de[i][j][k]*degree[j]-e[i][j][k]*dd[j]
                for j in index)/2 for k in range(3)))
        return flat(sub(z, out[0]) for z in out[1:])
    return u, v, list(zip(*(change(q) for q in axes(3*n))))


def basis(n):
    """Full mutually orthogonal basis. Rows are (block name, column vectors).
    A two-column block is repeated once per independent shift direction.
    """
    p = POINTS[n]
    l2 = dot(p[0], p[0])
    blocks = [("size", [flat(p)])]
    rotation_axes = [(1, -1, 0), (1, 1, -2), (1, 1, 1)] if n == 3 else axes(3)
    for axis in rotation_axes:
        rot = flat(cross(axis, a) for a in p)
        if any(rot):
            blocks.append(("rotation", [rot]))
    if n == 2:
        for k, axis in enumerate(axes(3)):
            blocks.append(("bend" if k < 2 else "slide", [flat([axis]*n)]))
    if n == 3:
        blocks.append(("lift", [flat([(1, 1, 1)]*n)]))
    if n == 4:
        for axis in [(1, -1, 0), (1, 1, -2)]:
            blocks.append(("stretch", [flat(tuple(d*x for d, x in zip(axis, a)) for a in p)]))
    if n >= 3:
        shifts = axes(3) if n == 4 else [(1, -1, 0), (1, 1, -2)]
        for z in shifts:
            shape = flat(tuple((n-1)*dot(a, z)*x-l2*v for x, v in zip(a, z))
                         for a in p)
            blocks.append(("coupled", [flat([z]*n), shape]))
    return blocks


def reduced(n, matrix, exact=False, parts=None):
    """Return every distinct invariant block. Certify spanning and action."""
    if parts is None:
        parts = basis(n)
    unique = {}
    if exact:
        all_vectors = [a for _, b in parts for a in b]
        if len(all_vectors) != len(matrix):
            raise ArithmeticError("wrong basis size")
        for i, col in enumerate(all_vectors):
            if dot(col, col) <= 0 or any(dot(col, x) for x in all_vectors[:i]):
                raise ArithmeticError("invalid basis")
    for name, group in parts:
        actions = [[dot(row, c) for row in matrix] for c in group]
        block = tuple(tuple(dot(col, y)/dot(col, col) for y in actions) for col in group)
        if exact:
            for j, y in enumerate(actions):
                for k, actual in enumerate(y):
                    rebuilt = sum(block[i][j]*x[k] for i, x in enumerate(group))
                    if actual != rebuilt:
                        raise ArithmeticError((name, "component outside block"))
            if name in unique and block != unique[name]:
                raise ArithmeticError((name, "broken degeneracy"))
        unique[name] = block
    return unique


class Mode(NamedTuple):
    kind: str
    count: int
    value: complex


def modes(n, mu, loss=0):
    """Values for visualization only. exact.py certifies the stability signs."""
    radius(n, mu, loss)
    w = sqrt((n-1)/(2*n))
    u, _, mat = linearization(n, float(mu), w, loss)
    for name, block in reduced(n, mat).items():
        count = sum(key == name for key, _ in basis(n))
        if len(block) == 1:
            yield Mode(name, count, complex(block[0][0]/u))
        else:
            (a, b), (c, d) = block
            disc = (a-d)**2+4*b*c
            root = sqrt(disc) if disc >= 0 else 1j*sqrt(-disc)
            for sign in (-1, 1):
                yield Mode(name, count, complex((a+d+sign*root)/(2*u)))
