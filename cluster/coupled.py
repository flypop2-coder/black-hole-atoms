# SPDX-License-Identifier: Apache-2.0
"""One common background plus records created at both ends of a contact.

All coefficients for the tetrahedron are in Q(sqrt(6)). Coordinates of the
four neighbors are sqrt(3) times the relative distances in equilibrium radii.
Time is measured in equilibrium radius**(3/2). Positions, velocities and
the five inertias are all dynamical variables.
"""
from __future__ import annotations

from fractions import Fraction as Q
from functools import lru_cache
from math import dist, sqrt
from typing import NamedTuple

import simplex as sm
from exact import Root, check, sign

W = Root(6, Q(0), Q(1, 4))
MU, BETA, DRAG = Q(5, 3), Q(1, 10), Q(1, 2)
P = (sm.ZERO,)+sm.POINTS[4]
M = (MU, 1, 1, 1, 1)
DIMS = 29


class Params(NamedTuple):
    radius: Root
    background: Root
    coefficient: Root  # alpha/R


@lru_cache(None)
def parameters():
    u, v = sm.geometry(4, MU, W)
    a = 2-BETA*(MU+1)
    c = 4*a
    o = MU*a+3*W*(2-2*BETA)
    t = (MU-1)/(MU*c-o)
    b = 1-t*o
    check(sign(b) > 0 and sign(t) > 0, "invalid background or record rate")
    check(sign(b/MU+t*c-1) == 0 and sign(b+t*o-1) == 0, "unbalanced records")
    return Params(u/v, b, t)


def state():
    return tuple(map(float, sm.flat(P[1:])+(0,)*12+M))


@lru_cache(None)
def numeric():
    return tuple(map(float, parameters()))


def derivative(x, rate):
    """Direct nonlinear right hand side without symmetry reductions."""
    positions = [sm.ZERO]+[x[i:i+3] for i in range(0, 12, 3)]
    velocity, m = x[12:24], x[24:]
    r, b, t = numeric()
    y = [tuple(a*r/sqrt(3) for a in v) for v in positions]
    a = sm.acceleration(y, m)
    relative = sm.flat(sm.sub(v, a[0]) for v in a[1:])
    force = tuple(sqrt(3)*r*r*f-float(DRAG)*v for f, v in zip(relative, velocity))
    dm = tuple(rate*(b-u+t*sum(
        u*v*(2-float(BETA)*(u+v))*r/dist(y[i], y[j])
        for j, v in enumerate(m) if i != j)) for i, u in enumerate(m))
    return tuple(velocity)+force+dm


@lru_cache(None)
def unscaled():
    """Construct the full first derivative at rate one, before block reduction."""
    r, _, t = parameters()
    u, _, k = sm.linearization(4, MU, W)
    idx = range(5)
    zero = W*0
    h = [[zero]*5 for _ in idx]
    e = [[(zero,)*3]*5 for _ in idx]
    for i in idx:
        for j in idx:
            if i == j:
                continue
            v = W if i*j else W.other(1)
            h[i][j] = M[j]*v
            e[i][j] = tuple(M[j]*v**3*a for a in sm.sub(P[j], P[i]))
    degree = list(map(sum, h))
    f = [tuple(map(sum, zip(*row))) for row in e]
    matrix = [[zero]*DIMS for _ in range(DIMS)]
    for i in range(12):
        matrix[i][i+12] = W.other(1)
        matrix[i+12][i+12] = W.other(-DRAG)
        matrix[i+12][:12] = [entry/u for entry in k[i]]
    # A change of m_j rescales column j of both weighted matrices.
    for j in idx:
        da = []
        for i in idx:
            da.append(tuple((e[i][j][c]+(
                h[i][j]*f[j][c]-e[i][j][c]*degree[j]
                +sum(h[i][l]*e[l][j][c]-e[i][l][c]*h[l][j]
                     for l in idx))/(2*r))/M[j] for c in range(3)))
        for row, val in enumerate(sm.flat(sm.sub(v, da[0]) for v in da[1:])):
            matrix[row+12][j+24] = val
    # Each contact creates a record at each endpoint. A displacement
    # changes 1/d, while a mass change also alters the return probability.
    for i in idx:
        row = matrix[24+i]
        row[24+i] -= 1
        for j in idx:
            if i == j:
                continue
            u0 = W if i*j else W.other(1)
            amp = t*M[i]*h[i][j]
            rem = 2-BETA*(M[i]+M[j])
            row[24+i] += amp*(rem-BETA*M[i])/M[i]
            row[24+j] += amp*(rem-BETA*M[j])/M[j]
            for axis, delta in enumerate(sm.sub(P[j], P[i])):
                val = amp*rem*delta*u0**2/3
                if i:
                    row[3*(i-1)+axis] += val
                if j:
                    row[3*(j-1)+axis] -= val
    return matrix


def jacobian(rate):
    """Varying the timescale only rescales the last five rows."""
    j = unscaled()
    return j[:24]+[[rate*x for x in row] for row in j[24:]]


def basis():
    out = []
    for name, vecs in sm.basis(4):
        cols = [v+(0,)*17 for v in vecs]+[(0,)*12+v+(0,)*5 for v in vecs]
        if name == "size":
            cols += [(0,)*24+(1, 0, 0, 0, 0), (0,)*24+(0, 1, 1, 1, 1)]
        elif name == "coupled":
            z = vecs[0][:3]
            cols.append((0,)*25+tuple(sm.dot(z, p) for p in P[1:]))
        out.append((name, cols))
    return out


@lru_cache(None)
def blocks():
    """Every block at arbitrary rate follows by rescaling its record rows."""
    return sm.reduced(4, unscaled(), exact=True, parts=basis())
