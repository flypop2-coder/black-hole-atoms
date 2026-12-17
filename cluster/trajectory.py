# SPDX-License-Identifier: Apache-2.0
"""Deterministic nonlinear checks. No projection onto any shape is used."""
from __future__ import annotations

from itertools import combinations
from math import acos, degrees, dist, hypot, sqrt
from typing import NamedTuple

import simplex as model


def box_axes(axes, mu):
    """For a unit-radius box, return (V_i, R_i) for its three axes."""
    if mu <= 0 or len(axes) != 3 or abs(hypot(*axes)-1) > 1.e-12:
        raise ValueError("positive inertia ratio and unit vector required")
    b = [1/(2*sqrt(1-x*x)) for x in axes]
    degree = mu+sum(b)
    result = []
    for i in range(3):
        v = mu+2*sum(t**3 for j, t in enumerate(b) if j != i)
        h = 2*b[i]-sum(b)
        result.append((v, (degree-h+mu*(4-degree)/v)/2))
    return result


def square(mu):
    """Radius and out-of-plane response scaled by the square's own R**3."""
    (v, r), _, (vz, rz) = box_axes((sqrt(.5), sqrt(.5), 0.), mu)
    return r, vz*(rz/r-1)


class Sample(NamedTuple):
    start: str
    ratio: float
    time: float
    min_angle: float
    max_angle: float
    radial_error: float
    edge_error: float
    max_speed: float


def initial(start, mu):
    """Coordinates relative to the moving center, in tetrahedral radii."""
    if start in ("flat", "raised"):
        half = square(mu)[0]/model.radius(4, mu)/sqrt(2)
        z = .01 if start == "raised" else 0.
        return model.flat(tuple(a*q for a, q in zip(p, (half, half, z)))
                          for p in model.POINTS[4])
    if start == "offset":
        # Shift all four neighbors together, preserving every exterior edge.
        return model.flat(tuple(v/sqrt(3)+e for v, e in zip(p, (.01, -.005, .007)))
                          for p in model.POINTS[4])
    raise ValueError("unknown initial condition")


def positions(q):
    return [q[i:i+3] for i in range(0, 12, 3)]


def describe(start, mu, t, q):
    p = positions(q)
    angles = []
    edges = []
    for a, b in combinations(p, 2):
        c = model.dot(a, b)/(hypot(*a)*hypot(*b))
        angles.append(degrees(acos(min(1., max(-1., c)))))
        edges.append(abs(dist(a, b)*sqrt(3/8)-1))
    return Sample(start, mu, t, min(angles), max(angles),
                  max(abs(hypot(*a)-1) for a in p), max(edges),
                  max(hypot(*a) for a in positions(q[12:])))


def step(state, rhs, dt):
    def increment(direction, h):
        return tuple(q+h*v for q, v in zip(state, direction))
    a = rhs(state)
    b = rhs(increment(a, dt/2))
    c = rhs(increment(b, dt/2))
    d = rhs(increment(c, dt))
    return tuple(q+dt/6*(x+2*y+2*z+w) for q, x, y, z, w in zip(state, a, b, c, d))


def simulate(start, mu, end=80, per_unit=10, damping=.5):
    """Integrate in time units R**(3/2) using fourth-order Runge-Kutta."""
    r = model.radius(4, mu)
    q = initial(start, mu)+(0.,)*12

    def rhs(state):
        points = positions(tuple(r*x for x in state[:12]))
        acc = model.flat(model.relative(points, mu))
        return state[12:]+tuple(r*r*a-damping*v for a, v in zip(acc, state[12:]))

    yield describe(start, mu, 0, q)
    for t in range(1, end+1):
        for _ in range(per_unit):
            q = step(q, rhs, 1/per_unit)
        yield describe(start, mu, t, q)
