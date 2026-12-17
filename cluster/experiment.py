# SPDX-License-Identifier: Apache-2.0
"""Joint evolution from five equal inertias; shape tests ignore the labels."""
from __future__ import annotations

from itertools import combinations
from math import dist, sqrt
from typing import NamedTuple

import coupled
import simplex as sm
import trajectory

# Asymmetric perturbations break the reflection constraints of the exact box.
OFFSET = ((.001, -.003, .002), (0., -.002, .005), (.002, -.004, .003),
          (.002, .005, -.004))
IDX = range(5)
PAIRS = tuple(combinations(IDX, 2))


def initial(height):
    u = (.7, .7, height)
    pos = sm.flat(tuple(sqrt(3)*(sign*r+delta) for sign, r, delta in zip(p, u, e))
                  for p, e in zip(coupled.P[1:], OFFSET))
    return pos+(0.,)*12+(1.,)*5


def distances(points):
    return {pair: dist(points[pair[0]], points[pair[1]]) for pair in PAIRS}


def tetra_error(edges):
    """Absolute distance error for the specified equilibrium radius, in R."""
    def error(center):
        return max(abs(d-(1. if center in pair else sqrt(8/3)))
                   for pair, d in edges.items())
    return min((error(i), i) for i in IDX)


def bipyramid_error(edges):
    """Try all ten choices of poles. Fit an equilateral equator and two
    opposite poles at equal height using the equatorial and polar distances.
    """
    def fit(poles):
        d = [x for pair, x in edges.items() if not set(pair).intersection(poles)]
        side = sum(d)/3
        height = edges[poles]/2
        target = sqrt(side**2/3+height**2)
        err = max(abs(v-(target if set(pair).intersection(poles) else side))
                  for pair, v in edges.items() if pair != poles)
        return err, poles, side, height, target
    return min(map(fit, PAIRS))


class Sample(NamedTuple):
    height: float
    rate: float
    time: int
    m0: float
    m1: float
    m2: float
    m3: float
    m4: float
    theta_min: float
    theta_max: float
    tetra_error: float
    center: str
    bipyramid_error: float
    poles: str
    equator_edge: float
    pole_height: float
    pole_edge: float
    speed: float


def row(height, rate, time, x):
    q = [a/sqrt(3) for a in x[:24]]
    d = distances([sm.ZERO]+trajectory.positions(q))
    tet, center = tetra_error(d)
    bip, poles, side, high, cross = bipyramid_error(d)
    obs = trajectory.describe("joint", 1., time, q)
    # A label is meaningful only for a sufficiently close template.
    return Sample(height, rate, time, *x[24:], obs.min_angle, obs.max_angle,
                  tet, str(center) if tet < .001 else "-", bip,
                  "-".join(map(str, poles)) if bip < .001 else "-", side, high,
                  cross, obs.max_speed)


def evolve(height, rate=.25, end=240, per_unit=10):
    x = initial(height)

    def rhs(y):
        # beta*m <= (g-1)/g = 0.3405... . A conservative cutoff suffices.
        if not min(y[24:]) > 0 or max(y[24:]) > 3.4:
            raise ArithmeticError("inertia outside capture model")
        return coupled.derivative(y, rate)

    yield row(height, rate, 0, x)
    for time in range(1, end+1):
        for _ in range(per_unit):
            x = trajectory.step(x, rhs, 1./per_unit)
        yield row(height, rate, time, x)
