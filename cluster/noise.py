# SPDX-License-Identifier: Apache-2.0
"""Completed-path fluctuations with all sites held still.

One event is a launch, including a possible self-return.
"""
from __future__ import annotations
from math import dist, fsum
from typing import NamedTuple

import simplex
import walk


class Noise(NamedTuple):
    neighbors: int
    ratio: float
    dilation: int
    probe: int
    inward: float
    variance: float
    launches: float


def variance(data, masses, kept, c):
    """Trace of covariance per exposure, Poisson launch rate m_i.
    c maps changes of the directional record to one vector observable.
    """
    walk.probability(kept)
    if len(data.hits) != len(masses) or len(masses) != len(c):
        raise ValueError("weights and masses must match the number of sites")
    return fsum(m*(c[i]**2*(1-fsum(row)) + kept**2*fsum(
        p*(c[j]-c[i])**2 for j, p in enumerate(row)))
        for i, (m, row) in enumerate(zip(masses, data.hits)))


def measure(n, mu, side, kappa=.25, order=64):
    """Tune at side, then measure at 5*side/4, with all parameters frozen."""
    if side % 4:
        raise ValueError("dilation must be divisible by four")
    probe = 5*side//4
    masses = [mu]+[1.]*n
    kept, _ = walk.tune(walk.arrangement(n, side), masses, kappa, order)
    points = walk.arrangement(n, probe)
    data = walk.moments(points, [kappa*m for m in masses], order=order)
    a = walk.response(data, masses, kept)
    delta = simplex.sub(a[1], a[0])
    inward = -simplex.dot(points[1], delta)/dist(points[1], simplex.ZERO)
    c = [-1/mu, 1.]+[0.]*(n-1)
    v = variance(data, masses, kept, c)
    return Noise(n, mu, side, probe, inward, v, sum(masses)*v/simplex.dot(delta, delta))
