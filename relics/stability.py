# SPDX-License-Identifier: Apache-2.0
"""Exact stability checks for a population with bilinear reciprocal contacts.

The inputs are equilibrium masses and the added record count PER END of
each edge. Infer the nonnegative baseline and the activity coefficients.
Everything in the finite graph certificate uses rational arithmetic.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from typing import NamedTuple


def positive_definite(matrix):
    """Exact symmetric elimination. Zero pivots also fail the strict test."""
    h = [[F(x) for x in row] for row in matrix]
    n = len(h)
    if any(len(row) != n for row in h) or any(
            h[i][j] != h[j][i] for i, j in combinations(range(n), 2)):
        raise ValueError("a square symmetric matrix is required")
    for k in range(n):
        if h[k][k] <= 0:
            return False
        for i in range(k+1, n):
            f = h[i][k]/h[k][k]
            for j in range(k+1, n):
                h[i][j] -= f*h[k][j]
    return True


class Result(NamedTuple):
    base: tuple
    fractions: tuple
    share: F
    stable: bool


def analyse(masses, edges):
    """Given fixed masses, test I-J with its equivalent symmetric form."""
    m = tuple(F(x) for x in masses)
    n = len(m)
    if not n or min(m) <= 0:
        raise ValueError("positive masses required")
    extra = [F(0)]*n
    h = [[F(0) for _ in m] for _ in m]
    for i, j, value in edges:
        w = F(value)
        if not (0 <= i < j < n) or w < 0:
            raise ValueError("edges require 0 <= i < j < n and a nonnegative weight")
        extra[i] += w
        extra[j] += w
        h[i][j] -= w
        h[j][i] -= w
    base = tuple(mi-x for mi, x in zip(m, extra))
    if min(base) < 0:
        raise ValueError("the chosen equilibrium would need a negative baseline")
    for i in range(n):
        h[i][i] = base[i]
    return Result(base, tuple(x/mi for x, mi in zip(extra, m)),
                  sum(extra)/sum(m), positive_definite(h))


def delayed_growth(slope, weights, refresh=1.):
    """Real amplification factor of the dominant mode at specified delays."""
    if not (0 < refresh <= 1 and slope > 0 and weights and min(weights) >= 0
            and abs(sum(weights)-1) < 1e-12):
        raise ValueError("positive slope, valid refresh and unit delay weights required")
    if slope == 1:
        return 1.
    lo, hi = min(1., slope), max(1., slope)
    for _ in range(80):
        z = (lo+hi)/2
        rhs = (1-refresh)+refresh*slope*sum(w*z**(-k) for k, w in enumerate(weights))
        if z < rhs:
            lo = z
        else:
            hi = z
    return (lo+hi)/2


def survey(masses):
    """Enumerate all four-site edge weights 0, 1, 2. Skip invalid baselines."""
    pairs = list(combinations(range(len(masses)), 2))
    if len(pairs) != 6:
        raise ValueError("four masses required for this finite survey")
    feasible = stable = low_unstable = one_high_stable = 0
    for values in product(range(3), repeat=len(pairs)):
        edges = [(i, j, w) for (i, j), w in zip(pairs, values)]
        if any(sum(w for i, j, w in edges if k in (i, j)) > m
               for k, m in enumerate(masses)):
            continue
        cert = analyse(masses, edges)
        feasible += 1
        stable += int(cert.stable)
        low_unstable += int(not cert.stable and cert.share < F(1, 2))
        one_high_stable += int(cert.stable and max(cert.fractions) > F(1, 2))
        if cert.stable and cert.share >= F(1, 2):
            raise ArithmeticError("necessary bound violated")
        if max(cert.fractions) < F(1, 2) and not cert.stable:
            raise ArithmeticError("sufficient bound violated")
    return feasible, stable, low_unstable, one_high_stable


if __name__ == "__main__":
    print("masses : feasible, strictly stable, below half but not strictly stable,")
    print("         strictly stable with at least one share above half")
    for masses in ((4, 4, 4, 4), (2, 3, 4, 5), (3, 5, 7, 9)):
        print(masses, survey(masses))
    for slope in (.8, 1., 1.2):
        print("slope", slope, "three ticks of delay",
              delayed_growth(slope, [0, 0, 0, 1]))
