# SPDX-License-Identifier: Apache-2.0
"""Exact consequences of the hypotheses. No element names or reference states."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

from model import capacity, cost, indices, initial, label, pair_cost, TAU


def slip(m, z):
    """Barrier in units of kappa*pi^2/2 in the equal-link ring model."""
    if type(m) is not int or type(z) is not int or not (0 < 2*z < m):
        raise ValueError("strict principal increments require 0 < 2Z < M")
    return F((m-2*z)**2, m*(m-1))


def ordered_bands():
    seen = []
    for n in range(1, 119):
        b, = (initial(n)-initial(n-1)).keys()
        if not seen or b != seen[-1]:
            if b in seen:
                raise ArithmeticError("interleaving")
            seen.append(b)
    return seen


def positive(lines):
    """Open x interval where intercept + slope*x > 0 for every supplied line."""
    lower, upper = [], []
    for c, m in lines:
        if m:
            (lower if m > 0 else upper).append(-F(c)/m)
        elif c <= 0:
            raise ArithmeticError("no feasible solution")
    a, b = max(lower), min(upper)
    if a >= b:
        raise ArithmeticError("empty intersection")
    return a, b


def order_interval():
    used = ordered_bands()
    # For positive tau, later r's in each angular family are dominated.
    # For ell above those used, include the lowest unused angular family.
    candidates = [label(sum(x.endswith(name) for x in used), j)
                  for j, name in enumerate("spdfg")]

    def difference(x, y):
        return tuple(a-b for a, b in zip(indices(y), indices(x)))

    lines = [difference(x, y) for x, y in zip(used, used[1:])]
    lines.extend(difference(used[-1], y) for y in candidates)
    return positive(lines+[(0, 1)]), sorted(set(lines))


def strength_ratio(partner):
    """All inequalities selecting exactly the neutral transfers in this family.
    Vary X = stiffness / linear gap. Subtracting any two candidates cancels
    the constant term. The ratio is common to all totals of this family.
    """
    if partner not in ("s", "f"):
        raise ValueError(partner)
    # In the neutral f case the starting d is empty and f is partially filled.
    # In the s case d and s may have any total from 0 to 12.
    counts = range(1, 14) if partner == "f" else range(1, 12)
    gap = 2-TAU if partner == "f" else 2*TAU-3
    lines = []
    for n in counts:
        start = 0 if partner == "f" else max(0, n-2)
        expected = int(n in (1, 8)) if partner == "f" else start+int(start in (4, 9))
        domain = range(0, min(n, 10)+1) if partner == "f" else range(start, min(n, 10)+1)
        if expected not in domain:
            raise ArithmeticError(n)

        def penalty(x):
            return pair_cost(n, x, partner, 0, stiff=1) - gap*x

        lines.extend((x-expected, penalty(x)-penalty(expected))
                     for x in domain if x != expected)
    return positive(lines)


def joint_interval():
    (a, b), (c, d) = map(strength_ratio, ("s", "f"))
    # a*(2t-3) < d*(2-t) and c*(2-t) < b*(2t-3)
    return positive([(2*d+3*a, -d-2*a), (-3*b-2*c, 2*b+c), (-5, 3), (2, -1)])


@lru_cache(None)
def marginal(n):
    if not 1 <= n <= 118:
        raise ValueError(n)
    b, = (initial(n)-initial(n-1)).keys()
    return cost(b)


def gap_peaks(rows):
    """What if the original linear filling cost itself set the energy?"""
    result = {}
    for r in rows:
        q, lo, hi = (int(r[k]) for k in ("q", "first_z", "last_z"))
        if int(r["compared"]) != hi-lo+1 or "|" in r["peak_n"]:
            raise ValueError("requires complete windows with a unique reference peak")
        gaps = {i: marginal(i+1)-marginal(i) for i in range(lo-q, hi-q+1)}
        high = max(gaps.values())
        wins = [i for i in gaps if gaps[i] == high]
        score = "miss" if int(r["peak_n"]) not in wins else "hit" if len(wins)==1 else "tie"
        result.setdefault(r["stage"], Counter())[score] += 1
    return result


if __name__ == "__main__":
    print("Neutral bands:", " ".join(ordered_bands()))
    print("Exact order interval, constraints:", order_interval())
    print("Stiffness divided by gap, s,d and f,d:", *(strength_ratio(p) for p in "sf"))
    print("Allowed tau with common stiffness:", joint_interval())
    print("Largest linear marginal:", max(map(marginal, range(1,119))))
    print("Ring barrier, M=237 Z=118:", slip(237, 118))
    print("119th cost, 8s and 5g:", cost("8s"), cost("5g"), "capacity", capacity("8s")+capacity("5g"))
    print("Fixed-count gaps from N=10 and 12:", marginal(11)-marginal(10), marginal(13)-marginal(12))
