# SPDX-License-Identifier: Apache-2.0
"""Frozen third comparison. No reads, no element identities, no fitted tables."""
from __future__ import annotations

from collections import Counter
from decimal import Decimal, localcontext
from functools import lru_cache

PRIMARY = range(17, 24)
STRESS = range(24, 41)
INTERVALS = ((2, 9), (10, 17), (18, 35), (36, 53), (54, 85))
OLD = (2, 10, 28, 46, 68)
SHIFTED = (2, 10, 28, 46, 78)
RYDBERG = Decimal("13.605693122990")  # eV, supplied CODATA scale
LETTERS = "spdfghi"


@lru_cache(None)
def sequence(q, radial=False):
    """One row per occupied place, by increasing loss then n then ell.

    The first six levels have 182 slots including two copies. n above 7
    cannot enter through N=91 for the stated charges: 92 slots through 5f
    have reduced cost at most 4*(1+12/41) < 6.
    """
    if type(q) is not int or not 17 <= q <= 40:
        raise ValueError("outside frozen comparison")
    states = []
    for n in range(1, 8):
        for ell in range(n):
            cost = (n-1)*(2*q+7+(0 if radial else 4*ell))
            states.extend([(cost, n, ell)]*(4*ell+2))
    return tuple(str(n)+LETTERS[ell] for cost, n, ell in sorted(states)[:91])


def predict(nleft, q, radial=False):
    if type(nleft) is not int or not 1 <= nleft <= 108-q:
        raise ValueError("outside frozen sample")
    return Counter(sequence(q, radial)[:nleft])


def forecast(nleft, q, at12, at16):
    """One common energy scale; at12/16 are removal energies at fixed N."""
    if type(nleft) is not int or not 1 <= nleft <= 108-q or q not in PRIMARY:
        raise ValueError("outside primary sample")
    with localcontext() as c:
        c.prec = 42
        start = at16.sqrt()
        step = RYDBERG.sqrt()
        empirical = start + (q-16)*(start-at12.sqrt())/4
        out = {"secant": empirical**2}
        for name in ("radial", "mixed"):
            value = start
            for k in range(17, q+1):
                last_n = int(sequence(k, name=="radial")[nleft-1][:-1])
                value += step/last_n
            out[name] = value**2
    return out
