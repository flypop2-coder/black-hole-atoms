# SPDX-License-Identifier: Apache-2.0
"""A conditional exterior response model. No measured data or element names.

One object has sector Z, q unscreened units, N = Z - q exterior records.
'1s', '2p', ... are names for (lag, angular order), not electron inputs.
All scores and ties are computed with rational arithmetic.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import atan2, cos, fsum, pi, sin
from typing import NamedTuple

LETTERS = "spdfghiklm"
TAU = F(7, 4)       # relative attenuation cost of one angular order
SHIFT = F(5, 8)     # cost of the angular mean in a blocked copy
STIFF = F(3)        # coefficient of angular anisotropy before division by l^2
MAX_Z = 118


def winding(phases):
    """Principal phase increments in radians. Last sample joins the first."""
    p = tuple(phases)
    if len(p) < 3:
        raise ValueError("at least three samples required")
    d = [atan2(sin(b-a), cos(b-a)) for a, b in zip(p, p[1:]+p[:1])]
    if any(abs(abs(v)-pi) < 1.e-10 for v in d):
        raise ValueError("antipodal neighbors have ambiguous phase increment")
    return round(fsum(d)/(2*pi))


def label(r, ell):
    return str(r+ell+1)+LETTERS[ell]


def indices(band):
    ell = LETTERS.index(band[-1])
    r = int(band[:-1])-1-ell
    if r < 0:
        raise ValueError(band)
    return r, ell


def capacity(band):
    return 2*(2*indices(band)[1]+1)


def cost(band, tau=TAU):
    r, ell = indices(band)
    return r+tau*ell


def key(band):
    r, ell = indices(band)
    return (r+ell+1, ell)


class Slice(NamedTuple):
    score: F
    band: str
    size: int


@lru_cache(None)
def spectrum(blocked, tau=TAU, shift=SHIFT):
    """Two angular copies. Enumerate only costs needed through index 118."""
    if blocked not in (0, 1, 2) or not F(5, 3) < tau < 2 or not 0 <= shift < 1:
        raise ValueError("outside the comparison domain")
    rows = []
    # With r >= 9 or ell >= 6 the cost exceeds all entries needed here.
    for r in range(9):
        for ell in range(6):
            band = label(r, ell)
            for sign in (0, 1):
                extra = shift if ell == 0 and sign < blocked else 0
                rows.append(Slice(r+tau*ell+extra, band, 2*ell+1))
    return tuple(sorted(rows))


def initial(n, q=0, tau=TAU, shift=SHIFT):
    """Global minimum of the linear cost at fixed exterior count n."""
    if type(n) is not int or not 0 <= n <= MAX_Z or type(q) is not int or q < 0:
        raise ValueError("nonnegative integer counts, n <= 118 required")
    left, result = n, Counter()
    rows = spectrum(min(q, 2), tau, shift)
    for i, row in enumerate(rows):
        if not left:
            break
        put = min(left, row.size)
        # A tie between copies of one band does not affect band totals.
        if left <= row.size and i+1 < len(rows) and rows[i+1].score == row.score:
            if rows[i+1].band != row.band:
                raise ValueError("inter-band tie at the filling boundary")
        result[row.band] += put
        left -= put
    if left:
        raise ArithmeticError("spectrum truncated")
    return result


def anisotropy(count, ell):
    """Minimum squared anisotropy over two opposite senses at fixed count."""
    g = 2*ell+1
    if count < 0 or count > 2*g:
        raise ValueError("occupancy outside capacity")
    h = count % g
    return F(h*(g-h), g)


def pair_cost(total, d_count, partner, q, tau=TAU, shift=SHIFT, stiff=STIFF):
    """Relative cost within one open pair. The partner is s or f.
    The angular penalty acts only on the active angular block in that pair.
    """
    k = total-d_count
    blocked = min(2, q)
    if partner == "f":
        # The d band costs (2 - tau) more than its f partner.
        return (2-tau)*d_count+stiff*anisotropy(k, 3)/9
    if partner != "s":
        raise ValueError(partner)
    # The d band costs (2*tau - 3) more than its unblocked s partner.
    return ((2*tau-3)*d_count+shift*max(0, k+blocked-2)
            +stiff*F(2-blocked, 2)*anisotropy(d_count, 2)/4)


def relax(start, q=0, tau=TAU, shift=SHIFT, stiff=STIFF):
    """One constrained redistribution after filling. No global refilling.
    In each disjoint group (n+1)s, nd, (n-1)f, first identify the active
    pair from the initial state. If f is open, hold s fixed, else hold f.
    """
    state = Counter(start)
    for n in range(3, 7):
        s, d, f = f"{n+1}s", f"{n}d", f"{n-1}f"
        partner = f if 0 < start.get(f, 0) < 14 else s
        total = start.get(d, 0)+start.get(partner, 0)
        candidates = range(max(0, total-capacity(partner)), min(10, total)+1)
        if len(candidates) < 2:
            continue
        trials = sorted((pair_cost(total, k, partner[-1], q, tau, shift, stiff), k)
                        for k in candidates)
        if trials[0][0] == trials[1][0]:
            raise ValueError("degenerate pair minimum")
        state[d] = trials[0][1]
        state[partner] = total-state[d]
    return +state


def occupancy(z, q=0, mode="relaxed"):
    """Modes: fixed (count only), screened (linear), relaxed (two stages)."""
    if type(z) is not int or type(q) is not int or not (0 <= q <= z <= MAX_Z):
        raise ValueError("integers 0 <= q <= Z <= 118 required")
    if mode not in ("fixed", "screened", "relaxed"):
        raise ValueError(mode)
    start = initial(z-q, 0 if mode == "fixed" else q)
    return relax(start, q) if mode == "relaxed" else start


def closures():
    """First s pair, then every completed p band, stopping at 118."""
    full, last = [], 0
    for n in range(1, MAX_Z+1):
        now = initial(n)
        change = now-initial(n-1)
        band, = change.keys()
        if (band == "1s" or band.endswith("p")) and now[band] == capacity(band):
            full.append((n, n-last))
            last = n
    return tuple(full)


def sectors(state):
    """Totals grouped by the conventional label n, not the filling order."""
    layers = Counter()
    for band, count in state.items():
        layers[int(band[:-1])] += count
    return tuple(layers[i] for i in range(1, max(layers, default=0)+1))


def distance(a, b):
    """Fewest relocated units between two states of equal size."""
    if sum(a.values()) != sum(b.values()):
        raise ValueError("unequal totals")
    return sum((Counter(a)-Counter(b)).values())


if __name__ == "__main__":
    print("end, length:", closures())
    for z in range(1, MAX_Z+1):
        print(z, " ".join(b+str(k) for b, k in sorted(occupancy(z).items(),
                                                     key=lambda p: key(p[0]))))
