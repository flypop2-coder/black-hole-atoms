# SPDX-License-Identifier: Apache-2.0
"""Cubic relay paths. Times, counts and distances are dimensionless.

Two independent methods are provided: an exact finite first-contact recurrence
and an infinite-time Green function computed by a reduced Fourier integral.
No external libraries or stored values of the return probability are needed.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import math
from typing import NamedTuple

Site = tuple[int, int, int]
ORIGIN = (0, 0, 0)
DIRS = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
        (0, 0, 1), (0, 0, -1))


def site(x):
    if len(x) != 3 or any(type(a) is not int for a in x):
        raise ValueError("expected three integer coordinates")
    return tuple(x)


def probability(x):
    if not 0 <= x <= 1:
        raise ValueError("probability must lie in [0, 1]")
    return x


def sub(x, y):
    return x[0]-y[0], x[1]-y[1], x[2]-y[2]


def canonical(x):
    return tuple(sorted(map(abs, x), reverse=True))


class Contact(NamedTuple):
    hit: float
    first: tuple[float, float, float]


def finite(target, steps: int, s=1, b=1) -> Contact:
    """Exact H_T and signed first hop D_T, including a possible hit at step 0.

    Pass integers or fractions for exact rational inputs. A packet is tested
    at most once per visit, before it can continue. Symmetry and the minimal
    distance prune the recursion.
    """
    x = site(target)
    if not isinstance(steps, int) or steps < 0:
        raise ValueError("negative or non-integer time horizon")
    stay = Fraction(probability(s)) / 6
    capture = Fraction(probability(b))

    @lru_cache(None)
    def h(y, t):
        if t < sum(y):
            return Fraction()
        immediate = capture if y == ORIGIN else Fraction()
        if t == 0 or immediate == 1:
            return immediate
        return immediate + (1-immediate)*stay*sum(
            h(canonical(sub(y, e)), t-1) for e in DIRS)

    leave = 1-capture if x == ORIGIN else 1
    weights = [leave*stay*h(canonical(sub(x, e)), steps-1) for e in DIRS]
    return Contact(h(canonical(x), steps),
                   tuple(weights[k]-weights[k+1] for k in (0, 2, 4)))


@lru_cache(None)
def legendre(n):
    """Gauss-Legendre (node, weight) pairs mapped onto [0, 1]."""
    if not isinstance(n, int) or n < 2:
        raise ValueError("quadrature order must be at least two")
    pairs = []
    for j in range(1, n+1):
        x = math.cos(math.pi*(j-.25)/(n+.5))
        for _ in range(24):
            p, q = 1., x
            for k in range(2, n+1):
                p, q = q, ((2*k-1)*x*q-(k-1)*p)/k
            deriv = n*(p-x*q)/(1-x*x)
            dx = q/deriv
            if abs(dx) < 2e-16:
                break
            x -= dx
        else:
            raise ArithmeticError("Legendre root did not converge")
        pairs.append(((1+x)/2, 1/((1-x*x)*deriv**2)))
    return tuple(pairs)


@lru_cache(12)
def spectrum(s, order):
    """Two triangles in [0, pi]^2. Squaring the radial coordinate resolves
    the integrable singularity at the origin even when s == 1.
    """
    nodes = []
    for t, wt in legendre(order):
        u = math.pi*t*t
        a = 3*(1-s)+2*s*math.sin(u/2)**2
        for w, ww in legendre(order):
            v = u*w
            d = a+2*s*math.sin(v/2)**2
            denom = math.sqrt(d*(d+2*s))
            z = s/(s+d+denom)
            weight = 6*t**3*wt*ww/denom
            nodes.append((u, v, z, weight))
    return tuple(nodes)


@lru_cache(4096)
def _green(x, s, order):
    if not s:
        return float(x == ORIGIN)
    a, b, c = x
    grid = spectrum(s, order)
    if b == 0:
        return 2*math.fsum(weight*z**a for u, v, z, weight in grid)
    return math.fsum(weight*z**a*(
        math.cos(b*u)*math.cos(c*v) + math.cos(b*v)*math.cos(c*u))
        for u, v, z, weight in grid)


def green(x: Site, s=1., order=64):
    """Infinite discounted visit count. Check convergence by changing order
    for new scales, near-unit survival, or strongly oscillatory arguments.
    """
    return _green(canonical(site(x)), float(probability(s)), order)


def kernel(x: Site, s=1., order=64):
    """First-step moment summed over all visits, with no capture."""
    x = site(x)
    s = float(probability(s))
    return tuple(s/6*(green(sub(x, DIRS[i]), s, order)
                      - green(sub(x, DIRS[i+1]), s, order))
                 if x[i//2] else 0. for i in (0, 2, 4))


def receptivity(b, s=1., order=64):
    b = float(probability(b))
    return b/(1+b*(green(ORIGIN, s, order)-1))


def contact(target: Site, s=1., b=1., order=64) -> Contact:
    """Eventual capture probability and unconditioned first-step moment."""
    k = receptivity(b, s, order)
    return Contact(k*green(target, s, order),
                   tuple(k*v for v in kernel(target, s, order)))


def competitors(targets, s=1., order=64):
    """Contact with each of several competing absorbers from one emitter.

    Each target is a (position, capture probability) pair. Solve the renewal
    equations for scalar and three vector right-hand sides in one elimination.
    """
    targets = [(site(x), float(probability(b))) for x, b in targets]
    n = len(targets)
    if any(x == ORIGIN for x, b in targets):
        raise ValueError("in competition the emitter occupies a separate site")
    if len({x for x, b in targets}) != n:
        raise ValueError("targets must occupy distinct sites")
    probability(s)
    rows = []
    for i, (x, b) in enumerate(targets):
        row = [b*green(sub(x, y), s, order) + (1-b)*(i == j)
               for j, (y, _) in enumerate(targets)]
        row.extend(b*v for v in (green(x, s, order), *kernel(x, s, order)))
        rows.append(row)
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        divisor = rows[i][i]
        rows[i] = [v/divisor for v in rows[i]]
        for j in range(n):
            if i != j:
                factor = rows[j][i]
                rows[j] = [v-factor*w for v, w in zip(rows[j], rows[i])]
    return tuple(Contact(row[n], tuple(row[n+1:])) for row in rows)


def pole_pair(r, spacing=2, s=1., order=64):
    """Axial and side-by-side x impulses from four signed pairings.

    Signed product enters with a minus sign. This is a difference between
    orientations, evaluated by separate paths, without competing capture.
    """
    if not (isinstance(r, int) and isinstance(spacing, int) and r > spacing > 0):
        raise ValueError("require integer separation > pole spacing > 0")

    def component(x, y=0):
        return kernel((x, y, 0), s, order)[0]

    center = 2*component(r)
    return (component(r-spacing)+component(r+spacing)-center,
            2*component(r, spacing)-center)
