# SPDX-License-Identifier: Apache-2.0
"""Certified coexistence of a bipyramid and a centered tetrahedron.

A reduced calculation locates each symmetric equilibrium. The final
test includes every relative displacement, velocity and inertia, with no
symmetry imposed on perturbations. Units here are R, not R/sqrt(3).
"""
from __future__ import annotations

from functools import lru_cache
from typing import NamedTuple
from enclose import Box, SCALE, val, differentiate
from exact import check
from simplex import sub, dot, flat, POINTS
import coupled
import hurwitz


def rational(q):
    return val(q.numerator)/q.denominator


def quadratic(a):
    return rational(a.a)+rational(a.b)*val(a.d).sqrt()


class Parameters(NamedTuple):
    length: Box
    background: Box
    strength: Box  # alpha / length
    rate: Box


# beta and the velocity damping are identical in these two sets of units.
# The second example uses unscaled distances, without assuming a ratio.
REFERENCE = Parameters(*map(quadratic, coupled.parameters()), val(1)/4)
DIRECT = Parameters(val(1), val(1)/4, val(1)/4, val(1)/10)
BETA = rational(coupled.BETA)
DRAG = rational(coupled.DRAG)
SQRT3 = val(3).sqrt()
ZERO = val(0)
IDX = range(5)


def fields(p, m, params):
    """Nonlinear accelerations and record rates, without drag or rate factor."""
    h = [[ZERO]*5 for _ in IDX]
    e = [[(ZERO,)*3]*5 for _ in IDX]
    for i in IDX:
        for j in IDX:
            if i == j:
                continue
            d = sub(p[j], p[i])
            d2 = dot(d, d)
            h[i][j] = m[j]/d2.sqrt()
            f = h[i][j]/d2
            e[i][j] = tuple(f*u for u in d)
    degree = list(map(sum, h))
    direct = [tuple(map(sum, zip(*row))) for row in e]
    a = [tuple(direct[i][k]+sum(h[i][j]*direct[j][k]-e[i][j][k]*degree[j]
                               for j in IDX)/(2*params.length) for k in range(3)) for i in IDX]
    rates = [params.background-m[i]+params.strength*m[i]*sum(
        h[i][j]*(2-BETA*(m[i]+m[j])) for j in IDX) for i in IDX]
    return a, rates


def symmetric(x):
    if len(x) == 3:
        r, u, v = x
        outer = [tuple(sign*r/SQRT3 for sign in q) for q in POINTS[4]]
        return [(ZERO,)*3]+outer, [v, u, u, u, u]
    r, h, u, v = x
    points = [(r, ZERO, ZERO), (-r/2, r*SQRT3/2, ZERO),
              (-r/2, -r*SQRT3/2, ZERO), (ZERO, ZERO, h), (ZERO, ZERO, -h)]
    return points, [u, u, u, v, v]


def residual(x, params):
    a, rates = fields(*symmetric(x), params)
    if len(x) == 3:
        return [a[1][0], rates[1], rates[0]]
    return [a[0][0], a[3][2], rates[0], rates[3]]


def nonlinear(x, params):
    p = [(ZERO,)*3]+[tuple(x[k:k+3]) for k in range(0, 12, 3)]
    v = x[12:24]
    a, rates = fields(p, x[24:], params)
    acc = flat(sub(q, a[0]) for q in a[1:])
    return list(v)+[b-DRAG*w for b, w in zip(acc, v)]+[params.rate*r for r in rates]


# Rounded numerical inverse used only as a fixed preconditioner. The proof
# verifies strict contraction, which also proves the matrix is nonsingular.
class Problem(NamedTuple):
    params: Parameters
    guess: tuple
    inverse: tuple


BIPYRAMID = Problem(REFERENCE, (864040, 778914, 1133427, 1228999), (
    (-290570, 933820, -2133684, -332454),
    (1393094, -801214, -198825, -1946659),
    (1365268, -15966, -2061318, -1140479),
    (290642, 1209856, -1480699, -1957093)))

DIRECT_TETRA = Problem(DIRECT, (1847364, 840374, 1324914), (
    (6386743, -3794774, -1742106),
    (5075842, -1967957, -594221),
    (9922475, -765352, -2854164)))

DIRECT_BIPYRAMID = Problem(DIRECT, (1610005, 1430600, 948166, 1023990), (
    (-3441674, 7018847, -4457460, -480686),
    (10483511, -7154160, -102209, -4165797),
    (4167465, -309918, -1878543, -1006441),
    (665351, 3639589, -1254239, -1837393)))


@lru_cache(None)
def locate(problem=BIPYRAMID):
    def f(x):
        return residual(x, problem.params)

    pre = [[val(v)/10**6 for v in row] for row in problem.inverse]
    unit = SCALE//10**6
    x = [Box((v-2)*unit, (v+2)*unit) for v in problem.guess]
    for step in range(32):
        center = [u.midpoint() for u in x]
        at_center = f(center)
        jac = list(zip(*differentiate(f, x)))
        enclosure = []
        for i in range(len(x)):
            row = [int(i == j)-dot(pre[i], col) for j, col in enumerate(jac)]
            check(sum(y.norm() for y in row) < SCALE, "not a contraction")
            new = center[i]-dot(pre[i], at_center)+dot(row, sub(x, center))
            if step == 0:
                check(new.inside(x[i]), "no inclusion")
            enclosure.append(Box(max(x[i].lo, new.lo), min(x[i].hi, new.hi)))
        x = enclosure
        if all(y.hi-y.lo < SCALE//10**100 for y in x):
            return tuple(x)
    raise ArithmeticError("insufficient enclosure accuracy")


def linearization(x, params=REFERENCE):
    p, m = symmetric(x)
    q = flat(sub(z, p[0]) for z in p[1:])+(ZERO,)*12+tuple(m)
    return differentiate(lambda y: nonlinear(y, params), q)


def coefficients(matrix):
    """Faddeev-LeVerrier recursion, enclosing every operation."""
    n = len(matrix)
    nonzero = [[(i, a) for i, a in enumerate(row) if a.norm()] for row in matrix]
    b = [[val(int(i == j)) for j in range(n)] for i in range(n)]
    coeffs = [val(1)]
    for k in range(1, n+1):
        b = [[sum((v*b[i][j] for i, v in row), ZERO) for j in range(n)]
             for row in nonzero]
        c = -sum(b[i][i] for i in range(n))/k
        coeffs.append(c)
        for i in range(n):
            b[i][i] += c
    return coeffs


def routh(coeffs):
    previous = coeffs[::2]
    current = coeffs[1::2]
    if len(current) < len(previous):
        current.append(ZERO)
    first = [previous[0], current[0]]
    for _ in range(len(coeffs)-2):
        q = previous[0]/current[0]
        new = [a-q*b for a, b in zip(previous[1:], current[1:])]+[ZERO]
        previous, current = current, new
        first.append(current[0])
    return first


def certificate():
    hurwitz.certificate()
    check(hurwitz.LOWER > 0 and REFERENCE.rate.hi*hurwitz.LOWER.denominator
          < SCALE*hurwitz.LOWER.numerator, "tetrahedron not in certified range")
    return verify(BIPYRAMID)


@lru_cache(None)
def verify(problem):
    x = locate(problem)
    check(min(y.lo for y in x) > 0 and max(y.hi for y in x[-2:]) < 2*SCALE,
          "outside admissible range")
    poly = coefficients(linearization(x, problem.params))
    check(len(poly) == 30, "wrong dimension")
    # Three exact zero eigenvalues follow from independent infinitesimal
    # rotations. Do not infer zero from an interval merely containing zero.
    check(all(y.lo <= 0 <= y.hi for y in poly[-3:]), "rotation check")
    first = routh(poly[:-3])
    check(len(first) == 27 and all(y.lo > 0 for y in first), "Routh test")
    return x, first


if __name__ == "__main__":
    root, first_column = certificate()
    print("Equator radius, pole height, equator inertia, pole inertia:")
    print(*(f"{float(u):.12f}" for u in root))
    print("Routh column:", *(f"{float(u):.5g}" for u in first_column))
    print("Both stationary shapes certified linearly stable modulo rotation at rate 1/4.")
    for name, case in [("tetrahedron", DIRECT_TETRA), ("bipyramid", DIRECT_BIPYRAMID)]:
        root, first_column = verify(case)
        print("b=alpha=1/4, beta=omega=1/10, gamma=1/2:", name)
        print(*(f"{float(u):.12f}" for u in root))
        print("Smallest Routh lower bound: %.6g" % (min(v.lo for v in first_column)/SCALE))
