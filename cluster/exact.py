# SPDX-License-Identifier: Apache-2.0
"""Exact, standard-library certificate for the continuum shape response.

All sign decisions are made in Q or Q(sqrt(d)), including the continuum of
mass ratios between the stated endpoints. Floats are for display only.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from simplex import linearization, reduced


def check(value, message):
    if not value:
        raise ArithmeticError(message)


@dataclass(frozen=True)
class Root:
    """a+b*sqrt(d), for fixed nonsquare positive d."""
    d: int
    a: Q
    b: Q

    def other(self, t):
        if isinstance(t, Root) and self.d == t.d:
            return t
        if isinstance(t, (int, Q)):
            return Root(self.d, Q(t), Q(0))
        raise TypeError("rational or matching quadratic field required")

    def __add__(self, other):
        r = self.other(other)
        return Root(self.d, self.a+r.a, self.b+r.b)

    __radd__ = __add__

    def __neg__(self):
        return Root(self.d, -self.a, -self.b)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        r = self.other(other)
        return Root(self.d, self.a*r.a+self.d*self.b*r.b, self.a*r.b+self.b*r.a)

    __rmul__ = __mul__

    def __pow__(self, power):
        if type(power) is not int or power < 0:
            raise ValueError("nonnegative integer power required")
        out = self.other(1)
        for _ in range(power):
            out *= self
        return out

    def __truediv__(self, other):
        t = self.other(other)
        den = t.a**2-self.d*t.b**2
        return self*Root(self.d, t.a/den, -t.b/den)

    def __rtruediv__(self, other):
        return self.other(other)/self

    def __float__(self):
        return float(self.a)+self.d**.5*float(self.b)


def sign(x):
    if isinstance(x, (int, Q)):
        return int(x > 0)-int(x < 0)
    if not isinstance(x, Root):
        raise TypeError("a floating point expression is not a sign certificate")
    a, b, d = x.a, x.b, x.d
    if a*b >= 0:
        return sign(a+b)
    return sign(a)*sign(a*a-d*b*b)


# Polynomial coefficients in ascending powers of the central/outer ratio.
def poly(values):
    out = list(values)
    while len(out) > 1 and sign(out[-1]) == 0:
        out.pop()
    return tuple(out)


def add(*terms):
    return poly(sum(t[i] for t in terms if i < len(t))
                for i in range(max(map(len, terms))))


def scale(p, c):
    return poly(c*x for x in p)


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            out[i+j] += v*w
    return poly(out)


def at(p, x):
    v = 0
    for a in reversed(p):
        v = v*x+a
    return v


def interpolate4(values):
    # Finite differences at 0,1,2,3 suffice for degree at most three.
    base, total, diff = (Q(1),), (Q(0),), list(values)
    for i in range(4):
        total = add(total, scale(base, diff[0]))
        base = scale(mul(base, (-i, 1)), Q(1, i+1))
        diff = [y-x for x, y in zip(diff, diff[1:])]
    return total


@lru_cache(None)
def blocks(n):
    w = {2: Q(1, 2), 3: Root(3, Q(0), Q(1, 3)), 4: Root(6, Q(0), Q(1, 4))}[n]
    values = []
    for ratio in (0, 1, 2, 3):
        u, v, mat = linearization(n, Q(ratio), w)
        b = reduced(n, mat, exact=True)
        check(sign(b["rotation"][0][0]) == 0, "rotation is not neutral")
        check(sign(b["size"][0][0]+u*v) == 0, "wrong size derivative")
        values.append(b)
    result = {}
    for name, block in values[0].items():
        size = len(block)
        result[name] = tuple(tuple(
            interpolate4([entry[name][i][j] for entry in values])
            for j in range(size)) for i in range(size))
    return result


def conditions(n):
    """Return polynomials required to be strictly positive for distinct,
    negative real shape responses within each coupled block.
    """
    rules = {}
    for name, a in blocks(n).items():
        if name == "rotation":
            continue
        if len(a) == 1:
            rules["-"+name] = scale(a[0][0], -1)
        else:
            (u, v), (w, x) = a
            tr = add(u, x)
            det = add(mul(u, x), scale(mul(v, w), -1))
            rules["-trace"] = scale(tr, -1)
            rules["det"] = det
            rules["discriminant"] = add(mul(tr, tr), scale(det, -4))
    return rules


def bernstein(p, lo, hi):
    """Coefficients in the positive Bernstein basis on [lo, hi]."""
    d = len(p)-1
    ordinary = [(hi-lo)**j * sum(p[k]*comb(k, j)*lo**(k-j)
                                 for k in range(j, d+1)) for j in range(d+1)]
    return tuple(sum(ordinary[j]*Q(comb(i, j), comb(d, j))
                     for j in range(i+1)) for i in range(d+1))


def certify_positive(p, lo, hi, depth=12):
    b = bernstein(p, lo, hi)
    if all(sign(t) > 0 for t in b):
        return 1
    check(sign(b[0]) > 0 and sign(b[-1]) > 0, ("nonpositive endpoint", lo, hi))
    check(depth > 0, "subdivision budget exhausted")
    mid = (lo+hi)/2
    return (certify_positive(p, lo, mid, depth-1)
            + certify_positive(p, mid, hi, depth-1))


def check_range(n, lo, hi, skip=()):
    return {key: certify_positive(p, lo, hi)
            for key, p in conditions(n).items() if key not in skip}


LOW = (Q(80720259, 10**8), Q(80720261, 10**8))
HIGH = (Q(138949898, 10**8), Q(138949900, 10**8))


def certificate():
    c = conditions(2)
    check(c["-slide"] == (Q(-6, 32), Q(-69, 32), Q(212, 32)), "slide polynomial")
    check(c["-bend"] == (Q(2, 16), Q(23, 16), Q(-38, 16)), "bend polynomial")
    # Bracket both positive roots; each polynomial has one positive root.
    for name, a, b, left in [("-slide", 39679746, 39679748, -1),
                             ("-bend", 68239130, 68239132, 1)]:
        check(sign(at(c[name], Q(a, 10**8))) == left, name)
        check(sign(at(c[name], Q(b, 10**8))) == -left, name)
    result = {}
    result["line"] = check_range(2, Q(39, 100), Q(69, 100), ("-bend", "-slide"))
    result["triangle"] = check_range(3, Q(39, 100), Q(69, 100))
    result["tetra"] = check_range(4, Q(39, 100), Q(69, 100))
    # Classify the entire interval [1/4, 12/5] in the four-neighbor case.
    a, b = Q(1, 4), Q(12, 5)
    p = conditions(4)["det"]
    result["tetra_except_det"] = check_range(4, a, b, ("det",))
    result["tetra_det"] = [
        certify_positive(p, a, LOW[0]),
        certify_positive(scale(p, -1), LOW[1], HIGH[0]),
        certify_positive(p, HIGH[1], b)]
    deriv = poly(i*p[i] for i in range(1, len(p)))
    for (lo, hi), direction in [(LOW, -1), (HIGH, 1)]:
        check(sign(at(p, lo)) == -direction and sign(at(p, hi)) == direction,
              "tetrahedral root not bracketed")
        certify_positive(scale(deriv, direction), lo, hi)
    return result


if __name__ == "__main__":
    for name, report in certificate().items():
        print(name, report)
    print("Certified common open interval, endpoints in (0.39679746,0.39679748)"
          " and (0.68239130,0.68239132).")
    print("Tetrahedral sign changes in (0.80720259,0.80720261) and"
          " (1.38949898,1.38949900).")
