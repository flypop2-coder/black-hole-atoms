# SPDX-License-Identifier: Apache-2.0
"""Outward rounded intervals and first derivatives, using only integers."""
from __future__ import annotations
from math import isqrt

SCALE = 10**120


class Box:
    """Closed interval [lo/SCALE, hi/SCALE]. No float inputs."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if not (type(lo) is int and type(hi) is int and lo <= hi):
            raise ValueError("expected ordered integer bounds")
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        y = val(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        if type(y) is int:
            return Box(min(self.lo*y, self.hi*y), max(self.lo*y, self.hi*y))
        y = val(y)
        p = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Box(min(p)//SCALE, -(-max(p)//SCALE))

    __rmul__ = __mul__

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains zero")
        return Box(SCALE**2//self.hi, -(-SCALE**2//self.lo))

    def __truediv__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        return self*val(y).reciprocal()

    def __rtruediv__(self, y):
        return y*self.reciprocal()

    def sqrt(self):
        # Adding one unit to the upper bound also covers exact squares.
        return Box(isqrt(self.lo*SCALE), isqrt(self.hi*SCALE)+1)

    def midpoint(self):
        m = (self.lo+self.hi)//2
        return Box(m, m)

    def norm(self):
        return max(abs(self.lo), abs(self.hi))

    def inside(self, other):
        return other.lo < self.lo and self.hi < other.hi

    def __float__(self):
        return (self.lo+self.hi)/(2*SCALE)


def val(x):
    if isinstance(x, Box):
        return x
    if type(x) is not int:
        raise TypeError("integer or interval required")
    return Box(x*SCALE, x*SCALE)


class Jet:
    """A value and its sparse gradient, both enclosed by intervals."""
    __slots__ = ("x", "d")

    def __init__(self, x, d):
        self.x, self.d = val(x), d

    def __add__(self, y):
        if not isinstance(y, Jet):
            return Jet(self.x+y, self.d)
        g = self.d.copy()
        for i, v in y.d.items():
            g[i] = g.get(i, 0)+v
        return Jet(self.x+y.x, g)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, {i: -v for i, v in self.d.items()})

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if not isinstance(y, Jet):
            return Jet(self.x*y, {i: v*y for i, v in self.d.items()})
        g = {i: v*y.x for i, v in self.d.items()}
        for i, v in y.d.items():
            g[i] = g.get(i, 0)+self.x*v
        return Jet(self.x*y.x, g)

    __rmul__ = __mul__

    def reciprocal(self):
        r = self.x.reciprocal()
        return Jet(r, {i: -v*r*r for i, v in self.d.items()})

    def __truediv__(self, y):
        return self*(y.reciprocal() if isinstance(y, Jet) else val(y).reciprocal())

    def __rtruediv__(self, y):
        return self.reciprocal()*y

    def sqrt(self):
        r = self.x.sqrt()
        return Jet(r, {i: v/(2*r) for i, v in self.d.items()})


def differentiate(function, x):
    jets = [Jet(a, {i: val(1)}) for i, a in enumerate(x)]
    out = function(jets)
    return [[j.d.get(i, val(0)) for i in range(len(x))] for j in out]
