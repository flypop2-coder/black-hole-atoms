# SPDX-License-Identifier: Apache-2.0
"""A tilted ring fixed to a torque-free triaxial body.

The existence proof uses only integer arithmetic, outward enclosures, and
a contraction on each small box. Floating point enters only the display
and independent reconstruction of the actual attitude, see attitude.py.
"""
from __future__ import annotations

from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import sys
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"cluster"))
try:
    from enclose import Box, Jet, SCALE, val
finally:
    sys.path.pop(0)

# Coordinates are (C, d, lambda) with e = 1-d, or (C, d, e, lambda).
# d and e are squared direction cosines on the first and second body axes.
CENTERS = {
    3: (693788584656373, 114303438692237, 387850213995372),
    4: (807396144637226, 503785759959262, 103737550548665, 645837139010096),
}
DENOM = 10**15
WIDTH = SCALE//10**11
TERMS = 220
NEAR = (914130907051009, 845854421682962, 145188397937439, 982825070597296)


def power(x,n):
    result = val(1)
    for _ in range(n):
        result = result*x
    return result


@lru_cache(None)
def cosine(k):
    return val(comb(2*k,k))/4**k


@lru_cache(None)
def coefficients(n):
    result = [val(1)]
    for k in range(1,n):
        result.append(result[-1]*(2*k-1)/(2*k))
    return result


def integrals(lam, order, terms=None):
    """Enclose E[y^r / sqrt(1-lam*y)] and derivatives, y=sin^2(t).

    E denotes a uniform angular mean over t from 0 to 2*pi. Both
    series have positive terms. Bound their tails by setting the
    central binomial factors <=1. terms is the first omitted index.
    """
    base = lam.x if isinstance(lam,Jet) else lam
    if terms is None:
        terms = TERMS if base.hi<7*SCALE//10 else 4700
    if not 0 < base.lo <= base.hi < SCALE or terms<1 or order<0:
        raise ValueError("invalid series")
    u = Box(base.hi,base.hi)
    tail = power(u,terms-1)/(1-u)
    extra = Box(0,(tail*u).hi)
    change = Box(0,(tail*(terms+u/(1-u))).hi)
    coeff = coefficients(terms+order)
    values = []
    for r in range(order+1):
        x = val(0)
        for k in reversed(range(terms)):
            x = x*lam+coeff[k]*coeff[k+r]
        if isinstance(lam,Jet):
            x = x+Jet(extra,{j:v*change for j,v in lam.d.items()})
        else:
            x = x+extra
        values.append(x)
    return values


def parts(x):
    if len(x)==3:
        c,d,lam = x
        e = 1-d
        f = 0
    elif len(x)==4:
        c,d,e,lam = x
        f = 1-d-e
    else:
        raise ValueError("expected three or four entries")
    a = 1-c*(1-lam)
    return c,d,e,f,a,lam


def weighted_moments(x,order):
    """Return unnormalized moments of the normal's vertical component.

    Sign averaging cancels every odd power of sin(t) or cos(t).
    Grouping the surviving terms gives the multinomial expression.
    """
    c,d,e,f,a,lam = parts(x)
    means = integrals(lam,order)
    X,Y,Z = c*d,a*e,(1-c)*f
    values = [means[0]]
    for p in range(1,order+1):
        total = val(0)
        for i in range(p+1):
            for j in range(p+1-i):
                h = p-i-j
                if len(x)==3 and h:
                    continue
                coeff = factorial(2*p)//(factorial(2*i)*factorial(2*j)*factorial(2*h))
                # Integrate y^j (1-lambda*y)^i (1-y)^h against the common weight.
                avg = sum(comb(i,b)*comb(h,k)*power(-lam,b)*(-1)**k*means[j+b+k]
                          for b in range(i+1) for k in range(h+1))
                total += coeff*power(X,i)*power(Y,j)*power(Z,h)*avg
        values.append(total)
    return values


def equations(x):
    data = weighted_moments(x,len(x))
    return [(2*p+1)*data[p]-data[0] for p in range(1,len(data))]


def jacobian(x):
    rows = equations([Jet(a,{j:val(1)}) for j,a in enumerate(x)])
    return [[r.d.get(i,val(0)) for i in range(len(x))] for r in rows]


def preconditioner(matrix):
    """Find a convenient fixed rational matrix. Its quality is tested later."""
    n = len(matrix)
    rows = [[a.midpoint() for a in r]+[val(int(i==j)) for j in range(n)]
            for i,r in enumerate(matrix)]
    for i in range(n):
        j = max(range(i,n),key=lambda k:rows[k][i].norm())
        rows[i],rows[j] = rows[j],rows[i]
        pivot = rows[i][i]
        rows[i] = [a/pivot for a in rows[i]]
        for j in range(n):
            if j!=i:
                factor = rows[j][i]
                rows[j] = [a-factor*b for a,b in zip(rows[j],rows[i])]
    return [[a.midpoint() for a in r[n:]] for r in rows]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def ring_moments(x,order):
    moments = weighted_moments(x,order)
    return [cosine(p)*sum((-1)**j*comb(p,j)*moments[j] for j in range(p+1))/moments[0]
            for p in range(order+1)]


class Proof(NamedTuple):
    box: list
    ratio: int      # upper infinity norm of I - B J, scaled by SCALE
    shift: int      # upper infinity norm of B F(x0), scaled by SCALE
    next_error: Box # next vertical even moment of the ring minus its spherical target
    duration: Box   # period divided by 2*pi, L=1, a-c=1
    turns: int      # whole turns before the additional 1/(2*n+1)


def center(n,near=False):
    if near and n!=4:
        raise ValueError("the near-separatrix example has order four")
    return [val(z)/DENOM for z in (NEAR if near else CENTERS[n])]


def prove(n,base=None,width=WIDTH):
    """Certify a zero by contraction. Also disprove the next, higher moment."""
    x = center(n) if base is None else base
    if len(x)!=n or any(t.lo!=t.hi for t in x) or width<=0:
        raise ValueError("an exact center and positive width are required")
    box = [t+Box(-width,width) for t in x]
    c,d,e,f,a,lam = parts(box)
    for v in [c,d,e,a,lam,c*lam/a]+([f] if n==4 else []):
        if not v.inside(Box(0,SCALE)):
            raise ValueError("outside the physical domain")
    J = jacobian(box)
    B = preconditioner(J)
    F = equations(x)
    shift = max(dot(b,F).norm() for b in B)
    ratio = max(sum((int(i==j)-dot(b,col)).norm()
                    for j,col in enumerate(zip(*J))) for i,b in enumerate(B))
    if shift*SCALE+ratio*width >= width*SCALE:
        raise ArithmeticError("box was not a contraction into itself")
    miss = ring_moments(box,n+1)[-1]-val(1)/(2*n+3)
    if miss.lo<=0<=miss.hi:
        raise ArithmeticError("next order is undecided")
    period = integrals(lam,0)[0]/(c*(1-c)/a).sqrt()
    turns = 8 if lam.hi<7*SCALE//10 else 16
    if 2*period.hi>=turns*SCALE:
        raise ArithmeticError("insufficient lower bound for common inverse inertia")
    return Proof(box,ratio,shift,miss,period,turns)


if __name__=="__main__":
    for n,near in ((3,False),(4,False),(4,True)):
        x0 = center(n,near)
        proof = prove(n,x0)
        print("Order",n,"center",[float(a) for a in x0])
        print("width, ratio upper, displacement upper",WIDTH/SCALE,proof.ratio/SCALE,
              proof.shift/SCALE)
        print("degree",2*n+2,"ring error",
              proof.next_error.lo/SCALE,proof.next_error.hi/SCALE)
        print("T/(2 pi) upper, turns",proof.duration.hi/SCALE,proof.turns)
