# SPDX-License-Identifier: Apache-2.0
"""Can one ring both store an integer and sample the three-dimensional angles?

All tabulated modal assignments use interval enclosures. The illustrations
of a weak phase and the independent trapezoidal checks use floating point.
"""
from __future__ import annotations

import argparse
import csv
from functools import lru_cache
import io
from math import acosh, cosh, exp, fsum, pi, sin
from pathlib import Path

from kerr import names
import tumble
from tumble import Box, val, SCALE

OUT = Path(__file__).with_name("alignment.csv")
EXAMPLES = ((3,False),(4,False),(4,True))


def bounds():
    """Two Gaussian nodes for the first three moments of s squared."""
    root = val(30).sqrt()
    low,high = ((15+sign*2*root)/35 for sign in (-1,1))
    w = (18+root)/36
    a,b = low.sqrt(),high.sqrt()
    drive = w*a+(1-w)*b
    cost = w*(1+low)/(2*a)+(1-w)*(1+high)/(2*b)
    ratio = b/a
    if not (3*ratio.lo>5*SCALE and 2*cost.lo>2*SCALE
            and drive.hi<53*SCALE//100):
        raise ArithmeticError("unexpected moment bounds")
    return a,b,ratio,drive,cost


def half_bound():
    """Bound near the Euler separatrix, lambda >= 49/50."""
    lam = val(49)/50
    h0,h1 = tumble.integrals(lam,1)
    bound = 1-lam*h1/h0+1-lam
    if not 3*bound.hi<SCALE:
        raise ArithmeticError("the sufficient near-flip exclusion did not close")
    return bound


@lru_cache(None)
def scenario(order,near):
    """Exact root enclosure, oriented mean, and sign of minimum projection."""
    data = tumble.prove(order,tumble.center(order,near))
    c,d,e,f,a,lam = tumble.parts(data.box)
    sign = c-e/(1-lam)-f
    mean = (c*d).sqrt()/tumble.integrals(lam,0)[0]
    if sign.lo<=0<=sign.hi or not 0<mean.lo<=mean.hi<SCALE:
        raise ArithmeticError("undecided sign or mean")
    return sign,mean


def certified_mode(u,beta):
    """Unique minimizer for positive drive. Fail on any undecided comparison."""
    if type(u) is not int or u<1 or not 0<beta.lo<=beta.hi<SCALE:
        raise ValueError("positive integral scale and positive subluminal drive required")
    def slope(j):
        den = val(u*u+j*j).sqrt()+val(u*u+(j+1)**2).sqrt()
        diff = (2*j+1)/den-beta
        if diff.lo<=0<=diff.hi:
            raise ArithmeticError("unresolved neighboring modes")
        return diff.lo>0
    lo,hi = -1,1
    while not slope(hi):
        lo,hi = hi,2*hi
    while hi-lo>1:
        mid = (lo+hi)//2
        if slope(mid):
            hi = mid
        else:
            lo = mid
    return hi


def local_phase(s,psi):
    """Derivative of the laboratory azimuth with respect to ring angle."""
    if not 0<abs(s)<=1:
        raise ValueError("a ring through the pole has no continuous phase")
    a = sin(psi)**2
    return s/(1-a+s*s*a)


def phase_check(s,steps=2048):
    v = [local_phase(s,2*pi*i/steps) for i in range(steps)]
    return fsum(v)/steps,fsum(q*q for q in v)/steps


def weakest(m,s):
    """Return transverse amplitude on the ring point nearest a pole."""
    if type(m) is not int or m<1 or not 0<=abs(s)<=1:
        raise ValueError("invalid winding or projection")
    if s==0:
        return 0.
    x = m*acosh(1/abs(s))
    return 1/cosh(x) if x<650 else 2*exp(-x)


def table():
    cases = [scenario(*key)[1] for key in EXAMPLES]
    a,b,ratio,drive,cost = bounds()
    factor = 1/val(2).sqrt()
    s = io.StringIO()
    writer = csv.writer(s,lineterminator="\n")
    writer.writerow(("u","reference_symbol","equatorial","mean_f","mean_g",
                     "mean_g_near_flip","max_mean_with_f_moments"))
    for z,symbol in names().items():
        items = [certified_mode(z,factor*v) for v in (val(1),*cases,drive)]
        if items[0]!=z or max(items[1:4])>items[4] or items[4]>=z:
            raise ArithmeticError((z,items))
        writer.writerow((z,symbol,*items))
    return s.getvalue()


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--check",action="store_true")
    group.add_argument("--write",action="store_true")
    args = cli.parse_args()
    content = table()
    if args.write:
        OUT.write_text(content,encoding="utf8")
    if OUT.read_text(encoding="utf8")!=content:
        raise SystemExit("alignment.csv has changed")
    print("Absolute tilt endpoints, ratio, mean and phase-cost bounds",list(map(float,bounds())))
    print("Near-flip second moment upper limit",half_bound().hi/SCALE)
    for key in EXAMPLES:
        delta,mean = scenario(*key)
        print("L, near flip, pole margin, mean",*key,float(delta),float(mean))
    for m in (1,8,79,118):
        print("Transverse amplitude ceiling",m,weakest(m,float(bounds()[0])))
    print("Compared 118 equatorial, 354 moving and 118 maximal-mean assignments.")
