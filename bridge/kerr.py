# SPDX-License-Identifier: Apache-2.0
"""An external, present-universe control for the winding hypothesis.

Vacuum Kerr, equatorial unstable circular light rays, time normalized at
infinity. All angular frequencies are in units of 1/t_g = c^3/(G M).
Tracking columns count *coordinate rotations* of a moving marker. They
are NOT the phase of a corotating mode and are not elemental assignments.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
import io
from math import acos, cos, exp, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def horizon(k):
    """Nonnegative horizon angular speed, using dimensionless spin k."""
    if not 0 <= k <= 1:
        raise ValueError("spin outside [0,1]")
    return k/(2*(1+sqrt((1-k)*(1+k))))


def radius(k, direction=1):
    if not 0 <= k <= 1 or direction not in (1,-1):
        raise ValueError("0 <= spin <= 1 and direction +/-1 required")
    if k in (0,1):
        return 3. if k==0 else (1. if direction==1 else 4.)
    return 2*(1+cos((2/3)*acos(-direction*k)))


def ray(k, direction=1):
    r=radius(k,direction)
    return direction*2/(sqrt(r)*(r+3))


def fixed(k, direction=1):
    """Rotations of a driver in one spatial circuit at fixed azimuth."""
    return horizon(k)/abs(ray(k,direction))


def tracking(k):
    """Rotations before a prograde ray next catches a corotating marker."""
    if k == 1:
        raise ValueError("the separate prograde circuit degenerates at extremality")
    x=fixed(k)
    return x/(1-x)


def lyapunov(r):
    if not 1 <= r <= 4:
        raise ValueError(r)
    return sqrt(3)*(r-1)/(r*(r+3))


def exponent(r, turns):
    """Log amplification of the growing *linear radial perturbation*."""
    return pi*sqrt(3)*(r-1)*(1+turns)/sqrt(r)


def compare(r, y):
    """Sign of X_+(r)-y using rationals. Both inputs are exact."""
    if not F(1) <= r <= 3 or not 0 <= y <= 1:
        raise ValueError((r,y))
    d=r*(9-r*r)-8*y
    if d < 0:
        return -1
    z=d*d-16*y*y*(r-1)**2*(4-r)
    return (z>0)-(z<0)


def spin_square(r):
    return r*(3-r)**2/4


@lru_cache(None)
def root_box(turns, bits=106):
    """Enclose the radius for tracking count 'turns' without floating bisection."""
    if turns < 0 or type(bits) is not int or bits < 2:
        raise ValueError("invalid count or precision")
    x=F(turns)
    y=x/(1+x)
    left,right=F(1),F(3)
    for _ in range(bits+1):
        mid=(left+right)/2
        if compare(mid,y)>0:
            left=mid
        else:
            right=mid
    return left,right


def centre(turns):
    """Round only after both sides of the bracket agree at 14 decimals."""
    lo,hi=root_box(F(turns))
    with localcontext() as c:
        c.prec=64

        def show(r):
            sq=spin_square(r)
            val=(Decimal(sq.numerator)/Decimal(sq.denominator)).sqrt()
            return format(val, ".14f")

        a,b=show(hi),show(lo)
        if a != b:
            raise ArithmeticError("rounding exceeds bracket")
    return a, float((lo+hi)/2)


def names():
    with (HERE.parent/"elements"/"names.csv").open(encoding="utf8") as f:
        return {int(r["z"]):r["symbol"] for r in csv.DictReader(f)}


def rows():
    for z,symbol in names().items():
        k,r=centre(z)
        below,_=centre(F(2*z-1,2))
        above,_=centre(F(2*z+1,2))
        gain=exponent(r,z)
        yield dict(z=z, symbol=symbol, tracking_spin_low=below, tracking_spin_center=k,
                   tracking_spin_high=above, prograde_radius_rg=f"{r:.9f}",
                   fixed_turns=f"{z/(z+1):.10f}", tracking_turns=z,
                   log_radial_growth=f"{gain:.7f}", inverse_growth=f"{exp(-gain):.5e}",
                   corotating_phase_change=0)


def table():
    f=io.StringIO()
    data=list(rows())
    out=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
    out.writeheader()
    out.writerows(data)
    return f.getvalue()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    p=parser.add_mutually_exclusive_group()
    p.add_argument("--write",action="store_true")
    p.add_argument("--check",action="store_true")
    args=parser.parse_args()
    path=HERE/"tracking.csv"
    if args.write:
        path.write_text(table(),encoding="utf8")
    if args.check and path.read_text(encoding="utf8")!=table():
        raise SystemExit("Stale tracking.csv")
    print("spin, fixed prograde and retrograde, tracking, growing exponent")
    for k in (.5,.9,.99,.998):
        print(k, *(f"{v:.7f}" for v in
                   (fixed(k),fixed(k,-1),tracking(k),exponent(radius(k),tracking(k)))))
    print("Fixed-azimuth suprema:",fixed(1),fixed(1,-1))
    print("Moving marker: helical phase delta = 0, regardless of coordinate turns.")
