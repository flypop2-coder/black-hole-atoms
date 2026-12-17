# SPDX-License-Identifier: Apache-2.0
"""Conditional model: a massive excitation constrained to an equatorial ring.

All sizes in r_g and times in r_g/c. Positive frequencies, fixed excitation
number and an independent rotating reservoir. No observed atom enters this file.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import io
from math import exp, expm1, floor, fsum, hypot, isfinite, log, pi, sqrt
from pathlib import Path

from kerr import horizon, names

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Ring:
    radius: float          # circumference / (2*pi*r_g)
    lapse: float
    drag: float            # dimensionless
    omega: float           # bath angular frequency
    beta: float            # signed speed in a local zero-angular-momentum frame
    temperature: float     # kT_H / (hbar*c/r_g), comparison scale only

    @property
    def gap_scale(self):
        return self.lapse/self.radius

    def mode(self, u, m):
        return self.drag*m+self.gap_scale*hypot(u,m)


def metric(chi, x, omega=None):
    drag_h = horizon(chi)
    root = sqrt((1-chi)*(1+chi))
    if not isfinite(x) or x<=1+root:
        raise ValueError("ring must be outside the horizon")
    s = x*x+chi*chi*(1+2/x)
    delta = (x-1-root)*(x-1+root)
    drag = 2*chi/(x*s)
    lapse,radius = sqrt(delta/s),sqrt(s)
    drive = drag_h if omega is None else omega
    speed = (drive-drag)*radius/lapse
    if not isfinite(speed) or abs(speed)>=1:
        raise ValueError("reservoir must be timelike at the ring")
    return Ring(radius,lapse,drag,drive,speed,root/(4*pi*(1+root)))


def example():
    """Illustration with b=beta^2/4=1/8 at x=6. Not a spin measurement."""
    target = sqrt(.5)
    lo,hi = 0.,.45
    if metric(hi,6).beta<target:
        raise ValueError("invalid example bracket")
    for _ in range(55):
        mid = (lo+hi)/2
        if metric(mid,6).beta<target:
            lo = mid
        else:
            hi = mid
    chi = (lo+hi)/2
    return chi,metric(chi,6)


def energy(m,u,beta):
    """Corotating energy divided by hbar*c*lapse/(r_g*radius)."""
    if not isfinite(u) or u<0 or not abs(beta)<1:
        raise ValueError("invalid mass or speed")
    return hypot(u,m)-beta*m


def minimum(u,beta):
    """Unique integer minimizer or both at a numerical near-tie."""
    if not isfinite(u) or u<0 or not abs(beta)<1:
        raise ValueError("invalid mass or speed")
    if not u:
        return (0,)
    v = u*beta/sqrt((1-beta)*(1+beta))
    left = floor(v)
    # Difference of consecutive energies avoids subtracting large square roots.
    diff = (2*left+1)/(hypot(u,left+1)+hypot(u,left))-beta
    if abs(diff)<=2.e-14:
        return left,left+1
    return (left,) if diff>0 else (left+1,)


def threshold(z,beta):
    """Boundary between z and z+1 in mass parameter u, for nonnegative z."""
    if not 0<beta<1 or type(z) is not int or z<0:
        raise ValueError("positive subluminal drive and integer z>=0 required")
    return sqrt((1-beta)*(1+beta)*(z+.5-beta/2)*(z+.5+beta/2))/beta


def optimal(z,beta):
    """Mass parameter maximizing the smaller of the two nearest gaps."""
    if not 0<beta<1 or type(z) is not int or z<=0:
        raise ValueError("positive subluminal drive and integer z>0 required")
    s = (1-beta)*(1+beta)
    u = sqrt(s*(z-beta)*(z+beta))/beta
    gap = beta*s/(z+sqrt(z*z-beta*beta*s))
    return u,gap


def probability(z,u,beta,temp,tol=1.e-13):
    """One equilibrium excitation. Return (retained probability, omitted bounds).

    Summation expands symmetrically about a minimum. Discrete convexity bounds
    both tails by geometric series. Bound excludes floating-point round-off.
    """
    if temp<=0 or not isfinite(temp) or not 0<tol<1 or z not in minimum(u,beta):
        raise ValueError("positive temperature at an integer minimum required")
    base = energy(z,u,beta)
    terms = [1.]
    for step in range(1,100001):
        tails = []
        for sign in (-1,1):
            j = z+sign*step
            value = energy(j,u,beta)
            w = exp((base-value)/temp)
            terms.append(w)
            d = (energy(j+sign,u,beta)-value)/temp
            if d<=0:
                raise ArithmeticError("tail did not decrease")
            tails.append(w/expm1(d) if d<700 else w*1.e-303)
        if sum(tails)<tol:
            return 1/fsum(terms),sum(tails)
    raise ArithmeticError("tail tolerance not reached")


def rows():
    _,ring = example()
    beta = ring.beta
    theta = ring.temperature/ring.gap_scale
    for z,symbol in names().items():
        lo,hi = threshold(z-1,beta),threshold(z,beta)
        u,gap = optimal(z,beta)
        prob,tail = probability(z,u,beta,theta)
        yield dict(z=z,symbol=symbol,u_lower=f"{lo:.9f}",u_upper=f"{hi:.9f}",
                   u_best_gap=f"{u:.9f}",max_gap=f"{gap:.10f}",
                   gap_over_kT_H=f"{gap/theta:.9f}",
                   single_excitation_p_at_best_gap=f"{prob:.9f}",
                   max_T_over_T_H_if_99pct=f"{gap/theta/log(99):.10f}")


def table():
    f = io.StringIO()
    all_rows = list(rows())
    writer = csv.DictWriter(f,fieldnames=list(all_rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(all_rows)
    return f.getvalue()


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--write",action="store_true")
    group.add_argument("--check",action="store_true")
    args = parser.parse_args()
    path = HERE/"resonance.csv"
    if args.write:
        path.write_text(table(),encoding="utf8")
    if args.check and path.read_text(encoding="utf8")!=table():
        raise SystemExit("Stale resonance.csv")
    print("Fixed x=6, beta=sqrt(1/2), chi and geometry:",example())
    for row in rows():
        if row["z"] in {1,8,79,118}:
            print(row)
