# SPDX-License-Identifier: Apache-2.0
"""Optional finite internal angular momentum experiment, using NumPy and SciPy.

Keep the old parameters as a control. For comparison solve the moment
and return-angle conditions, then check all complex harmonics by a
separate 3x3 initial value problem. See gyrostat.md for the local proof.
"""
from __future__ import annotations

from math import pi, sqrt
from functools import lru_cache

import numpy as np
from scipy.optimize import root

import attitude
import harmonics
import tumble


@lru_cache(None)
def grid(steps):
    if steps<64 or steps%4:
        raise ValueError("use a multiple of four")
    tau = np.arange(steps)*(2*pi/steps)
    return np.sin(tau),np.cos(tau)


def evaluate(vec,epsilon,turns,steps=4096):
    """Reconstruct one body-frame orbit using a polar angle about axis 1."""
    order = len(vec)-1
    g = vec[-1]
    c,d,e,f,a,lam = tumble.parts(vec[:-1])
    if not (0<c<1 and 0<lam<1 and d>0 and e>0 and f>=0 and g>1):
        raise ValueError("invalid parameters")
    h = c*lam/a
    normal = b1,b2,b3 = sqrt(d),sqrt(e),sqrt(f)
    rates = (g+1,g+h,g)
    j1,j2,j3 = (r*b for r,b in zip(rates,normal))
    s,t = grid(steps)
    m = j2*s+j3*t
    eta = 1-h*s*s
    target = c-2*epsilon*(j1*sqrt(c)+j3*sqrt(1-c))
    x = np.sqrt(1-(1-c)/eta)
    # Strictly increasing branch, with x chosen continuously from epsilon=0.
    for _ in range(20):
        if not np.all((0<x)&(x<1)):
            raise ArithmeticError("drifted beyond the first-axis chart")
        r = np.sqrt(1-x*x)
        speed = eta*x-epsilon*(j1-x*m/r)
        if np.min(speed)<=0:
            raise ArithmeticError("the regular branch is no longer certified numerically")
        gap = eta*x*x+h*s*s-2*epsilon*(j1*x+m*r)-target
        if np.max(abs(gap))<2.e-15:
            break
        x -= gap/(2*speed)
    else:
        raise ArithmeticError("energy constraint did not converge")
    w = 1/speed
    proj = x*b1+r*(b2*s+b3*t)
    phi = g+h*s*s-epsilon*m/r
    moments = [(2*p+1)*(w*proj**(2*p)).sum()/w.sum()-1 for p in range(1,order+1)]
    turn_error = (w*phi).mean()-(turns+1/(2*order+1))
    case = attitude.Case(order,c,normal,rates,2*pi*w.mean(),2*order+1)
    return np.array(moments+[turn_error]),case,float(min(speed))


def control(order,near=False):
    preset = attitude.setup(order,near)
    return np.array([float(a) for a in tumble.center(order,near)]+[preset.inverse[-1]])


def compare(order,near,epsilon):
    """Drop-in versus re-solved parameters. No atom labels are supplied."""
    start = control(order,near)
    turns = 16 if near else 8
    old,case0,speed0 = evaluate(start,epsilon,turns,8192)
    point = start
    for scale in (.1,.5,1.):
        sol = root(lambda v:evaluate(v,scale*epsilon,turns)[0],point,tol=1.e-11)
        if not np.max(abs(sol.fun))<1.e-9:
            raise ArithmeticError(sol.message)
        point = sol.x
    new,case,speed = evaluate(point,epsilon,turns,8192)
    check = harmonics.compare(order,near,case=case,epsilon=epsilon)
    if not (np.max(abs(new))<1.e-9 and check["max_error"]<1.e-7 and check["closure"]<1.e-7):
        raise ArithmeticError("independent orbit check failed")
    return dict(fixed_moment_error=float(max(abs(old[:-1]))),
                fixed_turn_error=float(old[-1]),
                fixed_period=float(case0.period),fixed_min_speed=speed0,
                adjusted=[float(v) for v in point],period=float(case.period),
                min_speed=speed,equation_error=float(max(abs(new))),check=check)


if __name__=="__main__":
    for n,near in ((3,False),(4,False),(4,True)):
        for eps in (1.e-4,-1.e-4):
            print("order",n,"near flip",near,"internal fraction",eps,
                  compare(n,near,eps),flush=True)
