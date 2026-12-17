# SPDX-License-Identifier: Apache-2.0
"""Independent time integration of the tilted-ring examples in tumble.py.

Euler's equation for attitude, fixed laboratory angular momentum (0, 0, 1).
No precession is imposed during the trajectory. Pure-Python RK4 suffices.
"""
from __future__ import annotations

from math import acos, asin, cos, degrees, fsum, hypot, pi, sin, sqrt
from typing import NamedTuple

import tumble


class Case(NamedTuple):
    order: int
    C: float
    normal: tuple
    inverse: tuple
    period: float
    periods: int


def setup(order,near=False,steps=1024):
    if order not in tumble.CENTERS or steps<8:
        raise ValueError((order,steps))
    c,d,e,f,a,lam = tumble.parts([float(v) for v in tumble.center(order,near)])
    base = sqrt(c*(1-c)/a)
    y = [sin(pi*(i+.5)/steps)**2 for i in range(steps)]
    w = [1/(base*sqrt(1-lam*t)) for t in y]
    time = fsum(w)/steps
    drift = fsum(m*c*lam*t/(1-c+c*lam*t) for m,t in zip(w,y))/steps
    cycles = 2*order+1
    turns = 16 if near else 8
    gamma = (turns+1/cycles-drift)/time
    return Case(order,c,(sqrt(d),sqrt(e),sqrt(f)),(gamma+1,gamma+c*lam/a,gamma),
                2*pi*time,cycles)


def body(q):
    """Components of fixed lab angular momentum along body axes."""
    w,x,y,z = q
    return (2*(x*z-w*y),2*(y*z+w*x),w*w+z*z-x*x-y*y)


def rotate(q,v):
    """From body axes to laboratory axes."""
    w,x,y,z = q
    a,b,c = v
    l,m,n = 2*(y*c-z*b),2*(z*a-x*c),2*(x*b-y*a)
    return a+w*l+y*n-z*m,b+w*m+z*l-x*n,c+w*n+x*m-y*l


def flow(q,rates):
    a,b,c = body(q)
    A,B,C = a*rates[0]/2,b*rates[1]/2,c*rates[2]/2
    w,x,y,z = q
    return (-x*A-y*B-z*C, w*A+y*C-z*B, w*B+z*A-x*C, w*C+x*B-y*A)


def step(q,rates,h):
    def trial(a,t):
        return tuple(q[i]+t*a[i] for i in range(4))
    a = flow(q,rates)
    b = flow(trial(a,h/2),rates)
    c = flow(trial(b,h/2),rates)
    d = flow(trial(c,h),rates)
    out = tuple(q[i]+h*(a[i]+2*(b[i]+c[i])+d[i])/6 for i in range(4))
    norm = hypot(*out)
    return tuple(t/norm for t in out)


def initial(c):
    a = -.5*asin(sqrt(c))
    return cos(a),0.,sin(a),0.


def orbit(case,steps):
    if type(steps) is not int or steps<32:
        raise ValueError("steps per period")
    q = initial(case.C)
    dt = case.period/steps
    for i in range(steps*case.periods+1):
        yield i,q
        if i!=steps*case.periods:
            q = step(q,case.inverse,dt)


def compare(case,steps):
    """Test a spanning set of even polynomials of the lab-frame normal.

    (x+i*y)^k z^j and its conjugate suffice since (x+i*y)(x-i*y)=1-z^2.
    Odd normal moments are not needed for a disk with two equivalent faces.
    """
    size = 2*case.order
    angle = 2*pi/case.periods
    start = initial(case.C)
    drift = energy = middle = 0.
    moments = [[0j]*(size+1-k) for k in range(size+1)]
    scale = case.inverse
    for i,q in orbit(case,steps):
        l,m,n = body(q)
        middle = max(middle,abs(m))
        energy = max(energy,abs(l*l*scale[0]+m*m*scale[1]+n*n*scale[2]-scale[2]-case.C))
        if i%steps==0:
            u = angle*(i//steps)/2
            target = (cos(u)*start[0],-sin(u)*start[2],cos(u)*start[2],sin(u)*start[0])
            drift = max(drift, min(hypot(*(a-s*b for a,b in zip(q,target))) for s in (-1,1)))
        if i==steps*case.periods:
            break
        x,y,z = rotate(q,case.normal)
        powers = [1.]
        for _ in range(size):
            powers.append(powers[-1]*z)
        w = complex(x,y)
        h = 1
        for k,row in enumerate(moments):
            for j in range(k%2,len(row),2):
                row[j] += h*powers[j]
            h *= w
    error = max(abs(row[j]/(steps*case.periods)-(0 if k else 1/(j+1)))
                for k,row in enumerate(moments) for j in range(k%2,len(row),2))
    return dict(pose=drift,energy=energy,moment=error,peak=middle)


def tilted(case,deg):
    """Vary just the angle to the middle axis while keeping its meridian."""
    x,y,z = case.normal
    t = acos(y)+deg*pi/180
    factor = sin(t)/hypot(x,z)
    return case._replace(normal=(x*factor,cos(t),z*factor))


def vertical(case,steps=512):
    """Ring mean of n_z^2 over one period, by an independent scalar quadrature."""
    c = case.C
    h = case.inverse[1]-case.inverse[2]
    a = (1-c)/(1-h)
    lam = h*a/c
    scores = []
    weights = []
    for i in range(steps):
        t = 2*pi*(i+.5)/steps
        v = sqrt(1-lam*sin(t)**2)
        u = sqrt(c)*v,sqrt(a)*sin(t),sqrt(1-c)*cos(t)
        dot = sum(x*y for x,y in zip(case.normal,u))
        scores.append((1-dot*dot)/(2*v))
        weights.append(1/v)
    return fsum(scores)/fsum(weights)


if __name__=="__main__":
    for n,near in ((3,False),(4,False),(4,True)):
        case = setup(n,near)
        print("order",n,"near separatrix",near,"tilt",degrees(acos(case.normal[1])))
        print("inverse inertias",case.inverse,"period",case.period,"x",case.periods)
        print("z second moment at -1°, base, +1°",
              [vertical(tilted(case,k)) for k in (-1,0,1)])
        lo = 2048 if not near else 4096
        for steps in (lo,2*lo):
            checks = compare(case,steps)
            print("steps per period",steps,checks,flush=True)
        if max(checks[key] for key in ("energy","pose","moment"))>2.e-6:
            raise ArithmeticError("trajectory check failed")
