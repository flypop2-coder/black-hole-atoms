# SPDX-License-Identifier: Apache-2.0
"""When can a collection of thin rings sample the s,p,d,f angular response?"""
from __future__ import annotations

from fractions import Fraction as F
from math import acos, comb, cos, degrees, fsum, pi, prod, sin, sqrt


def tilts():
    """Pairs (squared polar cosine of the normal, dwell fraction)."""
    return tuple(((15+sign*2*sqrt(30))/35, (18-sign*sqrt(30))/36)
                 for sign in (-1,1))


def axis_moment(k):
    """Sum w_i * (cosine_i^2)^k exactly by the two-node recurrence."""
    if type(k) is not int or k<0:
        raise ValueError(k)
    a,b = F(1),F(1,3)
    for _ in range(k):
        a,b = b,F(6,7)*b-F(3,35)*a
    return a


def phase_moment(k):
    return F(comb(2*k,k),4**k)


def ring_moment(k, moment=axis_moment):
    return phase_moment(k)*sum((-1)**j*comb(k,j)*moment(j) for j in range(k+1))


def nodes(motion=None,steps=7):
    if type(steps) is not int or steps<1:
        raise ValueError(steps)
    for v,dwell in tilts() if motion is None else motion:
        c,s = sqrt(v),sqrt(1-v)
        for i in range(steps):
            angle = 2*pi*i/steps
            a,b = cos(angle),sin(angle)
            for j in range(steps):
                phase = 2*pi*j/steps
                u,w = cos(phase),sin(phase)
                yield (a*c*u-b*w,b*c*u+a*w,-s*u), dwell/steps**2


def target(i,j,k):
    if (i%2 or j%2 or k%2):
        return F(0)
    return F(prod(prod(range(1,n,2)) for n in (i,j,k)),prod(range(1,i+j+k+2,2)))


def moments(grid,degree=6):
    grid = list(grid)
    for n in range(degree+1):
        for i in range(n+1):
            for j in range(n+1-i):
                k = n-i-j
                got = fsum(w*x**i*y**j*z**k for (x,y,z),w in grid)
                yield (i,j,k),got,target(i,j,k)


def harmonics(x,y,z):
    """Real harmonics through degree three, polynomials on the unit sphere."""
    return (1,x,y,z,x*y,x*z,y*z,x*x-y*y,3*z*z-1,
            z*(5*z*z-3),x*(5*z*z-1),y*(5*z*z-1),z*(x*x-y*y),
            x*y*z,x*(x*x-3*y*y),y*(3*x*x-y*y))


def gram(grid):
    rows = [(harmonics(*p),w) for p,w in grid]
    return [[fsum(row[i]*row[j]*w for row,w in rows) for j in range(16)]
            for i in range(16)]


def euler_moments(ratio,steps=2048):
    """Even moments of the intermediate projection, scaled to peak one.

    After u_2 = u_max * sin(theta) the weight is
    (1-ratio*sin(theta)^2)^(-1/2). ratio is the smaller squared turning
    point divided by the larger. Separatrix is represented by its limit.
    """
    if not 0<=ratio<=1 or type(steps) is not int or steps<2:
        raise ValueError((ratio,steps))
    if ratio==1:
        return 1.,1.
    samples = [sin(pi*(i+.5)/(2*steps))**2 for i in range(steps)]
    weights = [1/sqrt(1-ratio*y) for y in samples]
    return tuple(fsum(y**k*w for y,w in zip(samples,weights))/fsum(weights)
                 for k in (1,2))


def tetra_projection(height):
    """Overlaps of the four unnormalized rows (1,sqrt(3)n) for two latitudes."""
    if not 0<=height<=1:
        raise ValueError(height)
    h = height
    b = sqrt(1-h*h)
    v = [(b,0,h),(-b,0,h),(0,b,-h),(0,-b,-h)]
    return [[(1+3*sum(x*y for x,y in zip(a,c)))/4 for c in v] for a in v]


if __name__=="__main__":
    for v,w in tilts():
        print("tilt, fraction:",degrees(acos(sqrt(v))),w)
    print("normal even moments:",[str(axis_moment(k)) for k in range(5)])
    print("sample even moments:",[str(ring_moment(k)) for k in range(5)])
    data = list(moments(nodes()))
    print("98 nodes,",len(data),"monomials; largest residual",
          max(abs(x-y) for _,x,y in data))
    for r in (0,.1,.5,.9,.9999,1):
        second,fourth = euler_moments(r)
        print("turning-point ratio, fourth / second^2:",r,fourth/second**2)
