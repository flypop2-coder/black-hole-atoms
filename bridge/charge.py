# SPDX-License-Identifier: Apache-2.0
"""Degree, screening, and angular moments of a proposed exterior field."""
from __future__ import annotations

from cmath import phase
from math import atan2, asinh, cos, cosh, fsum, hypot, pi, sin, tanh
from typing import Callable


def texture(z,theta,phi,returned=False):
    """Same equatorial phase in both cases, different behaviour at the south pole."""
    if type(z) is not int or z<=0 or not 0<=theta<=pi:
        raise ValueError((z,theta))
    if theta in (0, pi):
        return 0., 0., 1. if returned else cos(theta)
    if returned:
        f = pi/2*sin(theta)**z
        s,h = sin(f),cos(f)
    else:
        # atanh(cos(theta)) loses the domain when cos rounds to +1 or -1.
        v = z*asinh(cos(theta)/sin(theta))
        h = tanh(v)
        s = 1/cosh(v) if abs(v)<700 else 0.
    return s*cos(z*phi),s*sin(z*phi),h


def defect(x,y,t,z,screen=(),split=0j):
    """Unit field; the third spatial coordinate is t, not time."""
    if type(z) is not int or z<1:
        raise ValueError(z)
    w = complex(x,y)
    h = w**z-split
    for a in screen:
        h *= (w-a).conjugate()
    m = hypot(h.real,h.imag,t)
    if not m:
        raise ValueError("unresolved core on the sampling surface")
    return h.real/m,h.imag/m,t/m


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def solid(a,b,c):
    """Signed solid angle of the oriented geodesic triangle."""
    cross = (b[1]*c[2]-b[2]*c[1],b[2]*c[0]-b[0]*c[2],b[0]*c[1]-b[1]*c[0])
    n,d = dot(a,cross),1+dot(a,b)+dot(b,c)+dot(c,a)
    if abs(n)<1.e-13 and d<=1.e-13:
        raise ValueError("ambiguous spherical triangle; refine mesh")
    return 2*atan2(n,d)


def surface_degree(field: Callable, lat=32, lon=96):
    """Numerical check using mapped oriented areas. Can alias if under-resolved."""
    if lat<2 or lon<3:
        raise ValueError("mesh too small")
    def ring(i):
        return [field(i*pi/lat,2*j*pi/lon) for j in range(lon)]
    prev = ring(0)
    areas = []
    for i in range(1,lat+1):
        nxt = ring(i)
        areas.append(fsum(solid(prev[j-1],nxt[j-1],nxt[j])+
                          solid(prev[j-1],nxt[j],prev[j]) for j in range(lon)))
        prev = nxt
    return fsum(areas)/(4*pi)


def enclosing(z,radius,screen=(),split=0j,**mesh):
    return surface_degree(lambda a,b:defect(radius*sin(a)*cos(b),radius*sin(a)*sin(b),
                                            radius*cos(a),z,screen,split),**mesh)


def equator(field,steps):
    vals = [complex(*field(pi/2,2*pi*j/steps)[:2]) for j in range(steps)]
    if any(abs(t)<1.e-13 for t in vals):
        raise ValueError("zero transverse amplitude")
    diffs = [phase(vals[j]/vals[j-1]) for j in range(steps)]
    if any(abs(abs(d)-pi)<1.e-10 for d in diffs):
        raise ValueError("ambiguous equatorial samples")
    return fsum(diffs)/(2*pi)


def moment(z,n=1024):
    """Weighted mean of cos^2(theta), composite Simpson in t=atanh(v)."""
    if type(z) is not int or z<1 or n<2 or n%2:
        raise ValueError((z,n))
    def f(i):
        t = i*22/n
        return (tanh(t/z)/cosh(t))**2
    return 22*fsum((1 if i in (0,n) else 4 if i%2 else 2)*f(i)
                   for i in range(n+1))/(3*n)


def quadrupole(z):
    return 2.5*(3*moment(z)-1)


def split_gain(z,k,flat,quadratic):
    """Energy before minus energy after fission into k and z-k."""
    if not 0<k<z:
        raise ValueError((z,k))
    return 2*quadratic*k*(z-k)-flat


if __name__=="__main__":
    for z in (1,2,8,79,118):
        print("z, equator, two degrees, quadrupole/mean",z,
              equator(lambda a,b:texture(z,a,b),4*z+4),
              *(round(surface_degree(lambda a,b:texture(z,a,b,back),16,4*z+4),8)
                for back in (False,True)),round(quadrupole(z),9))
    print("Degrees as screening cores enter:",
          *(round(enclosing(2,r,(.75,-1.25j)),9) for r in (.5,1.,1.5)))
