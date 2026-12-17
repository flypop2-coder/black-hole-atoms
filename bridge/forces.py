# SPDX-License-Identifier: Apache-2.0
"""Analytic counterexamples and scaling estimates. See forces.md."""
from __future__ import annotations

from fractions import Fraction as F
from math import pi, log, sqrt

C = 299792458.
G = 6.67430e-11
BOHR = 5.29177210544e-11
U = 1.660539069e-27
H_MASS = 1.00782503191*U


def inertia(g,radius,speed):
    """Translation of a Coulombic scalar profile of a thin spherical source."""
    if radius<=0 or speed<=0:
        raise ValueError("need a positive radius and speed")
    return g*g/(12*pi*radius*speed**2)


def induced_fraction(mass,radius,speed=C):
    if mass<=0 or radius<=0 or speed<=0:
        raise ValueError("need a positive scale")
    return G*mass/(3*radius*speed**2)


def co_moving_trace(g1,g2,separation,speed):
    """Extra trace of the mass tensor, neglecting changes of the static profiles."""
    if separation<=0 or speed<=0:
        raise ValueError("invalid separation or speed")
    return 2*g1*g2/(4*pi*separation*speed**2)


def dipole(surface_density,radius,positive_rate,negative_rate):
    if radius<=0:
        raise ValueError(radius)
    return 4*pi/3*surface_density*radius**4*(positive_rate-negative_rate)


def matrix_det(a,b,Gs=1,Ke=1):
    """Two species, each specified by (mass, charge)."""
    def k(x,y):
        return -Gs*x[0]*y[0]+Ke*x[1]*y[1]
    return k(a,a)*k(b,b)-k(a,b)**2


def dimensions(p,q):
    if type(p) is not int or type(q) is not int or min(p,q)<1:
        raise ValueError((p,q))
    return (p+q)**2-1,p*p-1,q*q-1,1,2*p*q


def echo_delay(eps):
    """Round trip from the photon sphere to 2(1+eps), Schwarzschild units."""
    if not 0<eps<.5:
        raise ValueError(eps)
    return 2*(1-2*eps+2*log(.5/eps))


def mixture(eta_e=F(132,1000)):
    """Illustrative two-error-unit sensitivity, no confidence statement."""
    return (F(15,10)+2*(F(23,10)+F(15,10)))/10**15/abs(eta_e)


if __name__=="__main__":
    h = induced_fraction(H_MASS,BOHR)
    print("Bohr-scale induced fraction",h,"radius required / m",h*BOHR)
    print("Neutral, ion determinant",matrix_det((1,0),(1,1)))
    print("Sensitivity to electron-count admixture:",float(mixture()))
    print("Generator counts:",dimensions(3,2))
    print("Photon sphere reflection geodesic delay / t_g:",echo_delay(1.e-10))
