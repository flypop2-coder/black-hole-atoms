# SPDX-License-Identifier: Apache-2.0
"""Certificate for the 74/86 ceiling in properties.md, using rational enclosures."""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from math import factorial

from contact import GAS, confusion, energies, open_bands, winner


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def atan_bounds(denominator):
    # Enclose atan(1/d) between the two consecutive alternating partial sums.
    d = denominator
    hi = sum(F((-1)**i, d**(2*i+1)*(2*i+1)) for i in range(9))
    return hi-F(1, 19*d**19), hi


a, b = atan_bounds(5)
c, d = atan_bounds(239)
# Machin's formula pi/4 = 4 atan(1/5) - atan(1/239).
PI = (F(31415926, 10**7), F(31415927, 10**7))
check(PI[0] < 16*a-4*d < 16*b-4*c < PI[1], "pi enclosure")


@lru_cache(None)
def sine(factor):
    """sin(factor*pi) by Taylor at 0, then a Lipschitz bound on the argument."""
    x = PI[0]*factor
    val = sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(8))
    err = x**16/factorial(16)+factor*(PI[1]-PI[0])
    return val-err, val+err


@lru_cache(None)
def decay(xmin, xmax):
    """Enclose exp(-x), x>=0. All derivatives have magnitude <=1 here."""
    check(0 <= xmin <= xmax, "nonnegative decay")
    val = sum((-xmin)**i/factorial(i) for i in range(16))
    err = xmin**16/factorial(16)+(xmax-xmin)
    return val-err, val+err


def certify(z, beta):
    """Compare the three energies without rounding, rho=1, shared link."""
    u = rlo = rhi = 0
    for ell, g, h in open_bands(z):
        s0, s1 = sine(F(h, 2*g))
        x0, x1 = decay(*(v*ell/z for v in beta))
        check(s0 > 0 and x0 > 0, (z, ell))
        u += h
        rlo += 4*g*s0*x0/PI[1]
        rhi += 4*g*s1*x1/PI[0]
    boundary = max(F(1, z), u+F(1, 2*z))
    check(rhi < boundary or rlo > boundary, ("ambiguous decision", z))
    if rlo > boundary:
        return "chain"
    return "pair" if u else "single"


def certificate():
    # Only an empty open-band list is used to force a zero gain.
    forced = {z for z in range(1, 87) if not open_bands(z) and z not in GAS}
    pairs = ((6, 8), (5, 9), (13, 17))
    used = set(forced)
    for lower, higher in pairs:
        check(lower < higher and lower not in GAS and higher in GAS, "gas ordering")
        check(lower not in used and higher not in used, "overlap")
        check(open_bands(lower) == open_bands(higher), "different contact inputs")
        used.update({lower, higher})
    upper = 86-len(forced)-len(pairs)
    # A single witness attains the upper bound. Also certify the example beta=2pi.
    scores = {}
    for name, beta in (("witness", (F(2), F(2))), ("example", tuple(2*v for v in PI))):
        pred = {z: certify(z, beta) for z in range(1, 119)}
        for z, kind in pred.items():
            expected = winner(energies(z, beta=2) if name == "witness" else energies(z))
            check(kind == expected, ("rounding mismatch", z))
        scores[name] = confusion(z for z in range(1, 87) if pred[z] != "chain")
    check(upper == scores["witness"]["correct"], "unattained upper bound")
    return sorted(forced), pairs, upper, scores


if __name__ == "__main__":
    fixed, pairs, upper, scores = certificate()
    print("Unavoidable false positives:", fixed)
    print("Disjoint monotone conflicts:", pairs)
    print("Sharp maximum for the gas proxy:", upper, "/ 86")
    print("Certified scores:", scores)
