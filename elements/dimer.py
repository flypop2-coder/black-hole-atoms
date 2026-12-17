# SPDX-License-Identifier: Apache-2.0
"""Two-centre s/p calculation, separate from the all-element contact limit."""
from __future__ import annotations

from fractions import Fraction as F
from math import sqrt
from typing import NamedTuple

from model import cost, occupancy

GAP = cost("2p")-cost("2s")
AXIAL = F(1, 4)
TRANSVERSE = F(1, 8)
MIXING = F(3, 8)


class Level(NamedTuple):
    energy: float
    name: str
    directions: int
    bonding: int


class Result(NamedTuple):
    gain: float
    order: int
    unpaired: int
    allocation: dict


def levels(mixing=MIXING, gap=GAP, axial=AXIAL, transverse=TRANSVERSE):
    # Diagonalize the two axial blocks with equal direct s and p strengths.
    shift = (sqrt(float(gap*gap+4*mixing*mixing))-float(gap))/2
    out = []
    for sign, suffix in [(1, ""), (-1, "*")]:
        out.append(Level(-shift-sign*float(axial), "s"+suffix, 1, sign))
        out.append(Level(float(gap)-sign*float(transverse), "pi"+suffix, 2, sign))
        out.append(Level(float(gap)+shift-sign*float(axial), "ax"+suffix, 1, sign))
    return sorted(out)


def solve(z, mixing=MIXING, gap=GAP, axial=AXIAL, transverse=TRANSVERSE):
    if type(z) is not int or z not in range(5, 10):
        raise ValueError("only the five B through F dimers")
    bands = levels(mixing, gap, axial, transverse)
    if any(abs(x.energy-y.energy) < 1.e-12 for x, y in zip(bands, bands[1:])):
        raise ValueError("unresolved inter-group degeneracy")
    atom = occupancy(z)
    left = 2*(atom["2s"]+atom["2p"])
    gain = 2*atom["2p"]*float(gap)
    unpaired = excess = 0
    allocated = {}
    for band in bands:
        take = min(left, 2*band.directions)
        left -= take
        gain -= take*band.energy
        excess += take*band.bonding
        unpaired += min(take, 2*band.directions-take)
        allocated[band.name] = take
    if left or excess % 2:
        raise ArithmeticError(z)
    return Result(gain, excess//2, unpaired, allocated)


def mixing_window():
    # Let delta be the upward shift of the p-like eigenvalue. Require
    # axial - transverse < delta < axial for the stated spin and gain ordering.
    return tuple(d*(GAP+d) for d in (AXIAL-TRANSVERSE, AXIAL))


def midpoint_check():
    # D0 in kJ/mol from twice the atom ΔfH(0 K), ATcT v1.228, see sources.md.
    n, o, f = [2*F(x) for x in ("470.655", "246.843", "77.284")]
    return (n+f)/2, o, (n+f)/2-o


if __name__ == "__main__":
    print("Allowed squared mixing for this ordering and spin comparison:", mixing_window())
    print("Z  formal order  unpaired  gain  allocation")
    for z in range(5, 10):
        r = solve(z)
        print(z, r.order, r.unpaired, f"{r.gain:.8f}", r.allocation)
    print("O2 midpoint prediction, reference, excess (kJ/mol):",
          *(float(x) for x in midpoint_check()))
