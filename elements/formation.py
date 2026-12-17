# SPDX-License-Identifier: Apache-2.0
"""Selection before freezing, and a null model of independent phase domains.
All phase differences are expressed in turns, not radians.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
import io
from math import comb, factorial

from reference import ROOT, names

OUTPUT = ROOT/"formation.csv"


def cold_choice(turns, sites=237):
    """Uniform preferred lag. Return both minima at a half-integer tie."""
    if type(sites) is not int or sites < 3:
        raise ValueError("at least three sites")
    x = F(turns)
    if abs(2*x) >= sites:
        raise ValueError("preferred advance reaches a half turn per edge")
    limit = (sites-1)//2
    candidates = range(-limit, limit+1)
    distance = min(abs(n-x) for n in candidates)
    return tuple(n for n in candidates if abs(n-x) == distance)


def minimize(advances, strengths, w):
    """Best actual differences in sector w when the free minimum is interior.
    Reject this branch if the principal phase cut is reached.
    """
    a, k = tuple(map(F, advances)), tuple(map(F, strengths))
    if len(a) != len(k) or len(a) < 3 or min(k) <= 0 or type(w) is not int:
        raise ValueError("expected positive link strengths and an integer sector")
    scale = 1/sum(1/x for x in k)
    offset = w-sum(a)
    chosen = tuple(x+scale*offset/y for x,y in zip(a,k))
    if any(abs(2*d) >= 1 for d in chosen):
        raise ValueError("unconstrained minimizer is not interior")
    return chosen, scale*offset**2/2


@lru_cache(None)
def histogram(m):
    """Absolute winding probabilities, including zero. No simulation or floats."""
    if type(m) is not int or m < 3:
        raise ValueError("expected integer m >= 3")
    # Score at -z by symmetry, giving a shorter alternating sum at the upper end.
    den = 2**(m-1)*factorial(m-1)
    coefficients = [(-1)**j*comb(m, j) for j in range(m//2+1)]
    result = []
    for z in range((m-1)//2+1):
        h = m-2*z
        value = sum(coefficients[j]*(h-2*j)**(m-1) for j in range(h//2+1))
        result.append(F(value*(1 if z == 0 else 2), den))
    return tuple(result)


def text_probability(x):
    if x == 0:
        return "0"
    with localcontext() as ctx:
        ctx.prec = 24
        return format(Decimal(x.numerator)/Decimal(x.denominator), ".6E")


def table():
    f = io.StringIO()
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["z", "symbol", "preferred_turns_lower_open", "preferred_turns_upper_open",
                  "min_samples", "half_width_percent_of_z", "random_abs_z_m237", "random_abs_z_m475"])
    small, large = histogram(237), histogram(475)
    for z,e in names().items():
        out.writerow([z, e["symbol"], z-.5, z+.5, 2*z+1, f"{50/z:.6f}",
                      text_probability(small[z]), text_probability(large[z])])
    return f.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write:
        OUTPUT.write_text(table(), encoding="utf8")
    if args.check and OUTPUT.read_text(encoding="utf8") != table():
        raise SystemExit("Generated file out of date: elements/formation.csv")
    print("Preferred turn ratios 8.2, 8.5, 78.8:", *(cold_choice(x) for x in ("8.2","8.5","78.8")))
    for m in (237,475):
        p = histogram(m)
        if (sum(p) != 1 or min(p) <= 0 or tuple(sorted(p[1:],reverse=True)) != p[1:]
                or sum(z*z*v for z,v in enumerate(p)) != F(m,12)):
            raise ArithmeticError("winding distribution")
        print("M =",m,"support 0..",len(p)-1)
        for z in (0,1,3,6,8,26,79,118):
            print(z,text_probability(p[z]))
        print("P(8)/P(3)",float(p[8]/p[3]))
        print("P(above 118)",text_probability(sum(p[119:],F())))


if __name__ == "__main__":
    main()
