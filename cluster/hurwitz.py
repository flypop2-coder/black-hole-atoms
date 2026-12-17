# SPDX-License-Identifier: Apache-2.0
"""Exact Routh-Hurwitz tests for the 29-variable feedback model."""
from fractions import Fraction as Q
from itertools import combinations

import coupled
import exact as ex
from exact import sign, check


def det(rows, product):
    """Determinant over either the base field or polynomials in rate."""
    if len(rows) == 1:
        return rows[0][0]
    terms = []
    for k, x in enumerate(rows[0]):
        sub = [row[:k]+row[k+1:] for row in rows[1:]]
        if product:
            terms.append(ex.scale(ex.mul(x, det(sub, True)), (-1)**k))
        else:
            terms.append((-1)**k*x*det(sub, False))
    return ex.add(*terms) if product else sum(terms)


def characteristic(rows, count):
    """Coefficients of det(z I - J), descending in z, ascending in rate.
    Each principal minor has one rate factor per included record row.
    """
    n = len(rows)
    coeffs = [(Q(1),)]
    for size in range(1, n+1):
        terms = [0]*(count+1)
        for subset in combinations(range(n), size):
            power = sum(i >= n-count for i in subset)
            minor = [[rows[i][j] for j in subset] for i in subset]
            terms[power] += (-1)**size*det(minor, False)
        coeffs.append(ex.poly(terms))
    return coeffs


def conditions():
    """Hurwitz determinants 1..n-1 and the constant coefficient.
    The last determinant is the product of the last two tests.
    """
    rules = {}
    blocks = coupled.blocks()
    for key, records in [("rotation", 0), ("stretch", 0), ("size", 2), ("coupled", 1)]:
        coeffs = characteristic(blocks[key], records)
        if key == "rotation":
            check(len(coeffs[2]) == 1 and sign(coeffs[2][0]) == 0, "bad rotation")
            coeffs = coeffs[:-1]
        n = len(coeffs)-1
        for k in range(1, n):
            h = [[coeffs[2*j-i+1] if 0 <= 2*j-i+1 <= n else (0,)
                  for j in range(k)] for i in range(k)]
            rules[f"{key}_H{k}"] = det(h, True)
        rules[f"{key}_constant"] = coeffs[-1]
    return rules


def strip(p):
    if not any(sign(t) for t in p):
        raise ArithmeticError("identically zero polynomial")
    while not sign(p[0]):
        p = p[1:]
    return p


LOWER, UPPER = Q(62244798, 10**8), Q(62244800, 10**8)


def certificate():
    # A uniform shift of the four outer inertias and a central change
    # form the fixed-geometry mass subsystem. Its determinant is negative.
    fixed = [row[2:] for row in coupled.blocks()["size"][2:]]
    check(sign(det(fixed, False)) < 0, "frozen mass block")
    # Remove positive powers of rate. Certify all auxiliary tests up to
    # 0.65. Above that rate, H2 of the size block is always negative.
    c = {key: strip(p) for key, p in conditions().items()}
    end = Q(13, 20)
    for key, p in c.items():
        if key not in ("size_H2", "size_H3"):
            ex.certify_positive(p, Q(0), end)
    h2, h3 = c["size_H2"], c["size_H3"]
    check(len(h2) == 4, "unexpected degree")
    a, b, c0 = 3*h2[3], 2*h2[2], h2[1]
    check(sign(a) < 0 and sign(b*b-4*a*c0) < 0, "H2 derivative not negative")
    check(sign(ex.at(h2, UPPER)) > 0 and sign(ex.at(h2, end)) < 0, "H2 signs")
    minus_derivative = ex.poly(-i*h3[i] for i in range(1, len(h3)))
    ex.certify_positive(minus_derivative, Q(0), end)
    check(sign(ex.at(h3, LOWER)) > 0 and sign(ex.at(h3, UPPER)) < 0, "H3 signs")
    return c


if __name__ == "__main__":
    r, b, t = coupled.parameters()
    print("R=%.10f  background=%.10f  alpha=%.10f" % (float(r), float(b), float(t*r)))
    for key, p in certificate().items():
        print(key, *(f"{float(v):.9g}" for v in p))
    print("Exact: fixed positions unstable. Joint stability for 0 < rate < root.")
    print(f"Root in ({float(LOWER):.8f}, {float(UPPER):.8f}).")
