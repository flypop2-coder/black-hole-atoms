# SPDX-License-Identifier: Apache-2.0
"""五体正四面体的解离能下界。只用 Python 标准库和有理数运算。
All returned intervals are outward enclosures, no floating-point comparison
is used in the proof. The conclusion applies only to the postulated potential.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt


def certify():
    b, mu, tau = Q(6,5), Q(1,100), Q(21,100)
    # Four neighbours of a heavy center. t is the inverse unit edge length.
    scale = 10**25
    floor_t = isqrt(3*scale*scale//8)
    t0, t1 = Q(floor_t,scale), Q(floor_t+1,scale)
    assert t0*t0 < Q(3,8) < t1*t1
    g = (b-Q(1,3))/(b+1)
    def AB(t):
        return 4 + 6*mu*t, 1 + 3*g**2 + (1+3*mu*t)**2
    a0, b0 = AB(t0)
    a1, b1 = AB(t1)
    r0, r1 = 2*b0/a1, 2*b1/a0
    e0, e1 = tau - a1*a1/(4*b0), tau - a0*a0/(4*b1)
    assert e0 <= e1 and r0 <= r1

    # k=1 at a vertex of a four-body fragment. Off-diagonal overlap
    # for each nonobtuse angle is at least h. Graph sizes 0..3 suffice.
    h = (b/(b+1))**2
    assert 2*h < 1
    S = [Q(3), 1+2/(1+h), 2+(1-2*h)**2/(1-2*h*h), 3/(1+2*h)]
    vertex = [min(-Q(1,4),tau-s/4,3*tau-Q(3,4)) for s in S]
    counts = [c for c in combinations_with_replacement(range(4),4) if sum(c)>=8]
    four, worst = min((sum(vertex[i] for i in c),c) for c in counts)
    # A fragment of size 2 or 3. For k>=1 drop positive cross terms.
    one = Q(0)
    two = 2*min(-Q(1,4),tau-Q(1,4))
    three = 3*min(-Q(1,4),tau-Q(2,4))
    breakup = {"4+1":four+one, "3+2":three+two, "3+1+1":three,
               "2+2+1":2*two, "2+1+1+1":two, "1+1+1+1+1":one}
    margin = min(breakup.values())-e1
    assert worst == (0,2,3,3)
    assert margin > Q(17574,10**6)
    # If the quadratic response is multiplied by eta, rescale coordinates
    # by eta and energy by 1/eta. The effective activation cost is tau*eta.
    # Every candidate lower bound minus the tetrahedral energy is affine
    # in eta in these rescaled units. Their minimum is concave, so endpoint
    # checks certify a uniform lower bound throughout [0.98,1].
    for eta in (Q(98,100), Q(1)):
        te = tau*eta
        costs = [min(-Q(1,4),te-s/4,3*te-Q(3,4)) for s in S]
        four_eta = min(sum(costs[i] for i in c) for c in counts)
        three_eta = 3*min(-Q(1,4),te-Q(2,4))
        fragments = min(four_eta,three_eta+two,three_eta,2*two,two,one)
        scaled_gap = fragments-(e1-tau+te)
        assert scaled_gap > Q(4975,10**6)
        print("response factor",float(eta),"gap lower bound / E*",float(scaled_gap/eta))
    # Strings below are only for display. The tests above use exact bounds.
    print("radius", float(r0),float(r1),"energy",float(e0),float(e1))
    print("vertex lower bounds", [float(v) for v in vertex], "worst",worst)
    print("breakup lower bounds", {s:float(v) for s,v in breakup.items()})
    print("rigorous minimum gap > 0.017574 E*, numerical lower bound",float(margin))


if __name__ == "__main__":
    certify()
