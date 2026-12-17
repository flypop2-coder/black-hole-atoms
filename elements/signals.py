# SPDX-License-Identifier: Apache-2.0
"""Readout limits for the neutral linear spectrum, before blocking and relaxation."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from math import exp, fsum, log, sqrt

from bounds import marginal, ordered_bands
from model import capacity, cost

BANDS = tuple(ordered_bands())+("8s","5g")


def readout_limits(z, b=.5):
    """Weakest optimal-product output and optimal common amplitude."""
    if type(z) is not int or not 1 <= z <= 118 or not 0 < b < 1:
        raise ValueError("requires Z in 1..118 and 0 < b < 1")
    losses=[float(marginal(i)) for i in range(1,z+1)]
    top=losses[-1]
    # Factoring out the largest inverse attenuation avoids overflow.
    last=exp(top*log(b))
    equal=last*sqrt(z/fsum(b**(2*(top-v)) for v in losses))
    return last, equal


def threshold(b=.5, repetitions=1):
    if type(repetitions) is not int or repetitions < 1 or not 0 < b < 1:
        raise ValueError("requires positive number of steps and 0 < b < 1")
    return (1-b**(1/(4*repetitions)))/2


def linear_with_flips(z, p, b=F(1,2), repetitions=1):
    """Exact ordering of channels by fourth powers of surviving amplitudes.
    p, b are rational. Avoid all floating comparisons of logarithms.
    """
    p,b=F(p),F(b)
    if type(z) is not int or not 1 <= z <= 118 or not 0 <= 2*p < 1:
        raise ValueError("requires 1 <= Z <= 118 and 0 <= p < 1/2")
    threshold(b,repetitions)
    if (1-2*p)**(4*repetitions) <= b**2:
        raise ValueError("this finite list only checks shifts below 1/2")
    # At shifts below 1/2 the symmetric 5g, 8s are the only possible outsiders.
    # All other labels cost at least 7.25. They cannot catch 7p+shift < 7.25.
    entries=[]
    for band in BANDS:
        exponent=4*cost(band)
        if exponent.denominator!=1:
            raise ValueError(band)
        for sign in range(2):
            value=b**int(exponent)*(1-2*p)**(4*repetitions*sign)
            entries.append((value,band,capacity(band)//2))
    entries.sort(reverse=True)
    state=Counter()
    for i,(value,band,count) in enumerate(entries):
        if not z:
            break
        if i+1<len(entries) and value==entries[i+1][0] and band!=entries[i+1][1]:
            # If the threshold is reached, a partial tied block has no unique split.
            j=i+1
            while j<len(entries) and entries[j][0]==value:
                j+=1
            if z < sum(c for _,_,c in entries[i:j]):
                raise ValueError("mixed-band tie")
        take=min(z,count)
        state[band]+=take
        z-=take
    if z:
        raise ArithmeticError("incomplete spectrum")
    return state


if __name__ == "__main__":
    print("First crossing probability, b=1/2:",threshold())
    print("Z, weakest at optimal product, best guaranteed amplitude")
    for z in (1,2,6,8,10,18,36,54,79,86,118):
        print(z,*(f"{x:.8f}" for x in readout_limits(z)))
    for p in (F(1,20),F(1,10)):
        print("p =",p,"oxygen candidate:",dict(linear_with_flips(8,p)))
