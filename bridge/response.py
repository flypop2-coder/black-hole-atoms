# SPDX-License-Identifier: Apache-2.0
"""A neutral fit conditional on Z. No claim about how Z originates.

The two feature lists, including their structure, were chosen with the
neutral ASD labels through 108 in view. There are six independent ratios
per family. No element-specific branch, table of labels, or fitted charge law.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"elements"))
import model

WEIGHTS = {"s": (2,46,-14,3,12,2,6), "f": (2,2,1,-27,3,21,1)}


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def components(kind,n,total,d,p):
    """Separate angular, one-place and pair penalties."""
    t = n-5
    pair = d*(d-1)//2
    if kind=="s":
        h = d%5
        return (h*(5-h), d, total*d, t*total*d, pair, t*t*pair, total*p)
    if kind=="f" and not p:
        h = (total-d)%7
        return (h*(7-h), d, total*d, t*d, t*total*d, pair, t*pair)
    raise ValueError("invalid branch")


@dataclass(frozen=True)
class Choice:
    d: int
    p: int
    feature: tuple


@dataclass(frozen=True)
class Block:
    kind: str
    n: int
    total: int

    def bands(self):
        return (f"{self.n}d", f"{self.n+1}p",
                f"{self.n+1}s" if self.kind=="s" else f"{self.n-1}f")

    def candidates(self):
        for d in range(min(10,self.total)+1):
            for p in (range(7) if self.kind=="s" else (0,)):
                if 0<=self.total-d-p<=(2 if self.kind=="s" else 14):
                    yield Choice(d,p,components(self.kind,self.n,self.total,d,p))

    def ranked(self,w=None):
        w = WEIGHTS[self.kind] if w is None else w
        return sorted(((dot(w,c.feature),c) for c in self.candidates()),
                      key=lambda item:item[0])

    def put(self,state,c):
        state = Counter(state)
        d,p,b = self.bands()
        state[d] = c.d
        if self.kind=="s":
            state[p] = c.p
        state[b] = self.total-c.d-c.p
        return +state


@lru_cache(None)
def active(z,q=0):
    if type(z) is not int or type(q) is not int or not 0<=q<=z<=118:
        raise ValueError("require integer 0 <= q <= Z <= 118")
    initial = model.initial(z-q,q)
    possible = []
    for n in range(3,7):
        f,d,s,p = f"{n-1}f",f"{n}d",f"{n+1}s",f"{n+1}p"
        if 0<initial[f]<14:
            possible.append(Block("f",n,initial[d]+initial[f]))
        else:
            k = initial[s]+initial[d]+initial[p]
            if 0<k<18:
                possible.append(Block("s",n,k))
    if len(possible)>1:
        raise ValueError("more than one active block")
    return possible[0] if possible else None


def occupancy(z,q=0,weights=WEIGHTS):
    block = active(z,q)
    state = model.initial(z-q,q)
    if block is None:
        return state
    items = block.ranked(weights[block.kind])
    if len(items)>1 and items[0][0]==items[1][0]:
        raise ArithmeticError("not a unique minimum")
    return block.put(state,items[0][1])


if __name__=="__main__":
    for z in range(1,119):
        state = occupancy(z)
        assert sum(state.values())==z
        if state!=model.occupancy(z) or z>=109:
            print(z," ".join(b+str(state[b]) for b in sorted(state,key=model.key)))
