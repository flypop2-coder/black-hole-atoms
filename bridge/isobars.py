# SPDX-License-Identifier: Apache-2.0
"""Same-A (isobar) control. One fitted rotor strength versus a Coulomb change.

All energy comparisons below use integer enclosures, not decimal near-ties.
The neutral count A-Z and the liquid-drop coefficients are additional inputs.
No claim about an observed black hole or nuclear lifetime is made.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
from typing import NamedTuple

from mass import HERE, pack, reference

UNIT = 10**24


def root3(n):
    if type(n) is not int or n<0:
        raise ValueError(n)
    lo,hi = 0,1<<((n.bit_length()+2)//3)
    while hi-lo>1:
        mid = (lo+hi)//2
        if mid**3<=n:
            lo = mid
        else:
            hi = mid
    return lo


@lru_cache(None)
def powers(a):
    # Floors of 1/cbrt(A), 1/sqrt(A), and 1/sqrt(2), in units of 10^-24.
    return root3(UNIT**3//a), isqrt(UNIT**2//a), isqrt(UNIT**2//2)


class Bound(NamedTuple):
    lo: int
    hi: int

    def scaled(self,num,den):
        v,w = sorted((self.lo*num,self.hi*num))
        return Bound(v//den,-((-w)//den))

    def __add__(self,rhs):
        return Bound(self.lo+rhs.lo,self.hi+rhs.hi)

    def __sub__(self,rhs):
        return Bound(self.lo-rhs.hi,self.hi-rhs.lo)


def root(n):
    return Bound(n,n+1)


@lru_cache(None)
def costs(z,a):
    """Terms depending on z at fixed a. Additive constants are immaterial."""
    if not 0<=z<=a or a<=0:
        raise ValueError((z,a))
    c,s,h = powers(a)
    coulomb = root(c).scaled(z*z,1)
    pairing = root(s).scaled(0 if a%2 else (2*(z%2)-1)*112,10)
    smooth = (Bound(UNIT,UNIT).scaled(-782347*z,10**6)
              +coulomb.scaled(714,1000)
              +Bound(UNIT,UNIT).scaled(232*(a-2*z)**2,10*a))
    radial = root(isqrt(UNIT**2*(4*a*a+25*z*z)//25))
    rotor = (radial-root(h).scaled(z,1)).scaled(1,a)
    return smooth,smooth+pairing,rotor,coulomb


def energy(z,a,model="base"):
    smooth,base,rotor,coulomb = costs(z,a)
    if model=="smooth":
        return smooth
    if model=="base":
        return base
    if model=="rotor":
        return base+rotor.scaled(60,1)
    if model=="repulsion":
        return base+coulomb.scaled(1,100)
    raise ValueError(model)


@lru_cache(None)
def winner(a,model="base"):
    states = [energy(z,a,model) for z in range(a+1)]
    k = min(range(a+1),key=lambda j:states[j].hi)
    if any(h.lo<=states[k].hi for i,h in enumerate(states) if i!=k):
        raise ArithmeticError("unresolved minimum")
    return k


def local(z,a,model="base"):
    target = energy(z,a,model)
    diffs = [energy(j,a,model)-target for j in (z-1,z+1) if 0<=j<=a]
    if any(d.lo<=0<=d.hi for d in diffs):
        raise ArithmeticError("unresolved neighbor")
    return all(d.lo>0 for d in diffs)


def relaxed_interval(z,a,mode="rotor",near=False):
    """Necessary open interval for any positive coefficient to select z.

    Compare base_j - base_z + g*(extra_j - extra_z) > 0. Taking both
    upper endpoints enlarges the feasible set since g>=0.
    """
    col = {"rotor":2,"repulsion":3}[mode]
    cost = costs(z,a)
    lower,upper = F(0),None
    others = (z-1,z+1) if near else range(a+1)
    for j in others:
        if j==z or j<0 or j>a:
            continue
        trial = costs(j,a)
        d = (trial[1]-cost[1]).hi
        w = (trial[col]-cost[col]).hi
        if w>0:
            lower = max(lower,F(-d,w))
        elif w<0:
            limit = F(-d,w)
            upper = limit if upper is None else min(limit,upper)
        elif d<=0:
            return None
        if upper is not None and lower>=upper:
            return None
    return lower,upper


def ceiling(sample,mode,near=False):
    events = []
    for z,a in sample:
        limits = relaxed_interval(z,a,mode,near)
        if limits:
            lo,hi = limits
            events.append((lo,1))
            if hi is not None:
                events.append((hi,-1))
    score = best = 0
    for _,direction in sorted(events):
        score += direction
        best = max(best,score)
    return best


def known(year=2026):
    with (HERE/"enclosures.csv").open(encoding="utf8",newline="") as f:
        return [(int(r["z"]),int(r["a"])) for r in csv.DictReader(f)
                if int(r["year"])==year]


def checks(sample):
    results = []
    for model in ("smooth","base","rotor","repulsion"):
        selected = [(z,a) for z,a in sample if z==winner(a,model)]
        near = sum(local(z,a,model) for z,a in sample)
        error = sum(abs(z-winner(a,model)) for z,a in sample)
        limit = ceiling(sample,model) if model in ("rotor","repulsion") else None
        if limit is not None and limit<len(selected):
            raise ArithmeticError("upper bound violated")
        results.append((model,len(selected),near,error,limit))
    return results


def table():
    families = defaultdict(list)
    for z,a in known():
        families[z].append(a)
    rows = []
    for z,e in reference.names().items():
        row = dict(z=z,symbol=e["symbol"],chinese=e["chinese"],stable_A=families[z])
        for model in ("smooth","base","rotor","repulsion"):
            row[model+"_match_A"] = [a for a in families[z] if winner(a,model)==z]
        row["neighbor_base_A"] = [a for a in families[z] if local(z,a)]
        rows.append(row)
    return pack(rows)


def classification(data):
    """Extra diagnostic on a supplied complete AME set, not used for fitting."""
    return {model:dict(Counter((bool(t.stable),local(z,a,model)) for (z,a),t in data.items()))
            for model in ("smooth","base","rotor","repulsion")}


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    opt = cli.add_mutually_exclusive_group()
    opt.add_argument("--check",action="store_true")
    opt.add_argument("--write",action="store_true")
    cli.add_argument("--directory",type=Path)
    args = cli.parse_args()
    sample = known()
    results = checks(sample)
    for result in results:
        print("model, global, neighbors, total |error|, positive-strength bound:",result)
    if any(count!=bound for name,count,near,total,bound in results if bound is not None):
        raise SystemExit("upper bound not attained by the selected parameter")
    if ceiling(sample,"rotor",near=True)!=results[2][2]:
        raise SystemExit("unresolved neighbor ceiling")
    print("New matches:",[(z,a) for z,a in sample
                          if winner(a)!=z and winner(a,"rotor")==z])
    path = HERE/"isobars.csv"
    if args.write:
        path.write_text(table(),encoding="utf8")
    if args.check and path.read_text(encoding="utf8")!=table():
        raise SystemExit("stale isotope table")
    if args.directory:
        from mass import FILES, parse
        data,missing = parse(2026,*((args.directory/f).read_bytes() for f in FILES[2026]))
        if set(sample)!={k for k,t in data.items() if t.stable}:
            raise SystemExit("stale sample")
        print("All nuclides, by (stable, local minimum):",classification(data))
