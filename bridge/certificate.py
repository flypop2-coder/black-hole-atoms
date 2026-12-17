# SPDX-License-Identifier: Apache-2.0
"""Exact implications of the chosen neutral feature family.

The saved certificates are checked with integers. Only the optional search
uses SciPy. A coefficient vector is admissible if the angular term, d-pair
coefficient at each supported layer, and (when present) p price are positive.
All remaining coefficients can take either sign.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from math import gcd, lcm

from response import HERE, active, dot, WEIGHTS

PROOF = HERE/"cone.json"


def primitive(v):
    g = gcd(*v)
    if not g:
        raise ArithmeticError("zero feature difference")
    return tuple(x//g for x in v)


def prior(kind):
    yield (1,0,0,0,0,0,0)
    if kind=="s":
        yield (0,0,0,0,0,0,1)
        for t in range(-2,2):
            yield (0,0,0,0,1,t*t,0)
    elif kind=="f":
        for t in (0,1):
            yield (0,0,0,0,0,1,t)
    else:
        raise ValueError(kind)


def alternatives(z):
    block = active(z)
    if block:
        items = block.ranked()
        w = items[0][1].feature
        for score,c in items[1:]:
            yield primitive(tuple(a-b for a,b in zip(c.feature,w,strict=True)))


def constraints(kind):
    rows = defaultdict(set)
    for r in prior(kind):
        rows[r].add(0)
    for z in range(1,109):
        if active(z) and active(z).kind==kind:
            for r in alternatives(z):
                rows[r].add(z)
    return dict(sorted(rows.items()))


def exact_weights(values):
    for denominator in (1000,1000000,1000000000):
        v = [F(float(x)).limit_denominator(denominator) for x in values]
        scale = lcm(*(x.denominator for x in v))
        yield [int(x*scale) for x in v]


def equal(row,src,indices,weights,scale):
    return all(row[j]*scale==sum(src[i][j]*w for i,w in zip(indices,weights,strict=True))
               for j in range(7))


def recover(row,src,idx):
    """Resolve the support chosen by the LP solver over the rationals."""
    m = [[F(src[i][j]) for i in idx]+[F(row[j])] for j in range(7)]
    for i in range(len(idx)):
        p = next(k for k in range(i,7) if m[k][i])
        m[i],m[p] = m[p],m[i]
        m[i] = [x/m[i][i] for x in m[i]]
        for k in range(7):
            if i!=k and m[k][i]:
                m[k] = [x-m[k][i]*y for x,y in zip(m[k],m[i])]
    vals = [m[i][-1] for i in range(len(idx))]
    scale = lcm(*(v.denominator for v in vals))
    return [int(x*scale) for x in vals],scale


def decomposition(row,src):
    """Find a sparse nonnegative combination. Never accept a rounded equation."""
    import numpy as np
    from scipy.optimize import linprog
    if not src:
        return None
    res = linprog(np.ones(len(src)),A_eq=np.array(src).T,b_eq=row,
                  bounds=(0,None),method="highs")
    if res.status==2:
        return None
    if not res.success:
        raise ArithmeticError(res.message)
    idx = [i for i,x in enumerate(res.x) if x>1.e-9]
    weights,scale = recover(row,src,idx)
    if min(weights)>0 and equal(row,src,idx,weights,scale):
        return [scale,*[v for pair in zip(idx,weights) for v in pair]]
    raise ArithmeticError("ambiguous LP witness")


def separate(rows,negative):
    """Return an integral vector satisfying all rows, reversing negative."""
    import numpy as np
    from scipy.optimize import linprog
    conditions = list(rows)+[tuple(-v for v in negative)]
    res = linprog(np.zeros(7),A_ub=-np.array(conditions),b_ub=-np.ones(len(conditions)),
                  bounds=(None,None),method="highs")
    if not res.success:
        raise ArithmeticError("no separator for "+str(negative))
    for w in exact_weights(res.x):
        if min(dot(c,w) for c in conditions)>0:
            return list(primitive(w))
    raise ArithmeticError("separator precision")


def generate(kind):
    rows = list(constraints(kind))
    keep = []
    for i,r in enumerate(rows):
        if not decomposition(r,[rows[k] for k in keep]):
            keep.append(i)
    extremes = [i for i in keep if not decomposition(rows[i],
                                 [rows[k] for k in keep if k!=i])]
    basis = [rows[i] for i in extremes]
    witnesses = [separate(rows[:i]+rows[i+1:],rows[i]) for i in extremes]
    combinations = [decomposition(r,basis) if i not in extremes else []
                    for i,r in enumerate(rows)]
    external = {}
    for z in range(109,119):
        if not active(z) or active(z).kind!=kind:
            continue
        proofs = []
        for r in alternatives(z):
            combination = decomposition(r,basis)
            if not combination:
                proofs = {"counterexample":separate(basis,r)}
                break
            proofs.append(combination)
        external[str(z)] = proofs
    return dict(extremes=extremes,separators=witnesses,positive=combinations,
                extensions=external)


def require(truth,text="invalid certificate"):
    if not truth:
        raise ValueError(text)


def check_equal(row,basis,cert):
    require(all(type(i) is int and i>=0 for i in cert) and
            len(cert)%2==1 and cert[0]>0 and all(w>0 for w in cert[2::2]))
    require(equal(row,basis,cert[1::2],cert[2::2],cert[0]),"combination mismatch")


def separates(w,rows):
    require(len(w)==7 and all(type(v) is int for v in w))
    require(all(dot(w,r)>0 for r in rows),"nonpositive comparison")


def verify(kind,item):
    owners = constraints(kind)
    rows = list(owners)
    separates(WEIGHTS[kind],rows)
    indices = item["extremes"]
    require(sorted(set(indices))==indices and all(0<=i<len(rows) for i in indices))
    basis = [rows[i] for i in indices]
    for row,proof in zip(rows,item["positive"],strict=True):
        if row not in basis:
            check_equal(row,basis,proof)
        else:
            require(proof==[])
    free = set()
    for i,w in zip(indices,item["separators"],strict=True):
        separates(w,rows[:i]+rows[i+1:])
        require(dot(w,rows[i])<0)
        own = owners[rows[i]]
        if len(own)==1 and 0 not in own:
            free.update(own)
    forced = set()
    for z in range(109,119):
        if not active(z) or active(z).kind!=kind:
            continue
        ext = item["extensions"][str(z)]
        if isinstance(ext,dict):
            w = ext["counterexample"]
            separates(w,basis)
            require(any(dot(r,w)<0 for r in alternatives(z)))
        else:
            for r,proof in zip(alternatives(z),ext,strict=True):
                check_equal(r,basis,proof)
            forced.add(z)
    return {"rows":len(rows),"extreme":len(basis),"not_forced":sorted(free),
            "forced_extension":sorted(forced)}


def read():
    return json.loads(PROOF.read_text(encoding="utf8"))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rebuild",action="store_true",help="requires NumPy and SciPy")
    args = cli.parse_args()
    if args.rebuild:
        obj = {k:generate(k) for k in WEIGHTS}
    else:
        obj = read()
    for kind in WEIGHTS:
        print(kind,verify(kind,obj[kind]))
    if args.rebuild:
        PROOF.write_text(json.dumps(obj,separators=(",",":"))+"\n",encoding="utf8")
