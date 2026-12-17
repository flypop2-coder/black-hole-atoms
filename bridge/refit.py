# SPDX-License-Identifier: Apache-2.0
"""Recover integer coefficients directly from the 108 neutral ASD labels.

Only the feature family and allowed candidates are supplied to the search.
Sampled from known configurations, not a blind prediction. Requires SciPy.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from response import active, dot
from certificate import primitive, prior
import model
import reference


def from_labels(neutrals):
    if set(neutrals)!={(z,0) for z in range(1,109)}:
        raise ValueError("expected the complete 108-label comparison")
    rules = {k:set(prior(k)) for k in ("s","f")}
    for (z,q),row in neutrals.items():
        initial = model.initial(z)
        b = active(z)
        if not b:
            if row.state!=initial:
                raise ValueError("closed assignment is wrong at "+str(z))
            continue
        choices = list(b.candidates())
        matches = [c for c in choices if b.put(initial,c)==row.state]
        if len(matches)!=1:
            raise ValueError("no unique admissible candidate at "+str(z))
        target, = matches
        for alt in choices:
            if alt!=target:
                rules[b.kind].add(primitive(tuple(x-y for x,y in
                                  zip(alt.feature,target.feature,strict=True))))
    return {k:sorted(rows) for k,rows in rules.items()}


def fit(rows):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    # Minimize sum(t) subject to t_i>=|w_i| and all integer margins >=1.
    # The 200 bound exceeds the full one-norm of the displayed solutions.
    m = np.array(rows,dtype=float)
    eye = np.eye(7)
    lhs = np.block([[m,np.zeros_like(m)],[eye,eye],[-eye,eye]])
    sol = milp([0]*7+[1]*7,integrality=[1]*7+[0]*7,
               constraints=LinearConstraint(lhs,[1]*len(rows)+[0]*14,np.inf),
               bounds=Bounds([-200]*7+[0]*7,200),
               options={"mip_rel_gap":0.})
    if not sol.success:
        raise ArithmeticError(sol.message)
    w = tuple(round(float(v)) for v in sol.x[:7])
    if min(dot(r,w) for r in rows)<1:
        raise ArithmeticError("candidate failed exact test")
    return w


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    how = cli.add_mutually_exclusive_group(required=True)
    how.add_argument("--directory",type=Path)
    how.add_argument("--fetch",action="store_true")
    args = cli.parse_args()
    code,charges = reference.FILES["all"]
    raw = (reference.download(reference.ENDPOINT+code+reference.FIELDS) if args.fetch
           else (args.directory/"all.csv").read_bytes())
    records = reference.records(raw,charges,reference.names())
    fitted = {k:fit(rows) for k,rows in from_labels(records).items()}

    # The saved solution and certificate only enter the comparison after fitting.
    from response import WEIGHTS, occupancy
    for k,w in fitted.items():
        print(k, w,"sum of absolute values",sum(map(abs,w)),"same witness",w==WEIGHTS[k])
    if not all(occupancy(z,weights=fitted)==records[z,0].state for z in range(1,109)):
        raise SystemExit("incorrect fitted assignments")
    print("All 108 provided labels recovered under the chosen restrictions.")
