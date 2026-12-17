# SPDX-License-Identifier: Apache-2.0
"""Exploratory first-ionization readout, distinct from the slot mechanism.

Only aggregate scores and fitted coefficients are written to the project.
All regression equations are solved exactly over rational numbers.
"""
from __future__ import annotations

from functools import lru_cache
from math import sqrt
from fractions import Fraction as F
from statistics import mean

from model import closures, occupancy

ENDS = tuple(z for z, _ in closures())


def period(z):
    return next(i for i, end in enumerate(ENDS, 1) if z <= end)


@lru_cache(None)
def features(z, mode="relaxed"):
    t = period(z)
    state = occupancy(z, mode=mode)
    s, p = state[f"{t}s"], state[f"{t}p"]
    d, f = state[f"{t-1}d"], state[f"{t-2}f"]
    return (F(1), F(1, t), F(1, t*t), F(s, t), F(p, t),
            F(int(p > 0), t), F(int(p > 3), t), F(d, 10), F(f, 14))


def solve(augmented):
    rows = [list(map(F, row)) for row in augmented]
    n = len(rows)
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            raise ArithmeticError("singular normal equations")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        a = rows[i][i]
        rows[i] = [v/a for v in rows[i]]
        for j in range(n):
            if i != j:
                b = rows[j][i]
                rows[j] = [v-b*u for v, u in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def fit(energies, n_features=9, mode="relaxed"):
    data = [features(z, mode)[:n_features]+(F(y),) for z, y in energies.items()]
    return solve([[sum(row[i]*row[j] for row in data)
                   for j in range(n_features+1)] for i in range(n_features)])


def errors(energies, n_features, mode):
    folds, coefficients = [], {}
    for p in range(1, 8):
        train = {z: y for z, y in energies.items() if period(z) != p}
        weights = fit(train, n_features, mode)
        coefficients[str(p)] = [round(float(w), 12) for w in weights]
        fold = []
        for z, value in energies.items():
            if period(z) == p:
                pred = sum(x*w for x, w in zip(features(z, mode), weights))
                fold.append((z, float(abs(pred-F(value)))))
        folds.append(fold)
    err = [item for fold in folds for item in fold]
    summary = dict(count=len(err), mae=round(mean(e for _, e in err), 6),
                   rmse=round(sqrt(mean(e*e for _, e in err)), 6),
                   largest=max(err, key=lambda item: item[1])[0],
                   period_counts=list(map(len, folds)),
                   period_mae=[round(mean(e for _, e in fold), 6) for fold in folds])
    return summary, coefficients


def calibrate(atoms):
    # The energy prefix concerns the energy only, never the shell assignment.
    ys = {z: a.energy for (z, q), a in atoms.items()
          if q == 0 and a.source == "plain" and a.energy is not None}
    stats = {}
    for size, mode in [(3, "fixed"), (7, "relaxed"), (8, "relaxed"),
                       (9, "fixed"), (9, "relaxed")]:
        stats[f"{mode}_{size}"], coeffs = errors(ys, size, mode)
    return {"metrics": stats, "weights": coeffs}


def estimate(z, report):
    """Use only coefficients from a fit excluding this element's full period."""
    w = report["readout"]["weights"][str(period(z))]
    return sum(float(x)*a for x, a in zip(features(z), w))
