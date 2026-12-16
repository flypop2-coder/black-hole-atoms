# SPDX-License-Identifier: Apache-2.0
"""Fixed-separation example. The same packets control storage and recoil.
Rates use one mean record lifetime as unit. A single persistent record at
each endpoint keeps the finite process irreducible. No real units assumed.
"""
from __future__ import annotations

import argparse
import csv
import io
import math
from pathlib import Path
from typing import NamedTuple

from lattice import ORIGIN, green, probability
from recoil import fates


class State(NamedTuple):
    mass: int
    attempts: float
    returned: float
    contacts: float
    outside: float
    births: float
    outward_kick: float
    retained_kick: float


class Summary(NamedTuple):
    distance: int
    mean_mass: float
    mean_contacts: float
    mean_outside: float
    mean_updates: float
    sign_threshold: float
    response: float
    response_ratio_of_means: float
    log10_reach_half: float
    log10_half_to_zero: float


def states(r, slots=100, persistent=1, activity=100., scale=.5, s=1.):
    """Two equal objects. 'scale' is k*S and activity is l*tau."""
    if not all(type(x) is int and x > 0 for x in (r, slots, persistent)):
        raise ValueError("positive distance, capacity and baseline required")
    if not (0 < activity < math.inf and 0 < scale < math.inf and 0 < s <= 1):
        raise ValueError("activities and survival must be positive")
    g = green(ORIGIN, s)
    if scale*(1+persistent/slots) > 1/g:
        raise ValueError("effective capture exceeds one-visit capacity")
    rows = []
    for m in range(slots+1):
        mass = persistent+m
        kappa = scale*mass/slots
        b = kappa/(1-(g-1)*kappa)
        one = fates((r, 0, 0), min(1., b), min(1., b), s)
        attempts = 2*activity*mass
        contacts = attempts*one.caught
        # A and B launch equally. Each contact may find an occupied slot.
        rows.append(State(mass, attempts, attempts*one.returned, contacts,
                          attempts*one.open, contacts*(1-m/slots),
                          -attempts*one.d_open[0]/2, attempts*one.d_catch[0]))
    return rows


def weights(rows):
    """Stationary probabilities and log weights with w[0]=1."""
    logs = [0.]
    for m, row in enumerate(rows[:-1]):
        logs.append(logs[-1]+math.log(row.births/(m+1)))
    peak = max(logs)
    weights = [math.exp(v-peak) for v in logs]
    norm = math.fsum(weights)
    return [v/norm for v in weights], logs


def logsum(logs):
    peak = max(logs)
    return peak+math.log(math.fsum(math.exp(v-peak) for v in logs))


def first_passage(rows, logs, target):
    """Log times to reach a threshold and hit zero, from edge flow sums."""
    if not 1 <= target < len(rows):
        raise ValueError("positive target no greater than capacity required")
    up, down = [], []
    for i in range(target):
        flow = logs[i]+math.log(rows[i].births)
        up.append(logsum(logs[:i+1])-flow)
        down.append(logsum(logs[i+1:])-flow)
    return logsum(up)/math.log(10), logsum(down)/math.log(10)


def solve(r, kept=.45, **settings):
    """Return both E[J/M] and E[J]/E[M] to expose the averaging error."""
    probability(kept)
    rows = states(r, **settings)
    p, logs = weights(rows)

    def avg(fn):
        return math.fsum(q*fn(row) for q, row in zip(p, rows))

    def impulse(row):
        return row.outward_kick-kept*row.retained_kick

    mass = avg(lambda row: row.mass)
    zero = avg(lambda row: row.outward_kick/row.mass)
    rate = avg(lambda row: row.retained_kick/row.mass)
    up, down = first_passage(rows, logs, len(rows)//2)
    return Summary(r, mass, avg(lambda row: row.contacts), avg(lambda row: row.outside),
                   avg(lambda row: row.births), zero/rate, avg(lambda row: impulse(row)/row.mass),
                   avg(impulse)/mass, up, down)


def table():
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(Summary._fields)
    for r in range(1, 33):
        out.writerow(format(v, ".12g") for v in solve(r))
    return stream.getvalue()


def survival_table():
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("survival", "distance", "mean_mass", "response"))
    for s in (1., .9999, .999, .99, .95):
        for r in range(1, 13):
            result = solve(r, s=s)
            values = s, r, result.mean_mass, result.response
            out.writerow(format(v, ".12g") for v in values)
    return stream.getvalue()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="regenerate joint.csv")
    args = ap.parse_args()
    if args.write:
        Path(__file__).with_suffix(".csv").write_text(table(), encoding="utf-8")
        Path(__file__).with_name("survival.csv").write_text(survival_table(), encoding="utf-8")
    else:
        print(table(), end="")
        print(survival_table(), end="")
