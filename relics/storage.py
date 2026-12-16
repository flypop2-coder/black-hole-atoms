# SPDX-License-Identifier: Apache-2.0
"""Bounded, reusable contact records. Time is measured in mean lifetimes."""
from __future__ import annotations

import argparse
import csv
import io
import math
from pathlib import Path


def check(slots, base, gain):
    if (type(slots) is not int or slots < 1 or min(base, gain) < 0
            or not (math.isfinite(base) and math.isfinite(gain))):
        raise ValueError("positive integer capacity and finite nonnegative parameters required")


def rates(slots, occupied, base, gain):
    """Birth and loss rates, excluding contacts that revisit an occupied slot."""
    check(slots, base, gain)
    if type(occupied) is not int or not 0 <= occupied <= slots:
        raise ValueError("invalid occupied count")
    return gain*(base+occupied/slots)**2*(slots-occupied), occupied


def stationary(slots, base, gain):
    """Exact finite-chain stationary weights computed in log space."""
    check(slots, base, gain)
    if base == 0 or gain == 0:
        return [1.]+[0.]*slots
    logs = [0.]
    for k in range(slots):
        inc = (math.log(gain)+2*math.log(base+k/slots)
               + math.log(slots-k)-math.log(k+1))
        logs.append(logs[-1]+inc)
    top = max(logs)
    terms = [math.exp(v-top) for v in logs]
    norm = math.fsum(terms)
    return [v/norm for v in terms]


def logadd(a, b):
    high, low = max(a, b), min(a, b)
    if high == -math.inf:
        return high
    return high+math.log1p(math.exp(low-high))


def log_lifetime(slots, occupied, gain, base=0.):
    """Log of the expected time to first hit zero, not log of a typical
    path's duration. A positive baseline permits recovery after that hit.
    """
    check(slots, base, gain)
    if type(occupied) is not int or not 0 <= occupied <= slots:
        raise ValueError("invalid occupied count")
    total = diff = -math.inf
    for k in range(slots, 0, -1):
        if k == slots or gain == 0:
            diff = -math.log(k)
        else:
            log_ratio = (math.log(gain)+2*math.log(base+k/slots)
                         + math.log(slots-k)-math.log(k))
            diff = logadd(-math.log(k), diff+log_ratio)
        if k <= occupied:
            total = logadd(total, diff)
    return total


def log_startup(slots, target, gain, base):
    """Log of expected first passage time from zero up to target."""
    check(slots, base, gain)
    if type(target) is not int or not 0 <= target <= slots:
        raise ValueError("invalid target count")
    if target == 0:
        return -math.inf
    if not base or not gain:
        return math.inf
    total = diff = -math.inf
    for k in range(target):
        log_birth = math.log(gain)+2*math.log(base+k/slots)+math.log(slots-k)
        diff = logadd(0., math.log(k)+diff if k else -math.inf)-log_birth
        total = logadd(total, diff)
    return total


def critical_gain():
    """Selection threshold for one persistent record in the large-S limit."""
    lo, hi = .5, 1.
    for _ in range(52):
        y = (lo+hi)/2
        if -math.log1p(-y) > 2*y:
            hi = y
        else:
            lo = y
    return 1/(y*(1-y))


def one_seed():
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("slots", "gain", "target", "mean_fill", "log10_startup",
                  "log10_first_empty", "ln_startup_per_slot", "ln_first_empty_per_slot"))
    for gain in (5., 9.):
        high = (1+math.sqrt(1-4/gain))/2
        for n in (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000):
            k = round(n*high)
            p = stationary(n, 1/n, gain)
            y = math.fsum(i*prob for i, prob in enumerate(p))/n
            up = log_startup(n, k, gain, 1/n)
            down = log_lifetime(n, k, gain, 1/n)
            row = n, gain, k, y, up/math.log(10), down/math.log(10), up/n, down/n
            out.writerow([format(x, ".12g") for x in row])
    return stream.getvalue()


def exponent(gain):
    """Limit of log(expected lifetime)/capacity for initial high occupancy."""
    check(1, 0, gain)
    if gain <= 4:
        return 0.
    d = math.sqrt(1-4/gain)
    # log((1+d)/(1-d)) = log(gain)+2*log((1+d)/2).
    if d < .01:
        return 2*math.fsum(d**n/n for n in range(3, 21, 2))
    return math.log(gain)+2*math.log((1+d)/2)-2*d


def summary(slots):
    """Two separate experiments: a=0.1 in equilibrium and a=0 until empty."""
    probs = stationary(slots, .1, 9.)
    mean = math.fsum(k*p for k, p in enumerate(probs))/slots
    sigma = math.sqrt(math.fsum(p*(k/slots-mean)**2 for k, p in enumerate(probs)))
    start = round(slots*(1+math.sqrt(5/9))/2)
    log_time = log_lifetime(slots, start, 9.)
    return (slots, mean, sigma, mean/(.1+mean), start,
            log_time/math.log(10), log_time/slots)


def table():
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("slots", "mean_fill_a01", "sd_fill_a01", "share_of_means_a01",
                  "start_a0", "log10_mean_time_a0", "ln_mean_time_per_slot_a0"))
    for n in (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000):
        out.writerow([format(x, ".12g") for x in summary(n)])
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate storage.csv")
    args = parser.parse_args()
    if args.write:
        Path(__file__).with_suffix(".csv").write_text(table(), encoding="utf-8")
        Path(__file__).with_name("one-seed.csv").write_text(one_seed(), encoding="utf-8")
    else:
        print(table(), end="")
        print(one_seed(), end="")
        print("asymptotic log time per slot at gain 9", exponent(9))
        print("one seed, critical gain", critical_gain())
