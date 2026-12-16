# SPDX-License-Identifier: Apache-2.0
"""A source recoils on launch. Returned directional credit cancels the kick.

The first strictly positive contact can be with the source itself. A packet
that never contacts either endpoint retains its initial credit in the field.
"""
from __future__ import annotations

import argparse
import csv
import io
import math
from pathlib import Path
from typing import NamedTuple

from lattice import ORIGIN, green, kernel, probability, receptivity, site


class Fates(NamedTuple):
    # Probabilities and unconditioned first-step moments, per launch.
    returned: float
    caught: float
    open: float
    d_return: tuple
    d_catch: tuple
    d_open: tuple


def scaled(a, vector):
    return tuple(a*v for v in vector)


def fates(x, source=1., target=1., s=1., order=64):
    """Renewal decomposition. Injection at the source is not a return.
    Uses effective receptivities, so transparent endpoints are also allowed.
    """
    if site(x) == ORIGIN:
        raise ValueError("a nonzero displacement is required")
    g, h, f = green(ORIGIN, s, order), green(x, s, order), kernel(x, s, order)
    a, b = receptivity(source, s, order), receptivity(target, s, order)
    den = 1-a*b*h*h
    # Multiply the two renewal equations by effective receptivities first.
    returned = a*(g-1-b*h*h)/den
    caught = b*h*(1-a*(g-1))/den
    unmatched = (1-a*(g-1))*(1-b*h)/den
    return Fates(returned, caught, unmatched, scaled(-a*b*h/den, f),
                 scaled(b/den, f), scaled(-b*(1-a*h)/den, f))


class Balance(NamedTuple):
    a: tuple
    b: tuple
    field: tuple
    pair_rate: float
    unmatched_rate: float


def recoil(x, kept, launch_a=1., launch_b=1., capture_a=1., capture_b=1., s=1.):
    """Signed mean changes at A, B, and in the field, in units of one mark."""
    probability(kept)
    if any(not math.isfinite(t) or t < 0 for t in (launch_a, launch_b)):
        raise ValueError("finite nonnegative launch rates required")
    one = fates(x, capture_a, capture_b, s)
    two = fates(scaled(-1, x), capture_b, capture_a, s)

    def delta(out, incoming, send, receive):
        return tuple(send*(u+(1-kept)*v)+receive*kept*w
                     for u, v, w in zip(out.d_return, out.d_catch, incoming.d_catch))

    return Balance(delta(one, two, launch_a, launch_b),
                   delta(two, one, launch_b, launch_a),
                   tuple(launch_a*u+launch_b*v for u, v in zip(one.d_open, two.d_open)),
                   launch_a*one.caught+launch_b*two.caught,
                   launch_a*one.open+launch_b*two.open)


def table():
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("r", "return", "capture", "open", "threshold", "outward_bias_x",
                  "J_keep_0", "J_keep_045", "J_keep_05", "J_keep_1"))
    for r in range(1, 65):
        x = (r, 0, 0)
        a = fates(x)
        ratio = a.open/(2*(a.caught+a.open))
        row = (r, a.returned, a.caught, a.open, ratio, a.d_open[0]/a.open,
               *(recoil(x, k).a[0] for k in (0, .45, .5, 1.)))
        out.writerow(format(t, ".12g") for t in row)
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate recoil.csv")
    args = parser.parse_args()
    if args.write:
        Path(__file__).with_suffix(".csv").write_text(table(), encoding="utf-8")
    else:
        print(table(), end="")
