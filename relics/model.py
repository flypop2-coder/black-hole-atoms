# SPDX-License-Identifier: Apache-2.0
"""Numerical examples and public data for the relic relay hypothesis."""
from __future__ import annotations

import argparse
import csv
import io
import math
from pathlib import Path
from typing import NamedTuple

from lattice import (ORIGIN, contact, green, kernel, pole_pair, probability,
                     receptivity, site)


def nonnegative(*args):
    if any(not math.isfinite(x) or x < 0 for x in args):
        raise ValueError("expected finite nonnegative input")


class Body(NamedTuple):
    base: float      # persistent records excluding the other body
    launch: float    # attempts per tick
    capture: float   # absorption probability at a visit


class Pair(NamedTuple):
    complete: float
    unmatched: float
    added: float
    records_a: float
    records_b: float
    impulse_a: tuple[float, float, float]
    impulse_b: tuple[float, float, float]


def pair(target, a, b, duration=1., step=1., s=1., order=64):
    """Fixed activities. Steady averages, per endpoint, after propagation."""
    x = site(target)
    if x == ORIGIN:
        raise ValueError("distinct endpoints required")
    nonnegative(a.base, b.base, a.launch, b.launch, duration)
    if not math.isfinite(step):
        raise ValueError("invalid step")
    coeff = (a.launch*receptivity(b.capture, s, order)
             + b.launch*receptivity(a.capture, s, order))
    complete = coeff*green(x, s, order)
    added = duration*complete
    impulse = tuple(step*coeff*f for f in kernel(x, s, order))
    return Pair(complete, (a.launch+b.launch)-complete, added, a.base+added,
                b.base+added, impulse, tuple(-v for v in impulse))


def layer_trace(outer, core, exchange, kick, origin, steps):
    """Return per-layer velocities and their conserved weighted mean.
    A kick is a signed increment of the SUM of translation records.
    """
    nonnegative(outer, core, exchange)
    if min(outer, core) <= 0 or exchange > min(outer, core):
        raise ValueError("invalid record counts or exchange")
    if not math.isfinite(kick) or origin not in ("outer", "core"):
        raise ValueError("unknown entry point or invalid kick")
    if type(steps) is not int or steps < 0:
        raise ValueError("expected nonnegative integer step count")
    u, v = (kick/outer, 0.) if origin == "outer" else (0., kick/core)
    rows = []
    for j in range(steps+1):
        rows.append((j, u, v, (outer*u+core*v)/(outer+core)))
        transfer = exchange*(u-v)
        u, v = u-transfer/outer, v+transfer/core
    return rows


def renewal(velocity, records, new_count, incoming, discarded, outgoing, kick):
    """Balance for signed translation records when membership changes."""
    nonnegative(records, new_count, discarded)
    if discarded > records or records+new_count-discarded <= 0:
        raise ValueError("record balance requires a surviving body")
    return ((records*velocity+kick+new_count*incoming-discarded*outgoing)
            / (records+new_count-discarded))


def coupled_step(body, field, c, e, k, mix, drive=None):
    """One Cartesian component over equal-weight sites in a body-centred grid.
    Repeat for the other two components. Drive is a signed budget per site.
    """
    nonnegative(c, e, k, mix)
    if min(c, e) <= 0 or k > c or k+mix > e:
        raise ValueError("nonnegative mixture weights required")
    if not body or len(body) != len(field):
        raise ValueError("two equally sized, nonempty lists required")
    if drive is None:
        drive = [0.]*len(body)
    if len(drive) != len(body):
        raise ValueError("one impulse per site required")
    avg = math.fsum(field)/len(field)
    u, w = [], []
    for x, y, kick in zip(body, field, drive):
        transfer = k*(x-y)
        u.append(x+(kick-transfer)/c)
        w.append(y+(transfer+mix*(avg-y))/e)
    return u, w


def sustained_rotation(rates, k, mix):
    """Steady field, sustaining impulses and relative rates at fixed body motion."""
    nonnegative(k, mix)
    if not rates or k <= 0:
        raise ValueError("positive contact and at least one site required")
    avg = math.fsum(rates)/len(rates)
    relative = [mix/(k+mix)*(x-avg) for x in rates]
    return ([x-r for x, r in zip(rates, relative)],
            [k*r for r in relative], relative)


def next_mass(x, base, gain):
    """Optional symmetric mean-field feedback with saturated activity."""
    nonnegative(x, base, gain)
    return base+gain*(x/(1+x))**2


def folds(base):
    """Lower and upper gains at which the number of equilibria can change."""
    nonnegative(base)
    if base > .125:
        return ()
    if base == 0:
        return (4., math.inf)
    d = math.sqrt(1-8*base)
    high, low = (1+d)/2, 4*base/(1+d)
    return tuple((1+x)**3/(2*x) for x in (high, low))


def equilibria(base, gain):
    """List (mass, local slope) including repelling and tangential roots."""
    nonnegative(base, gain)
    if base == 0:
        xs = [0.]
        if gain == 4:
            xs.append(1.)
        elif gain > 4:
            high = (gain-2+math.sqrt(gain*(gain-4)))/2
            xs += [1/high, high]
    elif gain == 0:
        xs = [base]
    else:
        # The gain needed for a fixed point is monotone on each interval.
        lo, hi = base, base+gain
        cuts = [lo, hi]
        if base <= .125:
            d = math.sqrt(1-8*base)
            cuts.extend(x for x in (4*base/(1+d), (1+d)/2) if lo < x < hi)
        cuts = sorted(set(cuts))

        def diff(x):
            return x-next_mass(x, base, gain)

        def at_root(x):
            return abs(diff(x)) <= 16*math.ulp(x)

        xs = [x for x in cuts if at_root(x)]
        for a, b in zip(cuts, cuts[1:]):
            if at_root(a) or at_root(b) or diff(a)*diff(b) >= 0:
                continue
            for _ in range(110):
                mid = (a+b)/2
                if mid == a or mid == b or diff(mid) == 0:
                    a = b = mid
                    break
                if (diff(a) > 0) == (diff(mid) > 0):
                    a = mid
                else:
                    b = mid
            xs.append((a+b)/2)
        xs.sort()
    return tuple((x, 2*gain*x/(1+x)**3) for x in xs)


# Nominal mass fractions from MICROSCOPE and abridged standard atomic weights
# from CIAAW. The URLs, interpretation and limits are in observations.md.
ALLOYS = {
    "TiAlV": (("Ti", .90, 22, 47.867), ("Al", .06, 13, 26.982),
              ("V", .04, 23, 50.942)),
    "PtRh": (("Pt", .90, 78, 195.08), ("Rh", .10, 45, 102.91)),
}


def electron_comparison():
    ti, pt = (math.fsum(w*z/m for _, w, z, m in ALLOYS[name])
              for name in ("TiAlV", "PtRh"))
    return ti, pt, 2*(ti-pt)/(ti+pt)


def distance_rows():
    yield ("survival", "r", "capture", "unmatched", "impulse",
           "bias_if_captured", "scaled_ratio", "snr1_captures")
    for s in (1., .99, .9):
        for r in range(1, 65):
            h, (d, _, _) = contact((r, 0, 0), s)
            yield (s, r, h, 1-h, d, d/h, 3*r*d/h, (h/d)**2-h)


def polar_rows():
    yield ("r", "spacing", "axial", "side", "ratio", "axial_scaled", "side_scaled")
    for spacing in (2, 4):
        for r in (6, 8, 12, 16, 24, 32, 48, 64, 96, 128):
            a, b = pole_pair(r, spacing)
            factor = 2*math.pi*r**4/(3*spacing**2)
            yield (r, spacing, a, b, a/b, a*factor/2, -b*factor)


def feedback_rows():
    yield ("base", "gain", "mass", "slope", "linear_test")
    for base in (0, .05, .125, .2):
        for gain in (0., 2., 3.375, 3.8, 4., 5., 6., 6.2, 8.):
            for x, slope in equilibria(base, gain):
                kind = ("marginal" if abs(slope-1) < 1e-10
                        else "stable" if slope < 1 else "unstable")
                yield base, gain, x, slope, kind


TABLES = {"distance.csv": distance_rows, "poles.csv": polar_rows,
          "feedback.csv": feedback_rows}


def csv_text(rows):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    for row in rows:
        writer.writerow([x if isinstance(x, str) else format(x, ".12g") for x in row])
    return stream.getvalue()


def same_field(left, right):
    if left == right:
        return True
    try:
        return math.isclose(float(left), float(right), rel_tol=5e-8, abs_tol=2e-30)
    except ValueError:
        return False


def compare(actual, expected):
    a = list(csv.reader(io.StringIO(actual)))
    b = list(csv.reader(io.StringIO(expected)))
    if len(a) != len(b):
        raise ValueError("wrong number of rows")
    for line, (x, y) in enumerate(zip(a, b), 1):
        if len(x) != len(y) or not all(same_field(u, v) for u, v in zip(x, y)):
            raise ValueError(f"mismatch on line {line}: {x} ; reference {y}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    io_mode = ap.add_mutually_exclusive_group()
    io_mode.add_argument("--write", action="store_true", help="regenerate CSV files")
    io_mode.add_argument("--check", action="store_true", help="verify CSV files")
    ap.add_argument("--distance", type=int, default=10)
    ap.add_argument("--survival", type=float, default=1.)
    ap.add_argument("--base", type=float, default=.05)
    ap.add_argument("--gain", type=float, default=5.)
    args = ap.parse_args()
    if args.write or args.check:
        for name, get_rows in TABLES.items():
            path = Path(__file__).with_name(name)
            content = csv_text(get_rows())
            if args.write:
                path.write_text(content, encoding="utf-8")
            else:
                compare(path.read_text(encoding="utf-8"), content)
            print(name, len(content.splitlines())-1, "rows")
    else:
        if not 1 <= args.distance <= 128:
            ap.error("distance must be an integer in 1..128")
        h, (d, _, _) = contact((args.distance, 0, 0), args.survival)
        print(f"capture {h:.12g}   unmatched {1-h:.12g}   signed impulse {d:.12g}")
        if h:
            print(f"bias per capture {d/h:.12g}")
        print("equilibria (mass, slope)", equilibria(args.base, args.gain))
        print("TiAlV, PtRh, electron-only eta", electron_comparison())


if __name__ == "__main__":
    main()
