# SPDX-License-Identifier: Apache-2.0
"""Reproduce the numerical tables. No simulation result is an input."""
from __future__ import annotations

import argparse
import csv
import io
from math import inf, isclose, sqrt
from pathlib import Path
from typing import NamedTuple

import experiment
import noise
import simplex
import trajectory
import walk

HERE = Path(__file__).resolve().parent


class Entry(NamedTuple):
    neighbors: int
    ratio: float
    loss: float
    radius: float
    sigma: float
    kind: str
    multiplicity: int
    real: float
    imaginary: float
    min_drag_exclusive: float


def spectra():
    for n in (2, 3, 4):
        for mu in (.5, 1., 5/3, 2.):
            for loss in ((0., .4, .5, .8, 1.) if mu == .5 else (0.,)):
                r = simplex.radius(n, mu, loss)
                for entry in simplex.modes(n, mu, loss):
                    if entry.kind == "rotation":
                        continue
                    a, b = entry.value.real, entry.value.imag
                    critical = abs(b)/sqrt(-a) if a < 0 else inf
                    yield Entry(n, mu, loss, r, loss/r, entry.kind, entry.count,
                                a, b, critical)


def lattice():
    for n in (2, 3, 4):
        for mu, loss in ((.5, 0.), (1., 0.), (5/3, 0.), (.5, .5), (.5, .8)):
            for side in (4, 12, 36, 108):
                yield walk.compare(n, mu, side, loss=loss, order=96)


def tables():
    yield "modes.csv", spectra()
    yield "lattice.csv", lattice()
    yield "noise.csv", (noise.measure(4, .5, d, order=96) for d in (4, 12, 36, 108))
    cases = [("flat", .5), ("raised", .5), ("offset", .5), ("offset", 1.), ("offset", 2.)]
    yield "paths.csv", (s for start, mu in cases for s in trajectory.simulate(start, mu))
    yield "joint.csv", (s for z in (.30, .01) for s in experiment.evolve(z))


def encode(rows):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    for i, row in enumerate(rows):
        if not i:
            writer.writerow(row._fields)
        writer.writerow(format(v, ".12g") if isinstance(v, float) else v for v in row)
    return stream.getvalue()


def verify(path, data):
    actual = list(csv.reader(io.StringIO(data)))
    expected = list(csv.reader(io.StringIO(path.read_text(encoding="utf8"))))
    if len(actual) != len(expected):
        raise ValueError(f"{path.name}: row count")
    for line, (row, ref) in enumerate(zip(actual, expected), 1):
        if len(row) != len(ref):
            raise ValueError(f"{path.name}:{line}: column count")
        for col, (a, b) in enumerate(zip(row, ref)):
            if a == b:
                continue
            key = expected[0][col]
            if key in ("poles", "center") or line == 1:
                raise ValueError(f"{path.name}:{line} {key}: {a} != {b}")
            absolute = 5.e-11
            if key in ("inward", "hit_one", "first_step_bias"):
                absolute = 1.e-17
            if not isclose(float(a), float(b), rel_tol=3.e-8, abs_tol=absolute):
                raise ValueError(f"{path.name}:{line} {key}: {a} != {b}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    for name, rows in tables():
        path = HERE/name
        data = encode(rows)
        if args.check:
            verify(path, data)
        else:
            path.write_text(data, encoding="utf8")
        print(f"{name}  {len(data.splitlines())-1} rows", flush=True)


if __name__ == "__main__":
    main()
