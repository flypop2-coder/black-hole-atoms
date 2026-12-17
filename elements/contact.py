# SPDX-License-Identifier: Apache-2.0
"""Conditional two-site vs long-chain comparison. See properties.md.
No page or state generates network requests. A PubChem CSV replay is opt-in.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from functools import lru_cache
from hashlib import sha256
import io
from math import exp, inf, pi, sin
from pathlib import Path

from model import capacity, indices, key, occupancy
from reference import ROOT, download, names
from turning import excess

CSV = ROOT/"contacts.csv"
SOURCE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV"
DIGEST = "c1354b71e83eeb7909dc6989c102284fc3a60b27f4d9405f1e5b3f9afd5bf1be"
# Derived list, PubChem StandardState=Gas in 1..86. Not an input to the model.
GAS = frozenset((1, 2, 7, 8, 9, 10, 17, 18, 36, 54, 86))
LIQUID = frozenset((35, 80))
BETA = 2*pi
TYPES = ("single", "pair", "chain")
ZH = dict(zip(TYPES, ("分离", "成对", "长链")))


def replay(payload):
    if sha256(payload).hexdigest() != DIGEST:
        print("Input bytes changed. Comparing the fields used in this calculation.")
    rows = list(csv.DictReader(io.StringIO(payload.decode("utf-8-sig"))))
    ids = names()
    if [r["Symbol"] for r in rows] != [e["symbol"] for e in ids.values()]:
        raise ValueError("expected all 118 element symbols in sequence")
    gas, liquid = set(), set()
    for z, row in enumerate(rows[:86], 1):
        if int(row["AtomicNumber"]) != z or row["StandardState"] not in ("Solid", "Liquid", "Gas"):
            raise ValueError(f"unexpected PubChem field at {z}")
        if row["StandardState"] == "Gas":
            gas.add(z)
        if row["StandardState"] == "Liquid":
            liquid.add(z)
    if liquid != LIQUID:
        raise ValueError(f"PubChem liquid set changed at {sorted(liquid ^ LIQUID)}")
    if gas != GAS:
        raise ValueError(f"PubChem gas set changed at {sorted(gas ^ GAS)}")
    print("PubChem standard-state comparison for Z <= 86 reproduced.")


@lru_cache(None)
def open_bands(z):
    m = occupancy(z)
    return tuple((indices(b)[1], capacity(b)//2, excess(b, m[b]))
                 for b in sorted(m, key=key) if 0 < m[b] < capacity(b))


def gains(z, beta=BETA):
    if not 1 <= z <= 118 or beta < 0:
        raise ValueError("expected 1 <= Z <= 118 and beta >= 0")
    pair = chain = 0
    for l, g, u in open_bands(z):
        pair += u
        chain += exp(-beta*l/z)*(4*g/pi)*sin(pi*u/(2*g))
    return pair, chain


def energies(z, beta=BETA, rho=1, shared=True):
    pair, chain = gains(z, beta)
    link = rho/z if shared else rho
    return (0., -pair+link/2, -chain+link)


def winner(costs):
    return TYPES[costs.index(min(costs))]


def threshold(z):
    """Chain to pair transition for rho=1 and shared link cost.
    Return -infinity if no chain even at beta=0, infinity if always chain.
    """
    def margin(beta):
        pair, chain = gains(z, beta)
        return chain-pair-1/(2*z)

    if margin(0) <= 0:
        return -inf
    if not any(l > 0 for l, g, u in open_bands(z)):
        return inf
    lo, hi = 0., 1.
    while margin(hi) > 0:
        hi *= 2
        if hi > 1.e6:
            raise ArithmeticError(z)
    for _ in range(65):
        mid = (lo+hi)/2
        if margin(mid) > 0:
            lo = mid
        else:
            hi = mid
    return hi


def confusion(proposed):
    pos = set(proposed)
    return {"tp": len(pos & GAS), "fp": len(pos-GAS), "fn": len(GAS-pos),
            "tn": 86-len(pos | GAS), "correct": 86-len(pos ^ GAS)}


def scan():
    """Increasing beta can only turn the gas proxy on, never off.
    Between changes at actual gases the total number correct cannot increase.
    """
    limits = {z: threshold(z) for z in range(1, 87)}
    starts = {0.} | {limits[z] for z in GAS if 0 < limits[z] < inf}
    return [(b, confusion(z for z, value in limits.items() if value <= b))
            for b in sorted(starts)]


def rows():
    for z, name in names().items():
        d, r = gains(z)
        costs = energies(z)
        critical = threshold(z)
        yield {"z": z, "symbol": name["symbol"], "pair_gain": d, "chain_gain": f"{r:.8f}",
               "pair_cost": f"{costs[1]:.8f}", "chain_cost": f"{costs[2]:.8f}",
               "minimum": winner(costs), "common_link_no_loss": winner(energies(z, 0, 1, False)),
               "shared_link_no_loss": winner(energies(z, 0, 1)),
               "common_link_loss": winner(energies(z, BETA, 1, False)),
               "critical_beta": ("never_chain" if critical == -inf else
                                 "always_chain" if critical == inf else f"{critical:.8f}")}


def table(items):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(items[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(items)
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--file", help="path to the PubChem periodic table CSV")
    source.add_argument("--fetch", action="store_true", help="query PubChem via HTTPS")
    parser.add_argument("--check", action="store_true", help="check the saved theoretical table")
    parser.add_argument("--write", action="store_true", help="write the theoretical table")
    args = parser.parse_args()
    if args.check and args.write:
        parser.error("choose --check or --write")
    if args.file:
        replay(Path(args.file).read_bytes())
    elif args.fetch:
        replay(download(SOURCE))
    data = list(rows())
    if args.write:
        CSV.write_text(table(data), encoding="utf8")
    if args.check and CSV.read_text(encoding="utf8") != table(data):
        raise SystemExit("Generated file out of date: elements/contacts.csv")
    for col in ("common_link_no_loss", "shared_link_no_loss", "common_link_loss", "minimum"):
        print(col, dict(Counter(r[col] for r in data)),
              confusion(r["z"] for r in data[:86] if r[col] != "chain"))
    print("rho=1, gas if the minimum is single or pair, including transition ties")
    for beta, values in scan():
        print(f"{beta:.8f}", values)


if __name__ == "__main__":
    main()
