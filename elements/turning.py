# SPDX-License-Identifier: Apache-2.0
"""Optional angular readout of a completed state, never used to choose a band.

Assumptions: maximize copy imbalance, align the excess across bands, maximize
azimuthal projection at that imbalance and couple L to S with a signed cost.
This is a Hund-like hypothesis. No magnetic moment or field is inferred.
"""
from __future__ import annotations

from fractions import Fraction as F
import re
from typing import NamedTuple

from model import indices

LETTERS = "SPDFGHIKLMNOQRTUVWXYZ"


class Term(NamedTuple):
    multiplicity: int
    l: int
    odd: bool
    two_j: int

    def label(self):
        return (f"{self.multiplicity}{LETTERS[self.l]}" + ("°" if self.odd else "")
                + f" {F(self.two_j, 2)}")


def excess(band, k):
    g = 2*indices(band)[1]+1
    if not 0 <= k <= 2*g:
        raise ValueError("invalid population")
    return min(k, 2*g-k)


def predict(state):
    unpaired = orbital = parity = bias = 0
    for band, k in state.items():
        ell = indices(band)[1]
        g = 2*ell+1
        u = excess(band, k)
        l = u*(g-u)//2
        unpaired += u
        orbital += l
        parity += k*ell
        bias += (g-k)*l
    # Minimize bias * J(J+1); bias=0 & L*S>0 would leave J unselected.
    if not bias and unpaired*orbital:
        raise ValueError("no unique angular coupling")
    twice = 2*orbital+unpaired if bias < 0 else abs(2*orbital-unpaired)
    return Term(unpaired+1, orbital, bool(parity % 2), twice)


def parse(value):
    """Use the LS symbol only if explicit. A J-only label stays J-only."""
    m = re.fullmatch(r"(?:(\d+)([A-Z])(\*?)|\([^()]+\)\*?|\*?)(0|<\d+(?:/2)?>)", value)
    if not m:
        if value not in ("", "*"):
            raise ValueError("unhandled NIST term "+value)
        return None, None
    j = F(m[4].strip("<>"))*2
    if j.denominator != 1:
        raise ValueError(value)
    if m[1] is None:
        return None, int(j)
    return Term(int(m[1]), LETTERS.index(m[2]), bool(m[3]), int(j)), int(j)


def check_terms(atoms, occupancy, mode):
    report = {}
    for q in range(9):
        scored = {"multiplicity": [], "orbital": [], "parity": [], "joint": [], "j": []}
        excluded = {"ls": [], "j": []}
        for (z, charge), a in sorted(atoms.items()):
            if q != charge:
                continue
            term, j = parse(a.level)
            state = a.state if mode == "given" else occupancy(z, q, mode)
            pred = predict(state)
            if not term:
                excluded["ls"].append(z)
            else:
                for name, x, y in zip(("multiplicity", "orbital", "parity", "joint"),
                                      (*pred[:3], pred), (*term[:3], term)):
                    if x != y:
                        scored[name].append(z)
            if j is None:
                excluded["j"].append(z)
            elif j != pred.two_j:
                scored["j"].append(z)
        report[str(q)] = {"excluded": excluded, "failed_z": scored}
    return report
