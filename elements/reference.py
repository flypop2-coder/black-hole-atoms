# SPDX-License-Identifier: Apache-2.0
"""Parse NIST Ground Shells and ionization flags. Never evaluate CSV formulas.

Reading local files or fetching public data is opt-in. Only derived summaries
are distributed with the repository. See sources.md for attribution.
"""
from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal
import hashlib
import io
import os
from pathlib import Path
import re
import ssl
import sys
from urllib.request import Request, urlopen

from model import capacity

ROOT = Path(__file__).resolve().parent
ENDPOINT = "https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra="
FIELDS = ("&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on"
          "&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on"
          "&e_out=0&unc_out=on&biblio=on")
FILES = {
    "all": ("H-Og+I", range(1)),
    "singly": ("He-Og+II", range(1, 2)),
    "doubly": ("Li-Og+III", range(2, 3)),
    "high": ("H-Og+IV-IX", range(3, 9)),
    "later": ("H-Og+X-XVII", range(9, 17)),
}


def names():
    with (ROOT/"names.csv").open(encoding="utf8", newline="") as f:
        records = list(csv.DictReader(f))
    if ([int(r["z"]) for r in records] != list(range(1, 119))
            or any(len({r[c] for r in records}) != 118 for c in ("symbol", "chinese", "english"))):
        raise ValueError("element index incomplete")
    return {int(row["z"]): row for row in records}


@dataclass
class Atom:
    state: Counter
    energy: Decimal | None
    source: str
    uncertainty: Decimal | None
    level: str


def number(x):
    if not x:
        return None
    v = Decimal(x)
    if not v.is_finite() or v < 0:
        raise ValueError(x)
    return v


def clean(t):
    x = t.strip()
    if x.startswith('="') and x.endswith('"'):
        return x[2:-1].strip()
    return x


def expand(value, cores):
    expanded = re.sub(r"\[([A-Za-z]+)\]", lambda m: cores[m[1]], value)
    counts = Counter()
    for item in expanded.split("."):
        m = re.fullmatch(r"(\d+[spdfgh])(\d*)", item)
        if not m:
            raise ValueError("unrecognized shell record "+value)
        label = m[1]
        if label in counts:
            raise ValueError(f"repeated shell {label}")
        counts[label] = int(m[2] or "1")
        if not 0 < counts[label] <= capacity(label):
            raise ValueError(f"out of range: {label}")
    return counts


def records(data, charges, elements):
    s = data.decode("utf-8-sig")
    cores = dict(re.findall(r"\[([A-Za-z]+)\]\s*=\s*([0-9.spdf]+)", s))
    rows = csv.reader(io.StringIO(s))
    header = next(rows)
    if ("Ground Shells" not in header[4] or header[6] != "Ground Level"
            or "Ionization Energy" not in header[9]
            or "(eV)" not in header[9] or header[2] != "Ion Charge"):
        raise ValueError("expected NIST Ground Shells CSV, energies in eV")
    out = {}
    for line in rows:
        fields = list(map(clean, line))
        if not fields or not fields[0].isdigit():
            continue
        z, q = int(fields[0]), int(fields[2])
        if not (q in charges and q < z <= 108):
            continue
        if (z, q) in out or fields[1].split()[0] != elements[z]["symbol"]:
            raise ValueError(f"duplicate or wrong element {z}, {q}")
        if not fields[4]:
            continue
        state = expand(fields[4], cores)
        if sum(state.values()) != z-q:
            raise ValueError(f"incorrect count {z}, {q}")
        prefix, suffix = fields[8], fields[10]
        source = {("", ""): "plain", ("[", "]"): "estimate",
                  ("(", ")"): "theory"}[prefix, suffix]
        out[z, q] = Atom(state, number(fields[9]), source, number(fields[11]), fields[6])
    return out


def download(url):
    """Use the macOS trust bundle when an alternate Python has no default file."""
    ctx = ssl.create_default_context()
    if (sys.platform == "darwin" and ssl.get_default_verify_paths().cafile is None
            and not (os.getenv("SSL_CERT_FILE") or os.getenv("SSL_CERT_DIR"))
            and Path("/etc/ssl/cert.pem").is_file()):
        ctx.load_verify_locations(cafile="/etc/ssl/cert.pem")
    request = Request(url, headers={"User-Agent":
                      "black-hole-atoms/1.0 (public research comparison)"})
    with urlopen(request, context=ctx, timeout=120) as response:
        return response.read()


def read(directory=None, *, fetch=False):
    if (directory is None) == (not fetch):
        raise ValueError("specify one of a local data directory or a live query")
    elements = names()
    atoms, digests = {}, {}
    for key, (spectra, charges) in FILES.items():
        if fetch:
            data = download(ENDPOINT+spectra+FIELDS)
        else:
            data = (Path(directory)/(key+".csv")).read_bytes()
        digests[key] = hashlib.sha256(data).hexdigest()
        atoms.update(records(data, charges, elements))
    return atoms, digests
