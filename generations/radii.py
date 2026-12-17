# SPDX-License-Identifier: Apache-2.0
"""Geometric projection against element-scale radii. External data are opt-in."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from decimal import Decimal as D
from fractions import Fraction as F
from hashlib import sha256
import io
from pathlib import Path
import sys

from core import ONE, U, size_projection, precise

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
FILE = BASE/"envelopes.csv"
URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV"
CODATA = "https://physics.nist.gov/cuu/Constants/Table/allascii.txt"
PIN = {"mass.mas26":"31b5d160f0680dc1df4eafa36f01bfcb7777d5144a7e37321244b42c330b2f39",
       "nubase_1.mas26":"ba2a259fac030247542495f1c76b5c69f78e998e9a8ada517d66afb5f6a0ece5",
       "pubchem.csv":"c1354b71e83eeb7909dc6989c102284fc3a60b27f4d9405f1e5b3f9afd5bf1be",
       "constants.txt":"77fb90e66c40db3e6eb16630bc9c88e4c7c8beddbe5e71be406f2f26e3f67e67"}


def names():
    with (ROOT/"elements"/"names.csv").open(encoding="utf8") as f:
        return {int(row["z"]):row["symbol"] for row in csv.DictReader(f)}


def verify_constants(raw):
    from core import (ALPHA, G, U, MP, ME, BOHR, MU, GF, C, H, KB, EV)
    table = {s[:60].strip():s[60:85].replace(" ","") for s in raw.decode().splitlines() if len(s)>60}
    values = {"fine-structure constant":ALPHA,"Newtonian constant of gravitation":G,
              "atomic mass constant":U,"electron mass":ME,"proton mass":MP,
              "Bohr radius":BOHR,"proton-electron mass ratio":MU,"Fermi coupling constant":GF,
              "speed of light in vacuum":C,"Planck constant":H,"Boltzmann constant":KB,
              "elementary charge":EV}
    for label,value in values.items():
        if D(table[label])!=value:
            raise ValueError(f"CODATA discrepancy for {label}")


def official(directory=None):
    """Obtain the aggregate mass ranges and compare sources to stored enclosures."""
    from core import M_H_U, M_HE_U
    sys.path.insert(0,str(ROOT/"bridge"))
    import mass
    raw = {fn:mass.source(2026,fn,directory) for fn in mass.FILES[2026]}
    for fn,url in (("pubchem.csv",URL),("constants.txt",CODATA)):
        raw[fn] = (directory/fn).read_bytes() if directory else mass.reference.download(url)
    for fn,x in raw.items():
        digest = sha256(x).hexdigest()
        print(fn,digest, "matched" if PIN[fn]==digest else "NEW BYTES, checking fields")
    verify_constants(raw["constants.txt"])
    data,missing = mass.parse(2026,*(raw[fn] for fn in mass.FILES[2026]))
    if data[1,1].mass!=F(M_H_U) or data[2,4].mass!=F(M_HE_U):
        raise ValueError("changed H or He reference")
    if any(not a-1 < item.mass-item.error <= item.mass+item.error < a+1
           for (_,a),item in data.items()):
        raise ValueError("one-u envelope violated")
    boxes = {(b.z,b.a): (int(b.low*mass.STEPS),int(b.high*mass.STEPS))
             for b in mass.cells(data)}
    if boxes!=stable():
        raise ValueError("AME/NUBASE comparison needs a new enclosure file")
    pub = list(csv.DictReader(io.StringIO(raw["pubchem.csv"].decode("utf-8-sig"))))
    ids = names()
    if len(pub)!=len(ids) or {int(r["AtomicNumber"]):r["Symbol"] for r in pub}!=ids:
        raise ValueError("PubChem element inventory changed")
    if len(data)!=3722 or len(missing)!=2:
        raise ValueError("AME source scope changed")
    print("AME records missing for NUBASE labels (Z,A)",missing)
    out = []
    for item in pub:
        z = int(item["AtomicNumber"])
        rows = [(a,n) for (j,a),n in data.items() if j==z]
        bound = 1+max(a for a,_ in rows)
        # Use the elemental data field once. No isotope-specific radius claimed.
        rad = item["AtomicRadius"]
        out.append(dict(z=z,symbol=ids[z],ame_count=len(rows),
                        flagged=sum(v.approximate for _,v in rows),
                        upper_u=bound,element_radius_pm=int(rad) if rad else "",
                        **bounds(bound,rad)))
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=out[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(out)
    return buf.getvalue()


def stable():
    with (ROOT/"bridge"/"enclosures.csv").open(encoding="utf8") as f:
        return {(int(r["z"]),int(r["a"])):(int(r["lower"]),int(r["upper"]))
                for r in csv.DictReader(f) if r["year"]=="2026"}


@precise
def bounds(upper,rad):
    limit = size_projection(D(upper)*U)
    # Round the upper length outwards and the corresponding necessary ratio down.
    from decimal import localcontext, ROUND_CEILING, ROUND_FLOOR
    with localcontext() as ctx:
        ctx.rounding = ROUND_CEILING
        high = format(limit,".9E")
        ctx.rounding = ROUND_FLOOR
        low = format(D(rad)*D("1e-12")/D(high),".9E") if rad else ""
    return dict(projected_upper_m=high,gap_lower=low)


def check():
    ids = names()
    with FILE.open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    if len(rows)!=118 or {int(r["z"]):r["symbol"] for r in rows}!=ids:
        raise ValueError("incorrect coverage")
    if sum(int(r["ame_count"]) for r in rows)!=3722:
        raise ValueError("incorrect total")
    for row in rows:
        new = bounds(row["upper_u"],row["element_radius_pm"])
        if any(row[k]!=v for k,v in new.items()):
            raise ValueError("rebuild the derived bounds")
        if not 0<=int(row["flagged"])<=int(row["ame_count"]):
            raise ValueError("invalid count")
    return rows


def windows(rows,tolerance=F(0)):
    """Closed intervals for the square of one fitted scale in pm/u.

    A marker is allowed its own continuous spin, and its mass may lie anywhere
    in its outward-rounded cell. This deliberately favors the geometric model.
    """
    tolerance = F(tolerance)
    if not 0<=tolerance<1:
        raise ValueError("use 0 <= tolerance < 1")
    radii = {int(r["z"]):int(r["element_radius_pm"])
             for r in rows if r["element_radius_pm"]}
    for (z,a),(lo,hi) in stable().items():
        p = F(radii[z]*100000)
        yield ((p*(1-tolerance)/hi)**2,2*(p*(1+tolerance)/lo)**2,z,a)


def cover(wins):
    """Exact endpoint sweep. At ties add closed starts before removing ends."""
    events = sorted((x,order,z) for l,h,z,_ in wins for x,order in ((l,0),(h,1)))
    tally = Counter()
    best = labels = count = 0
    arg = None
    for x,order,z in events:
        change = 1-2*order
        tally[z]+=change
        count += change
        if not tally[z]:
            del tally[z]
        if count>best:
            best,arg=count,x
        labels = max(labels,len(tally))
    return best,labels,arg


@precise
def summary(rows):
    gaps = [(D(r["gap_lower"]),r["symbol"]) for r in rows if r["gap_lower"]]
    wins = list(windows(rows))
    lo = max(wins,key=lambda x:x[0])
    hi = min(wins,key=lambda x:x[1])
    quotient = lo[0]/hi[1]
    span = (D(quotient.numerator)/quotient.denominator).sqrt()
    return dict(elements=len(rows),entries=sum(int(r["ame_count"]) for r in rows),
                flagged=sum(int(r["flagged"]) for r in rows),available=len(gaps),
                least_gap=min(gaps),max_length=max(D(r["projected_upper_m"]) for r in rows),
                stable=len(wins),stable_elements=len({w[2] for w in wins}),
                widest_pair=(lo[2:],hi[2:]),scale_span=span,
                minimax_multiplicative=span.sqrt(),min_uniform_relative=(span-1)/(span+1),
                cover={p:cover(windows(rows,F(p,100)))[:2] for p in (0,5,20,50)})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--directory",type=Path)
    g.add_argument("--fetch",action="store_true")
    p.add_argument("--write",action="store_true")
    args = p.parse_args()
    if args.fetch or args.directory:
        text = official(args.directory)
        if args.write:
            FILE.write_text(text,encoding="utf8")
        elif FILE.read_text(encoding="utf8")!=text:
            raise ValueError("derived results changed")
    elif args.write:
        p.error("select --directory or --fetch to regenerate")
    print(summary(check()))


if __name__=="__main__":
    main()
