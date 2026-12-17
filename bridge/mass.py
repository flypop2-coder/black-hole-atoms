# SPDX-License-Identifier: Apache-2.0
"""Two reproducible mass comparisons with AME / NUBASE, not a mass prediction.

Offline mode verifies conservative interval certificates, aggregate tables and
witnesses. Use --directory or --fetch to rebuild the certificates independently
from the four official releases. No nuclide is selected to tune the initial
orbital rule. The examples and the common-scale fits are retrospective.
"""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import io
import json
from math import sqrt
from pathlib import Path
import sys
from time import sleep

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"elements"))
import reference

SITE = "https://amdc.impcas.ac.cn/masstables/Ame"
FILES = {2020: ("mass_1.mas20","nubase_4.mas20"),
         2026: ("mass.mas26","nubase_1.mas26")}
K_ALL = F(4,25)
K_COUNT = F(19591,100000)
K_LABEL = F(19502,100000)
B = F(1,8)
STEPS = 100000  # one cell = 1e-5 u


@dataclass(frozen=True)
class Nuclide:
    mass: F             # u
    error: F            # u (one tabulated unit)
    excess: F           # keV
    excess_error: F     # keV
    approximate: bool   # '#' in AME atomic mass field
    stable: bool        # ground state + NUBASE stbl


@dataclass(frozen=True)
class Box:
    z: int
    a: int
    low: F
    high: F

    def interval(self, b=None, *, inside=False):
        """Closed mass cell. Return an open *outer* or *inner* k interval."""
        if b is None and inside:
            raise ValueError("inner bounds require fixed b")
        left = F((2*self.z-1)**2,4)-(F(1,4) if b is None else b)
        right = F((2*self.z+1)**2,4)-(0 if b is None else b)
        if inside:
            return left/self.low**2, right/self.high**2
        return left/self.high**2, right/self.low**2

    def covers(self,k,b=B):
        lo,hi = self.interval(b,inside=True)
        return lo < k < hi


def checked(x):
    return F(x.strip().replace("#","."))


def parse(year,massfile,nubase):
    # The AME2026 text file has a narrower display than AME2020.
    # Validate the actual locations against the beta tag and row identities.
    status = {}
    for line in nubase.decode("utf-8-sig").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        if line[7]!="0":
            continue
        k = int(line[4:7]), int(line[:3])
        if k in status:
            raise ValueError("duplicate status")
        status[k] = line[69:78].strip()=="stbl"

    data = {}
    e,d,b,t,h,end = ((42,54,79,106,123,135) if year==2020
                     else (41,52,73,96,112,123))
    lines = massfile.decode("utf-8-sig").splitlines()
    if "ATOMIC MASS" not in lines[34]:
        raise ValueError("unrecognized mass table")
    for r in lines[36:]:
        z, a = int(r[9:14]), int(r[14:19])
        k = z,a
        if z+int(r[4:9])!=a or r[b:b+2]!="B-" or k in data or k not in status:
            raise ValueError((k,"changed columns or missing label"))
        u = int(r[t:t+3])+checked(r[t+4:h])/10**6
        du = checked(r[h:end])/10**6
        x,dx = checked(r[28:e]),checked(r[e:d])
        if abs((u-a)*F("931494.1")-x)>2 or du<0 or dx<0:
            raise ValueError((k,"mass checksum"))
        data[k] = Nuclide(u,du,x,dx,"#" in r[t+4:h],status[k])
    if any(status[k] for k in status.keys()-data.keys()):
        raise ValueError("missing mass for an included ground state")
    del data[0,1]  # the free neutron has no element label
    return data, sorted(status.keys()-data.keys()-{(0,1)})


def cells(data):
    """Coarse outward enclosures. Also contain one tabulated uncertainty."""
    for (z,a),row in data.items():
        if row.stable:
            lower = (row.mass-row.error)*STEPS
            upper = (row.mass+row.error)*STEPS
            yield Box(z,a,F(lower//1,STEPS),F(-((-upper)//1),STEPS))


def by_sweep(ranges):
    """Max simultaneous intervals and distinct labels. End before start."""
    events = sorted((x,order,z) for (lo,hi,z) in ranges
                    for x,order in ((lo,1),(hi,-1)))
    counts = Counter()
    hits = most = labels = 0
    for x,change,z in events:
        hits += change
        counts[z] += change
        if counts[z]==0:
            del counts[z]
        most, labels = max(hits,most), max(labels,len(counts))
    return most, labels


def disjoint_rows(intervals):
    """Alternative upper proof: partition into rows of disjoint intervals."""
    ends = []
    for lo,hi in sorted(intervals):
        if lo>=hi:
            raise ValueError("empty interval")
        target = next((j for j,end in enumerate(ends) if end<=lo),None)
        if target is None:
            ends.append(hi)
        else:
            ends[target] = hi
    return len(ends)


def united(ranges):
    """One union per element, for the distinct-Z bound."""
    batches = defaultdict(list)
    for lo,hi,z in ranges:
        batches[z].append((lo,hi))
    for batch in batches.values():
        out = []
        for lo,hi in sorted(batch):
            if out and lo<out[-1][1]:
                out[-1] = (out[-1][0],max(hi,out[-1][1]))
            else:
                out.append((lo,hi))
        yield from out


def bound(boxes):
    ordered = sorted(boxes,key=lambda t:t.low)
    if any(a.high>=b.low for a,b in zip(ordered,ordered[1:])):
        raise ValueError("mass ordering not resolved")
    ranges = [(*c.interval(),c.z) for c in ordered]
    outer = by_sweep(ranges)
    color = (disjoint_rows((lo,hi) for lo,hi,z in ranges),
             disjoint_rows(united(ranges)))
    count = [t for t in ordered if t.covers(K_COUNT)]
    labels = sorted({t.z for t in ordered if t.covers(K_LABEL)})
    if outer!=color or outer!=(len(count),len(labels)):
        raise ArithmeticError(("inequality gap",outer,color,len(count),len(labels)))

    # Largest possible agreement for any monotone, nonlinear assignment.
    dp, tails = [], []
    for i,c in enumerate(ordered):
        dp.append(1+max((dp[j] for j in range(i) if ordered[j].z<=c.z),default=0))
        j = bisect_right(tails,c.z)
        tails[j:j+1] = [c.z]
    if len(tails)!=max(dp):
        raise ArithmeticError("subsequence disagreement")
    lower = max(ordered,key=lambda c:c.interval()[0])
    upper = min(ordered,key=lambda c:c.interval()[1])
    span = sqrt(lower.interval()[0]/upper.interval()[1])
    return dict(stable=len(boxes), elements=len({c.z for c in boxes}),
                max_stable_count=outer[0], max_element_count=outer[1],
                witness_count=[[t.z,t.a] for t in count], witness_z=labels,
                monotone_best=max(dp), same_A_best=len({t.a for t in boxes}),
                scale_floor=f"{span:.8f}",
                limiting_pairs=[[t.z,t.a] for t in (lower,upper)])


def atlas(data):
    elements = reference.names()
    out = {z:dict(z=z,symbol=row["symbol"],chinese=row["chinese"],
                  candidate_A=[], flagged_A=[], stable_A=[], stable_match_A=[])
           for z,row in elements.items()}
    for (z,a),nuclide in sorted(data.items()):
        row = out[z]
        if nuclide.stable:
            row["stable_A"].append(a)
        m = nuclide.mass
        if Box(z,a,m,m).covers(K_ALL):
            row["candidate_A"].append(a)
            if nuclide.approximate:
                row["flagged_A"].append(a)
            if nuclide.stable:
                row["stable_match_A"].append(a)
    return list(out.values())


def tally(table):
    return dict(matching=sum(len(r["candidate_A"]) for r in table),
                elements=sum(bool(r["candidate_A"]) for r in table),
                elements_unflagged=sum(bool(set(r["candidate_A"])-set(r["flagged_A"]))
                                       for r in table),
                stable=sum(len(r["stable_match_A"]) for r in table),
                stable_elements=sum(bool(r["stable_match_A"]) for r in table))


def channels(data):
    """Neutral atomic mass differences, *not* decay rates or branching ratios."""
    counts = Counter()
    gold = {}
    for (z,a),parent in data.items():
        if not parent.stable:
            continue
        for key,products in (("beta_minus", [(z+1,a)]),
                             ("capture", [(z-1,a)]),
                             ("alpha", [(z-2,a-4),(2,4)])):
            if not all(k in data for k in products):
                continue
            release = parent.excess-sum(data[k].excess for k in products)
            spread = parent.excess_error+sum(data[k].excess_error for k in products)
            counts[key+"_available"] += 1
            counts[key+"_positive"] += int(release>0)
            counts[key+"_positive_beyond_one"] += int(release>spread)
            counts[key+"_uses_estimate"] += int(parent.approximate or
                                              any(data[k].approximate for k in products))
            if (z,a)==(79,197):
                gold[key] = dict(keV=f"{float(release):.5f}",
                                 sum_units=f"{float(spread):.5f}")
    return dict(gold=gold, totals=dict(counts))


def pack(rows):
    f = io.StringIO()
    writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: " ".join(map(str,x)) if isinstance(x,list) else x
                         for key,x in row.items()})
    return f.getvalue()


def source(year,filename,folder):
    if folder:
        return (Path(folder)/filename).read_bytes()
    for attempt in range(3):
        try:
            return reference.download(f"{SITE}{year}/{filename}")
        except (OSError,TimeoutError):
            if attempt==2:
                raise
            sleep(1+attempt)


def generate(folder):
    report, cert, info = {}, [], []
    for year,pair in FILES.items():
        raw = [source(year,fn,folder) for fn in pair]
        data, no_mass = parse(year,*raw)
        boxes = list(cells(data))
        summary = bound(boxes)
        summary["mass_entries"] = len(data)
        summary["nuclear_only"] = no_mass
        summary["hashes"] = {fn:sha256(b).hexdigest() for fn,b in zip(pair,raw)}
        summary["estimated"] = sum(d.approximate for d in data.values())
        summary["channels"] = channels(data)
        summary["examples_u"] = {f"{a}-{z}":f"{float(data[z,a].mass):.11f}" for z,a in
                                 ((50,112),(50,124),(8,16),(79,197),(17,35),(16,36))}
        table = atlas(data)
        summary["all_labels_fit"] = tally(table)
        report[str(year)] = summary
        cert.extend(dict(year=year,z=x.z,a=x.a,lower=int(STEPS*x.low),upper=int(STEPS*x.high))
                    for x in sorted(boxes,key=lambda c:(c.z,c.a)))
        if year==2026:
            info = table
    return {"mass.json":json.dumps(report,indent=2,sort_keys=True)+"\n",
            "enclosures.csv":pack(cert), "mass-atlas.csv":pack(info)}


def verify(bundle):
    results = json.loads(bundle["mass.json"])
    boxes = defaultdict(list)
    for row in csv.DictReader(io.StringIO(bundle["enclosures.csv"])):
        year,z,a,lo,hi = map(int,row.values())
        if not 1<=z<=118 or a<z or not 0<=hi-lo<=3 or abs(lo/STEPS-a)>.3:
            raise ValueError("bad enclosure")
        boxes[year].append(Box(z,a,F(lo,STEPS),F(hi,STEPS)))
    if boxes.keys()!=FILES.keys():
        raise ValueError("edition mismatch")
    for year,items in boxes.items():
        if len({(r.z,r.a) for r in items})!=len(items):
            raise ValueError("duplicate entry")
        for key,result in bound(items).items():
            if result!=results[str(year)][key]:
                raise ValueError((year,key))
    table = list(csv.DictReader(io.StringIO(bundle["mass-atlas.csv"])))
    elements = reference.names()
    if [int(t["z"]) for t in table]!=list(range(1,119)):
        raise ValueError("incomplete atlas")
    for row in table:
        z = int(row["z"])
        for key in ("symbol","chinese"):
            if row[key]!=elements[z][key]:
                raise ValueError((z,key))
        for key in ("candidate_A","flagged_A","stable_A","stable_match_A"):
            row[key] = list(map(int,row[key].split()))
            if sorted(set(row[key]))!=row[key]:
                raise ValueError((z,key))
        sample = [t for t in boxes[2026] if t.z==z]
        hits = sorted(set(row["candidate_A"])&set(row["stable_A"]))
        if not (set(row["flagged_A"])<=set(row["candidate_A"])
                and row["stable_A"]==[t.a for t in sample]
                and hits==row["stable_match_A"]==[t.a for t in sample if t.covers(K_ALL)]):
            raise ValueError(("label check",z))
    if tally(table)!=results["2026"]["all_labels_fit"]:
        raise ValueError("example tallies")
    return results


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    src = cli.add_mutually_exclusive_group()
    src.add_argument("--directory",type=Path)
    src.add_argument("--fetch",action="store_true")
    cli.add_argument("--write",action="store_true")
    args = cli.parse_args()
    if args.directory or args.fetch:
        bundle = generate(args.directory)
        results = verify(bundle)
        for name,text in bundle.items():
            if args.write:
                (HERE/name).write_text(text,encoding="utf8")
            if (HERE/name).read_text(encoding="utf8")!=text:
                raise SystemExit(f"Source or result changed: {name}")
        print("AME and NUBASE comparison reproduced.")
    elif args.write:
        cli.error("writing requires explicit data")
    else:
        results = verify({k:(HERE/k).read_text(encoding="utf8")
                          for k in ("mass.json","enclosures.csv","mass-atlas.csv")})
        print("Offline proof checked on outward enclosures. Raw tables were not read.")
    for year,row in results.items():
        print(year, "best stable count", row["max_stable_count"], "/",row["stable"],
              "best distinct Z",row["max_element_count"],"/",row["elements"],
              "monotone upper bound",row["monotone_best"])
        print("  Single example with all labels:",row["all_labels_fit"])


if __name__=="__main__":
    main()
