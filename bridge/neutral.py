# SPDX-License-Identifier: Apache-2.0
"""Neutral fit, exact dependency audit and unretuned transfer to q=1,...,8."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from response import HERE, active, model, occupancy
from certificate import constraints, verify, read
from mass import pack
import reference
import turning

METRICS = HERE/"neutral.json"
TABLE = HERE/"neutral.csv"
SUP = str.maketrans("0123456789","⁰¹²³⁴⁵⁶⁷⁸⁹")


def annotate(proofs):
    anchors,changes,forced = set(),{},set()
    for k,item in proofs.items():
        report = verify(k,item)
        anchors.update(report["not_forced"])
        forced.update(report["forced_extension"])
        rows = constraints(k)
        # For this snapshot every extreme row belongs to a single element.
        # No external sign restriction is needed to span the cone.
        for idx,w in zip(item["extremes"],item["separators"],strict=True):
            owners = rows[list(rows)[idx]]
            if len(owners)!=1 or 0 in owners:
                raise ArithmeticError("recheck the claimed minimum subset")
            z, = owners
            result = active(z).ranked(w)
            if result[0][0]>=result[1][0] or result[0][1]==active(z).ranked()[0][1]:
                raise ArithmeticError("nonunique alternative")
            ans = result[0][1]
            changes.setdefault(z,[]).append((ans.d,ans.p))
    if anchors!=changes.keys():
        raise ArithmeticError("certificate mismatch")
    fixed = {z for z in range(1,119) if not active(z)}
    if not set(range(109,119))<=fixed|forced:
        raise ArithmeticError("extrapolations are no longer forced")
    return anchors,changes,fixed


def short(state):
    return " ".join(b+str(state[b]).translate(SUP) for b in sorted(+state,key=model.key))


def shell(state):
    for n,name in ((86,"Rn"),(54,"Xe"),(36,"Kr"),(18,"Ar"),(10,"Ne"),(2,"He")):
        base = model.initial(n)
        if sum(state.values())>n and base<=state:
            return "["+name+"] "+short(state-base)
    return short(state)


def table():
    anchors,changes,fixed = annotate(read())
    for z,e in reference.names().items():
        now = occupancy(z)
        old = model.occupancy(z)
        c = active(z)
        neighbor = gap = ""
        if c:
            ranking = c.ranked()
            gap = ranking[1][0]-ranking[0][0]
            neighbor = shell(c.put(now,ranking[1][1]))
        cases = []
        for d,p in changes.get(z,()):
            alt = next(t for t in c.candidates() if (t.d,t.p)==(d,p))
            cases.append(shell(c.put(now,alt)))
        yield dict(z=z,symbol=e["symbol"],chinese=e["chinese"],previous=shell(old),
                   fitted=shell(now),moved=model.distance(old,now),
                   comparison="in_sample" if z<=108 else "unscored",
                   basis="fixed" if z in fixed else "necessary" if z in anchors else "implied",
                   kind=c.kind if c else "",n=c.n if c else "",total=c.total if c else "",
                   normalized_gap=gap,runner_up=neighbor,
                   when_removed=" / ".join(cases),term=turning.predict(now).label())


def score(folder=None,fetch=False):
    entries,digests = {},{}
    for key in ("all","singly","doubly","high"):
        code,charges = reference.FILES[key]
        raw = (reference.download(reference.ENDPOINT+code+reference.FIELDS)
               if fetch else (folder/(key+".csv")).read_bytes())
        digests[key] = sha256(raw).hexdigest()
        entries.update(reference.records(raw,charges,reference.names()))
    result = {}
    for q in range(9):
        moves = {z:model.distance(at.state,occupancy(z,q))
                 for (z,k),at in entries.items() if k==q}
        result[str(q)] = dict(rows=len(moves),exact=sum(d==0 for d in moves.values()),
                              moved=sum(moves.values()),failed=sorted(z for z,d in moves.items() if d))
    return {"raw_sha256":digests,"configurations":result,
            "term":turning.check_terms(entries,lambda z,q,mode:occupancy(z,q),"neutral-fit")}


def check(saved):
    hits = saved["configurations"]
    if hits["0"]["rows"]!=108 or hits["0"]["exact"]!=108:
        raise ValueError("revisit neutral claims")
    for q in range(9):
        counts = hits[str(q)]
        if not (counts["rows"]==108-q and
                counts["rows"]-counts["exact"]==len(set(counts["failed"]))<=counts["moved"]):
            raise ValueError("inconsistent summary")
    old = json.loads((HERE.parent/"elements"/"evidence.json").read_text(encoding="utf8"))
    if old["turning"]["given"]["0"]!=saved["term"]["0"]:
        raise ValueError("mismatch in neutral term calculation")
    if old["failed_z"]["relaxed"]["0"]!=[r["z"] for r in table()
                                        if r["z"]<=108 and r["moved"]]:
        raise ValueError("affected elements changed")
    summary = {name:sum(hits[str(q)][name] for q in range(3,9))
               for name in ("rows","exact","moved")}
    return summary


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--directory",type=Path)
    group.add_argument("--fetch",action="store_true")
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = list(table())
    content = pack(data)
    if args.directory or args.fetch:
        report = score(args.directory,args.fetch)
        check(report)
        if args.write:
            METRICS.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf8")
            TABLE.write_text(content,encoding="utf8")
        if report!=json.loads(METRICS.read_text(encoding="utf8")):
            raise SystemExit("different ASD input or new results")
        print("Neutral labels and transfer reproduced from input data.")
    elif args.write:
        parser.error("explicit source required")
    else:
        report = json.loads(METRICS.read_text(encoding="utf8"))
        print("Offline certificates and consistency only; no ASD query.")
    if TABLE.read_text(encoding="utf8")!=content:
        raise SystemExit("stale neutral.csv")
    print("Conditional comparisons through 108:",Counter(r["basis"] for r in data[:108]))
    print("Neutral fit through 108:",report["configurations"]["0"])
    print("Charge transfer q=3 to 8:",check(report))
