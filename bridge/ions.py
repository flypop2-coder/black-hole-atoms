# SPDX-License-Identifier: Apache-2.0
"""Score the commit frozen in protocol.md. Standard library, offline by default."""
from __future__ import annotations

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"elements"))
import compare
from model import distance, occupancy
import reference
import prediction as p

SOURCE = {"third": ("H-Og+XVIII-XXIV", p.PRIMARY),
          "stress": ("H-Og+XXV-XLI", p.STRESS)}
TECHNIQUES = ("screened", "relaxed", "radial", "mixed", "copy16")
STORED = HERE/"scores.json"
PEAKS = HERE/"peaks.csv"


def load(folder=None, fetch=False):
    if bool(folder)==bool(fetch):
        raise ValueError("choose one data source")
    atoms, hashes = {}, {}
    for key, (spectrum, group) in {"later": reference.FILES["later"], **SOURCE}.items():
        data = (reference.download(reference.ENDPOINT+spectrum+reference.FIELDS)
                if fetch else (Path(folder)/(key+".csv")).read_bytes())
        hashes[key] = sha256(data).hexdigest()
        atoms.update(reference.records(data, group, reference.names()))
    return atoms, hashes


def cases(atoms, primary):
    for q in p.PRIMARY if primary else p.STRESS:
        for n in range(1,109-q) if primary else range(47,68):
            yield n, q, atoms.get((n+q,q))


def forecasts(n, q, atoms):
    old = atoms.get((n+16,16))
    return dict(screened=occupancy(n+q,q,"screened"), relaxed=occupancy(n+q,q),
                radial=p.predict(n,q,True), mixed=p.predict(n,q),
                copy16=old.state if old else None)


def scores(rows):
    result = {"rows": len(rows)}
    for m in TECHNIQUES:
        moves = [r[2][m] for r in rows if r[2][m] is not None]
        result[m] = {"exact": moves.count(0), "moved": sum(moves), "available": len(moves)}
    return result


def configs(atoms, primary):
    data, absent, wrong = [], [], []
    for n, q, row in cases(atoms, primary):
        if row is None:
            absent.append([n,q])
            continue
        estimates = forecasts(n,q,atoms)
        moves = {k: distance(v,row.state) if v is not None else None
                 for k,v in estimates.items()}
        data.append((n,q,moves))
        if moves["mixed"]:
            wrong.append([n,q,moves["mixed"]])
    paired = [r for r in data if r[2]["copy16"] is not None]
    results = {"all": scores(data), "common": scores(paired),
               "missing_N_q": absent, "mixed_wrong_N_q_moves": wrong,
               "by_q": {str(k): scores([r for r in data if r[1]==k])
                        for k in (p.PRIMARY if primary else p.STRESS)}}
    if primary:
        results["N_ge_47"] = scores([r for r in data if r[0]>=47])
        results["common_N_ge_47"] = scores([r for r in paired if r[0]>=47])
    by_ref = {}
    for name in TECHNIQUES:
        if name=="mixed":
            continue
        counts = Counter()
        for n,q,moves in data:
            if moves[name] is None:
                continue
            guesses = forecasts(n,q,atoms)
            if guesses[name]!=guesses["mixed"]:
                counts["mixed" if not moves["mixed"] else "reference"
                       if not moves[name] else "neither"] += 1
        by_ref[name] = {k:counts[k] for k in ("mixed","reference","neither")}
    results["where_different"] = by_ref
    return results


def energy(atoms):
    data, absent = [], []
    for n,q,last in cases(atoms,True):
        rows = [atoms.get((n+i,i)) for i in (12,16)] + [last]
        if any(not t or not t.energy or t.energy<=0 for t in rows):
            absent.append([n,q])
            continue
        values = p.forecast(n,q,rows[0].energy,rows[1].energy)
        data.append((n,q,last.energy,last.source,values))

    def metrics(items):
        m = len(items)
        result = {"rows":m}
        if m:
            with localcontext() as ctx:
                ctx.prec = 48
                for key in ("secant","radial","mixed"):
                    errors = [(abs(e-v[key]), e) for _,_,e,_,v in items]
                    mae = sum(d for d,e in errors)/m
                    percent = sum(100*d/e for d,e in errors)/m
                    result[key] = dict(mae_eV=format(mae,".6f"),
                                       mape_percent=format(percent,".6f"))
        return result
    return {"all":metrics(data), "missing_N_q":absent,
            "by_source":{k:metrics([r for r in data if r[3]==k])
                         for k in ("plain","estimate","theory")},
            "by_q":{str(q):metrics([r for r in data if r[1]==q]) for q in p.PRIMARY}}


def peaks(atoms):
    return [compare.peak(atoms,q,range(q+a,q+b+1),i+q,j+q)
            for q in p.PRIMARY for (a,b),i,j in zip(p.INTERVALS,p.OLD,p.SHIFTED)]


def peak_scores(rows):
    def group(items):
        return {field:dict(Counter(r[field] for r in items))
                for field in ("default_result","proposed_result","one_unit")}
    return {"all":group(rows), "different":group([r for r in rows
            if r["default_n"]!=r["proposed_n"]])}


def evaluate(folder, fetch):
    atoms, hashes = load(folder,fetch)
    entries = peaks(atoms)
    return {"raw_sha256":hashes, "primary":configs(atoms,True),
            "stress":configs(atoms,False), "energy":energy(atoms),
            "peaks":peak_scores(entries)}, compare.pack(entries)


def verify(report, rows):
    import csv
    import io
    def check(ok, message):
        if not ok:
            raise ValueError(message)

    for stage in ("primary","stress"):
        part = report[stage]
        qs = p.PRIMARY if stage=="primary" else p.STRESS
        planned = {(n,q) for n,q,_ in cases({},stage=="primary")}
        absent = set(map(tuple,part["missing_N_q"]))
        sample = planned-absent
        check(len(absent)==len(part["missing_N_q"]) and absent<=planned, "bad exclusions")
        check(len(sample)==part["all"]["rows"], "bad denominator")
        check({str(q) for q in qs}==part["by_q"].keys(), "bad q list")
        misses = part["mixed_wrong_N_q_moves"]
        check(all((n,q) in sample and 1<=d<=n for n,q,d in misses), "bad move")
        check(len({(n,q) for n,q,_ in misses})==len(misses), "repeated miss")
        for q in qs:
            box = part["by_q"][str(q)]
            check(box["rows"]==sum(j==q for n,j in sample), "q count")
            errors = [d for _,j,d in misses if j==q]
            check(box["mixed"]["exact"]==box["rows"]-len(errors)
                  and box["mixed"]["moved"]==sum(errors), "moves mismatch")
        for key in TECHNIQUES:
            total = part["all"][key]
            for metric,v in total.items():
                check(sum(b[key][metric] for b in part["by_q"].values())==v, "sum mismatch")
            check(0<=total["exact"]<=total["available"]<=len(sample), "invalid score")
            check(total["moved"]>=total["available"]-total["exact"], "invalid distance")
            if key!="mixed":
                pair = part["where_different"][key]
                other = (part["common"] if key=="copy16" else part["all"])
                check(pair["mixed"]-pair["reference"]==
                      other["mixed"]["exact"]-other[key]["exact"], "paired totals")
        if stage=="primary":
            check(sum(n>=47 for n,q in sample)==part["N_ge_47"]["rows"], "N count")
    en = report["energy"]
    check(en["all"]["rows"]+len(en["missing_N_q"])==sum(108-q for q in p.PRIMARY),
          "energy denominator")
    for group in ("by_q","by_source"):
        check(en["all"]["rows"]==sum(x["rows"] for x in en[group].values()), "energy groups")
        for rule in ("radial","mixed","secant"):
            for key in ("mae_eV","mape_percent"):
                tot = sum(Decimal(x[rule][key])*x["rows"] for x in en[group].values() if x["rows"])
                check(abs(tot/en["all"]["rows"]-Decimal(en["all"][rule][key]))
                      <= Decimal("0.000001"), "energy means")
    entries = list(csv.DictReader(io.StringIO(rows)))
    check(len(entries)==len(peaks({})) and peak_scores(entries)==report["peaks"],"peak counts")
    for row, planned in zip(entries,peaks({})):
        for key in ("q","first_z","last_z","default_n","proposed_n"):
            check(row[key]==str(planned[key]), "window changed")
        missing = int(row["compared"])!=planned["last_z"]-planned["first_z"]+1
        wins = row["peak_n"].split("|")
        for key in ("default","proposed"):
            grade = ("incomplete" if missing else "miss" if row[key+"_n"] not in wins
                     else "hit" if len(wins)==1 else "tie")
            check(row[key+"_result"]==grade,"peak assignment")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--directory", type=Path)
    group.add_argument("--fetch", action="store_true")
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    if args.directory or args.fetch:
        results, rows = evaluate(args.directory,args.fetch)
        verify(results,rows)
        if args.write:
            STORED.write_text(json.dumps(results,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
            PEAKS.write_text(rows,encoding="utf8")
        old = json.loads(STORED.read_text(encoding="utf8"))
        changed = [k for k in results if results[k]!=old.get(k)]
        if PEAKS.read_text(encoding="utf8")!=rows:
            changed.append(PEAKS.name)
        if changed:
            raise SystemExit("Different from snapshot, inspect source and results: "+str(changed))
        print("Public-data comparison reproduced.")
    elif args.write:
        parser.error("writing requires explicit data")
    else:
        results = json.loads(STORED.read_text(encoding="utf8"))
        verify(results,PEAKS.read_text(encoding="utf8"))
        print("Offline snapshot arithmetic checked. Raw ASD rows were not read.")
    for s in ("primary","stress"):
        print(s,results[s]["all"])
    print("Disagreeing peak windows:",results["peaks"]["different"])
    print("Energy:",results["energy"]["all"])


if __name__=="__main__":
    main()
