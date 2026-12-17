# SPDX-License-Identifier: Apache-2.0
"""Produce comparison summaries from user-supplied ASD CSV files or the API.

Offline by default: invoking without a data source checks the saved summary.
Use --directory DIR or --fetch for a fresh comparison. --write is explicit.
"""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import csv
import io
import json

from model import capacity, closures, distance, initial, occupancy
from readout import calibrate
from reference import FILES, ROOT, read
from turning import check_terms

MODES = ("fixed", "screened", "relaxed")
ENDS = [z for z, length in closures()]
LIMIT = 108
SUMMARY, PEAKS = ROOT/"evidence.json", ROOT/"peaks.csv"


def score(atoms):
    metrics, failures = {}, {}
    for q in range(9):
        by_z = {z: a for (z, charge), a in atoms.items() if charge == q}
        scores = {"compared": len(by_z),
                  "missing": sorted(set(range(q+1, LIMIT+1))-by_z.keys())}
        for mode in MODES:
            misses = {z: distance(occupancy(z, q, mode), a.state) for z, a in by_z.items()}
            scores[mode] = {"exact": sum(d == 0 for d in misses.values()),
                            "moved": sum(misses.values()), "max": max(misses.values())}
            failures.setdefault(mode, {})[str(q)] = sorted(z for z in misses if misses[z])
        metrics[str(q)] = scores
    return metrics, failures


def unrestricted(atoms, charges):
    """Upper bounds for a count-only classifier and a nested filling order.
    A state with k occurrences in a fixed-count class is worth k points.
    """
    grouped = {}
    for (z, q), a in atoms.items():
        if q in charges:
            grouped.setdefault(z-q, Counter())[tuple(sorted(a.state.items()))] += 1
    score_by_state = []
    for n in sorted(grouped):
        for items, count in grouped[n].items():
            row = Counter(dict(items))
            best_before = max((value for previous, value in score_by_state
                               if previous <= row), default=0)
            score_by_state.append((row, count+best_before))
    return {"count_only": sum(max(group.values()) for group in grouped.values()),
            "nested": max(weight for state, weight in score_by_state)}


def pair_ceiling(atoms):
    """Best neutral rule reading only (partner family, count in that pair)."""
    forced, impossible, groups = 0, [], {}
    for (z, q), atom in atoms.items():
        if q:
            continue
        raw, actual = initial(z), atom.state
        active = []
        for n in range(3, 7):
            s, d, f = f"{n+1}s", f"{n}d", f"{n-1}f"
            partner = f if 0 < raw[f] < 14 else s
            total = raw[d]+raw[partner]
            if 0 < total < 10+capacity(partner):
                active.append((d, partner, total))
        if len(active) > 1:
            raise ValueError("multiple adjustable pairs")
        if not active:
            if raw == actual:
                forced += 1
            else:
                impossible.append(z)
            continue
        d, partner, total = active[0]
        candidate = raw.copy()
        candidate[d] = actual[d]
        candidate[partner] = total-actual[d]
        if +candidate != actual or candidate[partner] < 0:
            impossible.append(z)
            continue
        signal = f"{partner[-1]}:{total}"
        groups.setdefault(signal, []).append((z, actual[d]))
    ceiling = forced
    conflicts = {}
    for signal, answers in groups.items():
        counts = Counter(d for z, d in answers)
        votes = max(counts.values())
        ceiling += votes
        if len(counts) > 1:
            conflicts[signal] = {"elements": sorted(z for z, d in answers),
                                 "max_exact": votes}
    return {"fixed": forced, "impossible": sorted(impossible),
            "conflicts": conflicts, "max_exact": ceiling}


def peak(atoms, q, candidates, original, alternate):
    """Compare central values with no exclusions by the energy flags.
    A separate sensitivity test perturbs by one quoted unit, no independence
    assumption or confidence interval is implied.
    """
    available = {}
    for z in candidates:
        pair = [atoms.get((z, q-1)), atoms.get((z, q))]
        if any(a is None or a.energy is None for a in pair):
            continue
        low, high = pair
        radius = None
        if low.uncertainty is not None and high.uncertainty is not None:
            radius = high.uncertainty+low.uncertainty
        available[z] = (high.energy-low.energy, radius, low.source, high.source)
    best = max((r[0] for r in available.values()), default=None)
    wins = [z for z, a in available.items() if a[0] == best]
    complete = len(available) == len(candidates)

    def grade(proposal):
        if not complete:
            return "incomplete"
        if proposal not in wins:
            return "miss"
        return "hit" if len(wins) == 1 else "tie"

    flag = "unknown"
    if complete and len(wins) == 1 and all(a[1] is not None for a in available.values()):
        target = wins[0]
        floor = best-available[target][1]
        others = [v+w for i, (v, w, x, y) in available.items() if i != target]
        flag = "separate" if floor > max(others) else "overlap"
    source = ["+".join(available[z][2:]) for z in wins]
    return dict(q=q, first_z=candidates.start, last_z=candidates.stop-1,
                compared=len(available), default_n=original-q, proposed_n=alternate-q,
                peak_n="|".join(str(z-q) for z in wins),
                peak_z="|".join(map(str, wins)), peak_energy_flags="|".join(source),
                default_result=grade(original), proposed_result=grade(alternate),
                one_unit=flag)


def peak_rows(atoms):
    for q in range(1, 9):
        for lo, end in zip(ENDS, ENDS[1:]):
            ids = range(max(lo, q)+1, min(LIMIT, end)+1)
            yield {"stage": "explore" if q <= 2 else "first",
                   **peak(atoms, q, ids, lo+q, lo+q)}
    for q in range(9, 17):
        for lo, end, shifted in zip(ENDS, ENDS[1:], (2, 10, 28, 46, 68)):
            yield {"stage": "later", **peak(atoms, q, range(q+lo, q+end),
                                             q+lo, q+shifted)}


def pack(rows):
    s = io.StringIO()
    writer = csv.DictWriter(s, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return s.getvalue()


def summarize(rows):
    out = {}
    for name in ("explore", "first", "later", "different"):
        if name == "different":
            subset = [r for r in rows if str(r["default_n"]) != str(r["proposed_n"])]
        else:
            subset = [r for r in rows if r["stage"] == name]
        out[name] = {
            "windows": len(subset),
            "default_hits": sum(r["default_result"] == "hit" for r in subset),
            "proposed_hits": sum(r["proposed_result"] == "hit" for r in subset),
            "unflagged_peak": sum(r["peak_energy_flags"] == "plain+plain" for r in subset),
            "sensitivity": dict(Counter(r["one_unit"] for r in subset)),
        }
    return out


def build(atoms, digests):
    metrics, failures = score(atoms)
    rows = list(peak_rows(atoms))
    caps = {name: unrestricted(atoms, charges) for name, charges in
            (("low", range(3)), ("test", range(3, 9)), ("all", range(9)),
             ("neutral", [0]))}
    report = {
        "as_of": "2026-12-17",
        "inputs_sha256": digests,
        "model_sha256": sha256((ROOT/"model.py").read_bytes()).hexdigest(),
        "scores": metrics, "failed_z": failures,
        "limits": caps, "neutral_pair_limit": pair_ceiling(atoms),
        "peaks": summarize(rows),
        "readout": calibrate(atoms),
        "turning": {mode: check_terms(atoms, occupancy, mode)
                    for mode in (*MODES, "given")},
        "energy_flags": {str(z): atom.source for (z, q), atom in atoms.items() if q == 0},
    }
    return report, pack(rows)


def audit(report, rows):
    """Check internal consistency offline. A source replay is a separate test."""
    def require(condition, issue):
        if not condition:
            raise ValueError(issue)

    require(report["model_sha256"] == sha256((ROOT/"model.py").read_bytes()).hexdigest(),
            "frozen model has changed")
    require(set(report["inputs_sha256"]) == set(FILES), "missing source")
    require(set(report["scores"]) == set(map(str, range(9))), "charges")
    for charge, scores in report["scores"].items():
        q = int(charge)
        missing = scores["missing"]
        allowed = set(range(q+1, LIMIT+1))
        require(set(missing) <= allowed and len(allowed-set(missing)) == scores["compared"],
                f"missing species, q={q}")
        for mode in MODES:
            errors = report["failed_z"][mode][charge]
            require(set(errors) <= allowed-set(missing) and errors == sorted(set(errors)),
                    f"error list {mode}, q={q}")
            v = scores[mode]
            require(v["exact"]+len(errors) == scores["compared"] and
                    len(errors) <= v["moved"] <= len(errors)*v["max"], f"score {mode} q={q}")
    neutral = report["scores"]["0"]
    require(neutral["fixed"]["exact"] <= report["limits"]["neutral"]["nested"],
            "fixed exceeds ceiling")
    require(neutral["relaxed"]["exact"] <= report["neutral_pair_limit"]["max_exact"],
            "pair rule exceeds ceiling")
    require(set(report["energy_flags"]) == set(map(str, range(1, LIMIT+1))) and
            set(report["energy_flags"].values()) <= {"plain", "estimate", "theory"},
            "energy metadata")
    require(report["readout"]["metrics"]["relaxed_9"]["count"] ==
            sum(v == "plain" for v in report["energy_flags"].values()), "training sample")
    table = list(csv.DictReader(io.StringIO(rows)))
    require(report["peaks"] == summarize(table), "inconsistent peak totals")
    expected = list(peak_rows({}))
    require(len(expected) == len(table), "peak window count")
    for a, b in zip(table, expected):
        for key in ("stage", "q", "first_z", "last_z", "default_n", "proposed_n"):
            require(a[key] == str(b[key]), "peak window "+key)
        z, n = a["peak_z"], a["peak_n"]
        if z:
            require(list(map(int, n.split("|"))) ==
                    [int(i)-b["q"] for i in z.split("|")], "peak position")
        complete = int(a["compared"]) == b["last_z"]-b["first_z"]+1
        for key in ("default", "proposed"):
            grade = ("incomplete" if not complete else "miss" if a[key+"_n"] not in n.split("|")
                     else "tie" if "|" in n else "hit")
            require(grade == a[key+"_result"], "peak grade")


def saved():
    report = json.loads(SUMMARY.read_text(encoding="utf8"))
    rows = PEAKS.read_text(encoding="utf8")
    audit(report, rows)
    return report, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--directory", help="NIST ASD exports named as in sources.md")
    source.add_argument("--fetch", action="store_true", help="query NIST ASD over HTTPS")
    parser.add_argument("--write", action="store_true", help="replace derived summaries")
    args = parser.parse_args()
    if args.directory or args.fetch:
        report, rows = build(*read(args.directory, fetch=args.fetch))
        audit(report, rows)
        if args.write:
            SUMMARY.write_text(json.dumps(report, ensure_ascii=False, indent=2, sort_keys=True)
                               +"\n", encoding="utf8")
            PEAKS.write_text(rows, encoding="utf8")
        else:
            old, old_rows = saved()
            if report["inputs_sha256"] != old["inputs_sha256"]:
                print("Input bytes changed. Check the ASD release and export format.")
            different = {k for k in set(old) | set(report) if k != "inputs_sha256"
                         and old.get(k) != report.get(k)}
            if rows != old_rows:
                different.add(PEAKS.name)
            if different:
                raise SystemExit("Recalculation differs in "+", ".join(sorted(different)))
            print("Recalculated from source, all derived values agree.")
    else:
        if args.write:
            parser.error("--write requires --directory DIR or --fetch")
        report, rows = saved()
        print("Saved summary is internally consistent. No source replay.")
    print("q  compared  fixed  screened  relaxed")
    for q in map(str, range(9)):
        v = report["scores"][q]
        print(q, v["compared"], *(v[m]["exact"] for m in MODES), sep="\t")
    for name, result in report["peaks"].items():
        print(name, result)


if __name__ == "__main__":
    main()
