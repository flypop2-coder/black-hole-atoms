# SPDX-License-Identifier: Apache-2.0
"""Build the 118-element joined view and offline experiment from checked tables."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORDINALS = "一二三四五六七"
KIND = {"fixed":"初排固定","necessary":"必要约束","implied":"约束推出"}


def text(name):
    return (HERE/name).read_text(encoding="utf8")


def fingerprint():
    """Independent classification at every slider tick via rational intervals."""
    labels = sorted((int(r["z"]),int(r["a"]),int(r["lower"]),int(r["upper"]))
                    for r in rows("enclosures.csv") if r["year"]=="2026")
    tick = 100000
    # Codes parallel the displayed mass numbers in increasing Z,A order.
    states = [bytearray(len(labels)) for _ in range(13001)]
    for j,(z,a,lo,hi) in enumerate(labels):
        left = (F((2*z-1)**2,4)-F(1,8))*tick**3
        right = (F((2*z+1)**2,4)-F(1,8))*tick**3
        # Include ties for the possible set. Exclude them for certain hits.
        for value,low,high in ((2,ceil(left/hi**2),floor(right/lo**2)),
                               (1,floor(left/lo**2)+1,ceil(right/hi**2)-1)):
            for k in range(max(14000,low),min(high,27000)+1):
                states[k-14000][j] = value
    return sha256(b"".join(states)).hexdigest()


def rows(name):
    with (HERE/name).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def join():
    stable = {}
    for d in rows("enclosures.csv"):
        if d["year"]=="2026":
            stable.setdefault(int(d["z"]),[]).append(
                [int(d["a"]),int(d["lower"]),int(d["upper"])])
    data = []
    for e,m,c,r,k,i in zip(rows("../elements/atlas.csv"),rows("mass-atlas.csv"),
            rows("neutral.csv"),rows("resonance.csv"),rows("tracking.csv"),
            rows("isobars.csv"),strict=True):
        z = int(e["z"])
        if z!=len(data)+1 or any(p["symbol"]!=e["symbol"] or p["z"]!=e["z"]
                                 for p in (m,c,r,k,i)):
            raise ValueError(z)
        values = stable.get(z,[])
        if [a for a,_,_ in values]!=list(map(int,m["stable_A"].split())):
            raise ValueError("mass labels do not agree")
        data.append(dict(z=z,s=e["symbol"],zh=e["chinese"],period=int(e["period"]),
                         x=int(e["column"]),y=int(e["row"]),c=c["fitted"],
                         old=c["previous"],gap=c["normalized_gap"],alt=c["when_removed"],
                         kind=c["basis"],term=c["term"],m=values,
                         at16=m["candidate_A"].split(),estimate=m["flagged_A"].split(),
                         paired=i["base_match_A"].split(), rotor=i["rotor_match_A"].split(),
                         u=[r["u_lower"],r["u_upper"]],spin=k["tracking_spin_center"]))
    if len(data)!=118 or sum(len(r["m"]) for r in data)!=250:
        raise ArithmeticError("join failed")
    return data


def line(d):
    required = KIND[d["kind"]] if d["z"]<=108 else "未计分"
    pair = " / ".join([d["old"],d["c"]]) if d["c"]!=d["old"] else d["c"]
    m = "、".join(a+("†" if a in d["estimate"] else "") for a in d["at16"])
    matches = {int(a) for a in d["at16"]}
    stable = "、".join("**"+str(a)+"**" if a in matches else str(a) for a,_,_ in d["m"])
    return (f'| {d["z"]} | {d["s"]} {d["zh"]} | {pair} | {required} | {m or "无"} | '
            f'{stable or "—"} |')


def manual(data):
    out = ["# 从氢到鿫的两种逐项检验","",
           "[结论总览](README.md) · [原来的逐元素物性与成键说明](../elements/atlas.md) · "
           "[新占用式](exceptions.md) · [质量反例](masses.md) · [离线实验源码](index.html)","",
           "左半表给定 Z，求中性占用。右半表给定中性原子质量，反过来猜 Z。"
           "**两个方向必须分开判断。** 例如氧左边正确，右边没有一种标稳定的氧落入所选窗口。","",
           "- 占用只有一项时新旧相同。两项时斜线前是旧版，后面是修正结果。"
           "必要约束表示删掉它就能换一组系数把它改掉。约束推出表示在选定的公式族内，"
           "26 个必要元素的条件就能保证这项。初排固定的项无需重排。","",
           "- 前 108 行参与过拟合。109 至 118 号只有外推，不添入 NIST 分母。"
           "Ds 和 Rg 的不同公开指派见[超重元素对照](exceptions.md#五-另十项究竟有多确定)。","",
           "- 质量列用 AME2026 的中性原子质量，固定 k = 0.16、b = 1/8，"
           "列出能把序号猜对的质量数 A。† 表示该质量带估计号。末列按 NUBASE2026 "
           "的基态稳定标记列 A，**加粗表示恰好猜对**，破折号表示没有此类目标。"
           "质量数只是核素名，计算用实际质量数值。","",
           " · ".join(f"[第{n}周期](#第{n}周期)" for n in ORDINALS)]
    for j,name in enumerate(ORDINALS,1):
        out += ["",f"## 第{name}周期","",
                "| Z | 元素 | 中性占用 | 依据 | 该参数下序号相符的 A | 稳定基态的 A |",
                "|---:|---|---|---|---|---|"]
        out.extend(line(d) for d in data if d["period"]==j)
    out += ["","[核数据文献及筛选方法](masses.md#数据与复核) · [占用表](neutral.csv) · "
            "[质量表](mass-atlas.csv) · [相同质量数下的核模型](isobars.csv) · [复算](reproduce.md)"]
    return "\n".join(out)+"\n"


def build():
    dataset = join()
    payload = json.dumps(dataset,ensure_ascii=False,separators=(",",":")).replace("<",r"\u003c")
    page = text("page.html").replace("@@DATA@@",payload).replace("@@RULES@@",text("solver.js"))
    return {"catalogue.md":manual(dataset),"index.html":page}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    opt = parser.add_mutually_exclusive_group(required=True)
    opt.add_argument("--write",action="store_true")
    opt.add_argument("--check",action="store_true")
    args = parser.parse_args()
    for name,content in build().items():
        if args.write:
            (HERE/name).write_text(content,encoding="utf8")
        if text(name)!=content:
            raise SystemExit("stale file "+name)
        print("Checked",name)
