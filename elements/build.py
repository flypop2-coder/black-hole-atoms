# SPDX-License-Identifier: Apache-2.0
"""Generate 118 readings, a compact table and a standalone page, offline."""
from __future__ import annotations

import argparse
import csv
import io
import json

from contact import GAS, LIQUID, ZH, energies, winner
from compare import ENDS, MODES, ROOT, saved
from model import key, occupancy, sectors
from readout import estimate, period
from reference import names
from turning import predict

SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
ORD = "一二三四五六七"


def short(state):
    return " ".join(band + str(state[band]).translate(SUPERSCRIPT)
                    for band in sorted(state, key=key))


def position(z):
    t = period(z)
    n = z - ([0]+ENDS)[t-1]
    length = ENDS[t-1]-([0]+ENDS)[t-1]
    if length == 32 and 3 <= n <= 17:
        return t+2, n
    return t, (n if n == 1 or n == 2 and length > 2 else 18-length+n)


def comparison(report, z, mode="relaxed", q=0, field="state"):
    charge = str(q)
    if z <= q or z > 108 or z in report["scores"][charge]["missing"]:
        return None
    if field == "state":
        return z not in report["failed_z"][mode][charge]
    data = report["turning"][mode][charge]
    if z in data["excluded"]["j" if field == "j" else "ls"]:
        return None
    return z not in data["failed_z"][field]


def records(report):
    rows = names()
    with (ROOT/"notes.tsv").open(encoding="utf8", newline="") as f:
        notes = list(csv.DictReader(f, delimiter="\t"))
    if [n["symbol"] for n in notes] != [v["symbol"] for v in rows.values()]:
        raise ValueError("element notes are not in order")
    for z, e in rows.items():
        t = period(z)
        y, x = position(z)
        base = ([0]+ENDS)[t-1]
        prefix = "["+rows[base]["symbol"]+"] " if base else ""
        fixed = occupancy(z, mode="fixed")
        state = occupancy(z)
        term = predict(state)
        n = notes[z-1]
        if not n["reading"] or not n["limit"] or "|" in n["reading"]+n["limit"]:
            raise ValueError(n)
        costs = energies(z)
        benchmark = ("气" if z in GAS else "液" if z in LIQUID else "固") if z <= 86 else ""
        src = f'https://periodic-table.rsc.org/element/{z}/{e["english"].lower()}'
        yield {
            "z": z, "symbol": e["symbol"], "chinese": e["chinese"], "english": e["english"],
            "period": t, "row": y, "column": x, "base": base,
            "fixed": short(fixed), "relaxed": short(state),
            "abbreviated": prefix+short(state-occupancy(base)),
            "transfer": (short(fixed-state)+" → "+short(state-fixed)) if fixed != state else "",
            "layers": " ".join(map(str, sectors(state))),
            "excess": term.multiplicity-1, "term": term.label(),
            "configuration_match": comparison(report, z),
            "term_match": comparison(report, z, field="joint"),
            "j_match": comparison(report, z, field="j"),
            "estimate_eV": f"{estimate(z, report):.2f}" if z <= 108 else "",
            "ie_fold_scored": report["energy_flags"].get(str(z)) == "plain" if z <= 108 else None,
            "contact": ZH[winner(costs)], "pair_cost": f"{costs[1]:.4f}",
            "chain_cost": f"{costs[2]:.4f}", "standard_state": benchmark,
            "reading": n["reading"], "limit": n["limit"], "rsc": src,
        }


def csv_table(data):
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return output.getvalue()


def atlas(data):
    headings = ["第"+ord_+"周期" for ord_ in ORD]
    body = ["""# 一个黑洞怎样对应一个元素

[专题入口](README.md) · [36 页中文图册](../output/pdf/black-hole-atoms-118-zh.pdf) · [规则与推导](mechanism.md) · [角动量与物态](properties.md) · [检验记录](checks.md) · [数据来源](sources.md) · [完整 CSV](atlas.csv)

假定上代的一个黑洞整体成为一个原子。沿它的外部绕一圈，场的相位转过多少个完整周期，就给这个黑洞一个整数标记 Z。中性时有同样多份向外抵消的记录。每加一份都要找一个独立的位置，有时前面的记录也要重排。下表逐一追问，**从氢的第一份起，下一份会改变什么**。每一位对应的转动时间比见[形成区间](formation.md)和[数值表](formation.csv)。

这里假设这种标记能对应今天的原子序数。现实中，原子序数指核内质子数。没有测到黑洞具有这套记录，也没有证明下一代会重复本代的元素表。

""", " · ".join(f"[{s}](#{s})" for s in headings), """

![118 个中性单元的模型占用与参考指派的核对结果](periodic.svg)

### 怎么读

- **方括号**省去上一周期末的完整背景。例如 [Ne] 表示前十份占用。上标是份数。带箭头的第二行说明相对固定次序，哪一份被改放到了哪里。
- **净差**是两种环流次序尽量同向后相差的份数，不等于电荷。下方列出按此规则推演的光谱项，末数是总角动量 J，° 标出奇宇称。比如氧的 3P 2 表示三重 P 项、J = 2。
- **核对**按“完整占用 / 完整光谱项”排列。✓ 表示与 [NIST ASD](https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html) 相应指派逐项相同，× 表示有差异，— 表示不评分。有些指派依赖理论。铅和第 106 至 108 号没有直接可比的完整 LS 项，这里单独列 J。
- **连接与物态**的上行比较分离、成对、长链三种情况的模型代价，只取其中最低者。下行是 [PubChem 标准态](https://pubchem.ncbi.nlm.nih.gov/ptable/)的现实标签，统一比较至第 86 号。形状和物态是两个层次，[直接由前者判定气体会失败](properties.md#气体判据的上限)。
- **元素名**链接到英国皇家化学学会的独立资料。右栏提及的常见氧化态是现实对照。形式氧化态不能等同于抽空孤立单元的记录数。第 109 至 118 号的占用只作推演，另见[超重元素来源分歧](sources.md#超重元素)。
- 每条说明从中性、孤立的单元出发。文中的“允许”“候选”要再加相邻单元的作用才能成为化学预报。表里的先后代表比较不同 Z，不代表同一个黑洞靠增加一份外部记录就会变成另一个元素。

"""]
    for t, heading in enumerate(headings, 1):
        group = [e for e in data if e["period"] == t]
        body.extend([f"## {heading}\n\n",
                     f'{group[0]["z"]} 至 {group[-1]["z"]} 号，共 {len(group)} 个位置。'
                     f'占用核对 {sum(e["configuration_match"] is True for e in group)} / '
                     f'{sum(e["configuration_match"] is not None for e in group)}。\n\n',
                     "| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |\n",
                     "|---|---|---|---|---|---|---|\n"])
        for e in group:
            def mark(value):
                return {None: "—", True: "✓", False: "×"}[value]
            moved = "<br>"+e["transfer"] if e["transfer"] else ""
            verify = mark(e["configuration_match"])+" / "+mark(e["term_match"])
            if e["term_match"] is None and e["j_match"] is not None:
                verify += "<br>J "+mark(e["j_match"])
            body.append(f'| {e["z"]} [{e["symbol"]} {e["chinese"]}]({e["rsc"]}) '
                        f'| {e["abbreviated"]}{moved} | {e["excess"]}<br>{e["term"]} '
                        f'| {verify} | {e["contact"]}<br>{e["standard_state"] or "—"} '
                        f'| {e["reading"]} | {e["limit"]} |\n')
        body.append("\n")
    body.append("若某些新元素的汉字无法显示，可按符号或序数辨认。"
                "[怎么看 119 以后的排序](mechanism.md#第八周期的岔路) · [回到专题入口](README.md)\n")
    return "".join(body)


def periodic(data):
    # Fixed geometry for a repository figure. Text remains selectable.
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 918" role="img" '
           'aria-labelledby="title desc">',
           '<title id="title">中性单元的 118 个位置</title>',
           '<desc id="desc">绿色 95 项占用相符。橙色斜线 13 项未符。'
           '灰色虚框 10 项未计分。另有逐项文字版。</desc>',
           '<rect width="1440" height="918" rx="20" fill="#faf9f5"/>',
           '<g font-family="Arial, PingFang SC, Microsoft YaHei, Noto Sans CJK SC, sans-serif">']
    def label(x, y, value, size=20, color="#4b5c62", weight=400, anchor="start"):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{weight}" '
                   f'font-size="{size}" fill="{color}">{value}</text>')

    label(43, 54, "一个黑洞，多少种外部排布？", 34, "#17313a", 650)
    label(1394, 52, "中性占用   /   与 NIST ASD 的逐项比较", 21, anchor="end")
    out.append('<path d="M44 80H1396" stroke="#c7cfcc"/>')
    palette = {True: ("#dbefe8", "#124e48", "#bdded1"),
               False: ("#ffe0c5", "#8b340d", "#d87737"),
               None: ("#ebedf1", "#4d5262", "#838b9a")}

    def cell(x, y, flag, w=70, h=72):
        fill, text, edge = palette[flag]
        dash = ' stroke-dasharray="6 4"' if flag is None else ""
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="7" '
                   f'fill="{fill}" stroke="{edge}" stroke-width="1.6"{dash}/>')
        if flag is False:
            out.append(f'<path d="M{x+w-15} {y+6}l9 9 M{x+w-6} {y+6}l-9 9" '
                       f'stroke="{text}" stroke-width="2.6" stroke-linecap="round"/>')
        return text

    for i, (flag, tag) in enumerate(((True, "占用相符"), (False, "占用有差异"), (None, "只作推演"))):
        x = 260+i*248
        color = cell(x, 165, flag, 32, 32)
        count = sum(1 for e in data if e["configuration_match"] is flag)
        label(x+45, 190, f"{count}  {tag}", 24, color, 600)
    label(262, 243, "每格代表一个上代黑洞。左上角的整数是模型假设的绕数。", 21, "#35555a")
    label(262, 283, "能排对占用，仍不能证明黑洞就是原子。", 21, "#35555a")
    def xy(row, col):
        return 58+(col-1)*74, 128+(row-1)*76+(30 if row >= 8 else 0)
    for col in range(1, 19):
        label(xy(1, col)[0]+35, 114, col, 18, anchor="middle")
    for i in range(1, 8):
        label(32, xy(i, 1)[1]+44, i, 20, anchor="middle")
    for i, start in enumerate((57, 89)):
        x, y = xy(i+6, 3)
        out.append(f'<rect x="{x}" y="{y}" width="70" height="72" rx="7" '
                   'fill="#f0eee6" stroke="#d8d9cb"/>')
        label(x+35, y+29, f"{start}–", 18, anchor="middle")
        label(x+35, y+54, start+14, 18, anchor="middle")
        label(x-17, xy(i+8, 3)[1]+42, ("镧系", "锕系")[i], 22, anchor="end")
    for e in data:
        x, y = xy(e["row"], e["column"])
        ink = cell(x, y, e["configuration_match"])
        label(x+7, y+21, e["z"], 17, ink)
        label(x+35, y+56, e["symbol"], 32, ink, 650, "middle")
    label(58, 885, "118 个位置   /   周期长度  2 · 8 · 8 · 18 · 18 · 32 · 32", 20)
    label(1384, 885, "flypop2-coder     /     黑洞与终局物质", 19, anchor="end")
    out.append('</g></svg>')
    return "\n".join(out)+"\n"


def page(data, report):
    raw = (ROOT/"page.html").read_text(encoding="utf8")
    payload = {
        "rows": data,
        "errors": report["failed_z"],
        "missing": {q: r["missing"] for q, r in report["scores"].items()},
        "angular": {mode: report["turning"][mode] for mode in MODES},
    }
    if raw.count("@@DATA@@") != 1 or raw.count("@@SOLVER@@") != 1:
        raise ValueError("invalid template")
    return (raw.replace("@@SOLVER@@", (ROOT/"solver.js").read_text(encoding="utf8").rstrip())
               .replace("@@DATA@@", json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
                        .replace("<", "\\u003c")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check generated files without writing")
    args = parser.parse_args()
    report, _ = saved()
    data = list(records(report))
    generated = {"atlas.csv": csv_table(data), "atlas.md": atlas(data),
                 "periodic.svg": periodic(data), "index.html": page(data, report)}
    for name, content in generated.items():
        path = ROOT/name
        if args.check:
            if not path.exists() or path.read_text(encoding="utf8") != content:
                raise SystemExit("Generated file out of date: elements/"+name)
        else:
            path.write_text(content, encoding="utf8")
    print("Checked" if args.check else "Wrote", ", ".join(generated))


if __name__ == "__main__":
    main()
