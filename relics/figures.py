# SPDX-License-Identifier: Apache-2.0
"""Rebuild the three SVG figures from model outputs, no graphics packages."""
from __future__ import annotations

import argparse
import math
from pathlib import Path
from xml.sax.saxutils import escape

from lattice import competitors
from model import next_mass
from storage import stationary, log_startup, log_lifetime

TEXT, DIM, GRID = "#edf5fa", "#b5c9d9", "#335069"
COOL, WARM, PAPER = "#69ddd0", "#ffba78", "#0b1e30"


def head(title, desc, h):
    return [f'''<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="{h}"
 viewBox="0 0 1080 {h}" role="img" aria-labelledby="title desc">
<title id="title">{escape(title)}</title><desc id="desc">{escape(desc)}</desc>
<style>text{{font-family:"PingFang SC","Noto Sans CJK SC","Microsoft YaHei",sans-serif;
font-variant-numeric:tabular-nums}}</style>
<rect width="1080" height="{h}" rx="18" fill="{PAPER}"/>''',
            label(36, 49, title, 27, bold=True)]


def label(x, y, value, size=19, color=TEXT, align="start", bold=False):
    weight = 600 if bold else 400
    return (f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{align}" font-size="{size}"'
            f' font-weight="{weight}" fill="{color}">{escape(str(value))}</text>')


def line(x, y, u, v, color=GRID, width=1, dash=""):
    style = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {v:.2f}" '
            f'stroke="{color}" stroke-width="{width}"{style}/>')


def disk(x, y, r, color):
    return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>'


def curve(path, color, dash=""):
    coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in path)
    style = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="3.4"'
            f' stroke-linejoin="round" stroke-linecap="round"{style}/>')


def end(parts):
    return "\n".join([*parts, "</svg>", ""])


def balance():
    parts = head("两边的方向可以抵消，留下的记录仍然相加",
                 "中心发出一千次，两端各距两格时接通总数约三百一十四，净方向为零。"
                 "右邻格加入接收者以后，远端分项反号。", 535)
    parts += [label(1042, 46, "中心发出 1,000 次  ·  无损传递", 17, DIM, "end"),
              line(36, 71, 1044, 71)]
    for x, title in ((36, "接收者的位置"), (414, "相对中心的格数"),
                     (752, "期望接通数"), (1010, "向右的净改写量")):
        parts.append(label(x, 107, title, 18, DIM,
                           "start" if x == 36 else "middle" if x == 414 else "end"))
    for j in range(-2, 3):
        parts.append(label(414+j*81, 139, f"{j:+d}".replace("-", "−") if j else "0",
                           16, DIM, "middle"))
    for i, (title, sites) in enumerate([("仅右侧", (2,)), ("左右对称", (-2, 2)),
                                         ("右侧增加近邻", (1, 2))]):
        y = 183+i*95
        data = competitors([((x, 0, 0), 1) for x in sites])
        total = 1000*sum(row.hit for row in data)
        net = 1000*sum(row.first[0] for row in data)
        parts += [label(36, y+7, title, 20), line(237, y, 591, y, GRID, 2)]
        for j in range(-2, 3):
            x = 414+81*j
            parts.append(disk(x, y, 5, "#5b778a"))
            if j == 0 or j in sites:
                color = WARM if j == 0 else COOL
                parts += [disk(x, y, 18, color), label(x, y+6, "发" if j == 0 else "收",
                                                      16, PAPER, "middle", True)]
        parts.append(label(752, y+9, f"{total:.2f}", 27, TEXT, "end", True))
        amount = "0" if abs(net) < 1e-10 else f"{net:+.2f}"
        parts.append(label(1010, y+9, amount, 27, WARM, "end", True))
        parts.append(line(36, y+47, 1044, y+47))
    parts += [label(36, 462, "最后一行", 18, WARM, bold=True),
              label(143, 462, "近邻贡献 +141.67，远端贡献 −9.65。先向右走的消息都在近处被接收。", 19),
              label(36, 501, "每份成功消息按第一步方向改写 1 单位。右正左负。这里比较期望值，单次结果会波动。", 17, DIM)]
    return end(parts)


def feedback():
    parts = head("同一环境，两种长期响应",
                 "起点在零点二五两侧各差千分之一。五十次更新内，两条轨迹趋向不同的稳定值。",
                 516)
    parts += [label(1040, 46, "发出与接收同时饱和   ·   a = 0.05    z = 5", 17, DIM, "end"),
              line(36, 70, 1044, 70), label(38, 102, "每端的总记录数  /  参考值", 17, DIM)]
    x = lambda i: 104+i*14.5
    y = lambda v: 416-286*math.log(v/.05)/math.log(60)
    for v in (.05, .1, .25, .5, 1, 2, 3):
        parts.append(line(103, y(v), 850, y(v), GRID if v != .25 else "#98afc0",
                          1, "4 5" if v == .25 else ""))
        parts.append(label(88, y(v)+6, f"{v:g}", 17, DIM, "end"))
    for t in range(0, 51, 10):
        parts.append(label(x(t), 445, t, 17, DIM, "middle"))
    for start, color, dash in ((.251, COOL, ""), (.249, WARM, "9 5")):
        values = [start]
        for i in range(50):
            values.append(next_mass(values[-1], .05, 5))
        parts.append(curve([(x(i), y(v)) for i, v in enumerate(values)], color, dash))
        parts += [disk(x(50), y(values[-1]), 5, color),
                  label(865, y(values[-1])+6, f"趋向 {values[-1]:.5f}", 19, color, bold=True)]
    parts += [label(137, y(.25)-28, "起点 0.251", 18, COOL),
              label(137, y(.25)+44, "起点 0.249", 18, WARM),
              label(865, y(.25)+6, "不稳定点 0.25", 18, DIM),
              label(830, 479, "更新轮次", 17, DIM, "end"),
              label(36, 482, "纵轴按相同比例等距。两条轨迹只改变初始记录数。", 17, DIM)]
    return end(parts)


def scientific(value):
    exponent = math.floor(value/math.log(10))
    superscript = str(exponent).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{math.exp(value-exponent*math.log(10)):.2f} × 10{superscript}"


def storage():
    parts = head("每端只留一份记录，长期更常处在哪一侧？",
                 "一百个可复用位置，增益五时通常接近空置，增益九时常有八十余个位置被占用。",
                 538)
    parts += [label(1040, 46, "100 个位置   ·   有限数量的稳态分布", 17, DIM, "end"),
              line(36, 70, 1044, 70), label(36, 106, "长期处在该占用数的概率", 18, DIM),
              label(722, 106, "首次到达的平均时间", 18, DIM), line(682, 94, 682, 446)]
    x = lambda i: 101+5.38*i
    y = lambda v: 140-12*math.log10(v)
    for j, name in enumerate(("1", "10⁻⁴", "10⁻⁸", "10⁻¹²", "10⁻¹⁶", "10⁻²⁰", "10⁻²⁴")):
        yy = 140+48*j
        parts += [label(86, yy+6, name, 16, DIM, "end"), line(101, yy, 639, yy)]
    for i in range(0, 101, 20):
        parts.append(label(x(i), 455, i, 16, DIM, "middle"))
    for z, color, dash, top in [(5, WARM, "8 5", 153), (9, COOL, "", 314)]:
        p = stationary(100, .01, z)
        parts.append(curve([(x(i), y(v)) for i, v in enumerate(p)], color, dash))
        mode = p.index(max(p))
        parts.append(disk(x(mode), y(p[mode]), 5, color))
        target = round(50*(1+math.sqrt(1-4/z)))
        a = log_startup(100, target, z, .01)
        b = log_lifetime(100, target, z, .01)
        parts += [line(721, top-7, 764, top-7, color, 3, dash),
                  label(778, top, f"增益 {z}    目标 {target} 个", 19, color, bold=True),
                  label(722, top+41, "从 0 到目标", 17, DIM),
                  label(1040, top+41, scientific(a), 20, TEXT, "end"),
                  label(722, top+78, "从目标回到 0", 17, DIM),
                  label(1040, top+78, scientific(b), 20, TEXT, "end")]
    parts += [line(722, 265, 1040, 265),
              label(125, 147, "增益 5", 17, WARM, bold=True),
              label(552, 145, "增益 9", 17, COOL, "end", True),
              label(370, 487, "占用的位置数", 17, DIM, "middle"),
              label(722, 440, "时间单位为一份记录的平均寿命。", 17, DIM),
              label(370, 518, "纵轴为对数刻度，每向下一格概率缩小一万倍。", 16, DIM, "middle")]
    return end(parts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify committed figures")
    args = parser.parse_args()
    for render in (balance, feedback, storage):
        path = Path(__file__).with_name(render.__name__+".svg")
        svg = render()
        if args.check:
            if path.read_text(encoding="utf-8") != svg:
                raise SystemExit(f"stale {path.name}")
        else:
            path.write_text(svg, encoding="utf-8")
        print(path.name)
