# SPDX-License-Identifier: Apache-2.0
"""Build the two static research figures from the model and its CSV output."""
import argparse
import csv
from html import escape
from itertools import combinations
from math import cos, sin, sqrt
from pathlib import Path

import coexist
import exact
import simplex

ROOT = Path(__file__).resolve().parent
BG = "#0a1c2c"
WHITE = "#f0f7fb"
MUTED = "#b6cbd9"
LINE = "#30485b"
BLUE = "#65b9fa"
GREEN = "#65e3ca"
GOLD = "#ffc171"
CORAL = "#ff937f"


class Figure:
    def __init__(self, height, title, description):
        self.lines = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="{height}" '
                      f'viewBox="0 0 1080 {height}" role="img" aria-labelledby="title desc">',
                      f'<title id="title">{escape(title)}</title>',
                      f'<desc id="desc">{escape(description)}</desc>',
                      '<style>text{font-family:"PingFang SC","Noto Sans CJK SC","Microsoft YaHei",'
                      'sans-serif;font-variant-numeric:tabular-nums}</style>',
                      f'<rect width="1080" height="{height}" fill="{BG}" rx="16"/>']

    def label(self, x, y, text, size=20, color=MUTED, anchor="start", weight=400):
        self.lines.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '
                          f'font-weight="{weight}" fill="{color}" text-anchor="{anchor}">'
                          f'{escape(text)}</text>')

    def path(self, points, color=LINE, width=1.5, dash="", opacity=1.):
        line = "M"+" L".join(f"{x:.2f} {y:.2f}" for x, y in points)
        self.lines.append(f'<path d="{line}" stroke="{color}" fill="none" stroke-width="{width}" '
                          f'stroke-linecap="round" stroke-linejoin="round" opacity="{opacity}"'
                          + (f' stroke-dasharray="{dash}"' if dash else "")+'/>')

    def disk(self, x, y, radius, color, stroke="none", width=1):
        self.lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius:.2f}" fill="{color}" '
                          f'stroke="{stroke}" stroke-width="{width}"/>')

    def rectangle(self, x, y, width, height, color, opacity=1.):
        self.lines.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" '
                          f'height="{height:.2f}" fill="{color}" opacity="{opacity}"/>')

    def finish(self):
        return "\n".join(self.lines+["</svg>", ""])


def body(fig, points, group, cx, cy, scale, az, tilt, tetra):
    coords = []
    for x, y, z in points:
        q = sin(az)*x+cos(az)*y
        u, v = cos(az)*x-sin(az)*y, cos(tilt)*z-sin(tilt)*q
        coords.append((cx+scale*u, cy-scale*v, cos(tilt)*q+sin(tilt)*z))
    for i, j in combinations(range(5), 2):
        if not tetra and i == 3 and j == 4:
            continue
        link = tetra and i == 0
        a, b = coords[i], coords[j]
        rear = a[2]+b[2] < -.12
        fig.path([a[:2], b[:2]], GOLD if link else BLUE, 2.6 if link else 1.8,
                 "5 6" if rear and not link else "", .52 if rear else .89)
    for i in sorted(range(5), key=lambda j: coords[j][2]):
        x, y, depth = coords[i]
        r = (13.8 if i in group else 11.2)+1.5*depth
        color = GOLD if i in group else GREEN
        fig.disk(x, y, r+5, BG)
        fig.disk(x, y, r+2, BG, color, 1.4)
        fig.disk(x, y, r-2, color)
        fig.disk(x, y, r*.55, BG)


def growth(fig, data, top, upper, names):
    left, right = 450, 890
    lo = .86
    def xx(t):
        return left+float(t)*(right-left)/60
    def yy(val):
        return top+142*(upper-float(val))/(upper-lo)
    for level in ([1., 1.3, 1.6] if upper > 1.5 else [.9, 1., 1.1, 1.2]):
        y = yy(level)
        fig.path([(left, y), (right, y)], LINE, 1.3)
        fig.label(left-15, y+6, f"{level:.1f}", 17, MUTED, "end")
    for t in range(0, 61, 15):
        fig.path([(xx(t), top), (xx(t), top+142)], LINE, 1)
        fig.label(xx(t), top+166, str(t), 17, MUTED, "middle")
    for field, name, col in names:
        path = [(xx(row["time"]), yy(row[field])) for row in data]
        fig.path(path, col, 3.6)
        x, y = path[-1]
        fig.disk(x, y, 5., col)
        fig.label(x+19, y+6, f"{name}   {float(data[-1][field]):.3f}", 19, col, weight=600)


def shapes():
    f = Figure(648, "五个单元，两种局部稳定的排列",
               "左侧为平衡几何示意，右侧是从相同惯性出发的连续平均方程数值解。"
               "初始半高为零点三和零点零一时，分别接近四面体加中心与三角双锥。")
    f.label(36, 52, "五个单元，两种局部稳定的排列", 29, WHITE, weight=600)
    f.label(1043, 50, "同一组参数   ·   初始惯性均为 1", 19, MUTED, "end")
    f.path([(34, 78), (1046, 78)])
    f.path([(374, 98), (374, 582)])
    f.path([(34, 337), (1046, 337)])
    f.label(36, 118, "A    正四面体与中心", 21, WHITE, weight=600)
    f.label(36, 376, "B    三角双锥", 21, WHITE, weight=600)
    with (ROOT/"joint.csv").open(encoding="utf8") as fp:
        rows = list(csv.DictReader(fp))
    p = simplex.regular(4, 5/3)
    r = simplex.radius(4, 5/3)
    body(f, [tuple(v/r for v in q) for q in p], [0], 195, 225, 105, .10, .43, True)
    points, _ = coexist.symmetric(coexist.locate())
    body(f, [tuple(map(float, p)) for p in points], [3, 4], 196, 483, 112, .47, .40, False)
    for z, top, maximum, labels in [
        (.3, 146, 1.72, [("m0", "中心", GOLD), ("m1", "近邻", GREEN)]),
        (.01, 404, 1.34, [("m2", "极点", GOLD), ("m0", "赤道", GREEN)])]:
        data = [v for v in rows if float(v["height"]) == z and int(v["time"]) <= 60]
        f.label(416, top-28, f"初始半高 {z:.2f}    /    惯性随时间的变化", 20, WHITE)
        growth(f, data, top, maximum, labels)
    f.path([(34, 594), (1046, 594)])
    f.label(36, 628, "左图为平衡位置投影。右图各选两个单元，标出第 60 个时间单位的惯性。", 18)
    f.label(1043, 628, "ρ = 0.25", 19, WHITE, "end")
    return f.finish()


def windows():
    f = Figure(548, "固定惯性时的回复区间",
               "三种构型共同恢复要求中心与外点的惯性之比约在 0.397 和 0.682 之间。"
               "四面体在约 0.807 至 1.389 之间有三个增长方向。")
    f.label(36, 49, "中心惯性怎样影响构型的稳定性", 27, WHITE, weight=600)
    f.label(1042, 47, "μ = 中心惯性 ÷ 一个近邻的惯性", 19, MUTED, "end")
    f.path([(34, 72), (1046, 72)])
    lo, hi = .25, 2.4
    a, b = (69+sqrt(9849))/424, (23+sqrt(833))/76
    p, q = float(sum(exact.LOW)/2), float(sum(exact.HIGH)/2)
    def xx(u):
        return 190+823*(u-lo)/(hi-lo)
    def yy(v):
        return 318-v*385

    f.label(36, 134, "三种都回复", 20, WHITE)
    f.label(36, 204, "四面体回复", 20, WHITE)
    for y, col, strips in [(128, BLUE, [(a, b)]), (198, GREEN, [(lo, p), (q, hi)])]:
        for left, right in strips:
            f.path([(xx(left), y), (xx(right), y)], col, 8)
            for z in (left, right):
                if lo < z < hi:
                    f.disk(xx(z), y, 6., BG, col, 2.5)
                    f.label(xx(z), y-16, f"{z:.4f}", 18, col, "middle", 600)
    f.label(390, 135, "直线、正三角形、正四面体同时满足", 18)
    f.label(xx((p+q)/2), 205, "三种形变放大", 18, CORAL, "middle")
    f.path([(34, 231), (1046, 231)])
    f.label(36, 266, "正四面体的最大形变特征值", 20, WHITE, weight=600)
    f.label(1043, 266, "取所有非旋转特征值中的最大值", 17, MUTED, "end")
    f.rectangle(xx(p), 282, xx(q)-xx(p), 188, CORAL, .085)
    f.label(36, 309, "放大", 18, CORAL)
    f.label(36, 360, "回复", 18, GREEN)
    for z in (0., -.2, -.4):
        f.path([(xx(lo), yy(z)), (xx(hi), yy(z))], MUTED if z == 0 else LINE, 1.2)
        f.label(166, yy(z)+6, str(z).replace("-", "−"), 17, MUTED, "end")
    for left, right, col in [(lo, p, GREEN), (p, q, CORAL), (q, hi, GREEN)]:
        pts = []
        for i in range(81):
            u = left+(right-left)*i/80
            v = max(t.value.real for t in simplex.modes(4, u) if t.kind != "rotation")
            pts.append((xx(u), yy(v)))
        f.path(pts, col, 3.7)
    for z in (p, q):
        f.path([(xx(z), 287), (xx(z), 478)], CORAL, 1.2, "4 6", .75)
        f.disk(xx(z), yy(0.), 4.8, BG, CORAL, 2)
    for u in (.5, 1., 5/3):
        v = max(t.value.real for t in simplex.modes(4, u) if t.kind != "rotation")
        x, y = xx(u), yy(v)
        col = CORAL if v > 0 else GREEN
        f.disk(x, y, 5.5, col, BG, 2.)
        f.label(x, y+36 if v < 0 else y-11, f"{v:+.4f}".replace("-", "−"), 18, col, "middle")
    for u, label in [(lo, "0.25"), (.5, "0.5"), (1., "1"), (5/3, "5/3"), (2., "2"), (hi, "2.4")]:
        x = xx(u)
        f.label(x, 521, label, 18, WHITE, "middle")
    f.label(36, 521, "惯性比 μ", 18, WHITE)
    return f.finish()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, source in [("shapes.svg", shapes), ("windows.svg", windows)]:
        path = ROOT/name
        result = source()
        if args.check:
            if path.read_text(encoding="utf8") != result:
                raise SystemExit(f"stale figure: {name}")
        else:
            path.write_text(result, encoding="utf8")
        print(name)
