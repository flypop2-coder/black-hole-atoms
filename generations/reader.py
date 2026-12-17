# SPDX-License-Identifier: Apache-2.0
"""A4 companion to the adjacent-generation analysis. See reproduce.md for setup."""
from __future__ import annotations

import argparse
from hashlib import sha256
from html import escape
import json
from math import cos, sin, pi, sqrt
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unicodedata

import csv
from decimal import Decimal as D
from math import log10

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WORK = ROOT/"tmp"/"pdfs"
PDF = ROOT/"output"/"pdf"/"black-hole-atoms-generations-zh.pdf"
HOME = "https://github.com/flypop2-coder/black-hole-atoms"
DOC = HOME+"/blob/main/generations/"
COUNT = 16
GREEN,RUST,INK,PALE = "#006957","#ae4818","#143039","#dae7e5"


def link(name,url):
    return f'<a href="{escape(url,quote=True)}">{escape(name)}</a>'


def sources(*refs):
    return '<div class="refs">延伸阅读　'+"　·　".join(
        link(name,url if url.startswith(("http","#")) else DOC+url)
        for name,url in refs)+'</div>'


def sheet(i,group,title,lead,content,cls=""):
    start = f'<h2>{title}</h2><p class="intro">{lead}</p>' if title else ""
    return (f'<section id="p{i}" class="{cls}"><header><span>黑洞与终局物质　/　前后两代</span>'
            f'<span>{group}</span></header><main>{start}{content}</main>'
            f'<footer>{link("目录","#p2")}<span>flypop2-coder　·　2026.12</span>'
            f'<span>{i:02} / {COUNT}</span></footer></section>')


def table(headers,rows,cls=""):
    head = "".join("<th>"+str(x)+"</th>" for x in headers)
    body = "".join("<tr>"+"".join("<td>"+str(x)+"</td>" for x in row)+"</tr>" for row in rows)
    return f'<table class="{cls}"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>'


def facts(*pairs):
    return '<div class="facts">'+"".join(f"<div><b>{n}</b><span>{s}</span></div>"
                                        for n,s in pairs)+"</div>"


def figure(h,parts,note=""):
    return (f'<figure><svg viewBox="0 0 668 {h}" xmlns="http://www.w3.org/2000/svg" '
            f'font-family="Arial,PingFang SC,sans-serif">{"".join(parts)}</svg>'
            +(f'<figcaption>{note}</figcaption>' if note else "")+'</figure>')


def txt(x,y,label,size=14,col=INK,anchor="start"):
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'fill="{col}">{label}</text>')


def line(x,y,u,v,col=PALE,width=1):
    return f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{col}" stroke-width="{width}"/>'



INDEX=[
    ("前后两代宇宙","温度、黑洞的尺度与祖先的遗留"),
    ("阅读路线","可点按标题跳转"),
    ("上上上代留下多少","一份主黑洞与独立的遗留物"),
    ("无限时间之后","怎样保存，什么会消失"),
    ("热开端的计算","从一个标记的质量求温度"),
    ("把三代放在一起","同一个本代，两套相邻代数值"),
    ("常数改变了吗","尺度约定和原始场的响应"),
    ("不要混用五种温度","旧光、视界、波与新热浴"),
    ("两只钟能否对上","用数量和残留光独立推回年龄"),
    ("共同保留率的代价","多代累积与可见熵"),
    ("黑洞的大小与原子外形","氢、氧、金和全表检验"),
    ("让条件选择质量","六种取法与哈勃球计数"),
    ("原始场和自由辐射","固定质量与额外辐射两项检验"),
    ("旧光去了哪里","带能量转移的两种时钟"),
    ("算完吸收还要算发射","熵预算与辐射的必要上限"),
    ("数据与复算","来源、校准、程序和限制"),
]


def dot(x,y,r,fill,stroke="none",w=1):
    return f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{w}"/>'


def rect(x,y,width,height,col):
    return f'<rect x="{x:.3f}" y="{y}" width="{width:.3f}" height="{height}" fill="{col}"/>'


def frame(i,lead,content,*refs):
    group="遗留物" if i<5 else "热端与常数" if i<9 else "联合检验" if i<16 else "附录"
    return sheet(i,group,INDEX[i-1][0],lead,content+(sources(*refs) if refs else ""))


def eq(text):
    return f'<p class="eq">{text}</p>'


def warning(text):
    return f'<p class="warning">{text}</p>'


def paragraph(text):
    return f'<p>{text}</p>'


def nfmt(x,digits=5):
    a=D(x)
    if a==0:
        return "0"
    e=a.adjusted()
    if -2<=e<5:
        return format(a,f".{digits}g")
    return (format(a.scaleb(-e),f".{digits}g")+" × 10<sup>"+str(e)+"</sup>")


def cover():
    parts=[rect(0,0,668,356,"#102f37")]
    cols=["#71ceb5","#90cfca","#efaa76","#e1d2a5"]
    # 192 points on each side. Fractions are exact for a 50% kernel.
    for row in range(12):
        for j in range(16):
            a=16*row+j
            color=cols[0 if a<96 else 1 if a<144 else 2 if a<168 else 3]
            parts.append(dot(28+13*j,84+15*row,3.6,color))
            r=102*sqrt((a+.5)/192)
            phi=a*pi*(3-sqrt(5))
            parts.append(dot(520+r*cos(phi),167+r*sin(phi),3.7,color))
    parts.extend([line(264,166,372,166,"#b9d5cd",1.5),line(365,159,373,166,"#b9d5cd",1.5),
                  line(365,173,373,166,"#b9d5cd",1.5),txt(317,146,"交接",15,"#d7e6df","middle")])
    parts.append(dot(520,167,114,"none","#628b89",1))
    parts.extend([txt(125,40,"按来源年代排列",16,"#e8f5ed","middle"),
                  txt(520,40,"同一份总量",16,"#e8f5ed","middle")])
    for i,(x,v) in enumerate([(27,"上一代  50%"),(184,"上上代  25%"),(333,"第三代  12.5%"),(508,"更早  12.5%")]):
        parts.extend([dot(x,318,5,cols[i]),txt(x+13,323,v,15,"#e8f5ed")])
    return sheet(1,"跨代计算　/　研究读本",None,None,
        '<div class="hint">黑洞能否成为下一代宇宙的原子</div><h1>前后两代宇宙</h1>'
        '<p class="intro">温度、黑洞的尺度与祖先的遗留</p>'
        +figure(356,parts,"示意图按独立冷质量着色。取无限代、每代保留一半。点数表示份额，不代表粒子轨迹。")
        +'<h3>一份身份可以追溯多远</h3>'
        +paragraph("如果旧宇宙的一个黑洞，整体对应新宇宙的一个原子，那么更早的物质是否还在？这一册把每一份物质和每一种温度分别计算，再用两种方法计算交接时刻。")
        +warning("相邻宇宙和黑洞成为原子均为研究假说。以下数字属于指定规则下的计算。若让旧光与冷物质按同一方式完整延续，会遇到定量冲突。")
        +'<p class="note">flypop2-coder 提出假说　·　2026 年 12 月　·　含可复算数表与反例</p>',"cover")


def contents():
    rows="".join(f'<a href="#p{i}"><em>{i:02}</em><b>{title}</b><span>{short}</span></a>'
                  for i,(title,short) in enumerate(INDEX,1) if i>=3)
    return frame(2,"先看第 6 页的结果，再比较第 9 与 14 页的两只钟。点各页底部的“目录”可返回。",
                 '<div class="toc">'+rows+'</div><h3>三种不同的确定性</h3>'
                 +paragraph("<b>输入</b>　把本代观测、标尺和一组未测的传递参数写入模型。")
                 +paragraph("<b>推论</b>　求正根、总和、最大份额和必要上界。可独立复算。")
                 +paragraph("<b>待验证</b>　是否存在其他宇宙、谁携带记录、物理定律如何跨代延续。")
                 +'<p class="quote">数值相符能检验方程的实现。若两条独立推论互相矛盾，就需要指出哪一条假设必须改变。</p>',
                 ("项目首页",HOME),("完整推导","README.md"))

def heritage():
    col=[GREEN,"#6fa796","#c66d3e","#e3b478"]
    parts=[]
    for i,q in enumerate((.5,.9,.99)):
        x,y=92,17+45*i
        parts.append(txt(8,y+16,f"q = {q:.2f}",14))
        for j,p in enumerate((1-q,q*(1-q),q*q*(1-q),q**3)):
            parts.append(rect(x,y,563*p,22,col[j]))
            x+=563*p
    for j,label in enumerate(["上一代","上上代","第三代","更早各代"]):
        x=90+142*j
        parts.extend([dot(x,163,5,col[j]),txt(x+12,168,label)])
    return frame(3,"如果主黑洞已经包含一颗旧恒星的能量，就不能再把那颗恒星加一遍。先扣掉重复的谱系，再数还独立存在的冷质量。",
        '<h3>第一份取自最近一代</h3>'
        +paragraph("以主黑洞质量为一份，每多追溯一代，独立贡献就乘 q。数到 N 代的总份数是 C。若 q 小于 1，历史即使无穷长，也能得到有限总量。")
        +eq("C = 1 + q + q² + … = 1 / (1 - q)")
        +figure(181,parts,"每行宽度都是 100%。颜色对应各代在总量中的份额。")
        +table(["q","第三代单独","第三代及更早","总份数 C","覆盖 99%"],[
            (".50","12.5%","25%","2","7 代"),(".90","8.1%","81%","10","44 代"),
            (".99","0.9801%","98.01%","100","459 代"),(".999","0.0998001%","99.8001%","1,000","4,603 代")],"numbers")
        +'<h3>问第三代，还是问第三代以前的总和</h3>'
        +paragraph("第三代单独占 (1 - q)q²，在 q = 2/3 时取得最大值 4/27。第三代及更早合计占 q²。q 越接近 1，每个特定年代的占比越小，远古年代合计的比重却可以越大。")
        +warning("只算三代且 q = 1/2 时，总份数为 1.75，第三代占 1/7。若历史无限长且每代都新增一份永久不减的独立质量，部分和等于 N，没有有限的极限。"),
        ("有限和与尾项","memory.md"),("12 组参数","memory.csv"))


def lasting():
    p=[]
    for y,label in [(28,"100%"),(118,"50%"),(208,"0")]:
        p.extend([line(57,y,630,y),txt(48,y+5,label,13,INK,"end")])
    for j in range(7):
        x=57+95*j
        p.append(txt(x,230,str(j),13,INK,"middle"))
    from math import exp
    for f,col in [(lambda x:exp(-x/2),RUST),(lambda x:exp(-(1-exp(-x))/2),GREEN)]:
        pts=" ".join(f"{57+95*i/20:.2f},{208-180*f(i/20):.2f}" for i in range(121))
        p.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="3.3"/>')
        p.append(dot(627,208-180*f(6),4.5,col))
    p.extend([txt(425,82,"随膨胀下降的损失率",15,GREEN),
              txt(425,176,"每次等比膨胀损失率固定",15,RUST),
              txt(330,255,"尺度因子增长的自然对数",13,INK,"middle")])
    return frame(4,"一代本身就可能持续无限久。某种物质被消耗得越来越慢，是否一定能留下来？看损失率对时间的积分。",
        eq("剩余比例 = exp( - ∫ γ dt )")
        +paragraph("令初始尺度因子为 1，H 为膨胀率。若 γ/H 始终为 1/2，最终什么也不剩。若 γ/H = 1/(2a)，则到无限远还会剩下 exp(-1/2)，约 60.65%。")
        +figure(264,p,"两条曲线都从 100% 出发，初始损失速度相同。纵轴是同一批旧物质的剩余比例。")
        +'<h3>永久保留的三种含义</h3>'
        +table(["载体","规则","能保留什么"],[
           ("同一份守恒量","从一个载体转移到另一个","总量可恒定，来源未必可读"),
           ("有限容量的场","每代填补固定比例的空位","趋于饱和，初始差别衰减"),
           ("带相位的波","按复振幅相加","局域强度取决于相位关系")])
        +paragraph("相邻的功率比为 1/2 时，若所有波同相，局域强度约为第一份的 11.657 倍。没有相干项时为 2 倍，逐代反相时约为 0.343 倍。这些数字不能当成正质量总量。")
        +warning("更早的比特也能用不断缩小的权重写进一个有界实数。但第 100 代的一位只改变约 7.89 × 10<sup>-31</sup>。数学上仍有影响，不保证实际仪器能读出来。"),
        ("衰减、相干和永久性","memory.md"),("递推程序","memory.py"))


def hot():
    return frame(5,"黑洞整体留下一个身份。热开端还没有稳定的中性原子。先把这份身份叫作标记，约定它最终要获得多少静质量。",
        '<h3>先指定能量和成分</h3>'
        +paragraph("按净重子计，24.5% 归于氦-4，余下归于氢-1。平均一个标记对应 1.22511 个净重子，最终分得 2.04669 × 10<sup>-27</sup> kg。采用本代重子光子比，将每标记普通热熵校准成 1.41043 × 10<sup>10</sup> 个玻尔兹曼常数。")
        +'<h3>再把两侧的背景连接起来</h3>'
        +paragraph("设两侧的尺度因子相乘为常数，在离边界相等的共形时间处配对。为简洁，先令两侧的引力常数相同。记新旧长度比为 Ω，旧主黑洞质量为 M，连同独立冷遗留物合计为 X = CM。")
        +eq("新侧标记数密度 × Ω³ = 旧侧标记数密度")
        +paragraph("旧真空项对应新辐射。无压的旧冷物质映射成压强与能量密度之比为 -2/3 的项。它的能量密度减三倍压强为自身的三倍。将这部分分给标记，得到")
        +eq("最终质量 m = 3 Ω X")
        +paragraph("设 R 为新辐射能量密度，D 为标记的静能密度。标记曾经增重，需要从辐射中扣除能量。单独提取新真空项后，退出条件为")
        +eq("R + 2D / 3 = 旧真空能量密度 / Ω²")
        +paragraph("固定热自由度后，R 随温度四次方增加，D 随三次方增加。正温度只有一个解。辐射占主导时，温度近似与 X 的平方根成正比，热端年龄近似与 X 成反比。")
        +table(["共同设定 M = 10²⁶ kg","总份数","退出温度 K","热端年龄 s"],[
            ("只计上一代","1","4.08878 × 10<sup>27</sup>","1.88689 × 10<sup>-36</sup>"),
            ("三代，每代一半","1.75","5.40894 × 10<sup>27</sup>","1.07822 × 10<sup>-36</sup>"),
            ("无限代，每代一半","2","5.78240 × 10<sup>27</sup>","9.43446 × 10<sup>-37</sup>")],"numbers")
        +warning("退出指质量停止增长。给定的标记质量、普通热熵与热化条件都是输入，不能把这组温度当成大爆炸最高温度的观测。"),
        ("交接方程与反解","scales.md"),("原始场的修正","field.md"))


def neighbors():
    with (HERE/"history.csv").open(encoding="utf8") as f:
        records=[r for r in csv.DictReader(f) if D(r["step"])==D(".5") and
                 D(r["retention"])==D(".5") and r["depth"]=="inf" and abs(int(r["generation"]))<=1]
    if [int(x["generation"]) for x in records]!=[-1,0,1]:
        raise ValueError("history row order")
    items=[("热端温度 K","exit_K"),("热端年龄 s","exit_age_s"),
           ("前身黑洞质量 kg","incoming_primary_kg"),("传出黑洞质量 kg","self_primary_kg"),
           ("视界半径 m","radius_area_m"),("等面积直径 m","diameter_area_m"),("黑洞温度 K","hawking_K"),
           ("蒸发参照 年","schwarz_evap_ref_yr"),("玻尔半径 m","bohr_m"),
           ("数量匹配年龄 年","sample_age_yr"),("取样背景光 K","sample_photon_K"),
           ("晚期视界温度 K","vacuum_T_K"),("真空膨胀时标 年","vacuum_efold_yr")]
    rows=[[label]+[nfmt(r[key]) for r in records] for label,key in items]+[["整代固有时间","∞","∞","∞"]]
    return frame(6,"本代参照黑洞质量取 10²⁶ kg，无自转。无限多代各留一半独立冷质量。假定永久正真空，原始场暂不额外贡献质量。",
        '<h3>方案甲　各代使用完全相同的标尺</h3>'
        +paragraph("上一代和下一代都读下表的中列。上下代数值相同来自设定，不能当成周期性已经得到证实。")
        +'<h3>方案乙　每代的长度和时间减半</h3>'
        +paragraph("质量和温度加倍，引力常数除以四。统一以本代的计量单位记录。")
        +table(["计算对象","上一代","本代","下一代"],rows,"numbers")
        +paragraph("一列对应一个宇宙。第一行是它的热开端。传出黑洞在它的晚期存在，成为右边一代的前身。上一代自身的热开端需要从上上代计算。")
        +warning("这些是前后两代的条件结果。第 9 页会看到，若另要求旧光全部映出指定的新真空能，表中给出的数量匹配时刻与该要求不能同时成立。"),
        ("60 组历史与常数表","history.csv"),("数值约定","scales.md"))

def scales():
    return frame(7,"能否用本代的一组常数决定前后两代的常数？先做一个不改变无量纲物理的操作，再给出一个会产生真实差别的例子。",
        '<h3>先有跨代比较的标尺</h3>'
        +paragraph("设相对本代的长度和时间倍率为 s。约定光速、普朗克常数、玻尔兹曼常数和元电荷在比较中固定。只要按下表同时变换，各代自己用本地原子和钟测到的无量纲比例可以完全相同。")
        +table(["物理量","本代参照","相对倍率"],[
            ("引力常数 G，SI","6.67430 × 10<sup>-11</sup>","s²"),
            ("电子质量 kg","9.10938 × 10<sup>-31</sup>","1/s"),
            ("质子质量 kg","1.67262 × 10<sup>-27</sup>","1/s"),
            ("精细结构常数 α","0.00729735256","1"),
            ("质子电子质量比","1836.15267","1"),
            ("质子引力耦合","5.90615 × 10<sup>-39</sup>","1"),
            ("强耦合，相应的 Z 玻色子能标","0.1180","1"),
            ("费米常数，共同比较单位 GeV<sup>-2</sup>","1.1663787 × 10<sup>-5</sup>","s²"),
            ("普朗克长度 m","1.61626 × 10<sup>-35</sup>","s"),
            ("普朗克时间 s","5.39125 × 10<sup>-44</sup>","s"),
            ("普朗克温度 K","1.41678 × 10<sup>32</sup>","1/s"),
            ("真空能量密度 J/m³","5.25323 × 10<sup>-10</sup>","1/s⁴")],"numbers")
        +'<h3>如果第三代祖先留下过一次扰动</h3>'
        +paragraph("另设一条独立规则。上上上代的场给 ln α 一次 0.01 的扰动，以后每代减半。相对本代，上一代的 α 乘数为 1.00125078，下一代为 0.99937520。这次改变的是无量纲量。")
        +eq("q = -ln(下一代常数 / 本代常数) ÷ ln(上一代常数 / 本代常数)")
        +paragraph("若不同常数都是对同一脉冲的线性对数响应，每一种有变化的常数都应给出相同的 q。若不相同，这个单场单脉冲模型就失败。目前没有实现这类跨代比较。"),
        ("NIST 常数","https://physics.nist.gov/cuu/Constants/"),("完整换算表","scales.md"),
        ("脉冲响应","memory.md"))


def temperatures():
    labels=[
        ("新热浴","5.782 × 10²⁷",27.762,GREEN),
        ("孤立黑洞","1.227 × 10⁻³",-2.911,INK),
        ("自由背景光","1.473 × 10⁻⁸",-7.832,INK),
        ("波能量折算","1.972 × 10⁻²⁶",-25.705,RUST),
        ("宇宙学视界","2.198 × 10⁻³⁰",-29.658,RUST)]
    parts=[]
    for v in (-30,-20,-10,0,10,20,30):
        x=142+7.8*(v+30)
        parts.extend([line(x,15,x,223),txt(x,241,str(v),12,INK,"middle")])
    for j,(label,n,e,col) in enumerate(labels):
        y=29+45*j
        x=142+7.8*(e+30)
        parts.extend([txt(4,y+5,label,15),line(142,y,610,y,"#c5dbd4",1.3),dot(x,y,5,col)])
        parts.append(rect(x+9 if e<15 else x-106,y-11,97,22,"white"))
        parts.append(txt(x+12 if e<15 else x-13,y+5,n,14,col,"start" if e<15 else "end"))
    parts.append(txt(375,268,"温度以 K 表示，横轴取常用对数",13,INK,"middle"))
    return frame(8,"本页采用第 6 页中列的参数。横轴每移动一个大格，相差 100 亿倍。最冷的一个数字也不能代表整代的所有物质。",
        figure(278,parts,"热浴在新侧读出。波能量折算只把 kT 乘长度比 Ω，没有假设旧侧达到了热平衡。")
        +'<h3>热端与冷端</h3>'
        +paragraph("自由背景光的温度随膨胀趋于零。若正真空永久稳定，宇宙学视界有独立的非零温度。按照这里的本代参照值，约再过 1.21 万亿年，两者数值相等。")
        +paragraph("一个 10²⁶ kg 无自转黑洞本身温度约为 1.23 毫开。旧宇宙年龄约 1477 亿年时，稀释的背景光降到这个数值。改变黑洞质量会移动交点。")
        +'<h3>能否直接把霍金辐射变成热汤</h3>'
        +paragraph("若直接把黑洞温度除以 Ω，会外推到约 3.60 × 10<sup>50</sup> K，远超普朗克温度。与热方程要求相差 6.22 × 10<sup>22</sup> 倍。单靠先行红移，所需的尺度增长也会把能量密度再压低约 91 个数量级。")
        +warning("若改用自旋抑制，1 减去自旋绝对值必须约等于 3.23 × 10<sup>-47</sup>。尚无机制说明这种自旋如何产生并保持，也没有从辐射谱证明新侧能及时热化。"),
        ("两种视界与五种温度","clocks.md"),("de Sitter 温度","https://arxiv.org/pdf/1205.3855#page=22"))


def clocks_page():
    parts=[]
    for i in range(7):
        x=35+i*96
        parts.extend([line(x,23,x,173),txt(x,192,str(i*2000),13,INK,"middle")])
    for j,(n,t,col) in enumerate([(3463.08,"按黑洞和独立遗留物计数",GREEN),(10502.52,"由残留光产生指定真空能",RUST)]):
        y=58+j*77
        parts.extend([txt(35,y-11,t,15,col),rect(35,y,n*.048,27,col),
                      txt(42+n*.048,y+20,f"{n:,.0f}",15,col)])
    parts.append(txt(331,217,"从旧宇宙的形式起点算起，单位为亿年",13,INK,"middle"))
    return frame(9,"把本代全部物质都分给准备交接的黑洞和独立的冷遗留物。保留率取一半。要求下一代沿用相同真空能后，可以独立地算两次取样年龄。",
        figure(227,parts,"取本代参照值，尺度因子为 1。晚期按尘埃和正真空近似，两条均为条件时间。")
        +'<h3>第一只钟从数量出发</h3>'
        +paragraph("旧侧普通物质和暗物质的参照总质量密度约为 2.69 × 10<sup>-27</sup> kg/m³。每个新标记对应 2 × 10<sup>26</sup> kg 的旧冷质量。用这一预算和标记数守恒求出取样面。若可分配的物质更少，取样还要更早。")
        +'<h3>第二只钟从光出发</h3>'
        +paragraph("旧光子若自由传播，能量密度随尺度因子的四次方倒数下降。它在倒数映射中恰好对应新真空项。要让它与指定目标一致，只有等待旧光再稀释才行。")
        +eq("真空能超额倍数 = (光子所需尺度 / 数量所需尺度)⁴")
        +warning("按第一只钟取样，光子映出的真空能是目标的 5.83 × 10<sup>69</sup> 倍。若按第二只钟等待，原有共动格子里的标记数又远远不够。两组要求无法同时满足。")
        +paragraph("若把光交给原始场，需说明转换发生在哪里、能量存在哪里、此后怎样参与引力。换名为另一种仍自由红移的正辐射，原来的困难仍在。"),
        ("充分列出假设和必要条件","closure.md"),("参数角点","sensitivity.csv"))


def price():
    return frame(10,"前页用了一个指定的主黑洞质量。再把这个质量当作未知数，看能否找到一个足够小、同时仍可按通常黑洞处理的解。",
        '<h3>消去温度和两代长度比</h3>'
        +paragraph("在本章给定的成分和热自由度下，设 X 为旧冷质量总和，r 为退出时静能与辐射能之比，V 为旧光产生的真空能与目标的比值，则")
        +eq("V = ( X / X₀ )<sup>4/3</sup> ÷ (1 + 2r / 3)　　X₀ = 9.48174 × 10<sup>-27</sup> kg")
        +paragraph("要求 0 ≤ r ≤ 0.01 且 V ≤ 1，就必须有 X ≤ 9.52911 × 10<sup>-27</sup> kg。它只相当于普朗克质量的 4.38 × 10<sup>-19</sup> 倍。常规半经典黑洞的质量范围与这个上限没有重叠。")
        +warning("上限的用途是排除一组联合假设。不能据此宣布发现了这种黑洞，也不能在如此低的质量下继续套用高温近似。")
        +'<h3>若让光与冷物质共用保留率</h3>'
        +paragraph("若只有 q 份光能参与映射，同时规定 q 也控制独立冷物质的保留，须有 qV ≤ 1。由于 X 至少是主黑洞本身的质量，取 M = 10²⁶ kg 得")
        +eq("q ≤ 4.353 × 10<sup>-70</sup>　　　 第三代及更早份额 ≤ 1.895 × 10<sup>-139</sup>")
        +paragraph("若希望更早的冷质量占到四分之一，就不能同时保留这个共同系数和全部背景假设。两条通道如何区分，才是下一步的物理问题。")
        +'<h3>热熵能否原样带过去</h3>'
        +table(["比较内容，沿用第 6 页中列","比值"],[
            ("下一代普通热熵 ÷ 旧可见热熵","最多 6.56 × 10<sup>-53</sup>"),
            ("主黑洞视界熵 ÷ 单个标记的普通热熵","1.88 × 10<sup>58</sup>")])
        +paragraph("两行比较的对象不同。存入视界、隐场和关联中的信息还没有完整账目，不能从这两行单独证明总广义熵的增减。"),
        ("光与可见熵的推导","closure.md"),("程序","constraints.py"))

def size_page():
    pts=[]
    for i in range(6):
        x=141+88*i
        pts.extend([line(x,13,x,159),txt(x,179,str(42+i/2),13,INK,"middle")])
    for i,(label,lo,hi,col) in enumerate([
            ("氢-1",1.4483442764e44,2.0482884424e44,GREEN),
            ("氧-16",1.1559508239e43,1.6347623547e43,"#528a85"),
            ("金-197",1.0251640947e42,1.4498011135e42,RUST)]):
        y=34+52*i
        x0=141+176*(log10(lo)-42)
        x1=141+176*(log10(hi)-42)
        pts.extend([txt(10,y+5,label,16,col),line(141,y,581,y),line(x0,y,x1,y,col,10),
                    dot(x0,y,5,col),dot(x1,y,5,col)])
    pts.append(txt(365,205,"所需放大倍数的常用对数",13,INK,"middle"))
    return frame(11,"先让视界面积半径也随背景一起缩小。一个物种逐个满足迹质量方程时，旧黑洞质量会消去，无法靠挑选更重的前身放大结果。",
        eq("几何投影半径 ≤ 2 G<sub>新</sub> m / (3 c² C)")
        +paragraph("氢-1 取无自转、没有更早的独立冷质量，形式半径只有 8.285 × 10<sup>-55</sup> m。玻尔半径约为它的 6.39 × 10<sup>43</sup> 倍。投影远低于普朗克长度，说明经典外推已经越界。")
        +'<h3>再给整张表一个共同的放大倍数</h3>'
        +figure(211,pts,"三条短线允许从无自转到极端自旋的全部选择。比较长度改用 PubChem 的元素半径。")
        +paragraph("即使允许各自挑选自旋，氢-1 和金-197 的放大区间最近仍相差约 100 倍。对 NUBASE 标稳定的 250 个基态逐条做闭区间相交检验，结果如下。")
        +table(["可偏离表值","最多符合的核素 / 250","最多涉及的元素 / 80"],
               [("0","86","24"),("5%","109","27"),("20%","144","39"),("50%","202","58")],"numbers")
        +paragraph("两列分开取最大值。同一元素的核素共用一个表值，不能把它们算作独立半径测量。全表 118 种元素中有 99 个可比半径，另 19 个空缺。")
        +warning("外形仍可尝试由外围场的束缚模式产生。但若直接借用电子质量和电磁耦合，就还需解释这两个输入如何从上一代出现。"),
        ("118 行几何上界","envelopes.csv"),("全部计算条件","sizes.md"))


def choices():
    with (HERE/"conditions.csv").open(encoding="utf8") as f:
        data=[r for r in csv.DictReader(f) if D(r["load"])==2]
    rows=[[name,nfmt(r["mass_kg"]),nfmt(r["exit_K"]),nfmt(r["units_per_hubble_ball"])]
          for name,r in zip(["共同参照值","蒸发等于膨胀时标","每球一个标记","传统暴胀参照上沿",
                             "名义太阳质量","旧光与黑洞等温"],data)]
    return frame(12,"先不决定黑洞质量，分别给它增加一条条件。每条规则都能算出一个数，但代入其他条件后，答案未必能共存。",
        table(["附加条件","主黑洞 kg","热端温度 K","每哈勃球标记"],rows,"numbers")
        +'<p class="note">以上均按无限多代、每代保留一半、无自转和本代标尺计算。每个球的半径取 c/H。</p>'
        +'<h3>旧光与黑洞在取样时同温</h3>'
        +paragraph("自由背景光变冷，黑洞温度在固定质量近似下不变。在数量要求的取样时刻令两者相等。结合热方程，正质量只有一个解。")
        +facts(("40.38","名义太阳质量"),("119.26 km","视界面积半径"),("3860 亿年","等温时的宇宙年龄"))
        +paragraph("交点温度约为 1.53 × 10<sup>-9</sup> K。这个解却让一个哈勃球平均只有约 5.63 × 10<sup>-8</sup> 个标记。若热量只能由附近黑洞供给，怎样使空间各处都形成热浴？还需要输运和涨落模型。")
        +'<h3>额外要求接上传统暴胀会怎样</h3>'
        +paragraph("若采用标准真空张量谱、指定的张标比上限，且热端在枢轴尺度离开视界之后，膨胀率没有回升，则可得到上表第四行的参照上沿。等温行超过这个参照。若交接替代暴胀，这个限制便不直接适用。")
        +warning("哈勃球不是全部可观测宇宙。平均标记数小于一会限制局部供热图景，单独一项不能排除所有非局域模型。"),
        ("选择质量的正根","limits.md"),("BICEP/Keck 数据","https://arxiv.org/abs/2110.00483"),
        ("六组条件","conditions.csv"))


def new_field():
    return frame(13,"允许黑洞周围还有独立场。如果它的能量也分配给未来的原子，可以让下一代出现固定质量，同时保留原黑洞的局部几何。",
        '<h3>为什么会出现平方</h3>'
        +paragraph("旧侧每标记有效质量随尺度因子的 u 次方变化，标记数密度随三次方倒数下降。二者相乘，原背景连续性方程给出压强与能量密度之比为 -u/3。经过倒数变换，得到")
        +eq("新侧每标记的迹质量 ∝ 新尺度因子<sup>2 - u</sup>")
        +paragraph("所以在这族幂律中，u = 2 给出固定质量。若让一个 10²⁶ kg 黑洞本身一直按平方增长，在所用静态视界近似下，至多约 5375 亿年就触及质量上限。另一种办法是让增长来自视界外的均匀场。")
        +table(["冷质量份数 C","场提供的份额","热端温度 K","残光超额倍数"],[
            ("1","0","4.08878 × 10<sup>27</sup>","2.313 × 10<sup>69</sup>"),
            ("1","50%","5.78240 × 10<sup>27</sup>","2.313 × 10<sup>69</sup>"),
            ("2","0","5.78240 × 10<sup>27</sup>","5.828 × 10<sup>69</sup>")],"numbers")
        +paragraph("最后两行的温度几乎相等，残留光的结果却不同。加入场仍须说明它的稳定性、局部惯性和能量流。")
        +'<h3>若每代另留下 1% 自由辐射</h3>'
        +paragraph("单独试算额外辐射，令其每代保留一半。标准热浴在退耦后释放的熵会稀释其相对份额。用 Goldstein 与 Hill 一项联合分析给出的 95% 上限 0.107 对照。")
        +table(["退耦时热自由度","额外有效中微子数","允许的保留率上沿"],
               [("10.75","0.12286","42.59%"),("106.75","0.05716","73.29%")],"numbers")
        +warning("这个上限依赖指定的数据与先验。它只比较相应的自由辐射，不能直接用于旧黑洞或其他冷物质。"),
        ("原始场","field.md"),("热史与辐射","limits.md"),
        ("观测分析，式 5","https://arxiv.org/pdf/2603.13226#page=4"))



def conversion():
    with (HERE/"exchange.csv").open(encoding="utf8") as f:
        data=[x for x in csv.DictReader(f) if D(x["load"])==2]
    rows=[(int(D(x["start"])),int(D(x["stop"])),nfmt(x["beta"],6),nfmt(x["mass_gain_ratio"]))
          for x in data]
    return frame(14,"第 9 页的两只钟能否重新对上？试着让一段时间内被吸收的光能全部转入无压冷物质。重算初始预算，每个标记最后的总质量保持不变。",
        '<h3>一边失去的能量，另一边必须收到</h3>'
        +paragraph("把旧光能量密度记作 u，冷物质的静能密度记作 d，转换速率设为膨胀率 H 的 β 倍。取尺度因子的自然对数作时间变量，撇号代表对它求导。")
        +eq("u′ + 4u = -βu　　　 d′ + 3d = βu")
        +paragraph("两式相加时转移项消失，光子因膨胀红移的损失另算。转换只能发生在取样面以前。要求剩下的光恰好给出目标真空，再用新的冷质量密度计数，每个指定时段都有唯一的正速率解。")
        +table(["开启尺度","关闭尺度","反推的 β","共动冷质量增幅"],rows,"numbers")
        +'<p class="note">沿用第 6 页中列。以参照时刻的尺度因子为 1。这里的开启与关闭尺度是人为选择。</p>'
        +'<h3>取第二行，从尺度 2 开启，到 100 关闭</h3>'
        +paragraph("把通常红移扣除后，光保留约 1.716 × 10<sup>-70</sup> 的能量。因为开始时光所占比例很低，即使光几乎全被吸收，冷物质预算也仅多出约 0.00844%。")
        +table(["本代标尺，按数量取样","自由红移","加上转换"],[
          ("取样尺度","1.850196 × 10⁸","1.850248 × 10⁸"),
          ("剩余光等效温度 K","1.47308 × 10<sup>-8</sup>","5.33144 × 10<sup>-26</sup>"),
          ("残光对应真空能与目标之比","5.82804 × 10<sup>69</sup>","1")],"numbers")
        +warning("两只钟从本代参照时刻再走约 3325 亿年就能同时对上。这个吻合用到了反求的速率。只要新辐射继续进入同一批光，结果就会改变。"),
        ("守恒方程和严格时间上下界","exchange.md"),("12 组解","exchange.csv"))


def leakage():
    return frame(15,"吸收能把能量预算配平。若把吸收者认作普通黑洞，还要检查热流方向、消失的光熵和关闭吸收之后新发出的光。",
        '<h3>一个更热的黑洞能否被动吸光</h3>'
        +paragraph("若光一直处在黑体平衡，且只有它和黑洞两种热力学对象，正热量从光子转给黑洞时，总熵不下降要求背景光温度至少与黑洞温度一样高。")
        +facts(("9.86 × 10<sup>-20</sup> K","转换关闭前的等效光温度"),
               ("1.23 × 10<sup>-3</sup> K","同质量黑洞的温度"),
               ("1.10 × 10<sup>62</sup>","每标记转出光熵，单位 k<sub>B</sub>"))
        +paragraph("接近关闭时，两种温度的次序已相反。若由原始场主动完成转换，它如何做功，转走的熵存在哪里？只写一个能量转移率，还回答不了这两个问题。")
        +'<h3>把全部可用预算让给新发出的光</h3>'
        +paragraph("再做一次偏宽松的检验。把初始残光取零。假定关闭吸收后黑洞向外发射，光只受宇宙红移，取样前恢复无源传播。若有效功率维持到取样面附近，会有下列差距。")
        +table(["第 14 页的第二组质量和转换时段","每标记能量 J"],[
            ("目标真空允许的全部自由光","2.881 × 10<sup>-39</sup>"),
            ("按理想无自转黑体功率计算的累积下限","1.970 × 10<sup>-2</sup>")],"numbers")
        +eq("可保留下来的功率 ≤ 1.463 × 10<sup>-37</sup> × 理想黑体参照功率")
        +paragraph("还能消去特定质量。若发射覆盖的尺度因子跨度至少是取样尺度的一半，膨胀率不超过参照时刻的值，热端不超过普朗克温度，则本组输入下这个比例仍不超过约 2.08 × 10<sup>-23</sup>。")
        +warning("此界限只针对交接前最后恢复自由红移的辐射。若仍存在源、持续吸收或完全不同的场动力学，就要重新推导光与真空的对应。"),
        ("无自转功率界限","exchange.md"),("反求速率","exchange.py"),
        ("独立微分方程积分","independent.py"))


def references():
    return frame(16,"想改变假设，先打开项目中的离线页。想检查表中数字，可以从同一组输入重新生成各张表。下列绿色文字链接至资料和代码。",
        table(["使用哪一项","如何复核"],[
            ("本代常数",link("NIST CODATA","https://physics.nist.gov/cuu/Constants/")+"　"+
                     link("SI 定义常数","https://www.bipm.org/en/measurement-units/si-defining-constants")),
            ("背景膨胀和温度",link("Planck 2018","https://arxiv.org/abs/1807.06209")+"　"+
                             link("Fixsen 背景温度","https://arxiv.org/abs/0911.1955")),
            ("热熵与核合成",link("PDG 宇宙学","https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-cosmology.pdf")
             +"　"+link("PDG 核合成","https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf")),
            ("质量、标记与半径",link("AME / NUBASE","https://amdc.impcas.ac.cn/web/masseval.html")+"　"+
                                link("PubChem","https://pubchem.ncbi.nlm.nih.gov/ptable/atomic-radius/")),
            ("背景与两种视界",link("倒数映射文献","https://arxiv.org/abs/1604.08032")+"　"+
                                link("双视界","https://arxiv.org/abs/1908.02737")),
            ("完整推导",link("读者入口",DOC+"README.md")+"　"+link("计算程序与版本",DOC+"reproduce.md")),
            ("改变参数",link("下载整套项目",HOME+"/archive/refs/heads/main.zip")+"　解压后打开 generations/index.html"),
            ("重做数表",link("条件与结果",DOC+"checks.json")+"　"+link("四千余组独立检查的代码",DOC+"independent.py")),
        ])
        +'<h3>哪些量还无法从本代决定</h3>'
        +paragraph("即使准确知道热端温度，单独的前身质量与遗留份额仍有乘积歧义。即使知道两个时代常数的数值关系，若只改变了单位，局域实验仍不能区分。若要识别一个遥远祖先，还需要有年代信息的可读记录。")
        +paragraph("要把一组条件解变成具体预测，至少要有独立的跨代标尺、质量分布、不同载体的传递规则，以及一次可观测而且能与其他来源区分的物理效应。")
        +'<p class="quote">能量守恒能让两只钟同时对上。仍需独立解释转移率、熵的去向和新辐射的命运。</p>'
        +'<p class="note">假说与项目归属为 flypop2-coder。原创文字和图示采用 CC BY 4.0，程序采用 Apache-2.0。外部数据和文献遵循各自的许可。数值核对至 2026 年 12 月。</p>')


def document():
    pages=[cover(),contents(),heritage(),lasting(),hot(),neighbors(),scales(),temperatures(),
           clocks_page(),price(),size_page(),choices(),new_field(),conversion(),leakage(),references()]
    if len(pages)!=COUNT or any(f'id="p{i}"' not in s for i,s in enumerate(pages,1)):
        raise ValueError("page order")
    css=(HERE/"reader.css").read_text(encoding="utf8")
    return ('<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
            '<title>前后两代宇宙 · 黑洞与终局物质</title>'
            f'<style>{css}</style></head><body>'+"\n".join(pages)+'</body></html>\n')


def finalize(raw,output):
    """Keep the printed Chinese glyphs. Add a chapter rail, PDF navigation and metadata."""
    from io import BytesIO
    from pypdf import PdfReader,PdfWriter
    from reportlab.pdfgen.canvas import Canvas
    from reportlab.lib.colors import HexColor

    writer = PdfWriter(clone_from=str(raw))
    if len(writer.pages)!=COUNT:
        raise ValueError("unexpected page count")
    extra = dict(zip("⻅⻆⻓⻚⻧⻬⺟","见角长页卤齐母"))
    def alias(m):
        char = chr(int(m[2],16))
        if char not in extra and not 0x2f00<=ord(char)<=0x2fd5:
            return m[0]
        mapped = extra.get(char,unicodedata.normalize("NFKC",char))
        return f"{m[1]}<{ord(mapped):04X}>"

    def block(m):
        return re.sub(r"(?m)^([ \t]*<[a-fA-F0-9]+>[ \t]+)<([a-fA-F0-9]{4})>",alias,m[0])

    seen = set()
    for page in writer.pages:
        for font in page["/Resources"]["/Font"].values():
            stream = font.get_object().get("/ToUnicode")
            if stream is None or stream.idnum in seen:
                continue
            seen.add(stream.idnum)
            cmap = stream.get_object()
            data = cmap.get_data().decode("latin1")
            updated = re.sub(r"(?s)beginbfchar.*?endbfchar",block,data)
            if updated!=data:
                cmap.set_data(updated.encode("latin1"))

    parts = {i:item[0] for i,item in enumerate(INDEX,1)}
    width,height = float(writer.pages[0].mediabox.width),float(writer.pages[0].mediabox.height)
    scratch = BytesIO()
    pdf = Canvas(scratch,pagesize=(width,height),invariant=1)
    for i in range(1,COUNT+1):
        category = sum(1 for j in parts if j<=i)-1
        pdf.setFillColor(HexColor(GREEN if i<=8 else RUST))
        pdf.rect(width-6,height-70-46*category,6,32,stroke=0,fill=1)
        pdf.setFillColor(HexColor(PALE))
        pdf.rect(45,57,width-88,1.4,stroke=0,fill=1)
        pdf.setFillColor(HexColor(GREEN))
        pdf.rect(45,57,(width-88)*i/COUNT,1.4,stroke=0,fill=1)
        pdf.showPage()
    pdf.save()
    scratch.seek(0)
    rails = PdfReader(scratch)
    for i,page in enumerate(writer.pages,1):
        page.merge_page(rails.pages[i-1])
        if i in parts:
            writer.add_outline_item(parts[i],i-1)
    writer.add_metadata({"/Author":"flypop2-coder","/Subject":"黑洞与终局物质 · 残留物、温度与两种时钟"})
    writer.write(str(output))

    inspect(output)


def inspect(output):
    """Check the real PDF text, destinations, bookmarks and annotation targets."""
    from pypdf import PdfReader
    book = PdfReader(output)
    pages = [p.extract_text() for p in book.pages]
    if len(pages)!=COUNT or [book.get_destination_page_number(b) for b in book.outline]!=list(range(COUNT)):
        raise ValueError("incorrect page order or bookmarks")
    if re.search(r"[\u2e80-\u2fd5\ufffd]","".join(pages)):
        raise ValueError([(i+1,re.findall(r".{0,4}[\u2e80-\u2fd5\ufffd].{0,4}",p)) for i,p in enumerate(pages) if re.search(r"[\u2e80-\u2fd5\ufffd]",p)])
    clean = lambda t:re.sub(r"\s+","",unicodedata.normalize("NFKC",t))
    for i,(title,_) in enumerate(INDEX):
        if clean(title) not in clean(pages[i]):
            raise ValueError(f"missing text on page {i+1}: {title}")
    targets = {str(k):book.get_destination_page_number(d)+1 for k,d in book.named_destinations.items()}
    if targets!={f"/p{i}":i for i in range(2,COUNT+1)}:
        raise ValueError("incorrect page destination")
    links,nav = 0,0
    for i,page in enumerate(book.pages,1):
        found = []
        for annot in page.get("/Annots",[]):
            obj = annot.get_object()
            if "/Dest" in obj:
                nav += 1
                found.append(targets[str(obj["/Dest"])])
            else:
                dest = str(obj["/A"]["/URI"])
                if not dest.startswith("https://") or (
                        dest.startswith(DOC) and not (HERE/dest[len(DOC):]).is_file()):
                    raise ValueError("bad link "+dest)
                links += 1
        if sorted(found)!=([2] if i!=2 else list(range(2,COUNT+1))):
            raise ValueError("navigation on page "+str(i))
    print(f"PDF ok: {COUNT} pages, {len(book.outline)} bookmarks, {nav} page and {links} source links.")


def digests(doc):
    return dict(html=sha256(doc.encode()).hexdigest(),pdf=sha256(PDF.read_bytes()).hexdigest())


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    action = cli.add_mutually_exclusive_group(required=True)
    action.add_argument("--pdf",action="store_true")
    action.add_argument("--inspect",action="store_true",help="inspect existing PDF with pypdf")
    action.add_argument("--check",action="store_true")
    action.add_argument("--write",action="store_true")
    args=cli.parse_args()
    if args.inspect:
        inspect(PDF)
        return
    doc = document()
    if args.check:
        if (not PDF.read_bytes().startswith(b"%PDF-") or
                digests(doc)!=json.loads(PDF.with_suffix(".json").read_text(encoding="utf8"))):
            raise SystemExit("source or PDF changed")
        print("Supplement source, PDF hashes checked.")
        return
    WORK.mkdir(parents=True,exist_ok=True)
    html = WORK/"generations.html"
    html.write_text(doc,encoding="utf8")
    print(html)
    if args.write:
        return
    options=("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
             "google-chrome","chromium","chrome")
    browser=next((p for p in options if shutil.which(p)),None)
    if not browser:
        raise SystemExit("Chrome or Chromium required to typeset the Chinese text")
    PDF.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        raw,final = Path(tmp)/"print.pdf", Path(tmp)/"result.pdf"
        subprocess.run([browser,"--headless","--no-first-run","--disable-background-networking",
                        "--disable-component-update","--disable-gpu","--no-pdf-header-footer",
                        f"--user-data-dir={tmp}",f"--print-to-pdf={raw}",html.as_uri()],
                       check=True,timeout=120)
        finalize(raw,final)
        shutil.copyfile(final,PDF)
    PDF.with_suffix(".json").write_text(json.dumps(digests(doc),indent=2)+"\n",encoding="utf8")
    print(PDF)


if __name__=="__main__":
    main()
