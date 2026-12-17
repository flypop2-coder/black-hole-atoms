# SPDX-License-Identifier: Apache-2.0
"""Print the bilingual-symbol, Chinese-text sequel as locally editable A4 pages.

--check and --write use standard Python. --pdf also needs Chrome/Chromium,
Chinese fonts (including the newest element names), ReportLab and pypdf.
"""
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

import build
import disk
import material
import resonator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WORK = ROOT/"tmp"/"pdfs"
PDF = ROOT/"output"/"pdf"/"black-hole-atoms-evidence-zh.pdf"
HOME = "https://github.com/flypop2-coder/black-hole-atoms"
DOC = HOME+"/blob/main/bridge/"
NIST = "https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html"
MASS = "https://www-nds.iaea.org/amdc/"
COUNT = 24
GREEN,RUST,INK,PALE = "#006957","#ae4818","#143039","#dae7e5"


def link(name,url):
    return f'<a href="{escape(url,quote=True)}">{escape(name)}</a>'


def sources(*refs):
    return '<div class="refs">延伸阅读　'+"　·　".join(
        link(name,url if url.startswith(("http","#")) else DOC+url)
        for name,url in refs)+'</div>'


def sheet(i,group,title,lead,content,cls=""):
    start = f'<h2>{title}</h2><p class="intro">{lead}</p>' if title else ""
    return (f'<section id="p{i}" class="{cls}"><header><span>黑洞与终局物质　/　证据与反例</span>'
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


def bars(rows,denom):
    return '<div class="bars">'+"".join(
        f'<div class="bar">{label}<span><i style="width:{100*n/denom:.4f}%;'
        f'background:{color}"></i></span><b>{n} / {denom}</b></div>'
        for label,n,color in rows)+"</div>"


def figure(h,parts,note=""):
    return (f'<figure><svg viewBox="0 0 668 {h}" xmlns="http://www.w3.org/2000/svg" '
            f'font-family="Arial,PingFang SC,sans-serif">{"".join(parts)}</svg>'
            +(f'<figcaption>{note}</figcaption>' if note else "")+'</figure>')


def txt(x,y,label,size=14,col=INK,anchor="start"):
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'fill="{col}">{label}</text>')


def line(x,y,u,v,col=PALE,width=1):
    return f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{col}" stroke-width="{width}"/>'


def cover():
    parts = ['<rect width="668" height="360" fill="#f1f7f4"/>']
    for i,(v,dwell) in enumerate(disk.tilts()):
        circles = list(disk.nodes([(v,1.)],84))
        x,y = 174+i*320,156
        color = GREEN if i==0 else RUST
        parts.append(f'<circle cx="{x}" cy="{y}" r="132" fill="#fff" stroke="#c4d8d2"/>')
        parts.append(line(x,y-145,x,y+145))
        for j in range(7):
            points = circles[84*12*j:84*(12*j+1)]
            pairs = " ".join(f"{x+132*a:.3f},{y+132*(.9*c+.43589*b):.3f}" for (a,b,c),w in points)
            parts.append(f'<polygon points="{pairs}" fill="none" stroke="{color}" '
                         'stroke-width="1.2" opacity=".42"/>')
        for (a,b,c),w in disk.nodes([(v,1.)]):
            parts.append(f'<circle cx="{x+132*a:.3f}" cy="{y+132*(.9*c+.43589*b):.3f}" '
                         f'r="2.65" fill="{color}"/>')
        parts.append(f'<circle cx="{x}" cy="{y}" r="21" fill="{INK}"/>')
        from math import degrees,acos
        parts.append(txt(x,325,f"倾角 {degrees(acos(sqrt(v))):.2f}°　权重 {100*dwell:.2f}%",15,color,"middle"))
    return sheet(1,"黑洞原子假说　/　续篇","","",
        '<div class="hint">跨代宇宙与元素周期表　·　数学模型与公开数据</div>'
        '<h1>黑洞会成为<br>下一代宇宙的原子吗？</h1>'
        '<p class="subtitle">从一圈信号到 118 种元素</p>'
        +figure(360,parts,"两档法线倾角下的方向采样。每档画出七圈、每圈七个位置，详见第 6 页。")
        +'<p class="answer"><b>还没有证明。</b> 一套公式可以拟合本次纳入的 108 项中性主组态，'
         '另一套质量规律也可以为每个元素挑到一个例子。要辨认前身，还要证明换一个无视界的物体，答案就会不同。</p>'
         '<p class="by">flypop2-coder 提出原始假说　·　公开研究笔记　·　未经同行评议</p>',"cover")


def contents():
    topics = [(3,"光追上自转标记，能留下几圈"),(4,"让能量选择整数"),
              (5,"同一赤道，两种电荷"),(6,"吸积盘、翻转和杂化"),
              (7,"十三处占用修正"),(8,"哪些答案来自已知条件"),
              (9,"把规则交给更高电荷的离子"),(10,"同一质量规律的上限"),
              (11,"同位素还需要什么计数"),(12,"氧为什么是气体"),
              (13,"金的两种稳定"),(14,"惯性、两极与四种基本作用"),
              (15,"极冷末期与极热开端"),(16,"逐元素检验，氢至氩"),
              (17,"钾至氪"),(18,"铷至氙"),
              (19,"铯至镱"),(20,"镥至氡"),
              (21,"钫至锘"),(22,"铹至鿫"),(23,"编号与方向能否同时保留"),(24,"资料与复核")]
    return sheet(2,"阅读路线","把三个方向分开验证",
        "从一个黑洞选出序号，给序号求占用，再由物质性质反查来源。"
        "其中一条路走通，不保证另外两条成立。",
        facts(("108 / 108","中性主组态，回看拟合"),("52 / 250","共同质量规律的严格上限"),
              ("555 / 584","另一轮离子外推的相符数"))
        +'<div class="route">'+''.join(f'<a href="#p{i}"><b>{i:02}</b><span>{name}</span></a>'
                                       for i,name in topics)+'</div>'
        +'<h3>怎样读这些分数</h3><p>中性结果使用已知答案选择系数。质量上限针对一个特定的共同换算模型。'
         '离子结果在先定规则后查表，仍输给沿用较低电荷组态的 564 项。三者没有共同的分母，不能相加。</p>'
         '<p class="quote">建议先看第 10 页。能为 118 个名称各挑到一个例子，却连氧和金都不能同时解释，这个反例说明了检验为什么重要。</p>'
        +sources(("完整研究",HOME),("核数据",MASS),("原子光谱",NIST)))


def light():
    import kerr
    items = []
    for a in (.5,.9,.99,.998):
        items.append((a,f"{kerr.fixed(a):.4f}",f"{kerr.fixed(a,-1):.4f}",
                      f"{kerr.tracking(a):.4f}","0"))
    return sheet(3,"01　从自转到整数","追上标记时，留下了几圈？",
        "光回到原方位、光追上一个移动的刻度、刻度上的相位变化，是三个不同的读数。",
        '<h3>同一只远处时钟，两个终点</h3><p>先借用今天旋转黑洞的外部几何。取一条赤道圆形光轨道，'
        '让图样按视界角速度转动。若光回到原方位时图样转过 X 圈，顺行光追上图样时，图样已转过 Y 圈。</p>'
        '<p class="eq">X = Ω<sub>H</sub> / |Ω<sub>光</sub>|　　 Y = X<sub>顺</sub> / (1 − X<sub>顺</sub>)</p>'
        +table(("自旋 χ","顺行 X","逆行 X","追及 Y","同步标记相位变化"),items)
        +'<p>顺行 X 的上确界为 1，逆行最高 3.5。只走一圈且只用这一种驱动，连碳的 6 都够不到。'
        '改用追及时间，任意正整数都能找到一个自旋。比如自旋 0.9 对应约 8.21 圈，接近氧。</p>'
        '<h3>相位什么时候真正改变</h3>'
        '<p>把场的方位相位写成 mφ − ωt。标记在时间 T 内移动的角度为 Ω<sub>H</sub>T。'
        '两项相减，若场和标记同步转动，恰好相消。</p>'
        '<p class="eq">Δ<sub>标记</sub> = (mΩ<sub>H</sub> − ω)T = 0</p>'
        '<p>沿光路读则多出 2πm。这能读出先前已在场中的整数 m，却没有让坐标转数 Y 成为新写入的 m。'
        '自由圆形光轨道还会放大径向偏差。在 Y 取 79 的位置，线性增长倍数约为 3.27 × 10¹⁷。</p>'
        '<p class="quote">同一个读数可以来自不同过程。先明确谁读、读什么、信号走了哪条路，再判断能否锁住整数。</p>'
        +sources(("公式与 118 个逆解","rings.md"),("光轨道频率","https://arxiv.org/pdf/1801.03587#page=6"),
                 ("同步标量场","https://arxiv.org/abs/1403.2757")))


def selection():
    parts = [txt(44,18,"相对代价",13)]
    for value in (0,.05,.10):
        h = 143-1080*value
        parts += [line(44,h,644,h),txt(37,h+4,f"{value:.2f}",12,INK,"end")]
    beta = sqrt(.5)
    for i,m in enumerate((7,8,9)):
        col = (INK,GREEN,RUST)[i]
        points = []
        for j in range(201):
            u=7+2*j/200
            y = ring_value(m,u,beta)
            points.append(f"{44+j*3:.2f},{143-y*1080:.2f}")
        parts.append(f'<polyline points="{" ".join(points)}" fill="none" stroke="{col}" stroke-width="3"/>')
    for j in (7,8):
        x=44+(resonator.threshold(j,beta)-7)*300
        parts.append(line(x,35,x,143))
    for j in (7,8,9):
        parts += [txt(44+300*(j-7),165,str(j),13,INK,"middle"),
                  txt(218+110*(j-7),18,"m = "+str(j),14,(INK,GREEN,RUST)[j-7])]
    parts.append(txt(659,165,"u",14))
    return sheet(4,"01　从自转到整数","让环自己选择一个整数",
        "把一份有质量的场激发限制在环上。它不能消失，可以改变绕数，也可以与周围环境交换角动量。",
        '<p>以 u 表示场质量乘环半径，再除以相应的量子尺度。β 是环境相对局部拖曳的转速与光速之比。'
        '波绕得越多，运动代价越大。顺着环境转动又能减少交换代价。合在一起，比较各个整数 m。</p>'
        '<p class="eq">F(m) = √(u² + m²) − βm</p>'
        +figure(171,parts,"β = 1/√2。每一点减去三条曲线的最低值。两条竖线之间的最低项为 8。")
        +'<h3>相邻曲线给出边界</h3><p>函数严格凸，比较两边的邻居就能决定最低点。'
        '本例中，u 介于 7.49166 和 8.49264 时选 8，介于 78.49920 和 79.49921 时选 79。'
        '无质量或没有相对驱动时，只选零。允许这份激发消失时，空态还会更有利。</p>'
        '<h3>冷却还要与相邻能量差比较</h3>'
        '<p>取环坐标半径为六个引力长度的数例。若单份激发达到热平衡，想让第 79 个模式的概率达到 99%，'
        '温度至多约为相应霍金温度的 0.173%。这是必要条件。真实的黑洞周围未必形成这样的热浴。</p>'
        '<p class="quote">环能选出整数，不保证它对应质子数，也没有自动在 118 停止。外部环半径、驱动和场质量都还需要独立给出。</p>'
        +sources(("选择定理与概率","selection.md"),("全部数值","resonance.csv"),("旋转热平衡","https://arxiv.org/abs/gr-qc/0507116")))


def ring_value(m,u,beta):
    f = [resonator.energy(j,u,beta) for j in (7,8,9)]
    return f[m-7]-min(f)


def topology():
    parts = []
    for i,end in enumerate(("相反","相同","互换")):
        x=110+224*i
        col=(GREEN,INK,RUST)[i]
        parts += [f'<circle cx="{x}" cy="83" r="59" fill="#f4f8f6" stroke="{PALE}"/>',
                  f'<ellipse cx="{x}" cy="83" rx="59" ry="14" fill="none" stroke="{col}" stroke-width="1.5"/>',
                  txt(x,88,"赤道 8 圈",13,col,"middle"),
                  txt(x,173,f"两极{end}   d = "+("8","0","−8")[i],15,col,"middle")]
        for y,direction in ((35,(1,1,-1)[i]),(131,(-1,1,1)[i])):
            tip = y-17*direction
            parts += [line(x,y+14*direction,x,tip,col,2.4),line(x,tip,x-6,tip+9*direction,col,2.4),
                      line(x,tip,x+6,tip+9*direction,col,2.4)]
    return sheet(5,"01　从自转到整数","同样绕八圈，整球读数可以为零",
        "只看赤道，无法确定整个单元发出的净作用。再看南北两极如何与这条环相接，才知道方向球被完整扫过几次。",
        figure(186,parts,"箭头表示外场内部的方向。相同的赤道记录可以配上不同的两极。")
        +'<h3>次数怎样守恒</h3><p>设一个三分量单位向量在赤道绕 m 圈，两端的竖直分量分别为 s<sub>北</sub> 和 s<sub>南</sub>。'
        '在轴对称的角度构造下，对整个球面积分，可以得到有向覆盖次数。</p>'
        '<p class="eq">d = m (s<sub>北</sub> − s<sub>南</sub>) / 2</p>'
        '<p>内边界保留 Z，外层每个反向缺陷带 −1。把球扩大，只有经过方向失去定义的点，次数才会变化。'
        '于是包住 N 个反向缺陷，远处读到 q = Z − N。拿走一份外部记录，内层的种类不必改变。</p>'
        '<h3>为什么还不能称为电荷的证明</h3>'
        '<p>要使这个整数真正产生电场，还必须给它一个耦合和传播方程。一个带八个单位的缺陷和八个单位缺陷，'
        '在远处可以读出同一总量。总量识别不了内部组成。</p>'
        '<p class="quote">若方向场强度不衰减，分开最后一对正负缺陷将需要无限能量。有限电离能要求场在远处改变行为。</p>'
        +sources(("球面次数与氦的检验","charge.md"),("原子序数定义","https://goldbook.iupac.org/terms/view/A00499")))


def hybrid():
    return sheet(6,"02　从方向到占用","盘面怎样补齐立体方向",
        "一圈薄盘缺少法线方向的读数。把盘翻到背面，还是原来那个平面。若能保存不同时间的方向相关量，倾斜的盘才可能补足立体信息。",
        '<h3>一档倾角可以支持四面体</h3>'
        '<p>法线绕固定轴均匀进动。取倾角的余弦平方 v，则三个一次方向的平均强度为'
        ' (1 + v)/4、(1 + v)/4、(1 − v)/2。三者相等要求 v = 1/3，对应倾角约 54.74°。</p>'
        '<p>再加常量方向 S，三根一次方向合记为 P。四个等价且正交的组合满足</p>'
        '<p class="eq">Hᵢ = ½ S + (√3 / 2) nᵢ · P　　 nᵢ · nⱼ = −1/3　(i ≠ j)</p>'
        '<p>由此得到 sp³ 的 109.47°。同一原则也给出 sp 的 180° 和 sp² 的 120°。'
        '几何能容纳四个邻居，不保证四个邻居的能量最低。</p>'
        '<h3>再加 d 与 f，一档就不够</h3>'
        +table(("要分辨的分量","独立方向","法线分布需要满足"),[
             ("常量和 p","1 + 3","v 的平均为 1/3"),
             ("再加 d","另有 5 个","v² 的平均为 1/5"),
             ("再加 f","另有 7 个","v³ 的平均为 1/7")])
        +'<p>按封面的两种倾角和权重，每种取七个法线方位，每个方位在环上取七点，共 98 个加权样本。'
        '从零次到六次的 84 个单项式都与球面平均相等。这足够保留 16 个方向的全部内积。</p>'
        '<h3>自由翻转的关键在于环怎样安装</h3>'
        '<p>若法线对准自由三轴刚体的中间轴，一旦 p 的权重正确，沿角动量方向的四阶平均就至多 3/16，'
        '达不到球面的 1/5。法线偏离中间轴不超过约 12.92° 时，仍不能同时满足这两个要求。</p>'
        '<p>若把环斜装在刚体上，有一组约 19.76° 的解经过七个随体周期，精确保留到 f 的全部方向内积。'
        '另两组经过九周期能保留到 g 的 25 个分量。其中一组的中间轴会翻过至少约 165.6°。</p>'
        '<p class="quote">这些偏角来自主动寻找的解。它们证明了运动在几何上可行。'
        '无视界的刚体也可以做到，尚须说明黑洞周围怎样形成、维持并记住这样的运动。</p>'
        +sources(("两档倾角","disk.md"),("斜装与自由翻转","tumble.md"),("存在性核对","tumble.py")))


def fixes(data):
    labels = {d["z"]:d for d in data}
    changes = []
    for z,d in labels.items():
        if z>108 or d["old"]==d["c"]:
            continue
        common = set(d["old"].split()) & set(d["c"].split())
        cut = lambda s:" ".join(x for x in s.split() if x not in common)
        changes.append((z,d["s"]+" "+d["zh"],cut(d["old"]),cut(d["c"]),d["gap"],
                        "可改" if d["alt"] else "确定"))
    return sheet(7,"02　从方向到占用","为什么原来的十三处会排错",
        "过去 108 项中有 95 项相符。改进之后，这 13 处分配也能拟合。下面只写发生变化的部分，空位由同一单元内部调动。",
        table(("序号","元素","原占用","修正后","差距","删去此项"),changes)
        +'<h3>以铌和铈为例</h3><p>铌有五份参与 s、d、p 的竞争。在 p 为空时，'
         'd 取三、四、五份的新代价依次是 −63、−64、−55。取四份胜出。'
         '铈的两份在 f 与 d 之间分配，d 取零、一、两份分别得到 20、16、29，中间状态最低。</p>'
         '<p>旧式只给单位间隔和偏好半满的角向代价，许多中间解被排除。'
         '现在给每对 d 记录加代价，让层号和总占用改变间隔，并开放 p 通道。差距指亚军比最低项多出的模型单位，没有换成能量。</p>'
         '<p class="quote">本页结果全部用于选择公式。删去一行后若能保持其余答案而改变这一行，就在末列标为“可改”。</p>'
        +sources(("完整代价式","exceptions.md"),("重新拟合","refit.py"),("NIST 数据",NIST)), "dense")


def compression(data):
    blocks = []
    colors = {"necessary":RUST,"fixed":"#acbec4","implied":GREEN}
    for d in data:
        x,y = 5+36.8*(d["x"]-1),6+22*(d["y"]-1)+(7 if d["y"]>=8 else 0)
        col = colors[d["kind"]] if d["z"]<=108 else "#e7ebec"
        blocks += [f'<rect x="{x}" y="{y}" width="34" height="20" fill="{col}"/>',
                   txt(x+17,y+14.8,d["s"],12.5,INK if col in ("#acbec4","#e7ebec") else "white","middle")]
    return sheet(8,"02　从方向到占用","26 行能确定多少答案",
        "两个占用式各有七个系数。若把每式同乘正常数，谁最低不会变，因此共有十二个独立的系数比。",
        figure(213,blocks,"橙色为必要约束，深绿为由约束推出，灰蓝为初排固定，浅灰为未计分的十项。")
        +'<h3>每一行都是一组不等式</h3>'
         '<p>把其它排布与目标排布的代价相减，每个差都必须大于零。合并重复条件后，共有 810 条不同约束。'
         '只要其中的 27 条成立，其余每条都可用它们的非负组合推出。27 条只来自 26 个元素，因为铈提供两条。</p>'
        +facts(("26","拿掉就能改变答案"),("61","依赖这些约束确定"),("21","初排已固定"))
        +'<p>这个最小集合依赖已经选择好的函数形式。若改用别的函数，依赖关系也会改变。'
         '主组态全对也没有消除光谱反例。铈仍被读为三重 H 态，参考是单重 G 态，两者的 J 均为 4。</p>'
         '<p class="quote">前 108 行还固定了后十项的外推。Ds 与 Rg 的 7s² 和一种相对论计算一致，'
         '皇家化学学会的元素页列 7s¹。这里保留分歧。</p>'
        +sources(("整数证书","cone.json"),("铈的能级","https://physics.nist.gov/PhysRefData/Handbook/Tables/ceriumtable5.htm"),
                 ("Ds 和 Rg","https://arxiv.org/abs/1910.01414")))


def ions():
    return sheet(9,"02　从方向到占用","换一批离子，优势还在吗",
        "中性公式直接搬到三至八次正离子上，只剩 326 / 615 项相符。另做一项在读入资料前先发布的高电荷检验。",
        '<h3>固定新规则，再取 q = 17 至 23 的资料</h3>'
         '<p>剩余数 N = Z − q。让角向代价随正电荷增长而下降，预测 5f 在 q = 20.5 附近移到 6s 之前。'
         '在原有 616 个位置中，584 个取得可用排布，任何一组不同都判错。</p>'
        +bars([("旧版阻塞",415,"#718b92"),("按层号排",529,"#718b92"),
               ("新角向代价",555,GREEN),("沿用 q = 16",564,RUST)],584)
        +'<p>只看新式与“沿用 q = 16”不一致的 40 项，新式单独答对 11 项，对照单独答对 20 项，'
         '另外九项两边都错。全表分数容易被 322 个各个算法都正确的简单位置抬高。</p>'
         '<h3>绝对能量是另一件事</h3>'
        +table(("能量估计，582 项","平均绝对误差","平均绝对相对误差"),[
            ("已有两点的经验割线","6.98 eV","1.08%"),
            ("按层号的估计","14.79 eV","2.28%"),("新角向代价的估计","15.18 eV","2.37%")])
        +'<p>数据库中有 461 项目标能量带理论标记，116 项带估计标记。相邻电离能差的最后七个窗口，'
         '仅两组数据完整，两组都在 N = 78 居首，但领先经不确定度检查后都不能保证。</p>'
         '<p class="quote">再到更高电荷，另 357 项新式全对。但简单的层号排序也全部正确。这 357 项并不能区分两种方法。</p>'
        +sources(("先发布的方案",HOME+"/commit/479c551432dbd32f3b2a777b676c8af4c03b825f"),
                 ("全部比较","ions.md"),("逐窗口峰位","peaks.csv")))


def mass_windows(data):
    selected=[(79,197),(50,124),(50,112),(8,16),(6,12)]
    parts=[line(125,163,645,163)]
    def scale(x):
        return 125+520*(x-.135)/.17
    for x in (.14,.16,.18,.20,.22,.24,.26,.28,.30):
        v = scale(x)
        parts.extend([line(v,4,v,166),txt(v,184,f"{x:.2f}",13,INK,"middle")])
    for i,(z,a) in enumerate(selected):
        d=data[z-1]
        _,l,h = next(m for m in d["m"] if m[0]==a)
        m=(l+h)/2e5
        lo,hi = [scale(((z+delta)**2-.125)/m**2) for delta in (-.5,.5)]
        y=18+31*i
        parts.extend([txt(9,y+5,d["zh"]+"-"+str(a),15),
                      line(lo,y,hi,y,GREEN if z==79 else INK,10)])
    for x in (.16,.25):
        parts.append(line(scale(x),3,scale(x),164,RUST,2))
    return sheet(10,"03　从质量反推元素","为什么全表都有例子，仍然失败",
        "假设场的质量、无量纲自旋和相对环位置相同，原子质量与上代黑洞的质量成正比。用中性原子质量除以原子质量单位 u，记为 x。",
        '<p class="eq">Z = 最接近 √(k x² + b) 的整数　　0 &lt; b &lt; 1/4</p>'
        +figure(194,parts,"固定 b = 1/8。横条表示能给出正确序号的 k 范围。两条竖线为 0.16 和 0.25。")
        +'<p>k 取 0.16 时，从有质量数据的核素中事后挑选，118 个名称都能找到例子，'
         '其中 15 个名称只能靠带估计号的质量。它把金-197 判为金，却把氧-16 读成序号 6。</p>'
         '<h3>让参数在所有可能值中选择</h3>'
         '<p>把每条核素允许的 k 范围写成一个区间。允许各行独立放宽 b，所得上界最多 52 个区间重合。'
         '再用共同 k = 0.19591、b = 1/8，确能选中 52 项。如果同一元素只要求一种稳定核素，最优为 37 个元素。</p>'
        +facts(("52 / 250","2026 版稳定基态"),("37 / 80","至少符合一种的元素"),("194 / 250","改用任意质量非降规律"))
        +'<p class="quote">锡-124 与锡-112 的质量比约为 1.107。若同属第 50 个窗口，'
         '它们的质量比不能超过约 1.020。换一个共同系数解决不了这个矛盾。</p>'
        +sources(("区间上限证明","masses.md"),("AME 与 NUBASE",MASS),("质量表","mass-atlas.csv")))


def isobars():
    return sheet(11,"03　从质量反推元素","同位素需要第二个内部计数",
        "同一种元素可以有不同质量。设完整单元内有带正单位和不带净荷的两类记录，合计为质量数 A。外部的可交换记录另计。",
        '<h3>固定 A，问哪种 Z 能量最低</h3>'
         '<p>若每份体积相近，半径约按 A 的立方根增加。外部排斥代价随 Z 的平方增大，随半径增大而减小。'
         '两类记录过度失衡也有代价。这两项已有成熟的核物理对照。</p>'
         '<p>为公平比较，直接采用半经验核质量公式的一组公开参数。先去掉配对，再恢复配对。'
         '还可另加旋转环的能量，或者只增加电荷排斥系数。后两种各有一个可调量，均在已知答案上选择。</p>'
        +table(("比较项","全局最低命中","相邻两边最低命中"),[
           ("没有奇偶配对","124","124"),("加入配对","167","197"),
           ("再加一个旋转项","168","198"),("只给排斥系数加 0.010","171","203")])
        +'<p>分母均为 250 个标稳定的基态。全局最低只能给同一个 A 一个答案。'
         '这批样本的 A 只有 204 种。只和相邻序号比较时可以同时接受多个答案，但也会错收放射性核素。</p>'
         '<h3>把唯一新增的一项拿掉</h3>'
         '<p>加入旋转项后，氪-83 从 37 改到正确的 36。去掉 A = 83 再核算，'
         '标准对照和允许任意非负旋转幅度的模型都只能命中 167 项。单独调整原公式中的排斥系数反而可以多解释几项。</p>'
         '<p class="quote">第二个计数让同位素有了位置，但没有给出它的来源。给定 A 后选 Z，也没有解释哪些 A 会在宇宙中形成。</p>'
        +sources(("上界计算","isobars.md"),("逐元素核素名单","isobars.csv"),
                 ("核质量公式","https://cyclotron.tamu.edu/reu-archive/2015%20lecture%20notes/reu_2015_natowitz.pdf#page=5")))


def oxygen():
    parts = []
    for y in (0,.5,1,1.5,2):
        h = 158-68*y
        parts += [line(50,h,635,h),txt(38,h+4,str(y),13,INK,"end")]
    points = " ".join(f"{50+5*j:.2f},{158-68*material.vapor(65+j*.25):.2f}" for j in range(118))
    parts.append(f'<polyline points="{points}" stroke="{GREEN}" stroke-width="3" fill="none"/>')
    for t in (65,70,75,80,85,90):
        parts.append(txt(50+20*(t-65),176,str(t),13,INK,"middle"))
    for t in (70,80,90.198):
        x,y=50+20*(t-65),158-68*material.vapor(t)
        parts.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{RUST}"/>')
    parts += [line(50,89.1,552,89.1,RUST,1.6),txt(55,80,"1 标准大气压",13,RUST),
              txt(16,14,"bar",13),txt(636,176,"K",13),txt(535,78,"90.2 K",14,RUST,"end")]
    return sheet(12,"04　从轨道到物性","氧为什么是气体",
        "氧的八份占用可排成 1s²2s²2p⁴。两个氧单元靠近，横向不利分支留下两份未配对记录。从这里到气体，还隔着分子之间的作用。",
        table(("组合","形式键级","未配对","解离能，约 eV"),[
              ("O₂⁺","2.5","1","6.665"),("O₂","2","2","5.117"),("O₂⁻","1.5","1","4.104")])
        +'<p>由氧原子和氧分子的电离能、电子亲和能作热化学循环，可以算出表中能量。'
         '失去一份增强约 1.548 eV，获得一份减弱约 1.013 eV。相同的分支和分离代价会让两步等大，遗漏了约 0.535 eV。</p>'
         '<h3>把分子间的蒸气压也算进来</h3>'
        +figure(181,parts,"NIST 的蒸气压拟合。标出的 70 K 和 80 K 两点给出约 89.98 K 的正常沸点估计。")
        +'<p>在两个温度间取汽化焓近似不变，反算得到约 7.30 kJ/mol。直接反解完整经验式约为 90.20 K。'
         '两点与完整曲线来自同一资料，不能算作独立预言。</p>'
         '<p class="quote">20 °C 为 293.15 K，高于氧的临界温度 154.58 K，常压又远低于临界压强。'
         '室温常压下氧是气体。模型仍须独立给出分子间势，才能把这一步也接上。</p>'
        +sources(("分子与相变","chemistry.md"),("NIST 氧分子","https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782447&Mask=4")))


def gold():
    return sheet(13,"04　从轨道到物性","金的两种稳定",
        "金、铜、银都给出满 d 和单独的 s。要比较氧化难易，应计算整个反应。要比较核素能否改变，则要从原子质量差出发。",
        '<h3>相同的氧化剂，不同的反应结果</h3>'
         '<p>在 25 °C、酸性水溶液中的标准电极条件下，取氧还原为水一侧的标准电势 1.229 V。'
         '下表指金属氧化为指定离子的反应，每摩尔金属单独计。</p>'
        +table(("电对","标准还原电势","氧化反应的自由能变化"),[
              ("Cu²⁺/Cu","+0.340 V","−171.6 kJ/mol"),("Ag⁺/Ag","+0.7996 V","−41.4 kJ/mol"),
              ("Au³⁺/Au","+1.498 V","+77.9 kJ/mol")])
        +'<p>这个指定反应对金不利。溶剂、配体和浓度都可能改变答案。实际反应速度还取决于表面和路径。'
         '这些数字需要电化学输入，无法由原子的一个占用式决定。</p>'
         '<h3>金-197 能否自发改变种类</h3>'
        +table(("通道","用于质量差的产物","释放能 Q"),[
              ("β⁻","汞-197","−0.60005 MeV"),("电子俘获","铂-197","−0.71999 MeV"),
              ("α","铱-193 与氦-4","+0.97162 MeV")])
        +'<p>前两条缺能量，第三条能量上允许。简化的库仑势估计给约 8.84 fm 的内半径、228 fm 的外转折点，'
         '穿透因子的十进对数约为 −99.8。这个量没有给出金的半衰期。</p>'
         '<p class="quote">在标稳定且有对应产物数据的 246 项中，68 项的 α 通道有正释放能。'
         '能量足够、过程足够快、实验已观测，是三项不同的判断。</p>'
        +sources(("各项计算","chemistry.md"),("标准电势","https://openstax.org/books/chemistry/pages/17-3-standard-reduction-potentials"),
                 ("核数据",MASS)))


def forces():
    return sheet(14,"05　进一步的问题","惯性、两极与四种作用",
        "一个原始场也许能让不同现象共享部分机制。要分清它能同时产生哪些量，哪些仍需独立自由度。",
        '<h3>两边拉力相消，为什么仍有惯性</h3>'
         '<p>一个半径 a 的球壳向外建立平滑实场。单元一起移动，场也要随之改变。'
         '把场随时间的变化平方积分，可以得到一项正的平移动能。即使方向力为零，这部分惯性也不会消失。</p>'
         '<p>若同一个场还要按今天的引力强度吸引，令传播速度等于光速，'
         '这个平直空间球壳模型给出的质量比例为</p>'
         '<p class="eq">ΔM / M = GM / (3 a c²)</p>'
         '<p>以氢原子质量和玻尔半径作例子，只约 7.83 × 10⁻⁴⁵。'
         '整体平移时内部相对转速可以不变。两股相反的内部流同样加速，总方向也可以仍然为零。</p>'
         '<p>如果旧宇宙的残留物按普通电子数产生额外引力，钛与铂应该落得不一样。'
         '用卫星自由落体实验作粗估，在没有相消项时，这一份贡献占平均加速度的比例至多约为 6.9 × 10⁻¹⁴。'
         '若残留物响应的是总能量，这一估计就不适用。</p>'
         '<h3>为什么两极有出口，还不一定有磁极</h3>'
         '<p>设正反两层的角速度为 Ω₊、Ω₋。受阻程度只看两种速率平方之和，有向环流则看两者之差。'
         '反转其中一层，赤道压力图不变，环流可以从零变为非零。交换两层的转速，环流变号。'
         '因此即使星球保持自转方向，内部也有可能发生磁极反转。还须说明这些流如何维持和反转。</p>'
         '<h3>一种底层活动需要几个读数</h3>'
         '<p>若所有物体只发出一个实数，两个物体的作用系数只由这两个数相乘，所得矩阵秩至多一。'
         '同时要求引力和静电时，取一个中性和一个带电物体就得到秩二。单个线性读数不够。</p>'
         '<p class="quote">给几何路径加一个内部周期角，可以同时出现几何偏转和随荷换向的作用。'
         '还没有从同一组条件推出四种真实作用的动力学、耦合强度与粒子种类。</p>'
        +sources(("场模型与限制","forces.md"),("自由落体检验","https://arxiv.org/abs/2209.15487"),
                 ("标准模型","https://home.cern/science/physics/standard-model/")))


def aeons():
    return sheet(15,"05　进一步的问题","极冷末期，极热开端",
        "同一个扰动，对旧记录可以很弱，对刚出现的结合结构却很强。要进一步说它们是同一次宇宙交接，还得过三关。",
        '<p class="eq">新外层的结合阈值 ≪ 扰动能 ≪ 旧记录的保存阈值</p>'
         '<h3>第一关　能否保留到交接</h3>'
         '<p>若沿用孤立黑洞的半经典质量损失，质量三次方随时间消耗。'
         '在永远不补给、消耗系数有正下界的版本里，原有的宏观黑洞不可能原封不动留到无限远。'
         '提前交接、残留结构或外部记录都需要新的保存机制。</p>'
         '<h3>第二关　能量与数目如何换算</h3>'
         '<p>将早期物质简化成氢和氦，原初氦质量份额取 0.245。忽略结合能差与小成分后，'
         '每个重子约对应 0.81625 个可成原子的单元。若热熵固定，按每个完整单元分摊，比按重子分摊多约 22.5%。'
         '先前每重子约 1.15 × 10¹⁰ 个玻尔兹曼常数的热熵，换成每个单元约为 1.41 × 10¹⁰ 个。'
         '这离容纳一个太阳质量黑洞的全部视界熵仍差约 67 个数量级。</p>'
         '<p>只把能量单位调小，两侧的温度数字可以差得很远，却不能自动产生热浴。'
         '还需指出哪些旧自由度将能量交给新成分，剩余的熵去了哪里，以及膨胀和相互作用怎样影响最后的丰度。</p>'
         '<p>若保留一对一的交接，后续核反应仍会合并或拆分单元。每个旧黑洞在交接时对应一个新单元，'
         '与今天每个原子都曾从未分合地存在，是两种强度不同的说法。</p>'
         '<h3>第三关　外部数据能不能辨认前身</h3>'
         '<p>一个有视界物体和另一个无视界的受约束环，若给出的外部读数完全一样，'
         '只依赖这些读数的占用、质量和成键程序就给出一样的结果。即使逐项答对，也不能据此选出前身。</p>'
         '<p class="quote">真正能推进假说的下一项证据，是先由黑洞数据给出一个无视界对照无法复制的定量差异，'
         '再说明这个差异怎样跨过交接，留在今天可测的量里。</p>'
        +sources(("数目与来源","origin.md"),("早期宇宙","https://science.nasa.gov/universe/overview/"),
                 ("核合成","https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf")))


def catalogue(data):
    cuts = [1,19,37,55,71,87,103,119]
    leads = [
        "最轻的三周期。从锂起看到 s 与 p 重复。该质量参数能够选中氢和氦的一部分稳定核素，却遗漏了所有稳定的碳和氧。",
        "第四周期。铬和铜的占用揭示同组分配的变化。给质量数 56 做核模型时，奇偶配对能将候选从 25 推到铁的 26。",
        "第五周期。铌、钌、铑、钯在旧版上都曾失配。锡有十个稳定基态样本，但此处固定的质量参数只认出其中一个。",
        "第六周期前半。铈与钍的可动部分都只有两份，层号不同使新式给出不同分配。钷在此口径下没有稳定样本。",
        "第六周期后半。金-197 在本例确实落入 79 的窗口。拿同一条质量规律回看第 16 页的氧，便能看到它的限制。",
        "第七周期前半。下列各行都没有本次纳入的稳定基态，但仍然可以检验中性占用。核素是否稳定和电子组态要分别评分。",
        "第七周期后半。铹需要让 7p 提前参与竞争。第 109 至 118 号没有计入 NIST 中性分母，最后十行只给理论外推。"]
    types = {"necessary":"必要","implied":"推出","fixed":"固定"}
    for page,(lo,end,lead) in enumerate(zip(cuts,cuts[1:],leads),16):
        chunk=data[lo-1:end-1]
        rows=[]
        for d in chunk:
            candidates = " ".join(a+("†" if a in d["estimate"] else "") for a in d["at16"])
            stable = " ".join(f'<span class="hit">{a}</span>' if str(a) in d["at16"]
                              else str(a) for a,_,_ in d["m"])
            rows.append((d["z"],f'{d["s"]} {d["zh"]}',d["c"],
                         types[d["kind"]] if d["z"]<=108 else "外推",candidates,stable or "无"))
        yield sheet(page,"06　逐元素对照　/　"+str(page-15)+" 之 7",
            f'{lo} 至 {end-1}　{chunk[0]["zh"]}至{chunk[-1]["zh"]}',lead,
            table(("序号","元素","修正的中性占用","依据","相符的 A","稳定基态的 A"),rows)
            +'<p class="note"><b>左侧</b>　给定序号看占用。必要表示 26 个约束元素之一，推出表示由这些约束确定，'
             '固定表示初排已选定。最后十项单列。</p>'
             '<p class="note"><b>右侧</b>　给定原子质量猜序号，固定 k = 0.16、b = 1/8。'
             '表内 A 是质量数。† 标记估计质量，末列的下划线表示同时相符。无稳定目标时不计分。</p>'
            +sources(("新版文字表","catalogue.md"),("质量数据","mass-atlas.csv"),("组态数据","neutral.csv")),
            "atlas")


def compatibility():
    picked = [r for r in build.rows("alignment.csv") if int(r["u"]) in (1,6,8,79,118)]
    display = [(r["u"],r["equatorial"],r["mean_f"],r["mean_g"],
                r["mean_g_near_flip"],r["max_mean_with_f_moments"]) for r in picked]
    return sheet(23,"07　回到出发点","编号与方向能否同时保留",
        "把第 4 页的整数选择和第 6 页的转动放在同一条环上。让激发的角动量沿环法线，驱动始终绕一根空间固定轴。",
        '<h3>随时重选，能否保住 8</h3>'
        '<p>用 s 表示法线与驱动轴的夹角余弦。改变倾角后，角动量沿驱动轴的投影也变了。'
        '只修改这个投影，保持环尺度 u 和驱动速度 β 不变。</p>'
        '<p class="eq">F(m, s) = √(u² + m²) − β s m</p>'
        '<p>要保留到 f，法线的绝对投影必须有时不超过约 0.340，有时至少达到约 0.861。'
        '跨度至少 2.53 倍。要让同一个不小于 2 的编号始终是最低项，允许的跨度却小于 5/3。'
        '两者矛盾。若到达零投影，最低项直接退到零。</p>'
        '<h3>按整段平均能量，只选一次</h3>'
        '<p>仍取 β = 1/√2，第一列是比较用的输入。中间三列分别使用三组自由转动。'
        '末列是能保留到 f 的所有取向分布里，最有利的平均驱动所能给出的编号。</p>'
        +table(("尺度 u","赤道","七周期","九周期","接近翻转","最有利"),display)
        +'<p>若把相位改写在固定的空间轴上，让薄环去读它，三组转动又有两组会经过相位失去定义的极点。'
        '另一组虽能保住绕数，沿环相位也不再均匀变化。</p>'
        '<p class="quote">可以先锁住编号，再让环转动。把环流的反作用计入以后，足够小的环流仍允许附近出现合适的解。'
        '还须解释谁负责锁定，以及怎样自然地选到新参数。</p>'
        +sources(("同步选择的界","coherent.md"),("全部 118 组","alignment.csv"),("锁定和反作用","gyrostat.md")))


def citations():
    return sheet(24,"08　复核","资料与复核路径",
        "下载项目后，打开 bridge 文件夹中的 index.html 可比较核素，打开 tumble.html 可观察自由翻转。"
        "两页都能离线使用。在仓库根目录运行 python3 verify.py 可检查本地数据与证明。",
        table(("想复查什么","直接入口"),[
            ("假说和原稿",link("项目首页",HOME)+"　"+link("证据与反例",DOC+"README.md")),
            ("整数选择",link("自由光轨道",DOC+"rings.md")+"　"+link("旋转受约束环",DOC+"selection.md")),
            ("方向场",link("球面次数",DOC+"charge.md")+"　"+link("薄环方向采样",DOC+"disk.md")+"　"+link("自由翻转",DOC+"tumble.md")),
            ("原子组态",link("Kramida 等，NIST ASD 5.12","https://doi.org/10.18434/T4W30F")+"　"+link("查询",NIST)),
            ("约束与反例",link("整数核对",DOC+"certificate.py")+"　"+link("逐项变化",DOC+"neutral.csv")),
            ("高电荷数据",link("预先记录的规则",DOC+"protocol.md")+"　"+link("完整评分",DOC+"scores.json")),
            ("质量评价",link("Huang 等，AME2026 I","https://doi.org/10.1088/1674-1137/aebcec")+"　"
                            +link("AME2026 II","https://doi.org/10.1088/1674-1137/aebceb")),
            ("核性质",link("Kondev 等，NUBASE2026","https://doi.org/10.1088/1674-1137/aebced")+"　"
                       +link("两版比较",DOC+"masses.md")),
            ("氧和金",link("气体与核稳定",DOC+"chemistry.md")+"　"+link("热化学数据","https://atct.anl.gov/Thermochemical%20Data/version%201.228/index.php")),
            ("物理条件",link("原始场与作用",DOC+"forces.md")+"　"+link("交接与热历史",DOC+"origin.md")),
            ("复算与版本",link("命令、数据文件及外部引文",DOC+"reproduce.md"))],"listing")
        +'<h3>本册的定位</h3><p>这份续篇保留旧版的比较结果，另列新拟合与新的数据范围。'
         '本代物理的现有量作为对照和输入。所有跨代对应都是研究假设，未获得直接观测证实。</p>'
         '<p class="note">假说提出者与项目归属为 flypop2-coder。原创文字与图示采用 CC BY 4.0，'
         '程序采用 Apache-2.0。外部数据和文献遵循各自的来源说明。资料核对至 2026 年 12 月。</p>'
         '<p class="quote">一个可以继续检验的问题　若先不看任何元素名称，'
         '能否由天体的自转、质量和环境直接给出只有黑洞边界才会留下的记录？</p>')


def document():
    data = build.join()
    pages = [cover(),contents(),light(),selection(),topology(),hybrid(),
             fixes(data),compression(data),ions(),mass_windows(data),isobars(),
             oxygen(),gold(),forces(),aeons(),*catalogue(data),compatibility(),citations()]
    if len(pages)!=COUNT or any(f'id="p{i}"' not in s for i,s in enumerate(pages,1)):
        raise ValueError("broken pagination")
    css = (HERE/"reader.css").read_text(encoding="utf8")
    return ('<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
            '<title>黑洞会成为下一代宇宙的原子吗？ · 证据与反例</title>'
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

    parts = {1:"封面",2:"目录",3:"从自转到整数",6:"从方向到占用",10:"从质量反推元素",
             12:"氧与金",14:"基本作用和跨代身份",16:"逐元素对照",23:"编号与方向",24:"资料与复核"}
    width,height = float(writer.pages[0].mediabox.width),float(writer.pages[0].mediabox.height)
    scratch = BytesIO()
    pdf = Canvas(scratch,pagesize=(width,height),invariant=1)
    for i in range(1,COUNT+1):
        category = sum(1 for j in parts if j<=i)-1
        pdf.setFillColor(HexColor(GREEN if i<16 else RUST))
        pdf.rect(width-6,height-75-71*category,6,42,stroke=0,fill=1)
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
    writer.add_metadata({"/Author":"flypop2-coder","/Subject":"黑洞与终局物质 · 从整数到元素的证据与反例"})
    writer.write(str(output))

    inspect(output)


def inspect(output):
    """Check the real PDF text, destinations, bookmarks and annotation targets."""
    from pypdf import PdfReader
    book = PdfReader(output)
    pages = [p.extract_text() for p in book.pages]
    if len(pages)!=COUNT or [book.get_destination_page_number(b) for b in book.outline]!=[
            0,1,2,5,9,11,13,15,22,23]:
        raise ValueError("incorrect page order or bookmarks")
    if re.search(r"[\u2e80-\u2fd5\ufffd]","".join(pages)):
        raise ValueError([(i+1,re.findall(r".{0,4}[\u2e80-\u2fd5\ufffd].{0,4}",p)) for i,p in enumerate(pages) if re.search(r"[\u2e80-\u2fd5\ufffd]",p)])
    clean = lambda t:re.sub(r"\s+","",unicodedata.normalize("NFKC",t))
    data = build.join()
    cut = [0,18,36,54,70,86,102,118]
    for i,(left,right) in enumerate(zip(cut,cut[1:]),15):
        body = clean(pages[i])
        for e in data[left:right]:
            expected = clean(str(e["z"])+e["s"]+e["zh"]+e["c"])
            if body.count(expected)!=1:
                raise ValueError("check row on page "+str(i+1)+": "+e["s"])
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
    print(f"PDF ok: {COUNT} pages, 118 rows, {len(book.outline)} bookmarks, {nav} page and {links} source links.")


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
        print("Supplement source, 118 labels and PDF hashes checked.")
        return
    WORK.mkdir(parents=True,exist_ok=True)
    html = WORK/"evidence.html"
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
                        "--disable-component-update","--no-pdf-header-footer",
                        f"--user-data-dir={tmp}",f"--print-to-pdf={raw}",html.as_uri()],
                       check=True,timeout=120)
        finalize(raw,final)
        shutil.copyfile(final,PDF)
    PDF.with_suffix(".json").write_text(json.dumps(digests(doc),indent=2)+"\n",encoding="utf8")
    print(PDF)


if __name__=="__main__":
    main()
