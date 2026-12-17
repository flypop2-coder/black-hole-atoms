# SPDX-License-Identifier: Apache-2.0
"""Typeset a 36-page A4 reader from the same 118 entries as the offline page.

python3 elements/book.py --write   # HTML in tmp/pdfs
python3 elements/book.py --pdf     # also print with a locally installed Chrome
python3 elements/book.py --check   # only validate layout data and the published PDF header
"""
from __future__ import annotations

import argparse
import json
from hashlib import sha256
import re
from html import escape
from math import cos, pi, sin
from pathlib import Path
import shutil
import subprocess
import tempfile

from build import ENDS, ORD, periodic, records
from compare import saved
from reference import ROOT

WORK = ROOT.parent/"tmp"/"pdfs"
PDF = ROOT.parent/"output"/"pdf"/"black-hole-atoms-118-zh.pdf"
BASE = "https://github.com/flypop2-coder/black-hole-atoms"
DOC = BASE+"/blob/main/elements/"
COUNT = 36
PLAN = ((2,), (4, 4), (4, 4), (4, 4, 4, 3, 3), (4, 4, 4, 3, 3), (4,)*8, (4,)*8)
HEADINGS = {
    1: "第一份记录与第一次闭合",
    3: "从单份交换到四个方向", 7: "半满之后，空位逐个减少",
    11: "更长的滞后，相似的外层", 15: "三个、两个、一个空位",
    19: "为什么 4s 先于 3d", 23: "铬的 4s 为什么少了一份",
    27: "从镍到铜，哪一份转到 d", 31: "填完 d，再次打开 p",
    34: "同一周期的固体、液体和气体",
    37: "第五周期从 5s 重新开始", 41: "铌和钌为什么成为反例",
    45: "钯的两份偏差与银的全满", 49: "外层的一对是否参与",
    52: "接近闭合仍能发生反应",
    55: "第一次接近 f 通道", 59: "向七个方向逐一填入",
    63: "铕和钆怎样保留半满", 67: "用空位读出另一半",
    71: "回到 d，钨打破同列规律", 75: "同样十份，铂为何不同",
    79: "金、汞与两种不同的闭合", 83: "第一个三十二位周期的终点",
    87: "第二次打开长周期", 91: "同样的净差，不同的排布",
    95: "七个方向与第八份记录", 99: "5f 的最后四个位置",
    103: "铹越过了重排的边界", 107: "从参考指派走到理论类推",
    111: "第七周期的 d 如何收尾", 115: "填到 118，还有没有下一位",
}
INSETS = {
    31: ("为什么第三十一位回到主族", "从氩到锌一共增加十二份，先填 4s 的两份和 3d 的十份。"
         "从镓开始，4p 接过接下来的六份。外部反复出现三份、四份、五份的组合，内部背景却已改变。"),
    34: ("相同方向数为什么会有不同物态", "溴和氯都只差一份，常温下却一液一气。"
         "两颗单元能否彼此结合，与许多分子之间是否还能凝聚，是两个不同的能量问题。"),
    49: ("同一种输入给不出三个答案", "看上一页的钯，再回看镍和后面的铂。三者的 s 与 d 一共十份。"
         "若只读这个总量，模型不会知道该挪走零份、一份还是两份。这给重排规则设下了上限。"),
    52: ("第五十四位之后为什么多了十四份", "沿用同一组损失比，6s 后面的 4f 比 5d 先到。"
         "这次在两个 s 与六个 p 之间，除了十个 d，还要加进十四个 f。新周期因此能放三十二份。"),
}


def sheet(page, section, inner, cls="", label="", jump=None):
    left = f'<a href="{BASE}">黑洞与终局物质</a>'
    tail = ('<a href="#p2">返回总表</a>' if not jump else
            f'<a href="{jump}">项目原文与计算</a>')
    return (f'<section class="paper {cls}" id="p{page}">'
            f'<div class="head">{left}<span>{section}</span></div>'
            f'{inner}<div class="foot">{tail}<span>{label}</span>'
            f'<b>{page:02d} / {COUNT}</b></div></section>')


def cover():
    drawing = ['<svg class="figure" viewBox="0 0 680 444" xmlns="http://www.w3.org/2000/svg" '
               'role="img" aria-label="八周期相位的示意图，圆周外侧共 118 个采样标记">'
               '<g transform="translate(340 222)">']
    for i in range(118):
        t = 360*i/118
        color = "#ae471e" if i%15 == 0 else "#69978b"
        drawing.append(f'<path d="M0 -202v{13 if i%15==0 else 5}" stroke="{color}" '
                       f'stroke-width="1.7" transform="rotate({t:.6f})"/>')
    for r in (86, 131, 183):
        drawing.append(f'<circle r="{r}" stroke="#cddbd6" stroke-width="1" fill="none"/>')
    for j in range(11):
        pts = []
        for i in range(640):
            t = 2*pi*i/640-pi/2
            r = 133+4.8*(j-5)+(25-.65*abs(j-5))*cos(8*t+.09*(j-5))
            pts.append(f"{r*cos(t):.2f},{r*sin(t):.2f}")
        color = "#086858" if j!=5 else "#b45021"
        drawing.append(f'<path d="M{" L".join(pts)} Z" fill="none" stroke="{color}" '
                       f'stroke-width="{2.2 if j==5 else 1.2}"/>')
    drawing.append('<circle r="71" fill="#142f36"/><circle r="79" fill="none" stroke="#37685f" '
                   'stroke-width="1.5"/><text fill="white" font-family="Arial" font-size="52" '
                   'text-anchor="middle" y="16">O</text></g></svg>')
    body = ('<h1>一个黑洞，一个原子</h1><div class="subtitle">从氢到鿫的 118 个位置</div>'
            + "".join(drawing) +
            '<div class="figcaption"><span>以氧为例</span><span>绕行一周　/　相位重复八次</span></div>'
            '<p class="question"><b>假如一个上代黑洞整体成为下一代的一个原子，'
            '什么会让它成为氧，又是什么会让另一个黑洞成为金？</b></p>'
            '<p class="statement">这本图册用一套自定的外场规则生成候选排布，逐一和本代元素对照。'
            '封面波纹只表示相位变化。跨代身份仍是假说，尚无实验确认。</p>')
    return sheet(1,"元素图册　 /　 2026.12",body,"hero","研究设想　flypop2-coder　·　含 AI 辅助内容",BASE)


def overview(data):
    body = ('<div class="top"><div class="eyebrow">01 - 118　 /　 阅读索引</div>'
            '<h2>七个周期，七次闭合</h2></div>'+periodic(data)+
            '<table class="contents"><thead><tr><th>周期</th><th>范围</th><th>新开通道</th>'
            '<th>占用相符 / 可比</th><th>页码</th></tr></thead><tbody>')
    first = 4
    for t,group in enumerate(PLAN,1):
        group_data = [e for e in data if e["period"]==t]
        lo,hi = group_data[0],group_data[-1]
        hit = sum(e["configuration_match"] is True for e in group_data)
        available = sum(e["configuration_match"] is not None for e in group_data)
        title = ("1s","2s  2p","3s  3p","4s  3d  4p","5s  4d  5p",
                 "6s  4f  5d  6p","7s  5f  6d  7p")[t-1]
        pages = str(first) if len(group)==1 else f"{first} - {first+len(group)-1}"
        body += (f'<tr><td><a href="#p{first}">第{ORD[t-1]}周期</a></td>'
                 f'<td>{lo["z"]} {lo["symbol"]} 至 {hi["z"]} {hi["symbol"]}</td>'
                 f'<td>{title}</td><td>{hit} / {available}</td>'
                 f'<td><a href="#p{first}">{pages}</a></td></tr>')
        first += len(group)
    body += ('</tbody></table><p class="sub">点周期或页码跳读，点元素符号查资料。'
             '第 3 页讲规则，35 页讲分子，36 页列检验和出处。</p>')
    return sheet(2,"总表　 /　 中性占用",body,"overview","数据核对　2026 年 12 月 17 日",DOC+"README.md")


def step(number, title, text):
    return (f'<div class="step"><span class="index">{number:02d}</span>'
            f'<div><h3>{title}</h3><p>{text}</p></div></div>')


def guide():
    body = ('<div class="top"><div class="eyebrow">模型的四步　 /　 以氧为例</div>'
            '<h2>同一个黑洞，怎样留下八圈</h2></div>'
            '<div class="bar">每个对象始终只算一个黑洞。三个数分别是沿闭路积累的驱动圈数 X、'
            '锁定后的整数 Z、可交换的记录数 N。改变 N 会改变电荷，未必改变 Z。</div>')
    body += step(1,"交接前，比较两种时间",
        "信号环行一周用 T，自转图样重复一次用 P。若 X = T / P 为 8.2，"
        "要求相位首尾闭合、偏差的平方和最小，就选离它最近的 8 个整周。"
        "恰好 8.5 时，八圈和九圈同价。这里假设冷却前能调节，之后可以锁定。")
    body += step(2,"交接后，给每一圈配一份反向记录",
        "若留下净绕数的代价够高，八圈倾向接入八份记录。记录本身需要独立读回，"
        "重复写入同一模式会混淆。两种先后次序能区分时，每个方向能各放一份。")
    body += step(3,"按一次往返的损耗排队",
        "球面角向的 s、p、d、f 分别有 1、3、5、7 个独立方向，容量为 2、6、10、14。"
        "选取已知顺序容许的损失比 7/4，八份记录依次排成 1s² 2s² 2p⁴。"
        "相邻组有时还会重新分配。")
    body += step(4,"两种次序先后填入，读出方向净差",
        "氧的 2p 有三个方向。先给每个方向放一份，再将第四份与其中一份配对，净差为 2。"
        "若两颗这样的单元接通，两个方向可以给同一个伙伴，也可以分别给不同伙伴。")
    body += ('<div class="guideRow"><b>氧</b><span>2s</span><div class="boxes"><b>↑↓</b></div>'
             '<span>2p</span><div class="boxes"><b>↑↓</b><b>↑</b><b>↑</b></div>'
             '<span>箭头表示两种次序，剩两份没有配对。</span></div>')
    body += ('<div class="rule"><h3>逐项页怎么看</h3>'
             '<p class="caption">方括号省略上一周期末的完整占用。X 的两端不包括在选择区间内。'
             '光谱项的首数是多重度，末数是总角动量，° 表示奇宇称。'
             '“成对、分离、长链”只在三种候选中比较。现实物态标签采用 PubChem 前六周期的标准态。</p>'
             '<div class="legend"><span class="status">占用相符</span><span class="status bad">占用有差异</span>'
             '<span class="status none">未计分</span><span>只核对中性组态，不代表跨代假说获证。</span></div></div>')
    return sheet(3,"阅读说明　 /　 假设与推论",body,"feature","现实中的原子序数由核内质子数定义",DOC+"mechanism.md")


def entry(e):
    z = e["z"]
    tag, status = {True: ("", "占用相符"),False: ("bad","占用有差异"),
                   None: ("none","未计分")}[e["configuration_match"]]
    ambient = e["standard_state"]+"态" if e["standard_state"] else "物态未核对"
    return f'''
    <article class="entry" id="z{z}">
      <a class="key" href="{escape(e['rsc'])}">
        <span class="z">Z　{z}</span>
        <b>{e["symbol"]}</b><span class="cn">{e["chinese"]}</span>
        <span class="en">{e["english"]}</span>
      </a>
      <div class="entrytext">
        <div class="itemhead"><span class="config">{escape(e["abbreviated"])}</span>
          <span class="status {tag}">{status}</span></div>
        <p>{escape(e["reading"])}</p><p class="limit">{escape(e["limit"])}</p>
        <div class="meta"><span>X　{z-.5} - {z+.5}</span><span>净差 {e["excess"]}</span>
        <span>{escape(e["term"])}</span><span>{e["contact"]}</span><span>{ambient}</span></div>
      </div>
    </article>'''


def group(page, t, position, group_data):
    first,last = group_data[0],group_data[-1]
    z=first["z"]
    body = (f'<div class="top"><div class="between"><span class="eyebrow">'
            f'第{ORD[t-1]}周期　 /　 {position} / {len(PLAN[t-1])}</span>'
            f'<span class="bandname">{first["symbol"]} - {last["symbol"]}</span></div>'
            f'<h2>{HEADINGS[z]}</h2></div>'
            '<div class="entries">'+"".join(entry(e) for e in group_data)+'</div>')
    if z==1:
        body += ('<div class="extra"><div class="bar"><h3>为什么氦后面不接着放第三份</h3>'
                 '层号由滞后阶次与角阶的和再加一得到。第一层的两者都只能取零，'
                 '只有一个球对称方向。两种次序都使用后，第三份必须换到另一个模式。'
                 '若不要求独立读回，所有记录都可以挤在最低模式，这种周期就消失了。</div>'
                 '<p class="caption">氢和氦只相差一圈。氢还留着一个配对位置，氦则闭合。'
                 '这说明一处记录的变化可以改变单元与外界交换的方式。</p></div>')
    elif z in INSETS:
        h,p=INSETS[z]
        body+=f'<div class="extra"><div class="bar"><h3>{h}</h3>{p}</div></div>'
    label = "末行依次给出驱动圈数区间、方向净差、模型光谱项、连接候选和标准态"
    if t==7:
        label="第 109 至 118 号的中性占用只作推演，第七周期不核对物态"
    return sheet(page,f'元素逐项　 /　 {z:03d} - {last["z"]:03d}',body,"items",label)


def joining():
    body = ('<div class="top"><div class="eyebrow">结合与物态　 /　 三个不同层次</div>'
            '<h2>从单个原子到分子，再到物态</h2></div>')
    body += step(1,"一个碳单元为什么能开出四个方向",
        "原有的 2s²2p² 只有两个单占方向。若将一份 2s 调至 2p，需花 3/4 个代价单位。"
        "四个伙伴各能完成一次接触时，多出两次接触。每次收益超过 3/8 就能补回代价。"
        "再要求四种组合等价又正交，夹角为 109.47°。")
    body += step(2,"两个氧单元怎样分配十二份外部记录",
        "扣去各自的 1s 背景，两个氧单元各剩六份。让沿连线的方向与 s 混合，"
        "分裂出低、高两支。p 的低支占六份，高支占两份。低减高再除以二，"
        "得到形式键级 2。高支两份仍可分处两个横向方向。")
    body += ('<table class="contents"><tr><th>组合</th><th>合计 p 占用</th>'
             '<th>形式键级</th><th>未配对数</th><th>无量纲收益</th></tr>')
    from dimer import solve
    for z,symbol in enumerate("BCNOF",5):
        s=solve(z)
        body+=(f'<tr><td>{symbol}₂</td><td>{2*(z-4)}</td><td>{s.order}</td>'
               f'<td>{s.unpaired}</td><td>{s.gain:.5f}</td></tr>')
    body+='</table>'
    body+=step(3,"一群分子能否凝聚，还需要分子之间的作用",
        "另一项均匀接通模型分别给出分离、成对、延展连接的代价。"
        "示例中氧选择成对，金选择长链。即使在同一批参数下得到这两种偏好，"
        "仍不能直接读出沸点或金属的耐腐蚀性。")
    body+=('<div class="bar warn"><b>解离能的反例</b>　第二步的矩阵要求氧分子的收益正好居于氮和氟之间。'
           '用两端的 0 K 解离能定标，氧的估计为 547.939 kJ/mol，'
           '比 ATcT 1.228 的参考结果高约 54.253 kJ/mol。</div>'
           '<p class="caption">金的反例也在能量上。用其他六个周期的原子估计金的第一电离能，'
           '得到约 6.86 eV，低于 NIST 的约 9.23 eV。正确的外层排布还解释不了耐腐蚀。</p>')
    return sheet(35,"双中心模型　 /　 能量检查",body,"science","几个近似回答不同的问题，代价不能相加",DOC+"properties.md")


def references():
    body = ('<div class="top"><div class="eyebrow">研究记录　 /　 复核入口</div>'
            '<h2>哪些结论经得起对照</h2></div>'
            '<table class="contents"><tr><th>比较对象</th><th>方法</th><th>结果</th></tr>'
            '<tr><td>中性占用</td><td>固定次序</td><td>88 / 108</td></tr>'
            '<tr><td>中性占用</td><td>允许相邻组重排</td><td>95 / 108</td></tr>'
            '<tr><td>中性占用和完整光谱项</td><td>要求两项都符</td><td>92 / 104</td></tr>'
            '<tr><td>另查三至八次正离子</td><td>阻塞后重排</td><td>533 / 615</td></tr>'
            '<tr><td>相同的高电荷样本</td><td>只加阻塞</td><td>547 / 615</td></tr>'
            '<tr><td>第一电离能</td><td>留出整周期，98 项平均绝对误差</td><td>0.706 eV</td></tr></table>'
            '<div class="bar">参考资料参与了模型选择。高电荷比较先固定程序再读取对应资料。'
            '数据库中有理论与半经验值。图中的符合数不等于假说成立的概率。</div>'
            '<div class="links rule"><h3>两个有用的限制</h3>'
            '<p><b>相同总数给不出三个答案。</b> 镍、钯、铂的 s 和 d 都有十份。'
            '现实分别要求 d 占八、十、九份。只看搭配种类和总数，当前这类重排最多符合 96 / 108。</p>'
            '<p><b>分子不决定物态。</b> 把分离或成对都视为气体，默认参数只能符合 66 / 86。'
            '无论怎样调两个非负参数，最多符合 74 项。一律猜非气体反而能符合 75 项。</p></div>'
            '<div class="links rule"><h3>原始资料与完整推导</h3>'
            '<p>元素名称与性质　<a href="https://www.chemsoc.org.cn/a2613.html">中国化学会</a>　'
            '<a href="https://periodic-table.rsc.org/">英国皇家化学学会</a>　'
            '<a href="https://pubchem.ncbi.nlm.nih.gov/ptable/">PubChem</a></p>'
            '<p>原子组态、光谱与能量　<a href="https://doi.org/10.18434/T4W30F">NIST ASD 5.12</a>　'
            '<a href="https://atct.anl.gov/Thermochemical%20Data/version%201.228/index.php">ATcT 1.228</a></p>'
            f'<p>项目文档　<a href="{DOC}formation.md">自转和冷却</a>　<a href="{DOC}mechanism.md">七个周期</a>　'
            f'<a href="{DOC}properties.md">成键</a>　<a href="{DOC}checks.md">检验</a>　'
            f'<a href="{DOC}sources.md">全部来源与复算</a></p></div>'
            '<div class="tail">研究设想与项目　flypop2-coder　　整理与计算含生成式 AI 辅助内容<br>'
            '原创文字与图示采用 CC BY 4.0。外部资料适用原来源条款。<br>'
            f'<a href="{BASE}">github.com/flypop2-coder/black-hole-atoms</a></div>')
    return sheet(36,"结论与局限　 /　 参考资料",body,"science","探索性模型，未经同行评议")


def document():
    data = list(records(saved()[0]))
    pages = [cover(),overview(data),guide()]
    i=0
    for t,group_sizes in enumerate(PLAN,1):
        for position, size in enumerate(group_sizes,1):
            chunk = data[i:i+size]
            if len(chunk)!=size or any(e["period"]!=t for e in chunk):
                raise ValueError("inconsistent period")
            pages.append(group(len(pages)+1,t,position,chunk))
            i+=size
        if i!=ENDS[t-1]:
            raise ValueError(t)
    pages.extend((joining(),references()))
    if len(pages)!=COUNT or i!=118:
        raise ValueError("incomplete book")
    css=(ROOT/"book.css").read_text(encoding="utf8")
    return ('<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
            '<title>一个黑洞，一个原子 · 从氢到鿫的 118 个位置</title>'
            f'<style>{css}</style></head><body>'+"\n".join(pages)+'</body></html>\n')


def searchable(source, destination):
    """Fix duplicated Kangxi-radical glyph codes sometimes chosen by macOS.
    Only the Unicode text mapping is changed. Leave glyphs and page content alone.
    """
    from pypdf import PdfReader, PdfWriter
    import unicodedata

    extra = dict(zip("⻅⻆⻓⻚⻧⻬","见角长页卤齐"))

    def alias(match):
        value = chr(int(match[2],16))
        if value not in extra and not 0x2f00 <= ord(value) <= 0x2fd5:
            return match[0]
        mapped = extra.get(value,unicodedata.normalize("NFKC", value))
        return f"{match[1]}<{ord(mapped):04X}>"

    writer=PdfWriter(clone_from=str(source))
    if len(writer.pages)!=COUNT:
        raise ValueError("check fonts, page size and margins")
    changed, seen = 0, set()
    for page in writer.pages:
        for font in page["/Resources"]["/Font"].values():
            stream = font.get_object().get("/ToUnicode")
            if stream is None or stream.idnum in seen:
                continue
            seen.add(stream.idnum)
            cmap = stream.get_object()
            data = cmap.get_data().decode("latin1")
            def repair(block):
                return re.sub(r"(?m)^([ \t]*<[a-fA-F0-9]+>[ \t]+)<([a-fA-F0-9]{4})>",
                              alias, block[0])
            updated = re.sub(r"(?s)beginbfchar.*?endbfchar", repair, data)
            if updated != data:
                changed += 1
                cmap.set_data(updated.encode("latin1"))
    writer.add_metadata({"/Author":"flypop2-coder",
                         "/Subject":"黑洞与终局物质 · 118 种元素的假说与核对"})
    writer.write(str(destination))
    pdf = PdfReader(destination)
    text = "".join(page.extract_text() for page in pdf.pages)
    if re.search(r"[\u2e80-\u2fd5\ufffd]", text):
        raise ValueError("recheck PDF to-Unicode mappings")
    def normalized(value):
        return re.sub(r"\s+", "", unicodedata.normalize("NFKC",value))

    content = normalized(text)
    links = {ref.get_object().get("/A",{}).get("/URI","") for page in pdf.pages
             for ref in page.get("/Annots",[])}
    for e in records(saved()[0]):
        for key in ("chinese", "english", "reading", "limit", "abbreviated", "term"):
            if normalized(e[key]) not in content:
                raise ValueError("check font coverage and text for "+e["symbol"]+" "+key)
        if e["rsc"] not in links:
            raise ValueError("missing link for "+e["symbol"])
    print("PDF text verified, corrected mappings in",changed,"font subsets.")


def hashes(html, path):
    return {"source":sha256(html.encode("utf8")).hexdigest(),
            "pdf":sha256(path.read_bytes()).hexdigest()}


def publish(source, html):
    PDF.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as temp:
        out = Path(temp)/PDF.name
        searchable(source,out)
        shutil.copyfile(out,PDF)
    PDF.with_suffix(".json").write_text(
        json.dumps(hashes(html,PDF),indent=2)+"\n",encoding="utf8")
    print(PDF)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check",action="store_true")
    action.add_argument("--write",action="store_true")
    action.add_argument("--pdf",action="store_true")
    action.add_argument("--finish",type=Path,help="check and normalize a print of this HTML")
    args=parser.parse_args()
    html=document()
    if args.check:
        if (html.count('<article class="entry"')!=118 or html.count('<section class="paper ')!=36
                or not PDF.is_file() or PDF.read_bytes()[:5]!=b"%PDF-"):
            raise SystemExit("Expected a 36-page layout, 118 entries, and an exported PDF")
        if hashes(html,PDF)!=json.loads(PDF.with_suffix(".json").read_text(encoding="utf8")):
            raise SystemExit("Book source or PDF changed. Rebuild using --pdf after review.")
        print("Book layout covers 118 elements, source and PDF digests agree.")
        return
    WORK.mkdir(parents=True,exist_ok=True)
    src=WORK/"atlas.html"
    src.write_text(html,encoding="utf8")
    print(src)
    if args.finish:
        publish(args.finish,html)
    if args.pdf:
        programs=("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                  "google-chrome","chromium","chrome")
        chrome=next((p for p in programs if shutil.which(p)),None)
        if not chrome:
            raise SystemExit("Open the generated HTML and print A4 at 100% without headers or margins.")
        PDF.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=WORK) as temp:
            target=Path(temp)/PDF.name
            subprocess.run([chrome,"--headless","--no-first-run","--disable-background-networking",
                            "--disable-component-update","--no-pdf-header-footer",
                            f"--user-data-dir={temp}",f"--print-to-pdf={target}",src.as_uri()],
                           check=True, timeout=120)
            publish(target,html)


if __name__ == "__main__":
    main()
