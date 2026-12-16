# SPDX-License-Identifier: Apache-2.0
"""Orthographic projection of two ordered, outgoing sequences."""
from math import cos,sin,pi
from pathlib import Path


def point(s,t):
    # One turn per unit t. The projected turning coordinates are unchanged.
    angle=2*pi*t
    return 550+s*(114+139*t),212-49*cos(angle),sin(angle)


def render():
    parts=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 395" width="1100" height="395" role="img" aria-labelledby="title description">
<title id="title">同一个转动次序，沿轴向两端传出</title>
<desc id="description">球体左右两端都向外延伸，记录都依次经过一二三四。每一步沿轴前进的方向相反，所以两串记录互成镜像。</desc>
<style>text{font:19px "PingFang SC","Noto Sans CJK SC","Microsoft YaHei",sans-serif;fill:#eaf3fa} .label{font-weight:600;font-size:21px}.note{fill:#bdcfde;font-size:17px}.idx{font:600 15px Arial,sans-serif;fill:#091b2e}</style>
<defs><linearGradient id="p"><stop stop-color="#14334d"/><stop offset=".5" stop-color="#ba7a52"/><stop offset="1" stop-color="#14334d"/></linearGradient></defs>
<rect width="1100" height="395" rx="20" fill="#091b2e"/>
<text x="35" y="46" style="font-size:26px;font-weight:650">同一转动次序，两端同时向外</text>
<text class="note" x="1065" y="45" text-anchor="end">实线在近侧，虚线在远侧</text>
<path d="M35 66H1065 M35 340H1065" stroke="#36536c"/>
<path d="M46 212H1054" stroke="#8cabc1" stroke-dasharray="4 5"/>
<circle cx="550" cy="212" r="86" fill="url(#p)" stroke="#86a3b7"/>
<ellipse cx="550" cy="212" rx="19" ry="86" fill="none" stroke="#f2c396" stroke-width="1.2" stroke-dasharray="4 5"/>
<path d="M550 126A19 86 0 0 1 567 249L562 238M567 249L574 240" stroke="#ffe3c0" stroke-width="2.5" fill="none"/>
<text text-anchor="middle" class="note" x="550" y="324">共同的次序</text>''']
    for s,color in [(-1,"#66d9d6"),(1,"#ffbd7a")]:
        cx=550+s*300
        parts.append(f'<text x="{cx}" y="103" text-anchor="middle" class="label">绕向 {"−" if s<0 else "+"}</text>')
        x0=550+s*124
        x1=550+s*469
        parts.append(f'<path d="M{x0} 304 H{x1} l{-s*13} -8 M{x1} 304 l{-s*13} 8" fill="none" stroke="{color}" stroke-width="2.6"/>')
        for segment in range(5):
            pts=[point(s,segment/2+i/100) for i in range(51)]
            path=' '.join(f'{x:.2f},{y:.2f}' for x,y,z in pts)
            style=' stroke-dasharray="6 6" opacity=".6"' if segment%2 else ''
            parts.append(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="4" stroke-linecap="round"{style}/>')
        for i in range(4):
            x,y,_=point(s,i/4)
            parts.append(f'<circle cx="{x}" cy="{y:.2f}" r="12" fill="{color}" stroke="#091b2e" stroke-width="2"/>')
            parts.append(f'<text x="{x}" y="{y+5:.2f}" class="idx" text-anchor="middle">{i+1}</text>')
    parts.append('''<text x="550" y="373" class="note" text-anchor="middle">两端都按 1、2、3、4 的顺序延伸。正负号只区分空间绕向，箭头表示向外传递。</text>
</svg>''')
    return '\n'.join(parts)+'\n'


if __name__=="__main__":
    Path(__file__).with_name("opposite.svg").write_text(render(),encoding="utf-8")
