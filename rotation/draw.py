# SPDX-License-Identifier: Apache-2.0
"""Rebuild the polar projection of the q=2 regular-timing example."""
from pathlib import Path
import math
from model import solve,profile


def palette(u):
    anchors=[(15,37,60),(22,75,102),(28,137,150),(85,192,186),(251,223,129)]
    t=4*max(0,min(1,u))
    j=min(3,int(t))
    return '#'+''.join(f'{round(a+(b-a)*(t-j)):02x}' for a,b in zip(anchors[j],anchors[j+1]))


def render():
    defs=[]
    panels=[]
    for index,ratio in enumerate((0.,.2,.5)):
        s=solve(2,ratio)
        # Inside the polar cap, projected radius = 2*sin(theta) = p.
        value=lambda radius:profile(radius,s.extra)/s.peak
        stops=''.join(f'<stop offset="{i}%" stop-color="{palette(value(i/100))}"/>' for i in range(101))
        defs.append(f'<radialGradient id="p{index}">{stops}</radialGradient>')
        points=' '.join(f'{i},{398-56*value(abs(i)/105):.2f}' for i in range(-105,106))
        loc='极点' if s.peak_deg==0 else f'离极点 {s.peak_deg:.2f}°'
        dx=105*math.sin(math.radians(s.peak_deg))*2
        peaks=[0] if dx==0 else [-dx,dx]
        markers=''.join(f'<circle cx="{x:.2f}" cy="342" r="4" fill="#ffe39c"/>' for x in peaks)
        panels.append(f'''<g transform="translate({190+350*index} 0)" text-anchor="middle">
  <text y="98" class="label">转送 {ratio:.0%}</text>
  <circle cy="221" r="105" fill="url(#p{index})" stroke="#4c6c80"/>
  <path d="M-6 221H6 M0 215V227" stroke="#eaf6ff" stroke-width="1.5"/>
  <path d="M-105 398H105 M0 334V399" stroke="#60798a" stroke-dasharray="3 4"/>
  <polyline points="{points}" fill="none" stroke="#81d9d8" stroke-width="2.5" />
  {markers}
  <text y="433">{loc}</text>
</g>''')
    return '''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 510" width="1080" height="510" role="img" aria-labelledby="title desc">
<title id="title">受阻的变化可以转送时，峰值从环上移到极点</title>
<desc id="desc">三个球面极区的正投影，转送比例依次为零、百分之二十、百分之五十。每个圆覆盖离极点三十度以内的范围。</desc>
<style>text{fill:#e6f2fb;font:20px "PingFang SC","Noto Sans CJK SC","Microsoft YaHei",sans-serif}.label{font-size:22px;font-weight:600}.caption{font-size:17px;fill:#bdd0df}</style>
<rect width="1080" height="510" rx="20" fill="#091b2e"/>
<defs>''' + ''.join(defs) + '''</defs>
<text x="36" y="45" style="font-size:26px;font-weight:650">受阻以后，能不能换个地方继续？</text>
<text x="1040" y="44" text-anchor="end" class="caption">规律更换　·　赤道每拍两次</text>
<path d="M36 62H1044 M365 86V436 M715 86V436 M36 454H1044" stroke="#304962"/>
''' + ''.join(panels) + '''
<text x="540" y="487" text-anchor="middle" class="caption">从极点俯视 30° 以内的区域。十字标出极点，下方曲线沿直径取值。每幅按自身峰值着色，亮度仅供比较位置。</text>
</svg>
'''


if __name__=="__main__":
    Path(__file__).with_name("polar.svg").write_text(render(),encoding="utf-8")
