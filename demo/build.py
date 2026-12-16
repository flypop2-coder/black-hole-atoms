"""从归档的交互片段生成一个无需网络的演示页。只用 Python 标准库。"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "source" / "ring-orientation.html"
OUTPUT = ROOT / "index.html"

HEADER = """<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light dark">
<title>四面体通道与盘环转向 · 黑洞与终局物质</title>
<style>
:root {
  --background: #fff;
  --foreground: #14283c;
  --muted: #526575;
  --viz-series-1: #1460a2;
  --viz-series-2: #b94410;
}
@media (prefers-color-scheme: dark) {
  :root {
    --background: #101b27;
    --foreground: #e4edf7;
    --muted: #b2c1cd;
    --viz-series-1: #7cc5ff;
    --viz-series-2: #ffae7a;
  }
}
* {box-sizing: border-box}
body {
  margin: 0 auto;
  padding: clamp(16px,4vw,42px) 16px;
  background: var(--background);
  color: var(--foreground);
  max-width: 820px;
  font: 16px/1.6 system-ui,"PingFang SC","Microsoft YaHei",sans-serif;
}
h1,p {margin: 0}
h1 {font-size: clamp(21px,4.5vw,27px); font-weight: 650}
.text-muted,aside {color: var(--muted)}
.text-small,aside {font-size: 14px}
.viz-controls {display: grid; grid-template-columns: repeat(4,1fr); gap: 8px}
@media (max-width: 530px) {.viz-controls {grid-template-columns: repeat(2,1fr)}}
button {
  font: inherit;
  color: inherit;
  background: var(--background);
  border: 1px solid var(--hair);
  border-radius: 8px;
  padding: 6px 10px;
  min-height: 44px;
  cursor: pointer;
}
button[aria-pressed="true"], #rt-play {
  background: var(--ax);
  color: var(--background);
  border-color: var(--ax);
}
button:hover {box-shadow: 0 0 0 2px var(--ax)}
:focus-visible {outline: 3px solid var(--mv); outline-offset: 3px}
#rt-play {min-width: 76px}
input[type="range"] {width: 100%; margin: 0; min-height: 30px; accent-color: var(--ax)}
.sr-only {position: absolute; width: 1px; height: 1px; overflow: hidden; clip-path: inset(50%)}
aside {margin-top: 18px; border-top: 1px solid color-mix(in srgb,var(--foreground) 18%,var(--background)); padding-top: 15px}
aside p+p {margin-top: 6px}
</style>
</head>
<body>
<main>
<noscript>请启用浏览器的 JavaScript 以查看盘环转向。</noscript>
"""
FOOTER = """<aside>
  <p>选择一组参数，拖动滑块或按播放。左图的四个数字是方向权重，右图的箭头表示盘环角动量。观察箭头能否越过赤道，再看它是否回到原来的一侧。</p>
  <p>这是固定参数下的理想盘环模型。翻转极限仅在无限长的时间区间内达到 180°，画面展示有限的一段。图中没有模拟真实吸积盘的流体和辐射。</p>
</aside>
</main>
</body>
</html>
"""


def build():
    fragment = SOURCE.read_text(encoding="utf-8")
    # 离线页用文字按钮，保留原始的方向函数、绘图和计时逻辑。
    for name, label in (("play", "播放"), ("pause", "暂停")):
        icon = f'<i data-lucide="{name}" aria-hidden="true"></i>'
        assert fragment.count(icon) == 1
        fragment = fragment.replace(icon, label)
    fragment = fragment.replace("padding-inline-end:88px;", "")
    fragment = fragment.replace("<h3>", "<h1>").replace("</h3>", "</h1>")
    # 在打开页面时从初始位置开始，不需要宿主的状态存储服务。
    fragment = "".join(line for line in fragment.splitlines(keepends=True)
                       if "window.openai?.setWidgetState" not in line)
    start = fragment.index("    function restore(state)")
    end = fragment.index("    new ResizeObserver", start)
    fragment = fragment[:start] + "    setPlaying(false);\n    render();\n" + fragment[end:]
    assert "window.openai" not in fragment and "data-lucide" not in fragment
    return HEADER + fragment.rstrip() + "\n" + FOOTER


if __name__ == "__main__":
    document = build()
    if sys.argv[1:] == ["--check"]:
        if document != OUTPUT.read_text(encoding="utf-8"):
            raise SystemExit("离线页需要重新生成。请运行 python3 demo/build.py")
        print("离线页与源文件一致")
    elif len(sys.argv) == 1:
        OUTPUT.write_text(document, encoding="utf-8")
    else:
        raise SystemExit("python3 demo/build.py [--check]")
