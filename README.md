# 黑洞与终局物质

如果一代宇宙的极冷末期是下一代的极热开端，黑洞能否保留身份，成为下一代完整的原子？怎样区分温标的变化和真正的物质转变？

这是 **flypop2-coder** 提出的宇宙尺度与物质演化假说。项目公开了数学构造、失败条件、图示和复算代码。历史档案另收录早期九次提问与七份 AI 答复。

[先读两代宇宙的交接](aeons/README.md) · [黑洞原子的杂化方向](cold/README.md) · [历史问答](archive/README.md) · [勘误](docs/errata.md) · [下载全部文件](https://github.com/flypop2-coder/black-hole-atoms/archive/refs/heads/main.zip)

> **研究状态**　探索性理论模型，尚未经过同行评议。现有观测没有证实上一代宇宙、跨代黑洞身份或黑洞原子。文中证明只对列明的假设成立。

## 从上一代的冷末期到本代的热汤

![两次假设的交接，各代分别以扰动能和本代结合能的比值衡量冷热](aeons/timeline.svg)

**为什么同一份扰动能显得既冷又热？** 如果它远低于旧结构的结合能，却远高于下一代的结合能，两边会得到相反的判断。同比例改动所有单位无法达到这个效果。[跨代模型](aeons/README.md)把两边的尺钟、物质和热熵放进同一组计算。

**什么可以保留下来？** 若每个黑洞留下一个可计数的标记，倒数匹配与能量守恒要求交接初期每个标记的非辐射质量尺度随新尺度因子的平方增长。把旧黑洞的固定质量原样带过去会与这条关系冲突。[完整推导](aeons/derivation.md)给出了两组反算、剩余辐射的观测限制，以及单靠平均间距处的旧引力为什么难以加热。

**冷却后能否成键？** [低温模型](cold/README.md)让所有黑洞都参与相互作用。在选定的饱和响应下，直线、三角形和四面体通过小扰动及解离检验。三角双锥能抵抗轻微扰动，却有能量更低的拆法。加入持续宇宙排斥后，[正四面体先沿改变形状的方向失稳](cold/expansion.md)。

## 从一把尺子到四条键

**一把尺子。** 在固定距离 $D$ 内，长度为 $\ell_0s(t)$ 的尺子可排下 $D/(\ell_0s(t))$ 把。尺长减半，读数就翻倍。若时钟周期也缩短，同一过程在两种时间坐标下可能呈现不同的加速度。[尺钟、红移与单向边界的推导](docs/model.md)还给出一个保持表观膨胀却没有陷获区的反例。

**四个方向。** 在三维空间里，一个常数模式与三个方向模式可以组合成四个相互等价的方向，两两夹角约为 $109.47^\circ$。它们与理想 sp³ 杂化共享这组几何关系。从四个方向到稳定的四条键，还需要能量模型。[成键专题](sp3/README.md)对比了四面体、平面构型和周期晶格。

![从一个黑洞单元的四个定向态，到四个近邻和向外延伸的网络](sp3/sp3-coordination.svg)

**一个会转向的环。** 黑洞自转提供进动轴，吸积盘用一个测试环近似。给四个通道分配不同权重，可以构造有中间轴不稳定性的方向方程。改变进动强度，就能比较保持倾角、同侧偏转、跨过赤道和趋近完全翻转四种轨迹。[离线演示](demo/index.html)展示这一条件模型。

## 资料索引

| 资料 | 内容 |
| --- | --- |
| [两代宇宙](aeons/README.md) · [公式与假设](aeons/derivation.md) · [33 项基准值](aeons/benchmarks.csv) · [离线计算页](aeons/index.html) | 交接面、有效质量、热熵、黑洞间距与可观测的额外辐射。 |
| [一至十二配位](cold/README.md) · [精确证明](cold/proof.md) · [宇宙排斥](cold/expansion.md) · [全部方向与系数](cold/hybrids.csv) | 另一种成键模型，直接假设方向响应饱和，给出正反两组参数和可复算结果。 |
| [问答阅读版](archive/README.md) · [逐条原文 JSON](archive/messages.json) | 按日期保留重复提问、完整长图引文和历次答复。对话从 2026 年 9 月延续到 12 月。 |
| [条件模型](docs/model.md) · [订正说明](docs/errata.md) | 尺子与钟、红移、单向边界、离散物质、四面体响应、盘环稳定性及可检验的反例。 |
| [Word 旧稿说明](archive/2026-10/README.md) · [原始 DOCX](archive/2026-10/黑洞即原子_统一构造.docx) · [生成脚本](archive/2026-10/build_docx.py) | 2026 年 10 月的历史版本。保留原稿中的术语与数值，请对照勘误阅读。 |
| [sp³ 成键专题](sp3/README.md) · [矢量示意图](sp3/sp3-coordination.svg) · [计算程序](sp3/verify_sp3.py) | 从一个中心到四个近邻，检验角度选择、扰动稳定性与周期网络。 |
| [尺度反演宇宙论长图](poster/scale-inversion.png) · [排版源码](poster/index.html) · [背景原图](poster/assets/cosmic-scale-inversion.png) | 2160 × 14400 像素的五章原稿，记录早期推理。长图和 Word 均保留旧版表述。 |
| [盘环演示](demo/index.html) · [原始交互片段](demo/source/ring-orientation.html) · [离线打包](demo/build.py) · [轨迹测试](demo/check.mjs) | 四组可拖动、可播放的方向轨迹，测试直接使用演示页里的函数。 |

## 在本地查看与复算

GitHub 文件页显示 HTML 源码。下载并解压[仓库 ZIP](https://github.com/flypop2-coder/black-hole-atoms/archive/refs/heads/main.zip) 后，用浏览器打开 `aeons/index.html` 可离线改变两代的能量阈值、旧真空能和热量转化比例。打开 `demo/index.html` 可查看盘环进动。两页都无需服务器。

先在仓库根目录验证交接条件、两代数值和小扰动证明。需要 Python 3.10 或更高版本，仅使用标准库。最后一行是可选的 Node.js 计算页交叉检查。

```sh
python3 aeons/model.py --check
python3 aeons/test_model.py
python3 cold/simplex_exact.py
python3 cold/breakup_bound.py
node aeons/check.mjs
```

重算一至十二配位的数值表需要 NumPy 和 SciPy。请参阅[复算步骤](cold/README.md#复算资料)，其中列有固定依赖版本和对照参数。

长图的 PNG 可以直接查看。若要编辑排版，请保留 `poster/assets/` 的目录结构，打开 `poster/index.html` 时需要联网加载 MathJax。Word 生成脚本会覆盖工作目录里的同名文件，请按[隔离重建步骤](archive/2026-10/README.md)运行。

在仓库根目录运行以下命令可复算成键模型。需要 Python 3 和 NumPy。

```sh
python3 -m pip install numpy
python3 sp3/verify_sp3.py
```

脚本使用固定随机种子。检查包含 10,000 组方向、6 个模式权重、250 组各向异性参数，以及 64 个单元与 128 条键组成的周期晶格。测试检验假设下的计算，不能代替天文观测。

离线页已经包含在仓库里。如果修改了原始交互片段，可用 Python 3 重新打包，并用 Node.js 复核四组轨迹和控件。两步都只用标准库。

```sh
python3 demo/build.py
python3 demo/build.py --check
node demo/check.mjs
```

## 来源与许可

问题和研究设想由 [flypop2-coder](https://github.com/flypop2-coder) 提出。问答明确区分提问与 AI 答复。推导、插图、代码和资料整理包含生成式 AI 辅助内容。尚未经过同行评议。引用时请注明所用版本，欢迎在 [Issues](https://github.com/flypop2-coder/black-hole-atoms/issues) 提交反例、计算复核和文献订正。

- 本项目的程序代码采用 [Apache License 2.0](LICENSE)，包括 Python、JavaScript 和 HTML 中的程序与排版代码。
- 本项目可授权的原创文字、问答、图示与长图采用 [CC BY 4.0](LICENSES/CC-BY-4.0.txt)，包括嵌在程序中的文稿。转载或改编时请注明项目与作者、链接到[许可说明](https://creativecommons.org/licenses/by/4.0/)，并标明所作修改。
- 外部论文、数据来源、引用材料与第三方依赖沿用各自的权利声明和许可。

建议署名为 [flypop2-coder，《黑洞与终局物质》](https://github.com/flypop2-coder/black-hole-atoms)（含 AI 辅助内容，图文 CC BY 4.0）。
