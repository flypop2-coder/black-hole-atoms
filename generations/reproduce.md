# 跨代计算的输入、文件和独立复核

[总览](README.md) · [模型](scales.md) · [遗留物](memory.md) · [残光](closure.md) · [可打印读本](../output/pdf/black-hole-atoms-generations-zh.pdf)

2026 年 12 月核对。所有命令从仓库根目录运行。普通计算和离线核对只需 Python 3.10 或更新版本的标准库。网页可直接在本地浏览器打开，计算时无需网络。

## 先复算三种历史

```sh
python3 generations/history.py --depth 1 --index -1 0 1
python3 generations/history.py --depth 3 --q 0.5 --index -1 0 1
python3 generations/history.py --depth inf --q 0.5 --step 0.5 --index -3 -2 -1 0 1
python3 generations/exchange.py --start 2 --stop 100 --q 0.5
```

`--mass` 指本代主黑洞质量，单位 kg。`--spin` 为无量纲 Kerr 自旋，`--q` 为折算后的独立冷物质代际系数，`--depth` 从每次交接向前追溯的代数，`--step` 为长度和时间每代相乘的因子。有限深度是每次交接都使用同样长度的历史窗口。`--helium` 是分给氦的重子比例，`--extra` 是退出时新侧的额外辐射与普通热浴能量比，`--g` 同时设置热能和熵的自由度。更一般的配置可传给 [Transfer](core.py)。`--digits` 控制小数点后的位数。

未知量不能靠改变显示精度确定。内部运算使用 76 位十进制工作精度，记录表按 16 位有效数字导出，便于回归测试。输入常数的实测不确定度和不同物理假设之间的差异远大于数值舍入误差。没有测得任何相邻宇宙参数。

## 程序与数据

| 入口 | 用途 |
|---|---|
| [core.py](core.py) · [history.py](history.py) · [history.csv](history.csv) | 热方程、各代常数和时间。3 套尺度、4 种历史、5 个年代，共 60 行 |
| [memory.py](memory.py) · [memory.csv](memory.csv) | 12 组保留率，含相位、统计、远古份额和额外辐射 |
| [clocks.py](clocks.py) · [conditions.csv](conditions.csv) | 两种总份数、六种质量选择与双视界温差 |
| [exchange.py](exchange.py) · [exchange.csv](exchange.csv) | 3 种冷质量份数与 4 种吸收区间，反求转换率与逃逸辐射上限 |
| [field.py](field.py) · [constraints.py](constraints.py) · [checks.json](checks.json) | 独立原始场、光子计数、熵、温度、无量纲常数响应和限制 |
| [tables.py](tables.py) · [sensitivity.csv](sensitivity.csv) | 数值表和六个输入的 64 种高低端组合 |
| [radii.py](radii.py) · [envelopes.csv](envelopes.csv) | 118 个元素的质量和视界投影上界，99 个元素有表列半径 |
| [test_generations.py](test_generations.py) · [independent.py](independent.py) | 标准库回归与可选独立数值算法 |
| [index.html](index.html) · [站点生成器](site.py) · [网页交叉核对](check.mjs) | 可独立复制的离线页，源为 [模板](page.html)、[样式](page.css)、[计算](lab.js)和[控件](controls.js) |
| [reader.py](reader.py) · [reader.css](reader.css) | 可编辑的中文读本排版源 |

`history.csv` 的 `incoming_primary_kg` 是产生本代标记的前身，`self_primary_kg` 是本代将传出的主黑洞。`exit_*` 是本代热开端的量，`sample_*` 是从本代向下一代交接时按数量反推的旧取样面。`vacuum_ratio` 是本代的残光映到下一代的真空能倍数。`whole_proper_duration_yr` 的 `inf` 表示在永久正真空前提下，固有时间无界。`depth` 的 `inf` 表示无限多代，二者不可互换。

## 离线核对

```sh
python3 generations/test_generations.py
python3 generations/radii.py
python3 generations/tables.py --check
python3 generations/site.py --check
python3 generations/reader.py --check
node generations/check.mjs python3
```

- 34 项标准库测试包括 128 对随机背景、与[原交接计算](../aeons/model.py)的低温和高温比较、两种积分、变量换算、温度反解、光子不等式、退化参数、光能移入冷物质的守恒检验、端点排序和暴力枚举。
- 网页测试使用 Node.js。用 412 组输入对比 Python 与 JavaScript 的结果，遍历 8,008 组代数和保留率，包含发散点。页面中的原始场参数按[独立外场分支](field.md)进入温度和投影，旧时钟忽略极小的外场背景修正。辐射条形图独立试用 1% 输入，没有再把它加进主模型。吸收对照单独采用无自转、无额外场质量和固定的转换区间。
- 从根目录运行 `python3 verify.py --web` 会连同原项目一并检查。若要更新输出，把 `tables.py` 或 `site.py` 的 `--check` 换成 `--write`。普通检查不改文件。

### 可选的独立数值方法

```sh
python3 -m venv .venv
.venv/bin/python -m pip install scipy
.venv/bin/python generations/independent.py --count 4096
```

[独立程序](independent.py)从两侧总能量和数密度建立残差，以对数能量求根。热端从旧侧的真空、尘埃和场直接求积分，冷端积分 $`d\ln a/H`$ ，每十组再反求一次等温质量。沿用相同的假设，避免复用主求根式和年龄级数。固定随机种子 629112。在 Python 3.12.11、SciPy 1.18.1、NumPy 2.5.5 上对 4,096 组输入，最大相对差约 $`3.15\times10^{-14}`$ ，检查阈值 $`3\times10^{-11}`$ 。还用 SciPy 的 DOP853 方法独立演化旧光、冷物质和时钟，12 组转移的最大相对残差约为 4.12 × 10⁻¹³。这是计算一致性，不能代替物理验证。

## 输入版本和来源

- [BIPM 定义常数](https://www.bipm.org/en/measurement-units/si-defining-constants)、[NIST CODATA 2022](https://physics.nist.gov/cuu/Constants/)和[机器可读表](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)提供 $`c,h,k_B,e,G,m_e,m_p,\mathrm u,\alpha`$ 等。费米常数选用该份 NIST 文件中的 $`1.1663787\times10^{-5}`$ GeV⁻²。强耦合采用 [PDG 2025 常数表](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-phys-constants.pdf)在 Z 玻色子质量处的 0.1180。两套表的末位修订可能不同。太阳质量用 [IAU 名义太阳引力参数](https://arxiv.org/abs/1605.09788)除以所用 $`G`$ 。一年为 31,557,600 秒。
- [Planck 2018 基本模型](https://arxiv.org/abs/1807.06209)的 $`H_0=67.4\pm0.5`$ km s⁻¹ Mpc⁻¹、 $`\Omega_m=0.315\pm0.007`$ 和 [Fixsen](https://arxiv.org/abs/0911.1955)的 $`T_0=2.72548\pm0.00057`$ K 是本代参照。没有重新拟合天空数据。取 $`\Omega_\Lambda=1-\Omega_m`$ 是尘埃与真空的晚期近似。
- 净重子光子比用 [PDG 2025 核合成综述](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf#page=7)的 $`(6.115\pm0.038)\times10^{-10}`$ 。普通热熵近似用 [PDG 宇宙学式 22.50](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-cosmology.pdf#page=13)的 7.04。高温参考用[标准模型相对论性理想极限](https://cds.cern.ch/record/360593/files/9807454.pdf?version=1#page=8) 106.75，忽略相互作用修正、未知粒子和温度依赖。额外辐射和张量谱条件另见[适用范围](limits.md)。
- [AME 与 NUBASE 2026](https://amdc.impcas.ac.cn/web/masseval.html)及 [IAEA AMDC](https://www-nds.iaea.org/amdc/)用于质量和基态标签。氢-1 取 1.00782503191 u，氦-4 取 4.00260325465 u。用[既有解析器](../bridge/mass.py)核对。NUBASE 中有标签但所查 AME 质量表中缺少的氟-32、氟-33 不参与计算。元素半径来自 [PubChem](https://pubchem.ncbi.nlm.nih.gov/ptable/atomic-radius/) 的[元素 CSV](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV)。单个元素的数值不能当作独立测得的同位素半径。
- 64 个角点采用上列四个带范围的宇宙参数，另取 $`G=(6.67430\pm0.00015)\times10^{-11}`$ SI 与 $`Y=0.240,0.250`$ 。氦的上下端是人为拓宽的例子，不能解释为观测误差。角点不含参数相关性、跨代理论误差、真实置信区间或全域极值证明。

### 可选的原始来源重读

```sh
python3 generations/radii.py --fetch
python3 generations/radii.py --directory /path/to/files
```

任选一种。前者通过 HTTPS 读取 [mass.mas26](https://amdc.impcas.ac.cn/masstables/Ame2026/mass.mas26)、[nubase_1.mas26](https://amdc.impcas.ac.cn/masstables/Ame2026/nubase_1.mas26)、PubChem CSV 与 NIST 常数表。后者要求同目录中的四份文件依次名为 `mass.mas26`、`nubase_1.mas26`、`pubchem.csv`、`constants.txt`。核对 SHA-256、12 个常数、两种质量、稳定区间和 118 行数据。输入摘要见 [radii.py 的 PIN](radii.py)。若网页更新，先报告文件变化并继续比对所用字段。没有显式传入 `--write` 时不覆盖数据。

## 生成和验证读本

```sh
python3 generations/reader.py --write
.venv/bin/python -m pip install reportlab pypdf
.venv/bin/python generations/reader.py --pdf
.venv/bin/python generations/reader.py --inspect
```

第一条生成本地排版稿 `tmp/pdfs/generations.html`。输出 PDF 还需要 Chrome 或 Chromium 及中文字体，发布时使用 ReportLab 4.4.9 和 pypdf 6.21.4。浏览器负责中文排版，程序补充页边定位、进度线、书签和元数据，并逐页核对标题、目录和来源链接。离线 `--check` 用标准库比对排版源和已发布 PDF 的摘要，不要求不同平台重新生成的二进制文件完全一致。项目自产文字、代码和外部数据的许可区分见[首页](../README.md#来源与许可)。
