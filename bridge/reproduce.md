# 怎样复核这批结论

[结论总览](README.md) · [项目首页](../README.md) · [118 行对照](catalogue.md) · [上一批原子资料](../elements/sources.md)

以下命令从仓库根目录运行。2026 年 12 月核对。建议先离线检查，再选择要从原始记录重做的部分。所有实例均不需要账号或密钥。

## 离线检查

Python 3.10 或更新版本即可运行第一条，第二条还需支持 BigInt 与 ES 模块的 Node.js。任选一条。两者都不会联网或重写已发布的数值表。

```sh
python3 verify.py
python3 verify.py --web
```

- 本专题的 [57 个测试](test_bridge.py)还可以用 `python3 bridge/test_bridge.py` 单独运行。它们覆盖光轨道的极限、旋转环、两极、方向矩、占用、核素、离子、热化学和场的反例。
- `python3 bridge/certificate.py` 用整数核对[给定的非负组合和反例向量](cone.json)。这证明选定的函数族中哪些排布被其它条件强制确定。**它不访问 NIST**，不能独立证明观测标签正确。
- `python3 bridge/mass.py` 用[向外包住表列值和一份表列不确定度的区间](enclosures.csv)检验精确上下界。两端的整数要除以 100000 才得到以 u 为单位的数值。与质量数 A 区分。
- `python3 bridge/build.py --check` 从各张表重新拼出 [文字表](catalogue.md)与[单文件实验](index.html)。`node bridge/check.mjs python3` 另用两种算法逐格核对 13,001 个滑块位置、每档 250 条，共 3,250,250 个分类结果。滑块只展示固定 b 的一段，覆盖全部连续参数的证明见[区间法](masses.md)。
- 浏览器可直接在解压后打开 `bridge/index.html`。生成源为 [page.html](page.html) 和 [solver.js](solver.js)。`page.html` 内尚未填入数据。

## 三轴刚体的独立验证

[薄环自由翻转](tumble.md)的检验分四步。前三条已经随 `verify.py --web` 一起运行。最后一条是可选的第二种积分方法，使用下文的 NumPy 和 SciPy 环境。

```sh
python3 bridge/tumble.py
python3 bridge/attitude.py
node bridge/track.mjs python3
.venv/bin/python bridge/harmonics.py
```

1. [tumble.py](tumble.py) 使用[整数外包算法](../cluster/enclose.py)检验三个小区间内的根和下一项失败的界，不使用浮点优化结果作证明。
2. [attitude.py](attitude.py) 对三组刚体直接求解姿态四元数。每例步数加倍，检查方位闭合、能量和角矩的误差。
3. [track.mjs](track.mjs) 从[离线页](tumble.html)中取出计算函数，与第二步的姿态在 803 个时刻逐一对比，还测试偏角与安装方向。浏览器可直接打开 `tumble.html`，无网络依赖。
4. [harmonics.py](harmonics.py) 改用三阶旋转矩阵的九个分量，另用 DOP853 推进。每周期取 768 个时刻，对真实轨迹上的环点直接计算复球谐函数和内积矩阵。

## 把编号和方向放到同一个物体上

- `python3 bridge/coherent.py --check` 复算[极点、投影、平均驱动与相位代价](coherent.md)，检查 [118 组编号](alignment.csv)。每行的 u 是按赤道解设置的输入值。三组被动旋转与最有利平均值均用区间核算整数选择。改变推导时可用 `--write` 重建该表。网页的 354 个转动结果也由 [track.mjs](track.mjs) 对照这张表。
- `.venv/bin/python bridge/gyrostat.py` 用下文的 NumPy 与 SciPy 环境重做[锁定后的反作用](gyrostat.md)。三组初态各取两个环流方向，同时打印固定参数和重求参数的结果。用能量曲线求参数，另用矩阵微分方程重做姿态。具体的非零算例只作数值检验，局部存在性证明使用隐函数定理。

## 从公开资料重新计算

### 原子主组态与电离能

使用 Kramida、Ralchenko、Reader 和 NIST ASD Team 的 [NIST Atomic Spectra Database 5.12](https://doi.org/10.18434/T4W30F) 与[电离能查询](https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html)。下载字段见 [reference.py](../elements/reference.py) 的 ENDPOINT、FILES、FIELDS 和 [ions.py](ions.py) 的 SOURCE。电离级的罗马数字等于电荷数 q 加一。按 Ground Shells 比较整套占用，按 Ground Level 另比项符号，能量单位 eV。没有数值或指派时保留缺失。

```sh
python3 bridge/neutral.py --fetch
python3 bridge/ions.py --fetch
```

| 存为 | q | 取数和用途 |
|---|---:|---|
| `all.csv`、`singly.csv`、`doubly.csv`、`high.csv` | 0 至 8 | [原有四个查询](../elements/sources.md)，中性拟合与转用检验 |
| `later.csv` | 9 至 16 | [上一轮查询](../elements/sources.md)，提供 q 为 12 和 16 的对照 |
| `third.csv` | 17 至 23 | [H 至 Og，XVIII 至 XXIV](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=H-Og+XVIII-XXIV&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on)，主检验只取 Z 不超过 108 |
| `stress.csv` | 24 至 40 | [H 至 Og，XXV 至 XLI](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=H-Og+XXV-XLI&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on)，另取 N 从 47 到 67 |

原始响应的 SHA-256 见 [neutral.json](neutral.json) 与 [scores.json](scores.json) 的 `raw_sha256`。不要用电子表格软件重新保存输入，它可能改变原始字节。脚本读出带引号的字段，不执行其中的公式。若官网更新导致哈希不同，先核对新旧记录与版本。摘要不同本身不说明物理结论改变。

**检验顺序可以追溯。** [479c551](https://github.com/flypop2-coder/black-hole-atoms/commit/479c551432dbd32f3b2a777b676c8af4c03b825f) 先记下第三轮离子规则与筛选范围，然后才载入上表最后两批响应。它没有排除既有原子知识的影响。[2042c3f](https://github.com/flypop2-coder/black-hole-atoms/commit/2042c3f7c6a23fc94ce43fd16e851a6068c54885) 先另存中性式和超重元素输出。前 108 行在选择函数时就已看过，最后十项只作理论比较。两次工作目的不同。[第三轮方案](protocol.md) · [中性拟合声明](neutral-plan.md)

### 核质量与稳定基态

入口为 [IAEA 原子质量数据中心](https://www-nds.iaea.org/amdc/)。采用[两版评价论文和筛选说明](masses.md#数据与复核)对应的定宽纯文本。每版分别匹配 Z 与 A，使用 AME 中性原子质量和 NUBASE 基态稳定标记。保留估计号，不以同位素丰度或元素平均原子量替代质量。

| 版次 | 质量表 | 核性质表 | 本次标稳定的基态 |
|---|---|---|---:|
| 2020 | [mass_1.mas20](https://amdc.impcas.ac.cn/masstables/Ame2020/mass_1.mas20) | [nubase_4.mas20](https://amdc.impcas.ac.cn/masstables/Ame2020/nubase_4.mas20) | 253 |
| 2026 | [mass.mas26](https://amdc.impcas.ac.cn/masstables/Ame2026/mass.mas26) | [nubase_1.mas26](https://amdc.impcas.ac.cn/masstables/Ame2026/nubase_1.mas26) | 250 |

```sh
python3 bridge/mass.py --fetch
```

上面三条 `--fetch` 命令只在内存中读取并比较。也可以将各项来源按表中原文件名存到同一个目录，以下用 `DATA` 代指该目录。最后一条还会输出对 2026 年全部可匹配核素的相邻最低点分类，便于统计误收了多少放射性核素。

```sh
python3 bridge/neutral.py --directory DATA
python3 bridge/ions.py --directory DATA
python3 bridge/mass.py --directory DATA
python3 bridge/isobars.py --directory DATA --check
```

[mass.json](mass.json) 保存每版的输入摘要、筛选数、区间最优值及衰变通道统计。[mass-atlas.csv](mass-atlas.csv) 按元素列示指定共同参数的覆盖，[isobars.csv](isobars.csv) 列示给定质量数后的能量检验。这两张表回答的问题不同。原始核表和 NIST 查询文件不随项目重新打包。外部数据仍按原来源署名和使用。

## 从已知答案重做系数搜索

这一项另需 NumPy 和 SciPy。以下用 Python 3.12 的独立环境和[测试过的版本](../cold/requirements.txt)。已有环境可直接调用相应 Python。Windows 上解释器位于 `.venv\Scripts\python.exe`。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r cold/requirements.txt
.venv/bin/python bridge/refit.py --fetch
```

[refit.py](refit.py) 只需第一张 `all.csv`，也接受 `--directory DATA`。保留两组候选、特征和先验符号，分别对每个候选与参考答案作差，约为互素整数行。对每式的七个整数系数，要求所有差值至少为 1，并尽量减小绝对值之和。本次得到 85 与 57。程序先求解，后对照保存的向量，最后逐一用整数复核排布。若存在并列系数，核对约束比核对向量是否逐字相同更重要。

[certificate.py](certificate.py) 的 `--rebuild` 使用数值优化寻找候选，再经整数检查，**会写入** `cone.json`。同一不等式可能有不同的合法分解。仅验证现有证明不需要优化器或写文件。

## 修改后如何重建

在项目副本中按需运行。下列选项会覆盖各自的派生文件，不能用重写结果来代替新旧数据比较。

| 计算程序 | 用途与选项 |
|---|---|
| [kerr.py](kerr.py)、[resonator.py](resonator.py) | `--write` 分别重算 [tracking.csv](tracking.csv)、[resonance.csv](resonance.csv)。`--check` 只核对 |
| [charge.py](charge.py)、[disk.py](disk.py)、[forces.py](forces.py)、[material.py](material.py) | 直接运行各程序打印例子。推导和物性输入见[方向场](charge.md)、[吸积盘](disk.md)、[四种作用](forces.md)、[氧与金](chemistry.md) |
| [neutral.py](neutral.py)、[ions.py](ions.py)、[mass.py](mass.py) | 必须指定输入，再加 `--write` 写派生表。新数据需先检查原有范围、计数和约束是否仍成立 |
| [isobars.py](isobars.py) | 在质量表之后用 `--write` 重做相同 A 下的核素比较 |
| [build.py](build.py) | 在上述输入齐全后用 `--write` 重建 118 行 Markdown 及离线页 |
| [reader.py](reader.py) 与 [样式](reader.css) | `--write` 仅生成 `tmp/pdfs/evidence.html`。`--check` 用标准库核对源码生成的 HTML 与已发布 PDF 的两个摘要 |

若要排印[24 页续篇](../output/pdf/black-hole-atoms-evidence-zh.pdf)，还需系统可找到 Chrome 或 Chromium、覆盖全部中文元素名的字体、pypdf 和 ReportLab。以下是本次所用 Python 包版本。`--pdf` 写入 PDF 和[摘要](../output/pdf/black-hole-atoms-evidence-zh.json)。不同字体、浏览器或生成时间可能改变 PDF 字节。`--inspect` 仅需 pypdf，检查已生成文件中的页数、118 个元素及占用、目录、书签和链接目标。

```sh
.venv/bin/python -m pip install pypdf==6.21.4 reportlab==4.4.9
.venv/bin/python bridge/reader.py --pdf
.venv/bin/python bridge/reader.py --inspect
```

程序通过，能说明推导与保存的结果在指定范围相符。是否正确描述天体和跨代物理，仍需[独立观测](origin.md)。
