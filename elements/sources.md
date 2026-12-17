# 资料、口径与复算

[专题入口](README.md) · [118 种元素](atlas.md) · [检验记录](checks.md)

本次核对日期为 2026 年 12 月 17 日。外部资料只用来确定命名、提出待解释的现象、选择或检验模型。黑洞整体成为原子、绕数对应元素、原始场保留记录和下一代仍有同样的周期表，都属于本项目的假设。下列资料来源没有为这些假设背书。

## 名称与化学性质

- 元素编号和符号参照 [IUPAC 周期表](https://iupac.org/wp-content/uploads/2018/12/IUPAC_Periodic_Table_A3-01Dec18.pdf)以及[最后四个名称的公布记录](https://iupac.org/iupac-announces-the-names-of-the-elements-113-115-117-and-118/)。简体中文名参照[中国化学会的中文版](https://www.chemsoc.org.cn/a2613.html)。个别罕用字受本机字体支持限制，始终一并提供序数和符号。
- [names.csv](names.csv) 列出 118 组编号及中英文名。英国拼写与[英国皇家化学学会的元素页](https://periodic-table.rsc.org/)对应。表中每个元素名称都链接到自己的资料页。常见氧化态、氯溴碘在 20 °C 的不同物态、金汞锡等例子可逐一查阅。[逐项说明原稿](notes.tsv)为本项目撰写。
- [原子序数的定义](https://goldbook.iupac.org/terms/view/A00499)与[氧化态的定义](https://goldbook.iupac.org/terms/view/O04365)出自 IUPAC Gold Book。在化合物里，形式氧化态不直接给出分离原子的净电荷。没有用氧化态数字替换离子组态。
- 金的三个问题分别参考 [CIAAW 金的同位素](https://ciaaw.org/gold.htm)、[金的性质](https://periodic-table.rsc.org/element/79/gold)和下方原子电离能。氧气参考 [RSC 氧](https://periodic-table.rsc.org/element/8/oxygen)与 [NIST Chemistry WebBook 氧分子相变](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782447&Mask=4)。另见[硫的成环与聚合](https://pubs.rsc.org/en/content/articlehtml/2024/sc/d3sc06282a)和[金刚石、硅、锗的共价结构](https://books.rsc.org/books/monograph/2129/chapter/7782757/Thermochemistry-of-Semiconductors)。
- [PubChem 元素表](https://pubchem.ncbi.nlm.nih.gov/ptable/)提供[标准态分类图](https://pubchem.ncbi.nlm.nih.gov/periodic-table/pdf/Periodic_Table_of_Elements_w_Standard_State_PubChem.pdf)和[机器可读表](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV)。物态比较只查前六个完整周期，即第 1 至 86 号的 StandardState。气体 11 项，液体 2 项，其余 73 项为固体。该分类用于比较常见单质的整体状态，不表示 86 份精度相同的实测报告。

## 原子和正离子

A. Kramida、Yu. Ralchenko、J. Reader 与 NIST ASD Team，2024 年，[NIST Atomic Spectra Database 5.12](https://doi.org/10.18434/T4W30F)。[版本与引用](https://physics.nist.gov/PhysRefData/ASD/Html/verhist.shtml) · [查询表单](https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html) · [字段定义](https://physics.nist.gov/PhysRefData/ASD/Html/iehelp.html)

| 本地文件名与同参数查询 | 光谱级次 | 正电荷 | 用途 |
|---|---|---|---|
| [all.csv](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=H-Og+I&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on) | I | 0 | 中性组态、光谱项、第一电离能 |
| [singly.csv](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=He-Og+II&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on) | II | 1 | 低电荷探索、相邻电离能差 |
| [doubly.csv](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=Li-Og+III&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on) | III | 2 | 低电荷探索、相邻电离能差 |
| [high.csv](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=H-Og+IV-IX&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on) | IV 至 IX | 3 至 8 | 第一轮组态与峰位核对、后续光谱项分析 |
| [later.csv](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=H-Og+X-XVII&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&shells_out=on&conf_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on) | X 至 XVII | 9 至 16 | 第二轮峰位核对，不加到 936 个组态的得分中 |

光谱级次 I 是中性，II 才是一次正离子。筛选时要求序数不超过 108，且至少剩余一份占用。第 109 至 118 号的某些离子即使有条目，也没有用来填补中性的缺口。数据列按以下方式处理。

- **Ground Shells** 用于比较每组占用。读取同一导出文件末尾给出的闭合组缩写，逐项展开。每次都核对总数等于 Z − q、容量没有越界。没有把字符串书写次序、能谱精细分裂当成占用差。
- **Ground Level** 用于比较角动量。只接受明确可辨的 LS 项，星号表示奇宇称。其他耦合记号若给出 J，可以单独比较。组态和项可能依赖基态本征向量的理论分解，最大成分未必占绝大多数。参见 [NIST 对耦合方案的说明](https://physics.nist.gov/Pubs/AtSpec/node09.html)及[本征向量成分](https://www.nist.gov/pml/atomic-spectroscopy-compendium-basic-ideas-notation-data-and-formulas/atomic-spectroscopy-3)。
- **Ionization Energy** 取 eV 和数值中心。方括号代表插值、外推等半经验值，圆括号代表理论计算或其他非评定实验来源。分别记为 `estimate` 和 `theory`，无括号记 `plain`。这些符号只说明能量来源。不能据此判断同一行的组态、光谱项是否由实验直接给出。第一电离能回归只用 98 个无括号项。差值峰位则保留所有标记并分列统计。
- **Uncertainty** 保留文件中的数值，不替缺失项补零。相邻差的敏感性分析把两项不确定度相加，取两个量分别朝最不利方向移动的范围。没有把它当作标准差的合成公式。

## 超重元素

这次 NIST 查询给出 H 至 Hs 的中性组态。其后 Mt、Ds、Rg、Cn、Nh、Fl、Mc、Lv、Ts、Og 十种没有纳入该分数。PubChem 导出的 ElectronConfiguration 对这十种使用 calculated 或 predicted 标记。这里不能把某一份表的建议排布当作已确定的观测。

两个很有用的分歧只差一份占用。前面的氡式背景和 5f¹⁴ 省略。

| 元素 | 本模型 | 英国皇家化学学会 | PubChem |
|---|---|---|---|
| 110 Ds | 6d⁸7s² | [6d⁹7s¹](https://periodic-table.rsc.org/element/110/darmstadtium) | [6d⁸7s²](https://pubchem.ncbi.nlm.nih.gov/element/Darmstadtium) |
| 111 Rg | 6d¹⁰7s¹ | [6d¹⁰7s¹](https://periodic-table.rsc.org/element/111/roentgenium) | [6d⁹7s²](https://pubchem.ncbi.nlm.nih.gov/element/Roentgenium) |

本模型在两行恰好各与一边一致。没有逐行挑选对本模型有利的来源。表中分出镧系和锕系只为排版，数据文件的 row 和 column 是图上位置，抽出的两行并非额外周期。

## 数学与物理对照

- 黑洞单向边界、周围气体盘与极区环境的观测背景见 [NASA 的结构介绍](https://science.nasa.gov/universe/black-holes/anatomy/)。本模型把外部可读的场独立列为假设，没有从吸积盘照片推断原子轨道。
- [自转与冷却模型](formation.md)的量级检查引自 [Tchekhovskoy 等对视界角速度的表达式](https://arxiv.org/abs/1108.0412)。随机相位的对照另见[超导环的绕数统计](https://arxiv.org/abs/1302.7296)和[太阳光球丰度表](https://www.aanda.org/articles/aa/pdf/2021/09/aa40445-21.pdf#page=5)。这些外部研究没有提出跨代身份。
- 角向平滑使用 NIST DLMF [勒让德生成函数](https://dlmf.nist.gov/18.12#E11)和[球谐加法定理](https://dlmf.nist.gov/14.30#E9)。已知的电子填充近似及其例外可与[组态和 Madelung 规则的研究](https://www.sciencedirect.com/science/article/abs/pii/S0009261402009193)对读。
- 对角动量的选择参照 [IUPAC 洪特规则](https://goldbook.iupac.org/terms/view/H02871)。[OpenStax 分子轨道章节](https://openstax.org/books/chemistry-2e/pages/8-4-molecular-orbital-theory)和[伊利诺伊大学的双原子分子比较](https://chemistry.illinois.edu/system/files/2023-07/Molecular%20Orbital%20Theory.pdf#page=39)用于比较 B₂ 到 F₂ 的形式键级与磁性。这里没有把这些教材规则当成黑洞的实测定律。
- [Active Thermochemical Tables 1.228](https://atct.anl.gov/Thermochemical%20Data/version%201.228/index.php)给出气态 N、O、F 在 0 K 的标准生成焓，单位 kJ/mol。同表中 N₂、O₂、F₂ 单质基准态为零。取两倍原子值与分子值之差，得到[双中心检验](properties.md)使用的三项。使用 0 K 列，没有与 298.15 K 数据混用。关于这种热化学换算，见 [Ruscic 等关于同核双原子分子解离能的论文](https://atct.anl.gov/~ruscic/reprints/Ruscic%202014.pdf)。
- 长链的最近邻矩阵可对照[紧束缚链的推导](https://physics-legacy.pbsci.ucsc.edu/~sriram/Courses_All/Physics-155-2016/tight-binding-Simon-Oxford-Book.PDF#page=5)。让绕数分担一次接通和转送后损失方向，是本项目额外加入的规则。

## 怎样复算

在仓库根目录运行，需 Python 3.10 或更新版本。先做离线检查。它会核对模型、已保存的汇总、图、逐项表与离线页是否一致。最后一条另需 Node.js。

```sh
python3 elements/formation.py --check
python3 elements/bounds.py
python3 elements/signals.py
python3 elements/compare.py
python3 elements/contact.py --check
python3 elements/contact_proof.py
python3 elements/dimer.py
python3 elements/test_model.py
python3 elements/build.py --check
python3 elements/book.py --check
node elements/check.mjs
```

离线检查无法代替重读数据库。若需与在线资料重新对照，下列命令通过 HTTPS 分别查询五份 NIST 表和一份 PubChem 表，不覆盖已发布结果。

```sh
python3 elements/compare.py --fetch
python3 elements/contact.py --fetch --check
```

若已有导出的 CSV 文件，也可指定所在目录和 PubChem 文件。五份 NIST 表请按上表命名，保留末尾闭合组说明、能量前后括号和列顺序，不要用电子表格另存而改变格式。

```sh
python3 elements/compare.py --directory /path/to/exports
python3 elements/contact.py --file /path/to/exports/pubchem.csv --check
```

NIST 输入的 SHA-256 见 [evidence.json](evidence.json)，PubChem 输入摘要见 [contact.py](contact.py)。若源文件字节发生变化，程序会提示并继续比较派生结果。模型摘要对应[第一次提交](https://github.com/flypop2-coder/black-hole-atoms/commit/e1ca41a37e976ec6d3d84030fb7cf3d0e894423f)。

只在主动更新资料时，才给 `compare.py` 的数据源命令加 `--write`，再用 `python3 elements/formation.py --write`、`python3 elements/contact.py --write` 和 `python3 elements/build.py` 重建派生文件。当前的 `as_of` 是此次资料日期，更换版本时须相应更新日期、输入摘要、核对文本与测试。不要只更新表格而保留旧结论。

## 重建图册

[36 页中文阅读版](../output/pdf/black-hole-atoms-118-zh.pdf)和逐元素表使用同一份记录。第 2 页的目录可跳转，逐项页的元素符号链接到独立资料。第 3 页列出图例。第 35 页对照分子，第 36 页汇总结果和来源。

常规离线验证只用标准库检查 118 个条目的覆盖、源版面和 PDF 的 SHA-256。重新排版时，先执行 `python3 elements/book.py --write`，即可检查生成的 `tmp/pdfs/atlas.html`。使用有简体中文和扩展汉字字体的系统，页面规格为 A4，背景图形开启，缩放 100%，无页边距、页眉和页脚。

若需在副本里重新导出 PDF，可使用已安装的 Chrome 或 Chromium，以及 `pypdf`。下面的完整生成步骤会覆盖图册和摘要文件。项目测试过 pypdf 6.21.4。

```sh
python3 -m venv .venv-book
.venv-book/bin/python -m pip install pypdf==6.21.4
.venv-book/bin/python elements/book.py --pdf
python3 elements/book.py --check
```

若已单独用浏览器将本次生成的 HTML 打印到临时文件，可用 `--finish /path/to/print.pdf` 代替 `--pdf`。程序核对页数、正文与链接，并修正部分字形的 Unicode 部首映射，以便搜索复制。字体和打印引擎会影响分页，重建后请按 36 页逐页核对。没有安装 pypdf 也可以直接阅读现成图册。

## 文件和许可

| 文件 | 内容 |
|---|---|
| [atlas.csv](atlas.csv) | 每种元素的中性排布、分层、重排、光谱项、对照状态、经验估值、连接候选、中文解释与出处。空的核对字段表示未评分 |
| [formation.csv](formation.csv) | 交接前的自转圈数区间、最小采样数、区间半宽与两种采样数下的随机对照概率。随机概率包括两种绕向，未按前 118 项再归一化 |
| [contacts.csv](contacts.csv) | 三种候选中分离代价为零。两列 gain 是扣接通成本前的降低量，两列 cost 是扣除分离基准后的代价。minimum 为默认参数下的最低者。另三列给去掉分担或损耗的对照 |
| [peaks.csv](peaks.csv) | 每组的电荷、Z 窗口、两种候选、实际居首的剩余数与 Z、能量来源标记及不确定度敏感性 |
| [evidence.json](evidence.json) | 各档的分数、失败项、输入摘要、角动量排除项与回归系数。given 一项使用参考占用，仅作诊断 |
| [index.html](index.html) | [页面模板](page.html)与[独立 JavaScript 算法](solver.js)合成的离线文件。打开后无需服务器或外部脚本，主动点击外部资料才访问网站 |

仓库发布自行计算的模型输出、对照结果和原创说明，未附 NIST 原始导出文件。第三方资料仍适用原来源的条款，参见 [NIST 标准参考数据声明](https://www.nist.gov/srd/public-law)及[项目的许可说明](../README.md#来源与许可)。
