# 一个黑洞怎样对应一个元素

[专题入口](README.md) · [36 页中文图册](../output/pdf/black-hole-atoms-118-zh.pdf) · [规则与推导](mechanism.md) · [角动量与物态](properties.md) · [检验记录](checks.md) · [数据来源](sources.md) · [完整 CSV](atlas.csv)

假定上代的一个黑洞整体成为一个原子。沿它的外部绕一圈，场的相位转过多少个完整周期，就给这个黑洞一个整数标记 Z。中性时有同样多份向外抵消的记录。每加一份都要找一个独立的位置，有时前面的记录也要重排。下表逐一追问，**从氢的第一份起，下一份会改变什么**。每一位对应的转动时间比见[形成区间](formation.md)和[数值表](formation.csv)。

这里假设这种标记能对应今天的原子序数。现实中，原子序数指核内质子数。没有测到黑洞具有这套记录，也没有证明下一代会重复本代的元素表。

[第一周期](#第一周期) · [第二周期](#第二周期) · [第三周期](#第三周期) · [第四周期](#第四周期) · [第五周期](#第五周期) · [第六周期](#第六周期) · [第七周期](#第七周期)

![118 个中性单元的模型占用与参考指派的核对结果](periodic.svg)

### 怎么读

- **方括号**省去上一周期末的完整背景。例如 [Ne] 表示前十份占用。上标是份数。带箭头的第二行说明相对固定次序，哪一份被改放到了哪里。
- **净差**是两种环流次序尽量同向后相差的份数，不等于电荷。下方列出按此规则推演的光谱项，末数是总角动量 J，° 标出奇宇称。比如氧的 3P 2 表示三重 P 项、J = 2。
- **核对**按“完整占用 / 完整光谱项”排列。✓ 表示与 [NIST ASD](https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html) 相应指派逐项相同，× 表示有差异，— 表示不评分。有些指派依赖理论。铅和第 106 至 108 号没有直接可比的完整 LS 项，这里单独列 J。
- **连接与物态**的上行比较分离、成对、长链三种情况的模型代价，只取其中最低者。下行是 [PubChem 标准态](https://pubchem.ncbi.nlm.nih.gov/ptable/)的现实标签，统一比较至第 86 号。形状和物态是两个层次，[直接由前者判定气体会失败](properties.md#气体判据的上限)。
- **元素名**链接到英国皇家化学学会的独立资料。右栏提及的常见氧化态是现实对照。形式氧化态不能等同于抽空孤立单元的记录数。第 109 至 118 号的占用只作推演，另见[超重元素来源分歧](sources.md#超重元素)。
- 每条说明从中性、孤立的单元出发。文中的“允许”“候选”要再加相邻单元的作用才能成为化学预报。表里的先后代表比较不同 Z，不代表同一个黑洞靠增加一份外部记录就会变成另一个元素。

## 第一周期

1 至 2 号，共 2 个位置。占用核对 2 / 2。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 1 [H 氢](https://periodic-table.rsc.org/element/1/hydrogen) | 1s¹ | 1<br>2S 1/2 | ✓ / ✓ | 成对<br>气 | 第一份抵消记录占了 1s 的一半。交出它或再共享一份，都能抵达没有半占通道的状态。 | 氢能呈 +1 或 −1。只看 s¹ 就把它划成碱金属，会漏掉第一层只能容纳两份的区别。 |
| 2 [He 氦](https://periodic-table.rsc.org/element/2/helium) | 1s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>气 | 第二份用相反的副本填完 1s。这个层号下没有 p 通道，第三份要另开一层。 | 这给出氦与氖同列的理由。低温液化性质还取决于原子之间很弱的作用。 |

## 第二周期

3 至 10 号，共 8 个位置。占用核对 8 / 8。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 3 [Li 锂](https://periodic-table.rsc.org/element/3/lithium) | [He] 2s¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 第三份避开已满的 1s，单独占 2s。失去它后，外部排布与氦相同，绕数仍是 3。 | 常见 +1 与此相容。但跨周期估算把第一电离能高估约 3.31 eV，是这项估算最大的误差。 |
| 4 [Be 铍](https://periodic-table.rsc.org/element/4/beryllium) | [He] 2s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 2s 的两份已配对，2p 仍空。去掉两份可回到第一周期末，保留两份则须重排才能给出两个单占方向。 | 铍常见 +2。局部配对不等于整个周期已经闭合。 |
| 5 [B 硼](https://periodic-table.rsc.org/element/5/boron) | [He] 2s² 2p¹ | 1<br>2P° 1/2 | ✓ / ✓ | 成对<br>固 | 2p 首次出现一份。若把一份 2s 调入 2p，三个单占方向可排成平面，仍有一个垂直方向空着。 | 三配位可以容纳缺少一对的结构。实际是否接收额外一对要看结合能。 |
| 6 [C 碳](https://periodic-table.rsc.org/element/6/carbon) | [He] 2s² 2p² | 2<br>3P 0 | ✓ / ✓ | 成对<br>固 | 2s 与 2p 一共四份。把一份 2s 调到空的 p 方向后，四份可以分别参与四个等价的接触。 | 这给 sp³ 提供了占用条件。石墨和金刚石都含碳，四份本身没有选定唯一的晶体。 |
| 7 [N 氮](https://periodic-table.rsc.org/element/7/nitrogen) | [He] 2s² 2p³ | 3<br>4S° 3/2 | ✓ / ✓ | 成对<br>气 | 2p 的三个方向各占一份，第一种次序刚好填满，2s 留一对。这为三个共享接触和一对保留记录提供空间。 | 氮可呈 −3，也可呈 +5。三个方向的计数不能概括全部氧化态。 |
| 8 [O 氧](https://periodic-table.rsc.org/element/8/oxygen) | [He] 2s² 2p⁴ | 2<br>3P 2 | ✓ / ✓ | 成对<br>气 | 2p 的第四份开始用相反次序，剩两个未配对方向。每个氧单元可以把两次接触都给同一伙伴。 | 这允许 O₂，也允许接成长环。20 °C 的氧气为何不凝结还要比较分子之间的吸引和热运动。 |
| 9 [F 氟](https://periodic-table.rsc.org/element/9/fluorine) | [He] 2s² 2p⁵ | 1<br>2P° 3/2 | ✓ / ✓ | 成对<br>气 | 2p 仅余一个空位，和氧比少了一个可配对方向，和氖比只差一份。 | 氟在化合物中常为 −1。一个空位给出接收数，不能决定它比氯更容易吸引共用记录。 |
| 10 [Ne 氖](https://periodic-table.rsc.org/element/10/neon) | [He] 2s² 2p⁶ | 0<br>1S 0 | ✓ / ✓ | 分离<br>气 | 2s 和 2p 的八份都成对。再增加一份须用滞后阶次更高的 3s。 | 这解释了第二周期在此结束和氖少参与成键的线索，未给出具体反应速率。 |

## 第三周期

11 至 18 号，共 8 个位置。占用核对 8 / 8。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 11 [Na 钠](https://periodic-table.rsc.org/element/11/sodium) | [Ne] 3s¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 把前十份看作闭合背景，新增的 3s¹ 恢复了锂那种单独一份的外层。 | 钠常见 +1。Na⁺ 与氖排布相同，内圈绕数不同，因此仍能受外场区别对待。 |
| 12 [Mg 镁](https://periodic-table.rsc.org/element/12/magnesium) | [Ne] 3s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 3s 填满。保留两份得到配对，交出两份则退回十份背景，两种闭合的范围不同。 | 镁常见 +2。是否形成金属或离子晶体还取决于周围单元。 |
| 13 [Al 铝](https://periodic-table.rsc.org/element/13/aluminium) | [Ne] 3s² 3p¹ | 1<br>2P° 1/2 | ✓ / ✓ | 长链<br>固 | 3p 开始占用。把它和 3s 的一对一起交出，会留下与氖相同的十份。 | +3 是自然的计数候选。表面保护层是否存在还需要氧化物的能量。 |
| 14 [Si 硅](https://periodic-table.rsc.org/element/14/silicon) | [Ne] 3s² 3p² | 2<br>3P 0 | ✓ / ✓ | 长链<br>固 | 外部也是 s²p²，四接触方案与碳相同，但 s 和 p 的滞后阶次都提高了一级。 | 硅有四配位网络。仅重复碳的方向数无法推出相同的键长、导电性或多重键强度。 |
| 15 [P 磷](https://periodic-table.rsc.org/element/15/phosphorus) | [Ne] 3s² 3p³ | 3<br>4S° 3/2 | ✓ / ✓ | 成对<br>固 | 3p 半满，和氮一样有三个未配对方向。若 s 的一对也参与分配，外层总计五份。 | 磷可呈 +3 或 +5。形式价升高不能直接解释成五条等价的键。 |
| 16 [S 硫](https://periodic-table.rsc.org/element/16/sulfur) | [Ne] 3s² 3p⁴ | 2<br>3P 2 | ✓ / ✓ | 长链<br>固 | 3p 的四份给出两个未配对方向。把它们连向两个不同邻居就能闭成环。 | 硫能形成环状 S₈，与氧的方向数相同。恰好八元环需要转角和扭转代价。 |
| 17 [Cl 氯](https://periodic-table.rsc.org/element/17/chlorine) | [Ne] 3s² 3p⁵ | 1<br>2P° 3/2 | ✓ / ✓ | 长链<br>气 | 3p 只差一份即闭合。两个各差一份的单元也可以彼此共享而不改变各自绕数。 | 这容许氯分子和 −1 的氯化物。正氧化态另需比较伙伴的吸引能力。 |
| 18 [Ar 氩](https://periodic-table.rsc.org/element/18/argon) | [Ne] 3s² 3p⁶ | 0<br>1S 0 | ✓ / ✓ | 分离<br>气 | 3p 全满，第三周期在 18 结束。这时虽有标成 3d 的空位，下一份却先进入 4s。 | 氩的闭合说明周期末和把同一层号的所有位置填满是两个条件。 |

## 第四周期

19 至 36 号，共 18 个位置。占用核对 18 / 18。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 19 [K 钾](https://periodic-table.rsc.org/element/19/potassium) | [Ar] 4s¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 4s 的线性代价为 3，低于 3d 的 3.5。第十九份落到常量通道，重现一份易单独交换的结构。 | 钾常见 +1。与同样剩十九份的 Sc²⁺ 比较，可以直接检验外部阻塞的作用。 |
| 20 [Ca 钙](https://periodic-table.rsc.org/element/20/calcium) | [Ar] 4s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 4s 刚好成对，3d 还没有开始。移去两份便到十八份闭合背景。 | 钙常见 +2。它和镁的外层相似，但再增加一份时钙之后先开 d，镁之后先开 p。 |
| 21 [Sc 钪](https://periodic-table.rsc.org/element/21/scandium) | [Ar] 3d¹ 4s² | 1<br>2D 3/2 | ✓ / ✓ | 长链<br>固 | 3d 第一次出现。它与 4s 的两份合成三份可变记录，移走三份留下氩式背景。 | 钪常见 +3。只数最大层号的两份会漏掉 d 对交换的贡献。 |
| 22 [Ti 钛](https://periodic-table.rsc.org/element/22/titanium) | [Ar] 3d² 4s² | 2<br>3F 2 | ✓ / ✓ | 长链<br>固 | 3d 有两份，可在五个方向中分开。先让两份 s 参与，再改变 d 的数量，便有几种分配方案。 | 钛常见 +3、+4。两种氧化态的相对稳定性还需要周围环境的能量。 |
| 23 [V 钒](https://periodic-table.rsc.org/element/23/vanadium) | [Ar] 3d³ 4s² | 3<br>4F 3/2 | ✓ / ✓ | 成对<br>固 | 3d 的三份与 4s 的两份共五份。再调一份到 d 仍到不了半满，因此这里保留 s 对。 | 钒有多种氧化态。铌也给局部规则五份输入，却不保留完整的 s 对。 |
| 24 [Cr 铬](https://periodic-table.rsc.org/element/24/chromium) | [Ar] 3d⁵ 4s¹<br>4s¹ → 3d¹ | 6<br>7S 3 | ✓ / ✓ | 成对<br>固 | 固定次序给 d⁴s²。调一份到 d 的代价是 0.5，消除不均匀的收益是 0.6，于是得到 d⁵s¹。 | 这次重排符合铬。d 的五个方向都占据时，方向分布均匀，两个副本的占用仍很不平衡。 |
| 25 [Mn 锰](https://periodic-table.rsc.org/element/25/manganese) | [Ar] 3d⁵ 4s² | 5<br>6S 5/2 | ✓ / ✓ | 成对<br>固 | d 半满而 s 成对。和铬相比，多出的一份进入 s，d 的五个单占方向保持不变。 | 锰有 +2 到 +7 之间的多种已知氧化态。五个单占方向不能直接读成一种固定化合价。 |
| 26 [Fe 铁](https://periodic-table.rsc.org/element/26/iron) | [Ar] 3d⁶ 4s² | 4<br>5D 4 | ✓ / ✓ | 成对<br>固 | d 的第六份与已有方向配对，留下四份净差。s 对可整体参与，d 再少一份则抵达半满。 | 这为 +2 和 +3 提供计数线索。单原子有净差并不能证明成块的铁会自发磁化。 |
| 27 [Co 钴](https://periodic-table.rsc.org/element/27/cobalt) | [Ar] 3d⁷ 4s² | 3<br>4F 9/2 | ✓ / ✓ | 长链<br>固 | d⁷ 有三份净差。相对铁多一份占用，方向上的净差反而少一份。 | 钴常呈 +2 或 +3。周围配位能改变实际自旋，表中只讨论孤立单元。 |
| 28 [Ni 镍](https://periodic-table.rsc.org/element/28/nickel) | [Ar] 3d⁸ 4s² | 2<br>3F 4 | ✓ / ✓ | 长链<br>固 | d⁸s² 总共十份。调两份去填满 d 要付 1，省下的不均匀代价只有 0.9，模型保留 s 对。 | 镍符合这个选择。钯、铂有同样的局部输入，却各自给出另一种分配。 |
| 29 [Cu 铜](https://periodic-table.rsc.org/element/29/copper) | [Ar] 3d¹⁰ 4s¹<br>4s¹ → 3d¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | d⁹s² 只需移一份就可填满 d，收益超过代价，外侧于是只剩一份 s。 | 中性铜符合。当前阻塞规则算错 Cu⁺ 的排布，因此不能据此宣称已经解释 +1 的稳定性。 |
| 30 [Zn 锌](https://periodic-table.rsc.org/element/30/zinc) | [Ar] 3d¹⁰ 4s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 在铜的基础上把 s 补成一对，d 仍满。移去两份 s 就能留下完整的 d 背景。 | 锌常见 +2。d 满并没有把锌变成稀有气体，因为同周期的 p 还空着。 |
| 31 [Ga 镓](https://periodic-table.rsc.org/element/31/gallium) | [Ar] 3d¹⁰ 4s² 4p¹ | 1<br>2P° 1/2 | ✓ / ✓ | 长链<br>固 | 3d 的十份已配对，4p 新添一份。可交换的 s、p 又合计三份。 | 镓常见 +3，与铝相似。独特的低熔点需要比较固液结构。 |
| 32 [Ge 锗](https://periodic-table.rsc.org/element/32/germanium) | [Ar] 3d¹⁰ 4s² 4p² | 2<br>3P 0 | ✓ / ✓ | 长链<br>固 | 4p 有两份，配合 4s 可开四个接触方向。相比硅，下面多了一组已满的 d。 | 锗常见 +4。两者都可构成四配位网络，但能带间隙不是方向数。 |
| 33 [As 砷](https://periodic-table.rsc.org/element/33/arsenic) | [Ar] 3d¹⁰ 4s² 4p³ | 3<br>4S° 3/2 | ✓ / ✓ | 长链<br>固 | 4p 恰好半满。保留 s 对或连同这对一起参与，可分别动用三份或五份。 | 砷有 +3 和 +5，也有 −3。方向相同并不指定转移朝哪一边。 |
| 34 [Se 硒](https://periodic-table.rsc.org/element/34/selenium) | [Ar] 3d¹⁰ 4s² 4p⁴ | 2<br>3P 2 | ✓ / ✓ | 长链<br>固 | 4p⁴ 留下两份净差。与硫相比，较长的滞后模式保留了同样的链式连接能力。 | 硒可呈 −2、+4、+6。链的长度和排列仍需比较不同近邻结构。 |
| 35 [Br 溴](https://periodic-table.rsc.org/element/35/bromine) | [Ar] 3d¹⁰ 4s² 4p⁵ | 1<br>2P° 3/2 | ✓ / ✓ | 长链<br>液 | 4p 只剩一个空位，两个单元能以一个共享接触互补。这个计数与氯完全相同。 | 20 °C 下溴为液体、氯为气体。两者直接反驳仅凭空位数判断物态的做法。 |
| 36 [Kr 氪](https://periodic-table.rsc.org/element/36/krypton) | [Ar] 3d¹⁰ 4s² 4p⁶ | 0<br>1S 0 | ✓ / ✓ | 分离<br>气 | 4p 补满，在前一周期末之后容纳了 2 份 s、10 份 d 和 6 份 p。 | 氪有 +2 的化合物。闭合只说明最简单的配对已用尽，仍允许代价更高的变化。 |

## 第五周期

37 至 54 号，共 18 个位置。占用核对 14 / 18。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 37 [Rb 铷](https://periodic-table.rsc.org/element/37/rubidium) | [Kr] 5s¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 氪式背景之后，5s 又只有一份。相对钾，重复的是常量角向形状，改变的是滞后阶次。 | 铷常见 +1。是否比钾更容易交出这份，需要能量标尺。 |
| 38 [Sr 锶](https://periodic-table.rsc.org/element/38/strontium) | [Kr] 5s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 第二份与第一份组成 5s 对。失去这两份后，4d 中还没有要重新安排的占用。 | 锶与钙都常呈 +2，说明不同层号可以有同样的外层计数。 |
| 39 [Y 钇](https://periodic-table.rsc.org/element/39/yttrium) | [Kr] 4d¹ 5s² | 1<br>2D 3/2 | ✓ / ✓ | 长链<br>固 | 新开的 4d 有一个方向被占，外加 5s 对。去掉三份得到三十六份闭合背景。 | 钇常见 +3。其相似对象既有钪，也有外部呈 d¹s² 的镧。 |
| 40 [Zr 锆](https://periodic-table.rsc.org/element/40/zirconium) | [Kr] 4d² 5s² | 2<br>3F 2 | ✓ / ✓ | 长链<br>固 | 4d 的两份分居不同方向，5s 有两份。四份都参与后，d 和 s 同时清空。 | 锆常见 +4。下一周期的铪多了一整组 f，外面的 d、s 计数仍会重复。 |
| 41 [Nb 铌](https://periodic-table.rsc.org/element/41/niobium) | [Kr] 4d³ 5s² | 3<br>4F 3/2 | × / × | 长链<br>固 | 模型对五份作 d³s² 分配。它的代价只看总数，无法区分铌和钒。 | 参考为 4d⁴5s¹。铌还未到 d 半满就移了一份，单靠半满奖励会漏掉它。 |
| 42 [Mo 钼](https://periodic-table.rsc.org/element/42/molybdenum) | [Kr] 4d⁵ 5s¹<br>5s¹ → 4d¹ | 6<br>7S 3 | ✓ / ✓ | 成对<br>固 | 六份分成 d⁵s¹，再现铬的重排。两个副本的占用差加起来达到六份。 | 钼的中性排布符合。这一规律延伸到钨就失效，不能把同列当成证明。 |
| 43 [Tc 锝](https://periodic-table.rsc.org/element/43/technetium) | [Kr] 4d⁵ 5s² | 5<br>6S 5/2 | ✓ / ✓ | 成对<br>固 | 在钼之后补回第二份 s，d 维持半满。外部可变总数是七。 | 锝可呈 +7。与锰相似的外部结构没有告诉我们为什么锝没有稳定核素。 |
| 44 [Ru 钌](https://periodic-table.rsc.org/element/44/ruthenium) | [Kr] 4d⁶ 5s² | 4<br>5D 4 | × / × | 长链<br>固 | 八份在模型中排成 d⁶s²，比 d 半满多一份。规则沿用了铁的答案。 | 参考为 4d⁷5s¹。两种排布恰好都给四份净差，但方向投影不同，单看净差会漏检。 |
| 45 [Rh 铑](https://periodic-table.rsc.org/element/45/rhodium) | [Kr] 4d⁷ 5s² | 3<br>4F 9/2 | × / ✓ | 长链<br>固 | 模型保留 5s 对，让 4d 占七份，和钴的局部排列一样。 | 参考为 4d⁸5s¹。两种排列还能给相同的总角动量标记，光谱项符合也不保证排布唯一。 |
| 46 [Pd 钯](https://periodic-table.rsc.org/element/46/palladium) | [Kr] 4d⁸ 5s² | 2<br>3F 4 | × / × | 长链<br>固 | 十份若全部调入 4d 就能完全配对，模型却因两份转移代价过高停在 d⁸s²。 | 参考为 4d¹⁰，5s 为空。钯同时推翻这一分配和由它推得的三重态。 |
| 47 [Ag 银](https://periodic-table.rsc.org/element/47/silver) | [Kr] 4d¹⁰ 5s¹<br>5s¹ → 4d¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 当总数从十变成十一，移一份就能闭合 4d。银重现铜的 d¹⁰s¹，5s 成为唯一单占组。 | 银常见 +1。模型对中性银符合，对失去一份后的 Ag⁺ 仍有偏差。 |
| 48 [Cd 镉](https://periodic-table.rsc.org/element/48/cadmium) | [Kr] 4d¹⁰ 5s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 第十二份把 s 也填满。若只让外面的两份参与，就保留了不带净差的 4d。 | 镉常见 +2。s 和 d 都成对仍不保证对环境没有反应。 |
| 49 [In 铟](https://periodic-table.rsc.org/element/49/indium) | [Kr] 4d¹⁰ 5s² 5p¹ | 1<br>2P° 1/2 | ✓ / ✓ | 长链<br>固 | 5p 刚开一个方向，下面的 4d 已经配满。若 5s 对也参与，总共可动用三份。 | 铟常见 +3。只动用最外一份与动用全部三份的能量差尚未计算。 |
| 50 [Sn 锡](https://periodic-table.rsc.org/element/50/tin) | [Kr] 4d¹⁰ 5s² 5p² | 2<br>3P 0 | ✓ / ✓ | 长链<br>固 | 5p 两份和 5s 两份可分开处理。单动 p 给两份，连 s 一起动给四份。 | 锡常呈 +2 或 +4。这个计数没有预设哪种化合物更稳定。 |
| 51 [Sb 锑](https://periodic-table.rsc.org/element/51/antimony) | [Kr] 4d¹⁰ 5s² 5p³ | 3<br>4S° 3/2 | ✓ / ✓ | 长链<br>固 | 5p 的三个方向都单占。再借用 s 对，所涉及的记录由三份增加到五份。 | 锑有 +3、+5 和 −3。与磷相同的外层可以处在很不同的凝聚环境。 |
| 52 [Te 碲](https://periodic-table.rsc.org/element/52/tellurium) | [Kr] 4d¹⁰ 5s² 5p⁴ | 2<br>3P 2 | ✓ / ✓ | 长链<br>固 | 5p 已配成一对，另有两份净差。两个方向可以通向相邻单元，给出长链的候选。 | 碲可呈 −2、+4、+6。单元能否形成长链还受不同链之间的作用影响。 |
| 53 [I 碘](https://periodic-table.rsc.org/element/53/iodine) | [Kr] 4d¹⁰ 5s² 5p⁵ | 1<br>2P° 3/2 | ✓ / ✓ | 长链<br>固 | 5p 差一份闭合。与溴相比，最简单的双单元共享方式相同，往返模式多一级滞后。 | 碘在 20 °C 为固体。氯、溴、碘恰好展示了同为 p⁵ 而物态各异。 |
| 54 [Xe 氙](https://periodic-table.rsc.org/element/54/xenon) | [Kr] 4d¹⁰ 5s² 5p⁶ | 0<br>1S 0 | ✓ / ✓ | 分离<br>气 | 5p 全部配对。再加一份要开 6s，之后 f 才第一次排到 d 的前面。 | 氙的 +2、+4、+6 化合物给闭合设下限制。闭合可以有代价，不能把交换直接禁止。 |

## 第六周期

55 至 86 号，共 32 个位置。占用核对 29 / 32。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 55 [Cs 铯](https://periodic-table.rsc.org/element/55/caesium) | [Xe] 6s¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 第五十四份后先开 6s。它的代价为 5，仍略低于首次出现的 4f 的 5.25。 | 铯常见 +1。增加一个新角阶并没有打断碱金属的重复。 |
| 56 [Ba 钡](https://periodic-table.rsc.org/element/56/barium) | [Xe] 6s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 6s 两份都已占用，下一组 4f 有十四个位置。移去 s 对可还原到氙式背景。 | 钡常见 +2。钡之后出现的长系列来自 f 的容量。 |
| 57 [La 镧](https://periodic-table.rsc.org/element/57/lanthanum) | [Xe] 5d¹ 6s²<br>4f¹ → 5d¹ | 1<br>2D 3/2 | ✓ / ✓ | 长链<br>固 | 线性次序先给 4f 一份。把它移到 5d 只费 1/4，消除 f 不均匀的收益为 2/7，于是 f 暂空。 | 镧呈 5d¹6s²，常见 +3。这里展示了 f 排在前面却没有在第一个元素留下占用。 |
| 58 [Ce 铈](https://periodic-table.rsc.org/element/58/cerium) | [Xe] 4f² 6s² | 2<br>3H 4 | × / × | 长链<br>固 | 在线性分配给 4f 两份后，局部重排停在原位。只移一份或连移两份的代价都超过收益。 | 参考为 4f¹5d¹6s²。即使换成参考占用，统一同向排列也会算错铈的光谱项。 |
| 59 [Pr 镨](https://periodic-table.rsc.org/element/59/praseodymium) | [Xe] 4f³ 6s² | 3<br>4I° 9/2 | ✓ / ✓ | 长链<br>固 | 4f 的三份分到三个方向。比起铈，模型没有再把其中一份送往 d。 | 镨常见 +3 和 +4。两种分配会留下不同的 f 数，不能由中性排布决定比例。 |
| 60 [Nd 钕](https://periodic-table.rsc.org/element/60/neodymium) | [Xe] 4f⁴ 6s² | 4<br>5I 4 | ✓ / ✓ | 长链<br>固 | 4f 的第四份继续增加同向净差，6s 仍成对。若取走三份，留下 f³ 的计数候选。 | 钕常见 +3。单原子方向多并不直接给出含钕材料的磁性强弱。 |
| 61 [Pm 钷](https://periodic-table.rsc.org/element/61/promethium) | [Xe] 4f⁵ 6s² | 5<br>6H° 5/2 | ✓ / ✓ | 长链<br>固 | 4f 有五个方向单占，距第一副本填满还差两份。外层的 s 对与钕相同。 | 钷常见 +3。相邻元素间平滑增加的 f 占用不能预测稳定核素在哪一处缺失。 |
| 62 [Sm 钐](https://periodic-table.rsc.org/element/62/samarium) | [Xe] 4f⁶ 6s² | 6<br>7F 0 | ✓ / ✓ | 长链<br>固 | 4f 离半满只差一份。外部 s 对交出后可保留六份 f，若再少一份则留下五份。 | 钐有 +2 和 +3。这两条计数路径都存在，环境会改变能量先后。 |
| 63 [Eu 铕](https://periodic-table.rsc.org/element/63/europium) | [Xe] 4f⁷ 6s² | 7<br>8S° 7/2 | ✓ / ✓ | 成对<br>固 | 4f 的七个方向恰好各占一份。去掉 s 对时仍可保持这组角分布均匀。 | 铕有 +2 和 +3。半满给保留 f⁷ 一个理由，不能排除再失去一份。 |
| 64 [Gd 钆](https://periodic-table.rsc.org/element/64/gadolinium) | [Xe] 4f⁷ 5d¹ 6s²<br>4f¹ → 5d¹ | 8<br>9D° 2 | ✓ / ✓ | 长链<br>固 | 第八份若进 f 就会开始配对。模型改让它进入 5d，留下半满的 4f 和一份 d。 | 中性钆确实保留 f⁷d¹。钆常见 +3，在计数上可以交出两份 s 和一份 d。 |
| 65 [Tb 铽](https://periodic-table.rsc.org/element/65/terbium) | [Xe] 4f⁹ 6s² | 5<br>6H° 15/2 | ✓ / ✓ | 长链<br>固 | 若从 f⁹ 回到半满要移两份，代价超过收益。于是 d 又空，f 比钆多了两份。 | 铽常见 +3、+4。这也说明原子序数只增加 1，某个通道却能增加 2。 |
| 66 [Dy 镝](https://periodic-table.rsc.org/element/66/dysprosium) | [Xe] 4f¹⁰ 6s² | 4<br>5I 8 | ✓ / ✓ | 长链<br>固 | 4f 有十份，净差回落到四份。它与 f⁴ 的钕净差相同，配对进程在半满的另一侧。 | 两者常见 +3。模型的角动量合成方向相反，能用光谱区分。 |
| 67 [Ho 钬](https://periodic-table.rsc.org/element/67/holmium) | [Xe] 4f¹¹ 6s² | 3<br>4I° 15/2 | ✓ / ✓ | 长链<br>固 | 4f 余三个空位，与 f³ 镨的三份净差互补，s 仍保留一对。 | 钬常见 +3。半满两侧可以有相同净差，却有不同总角动量。 |
| 68 [Er 铒](https://periodic-table.rsc.org/element/68/erbium) | [Xe] 4f¹² 6s² | 2<br>3H 6 | ✓ / ✓ | 长链<br>固 | 4f 有十二份，两个空位让它与 f² 的模型排布互补。 | 铒常见 +3。这个互补针对孤立的 f 组，不能据此用铒替铈决定 d 的占用。 |
| 69 [Tm 铥](https://periodic-table.rsc.org/element/69/thulium) | [Xe] 4f¹³ 6s² | 1<br>2F° 7/2 | ✓ / ✓ | 长链<br>固 | 4f 只缺最后一份。保留这个单空位或再打开一个空位，对应两类不同的剩余计数。 | 铥有 +2、+3。空位数本身还不是离子在某种介质里的稳定性。 |
| 70 [Yb 镱](https://periodic-table.rsc.org/element/70/ytterbium) | [Xe] 4f¹⁴ 6s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>固 | 4f 的十四份全部配成对。若只交出两份 6s，f 的净差仍为零。 | 镱有 +2 和 +3。与铕对照，前者保全满、后者保半满，均能给二价提供线索。 |
| 71 [Lu 镥](https://periodic-table.rsc.org/element/71/lutetium) | [Xe] 4f¹⁴ 5d¹ 6s² | 1<br>2D 3/2 | ✓ / ✓ | 长链<br>固 | 4f 填完后，新添的一份进入 5d。外部又是 d¹s²，与镧之间恰好隔着十四份。 | 镥常见 +3。镧和镥外部相似，内部相差一组已占满的 f。 |
| 72 [Hf 铪](https://periodic-table.rsc.org/element/72/hafnium) | [Xe] 4f¹⁴ 5d² 6s² | 2<br>3F 2 | ✓ / ✓ | 长链<br>固 | 5d 两份加上 6s 一对，恢复锆的四份结构，4f 作为填满的背景留在下面。 | 铪常见 +4。相同形式价不等于两个原子的实际尺寸必然相同。 |
| 73 [Ta 钽](https://periodic-table.rsc.org/element/73/tantalum) | [Xe] 4f¹⁴ 5d³ 6s² | 3<br>4F 3/2 | ✓ / ✓ | 长链<br>固 | 5d 三份、6s 两份。把一份调到 d 仍有一个方向空着，规则不支持这次调动。 | 钽常见 +5。相同的局部分配在钽符合、在铌失败。 |
| 74 [W 钨](https://periodic-table.rsc.org/element/74/tungsten) | [Xe] 4f¹⁴ 5d⁵ 6s¹<br>6s¹ → 5d¹ | 6<br>7S 3 | × / × | 长链<br>固 | 模型照搬铬和钼的半满重排，给出 5d⁵6s¹，净差达到六份。 | 参考为 5d⁴6s²。钨说明半满收益不会在所有层号都胜过转移代价。 |
| 75 [Re 铼](https://periodic-table.rsc.org/element/75/rhenium) | [Xe] 4f¹⁴ 5d⁵ 6s² | 5<br>6S 5/2 | ✓ / ✓ | 长链<br>固 | 七份足以同时保住 5d 半满和 6s 成对，不需要从 s 借用。 | 铼可呈 +7，也可处在较低氧化态。高形式价不表示孤立原子会自行失去七份。 |
| 76 [Os 锇](https://periodic-table.rsc.org/element/76/osmium) | [Xe] 4f¹⁴ 5d⁶ 6s² | 4<br>5D 4 | ✓ / ✓ | 长链<br>固 | 5d 的第二个副本开始占用，净差由五回落到四。与铁相似的计数在锇这里成立。 | 锇可呈 +8。参与分配的总数是八，未配对数却是四，两者作用不同。 |
| 77 [Ir 铱](https://periodic-table.rsc.org/element/77/iridium) | [Xe] 4f¹⁴ 5d⁷ 6s² | 3<br>4F 9/2 | ✓ / ✓ | 长链<br>固 | 5d 七份，6s 一对。模型保留三份净差，和铑的模型解一样。 | 铱的中性排布符合，铑却要重排。两者仅凭净差仍很难区分。 |
| 78 [Pt 铂](https://periodic-table.rsc.org/element/78/platinum) | [Xe] 4f¹⁴ 5d⁸ 6s² | 2<br>3F 4 | × / × | 长链<br>固 | 十份的选择又落在 d⁸s²。模型把镍的分配重复到了铂，没有移动任何一份。 | 参考为 5d⁹6s¹。镍、钯、铂分别要求转移零、两份和一份，是局部规则最清楚的冲突。 |
| 79 [Au 金](https://periodic-table.rsc.org/element/79/gold) | [Xe] 4f¹⁴ 5d¹⁰ 6s¹<br>6s¹ → 5d¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>固 | 5d⁹6s² 只要调一份就可填满 d。剩下的 6s¹ 让金与银具有相同的外部计数。 | 中性金符合，但第一电离能被低估约 2.37 eV。耐腐蚀与金核素的稳定性还需各自解释。 |
| 80 [Hg 汞](https://periodic-table.rsc.org/element/80/mercury) | [Xe] 4f¹⁴ 5d¹⁰ 6s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>液 | 在金的基础上补成 6s 对，5d 仍全满，两个副本的总净差归零。 | 20 °C 下汞为液体。锌、镉也有 d¹⁰s²，却是固体，这组计数不能决定熔点。 |
| 81 [Tl 铊](https://periodic-table.rsc.org/element/81/thallium) | [Xe] 4f¹⁴ 5d¹⁰ 6s² 6p¹ | 1<br>2P° 1/2 | ✓ / ✓ | 长链<br>固 | 6p 第一份可以单独参与，也可以连同 6s 对一起分配，对应一份和三份。 | 铊常见 +1、+3。模型尚未给出保留 s 对的实际代价。 |
| 82 [Pb 铅](https://periodic-table.rsc.org/element/82/lead) | [Xe] 4f¹⁴ 5d¹⁰ 6s² 6p² | 2<br>3P 0 | ✓ / —<br>J ✓ | 长链<br>固 | 6p 两份和 6s 两份给出两条不同的交换路径。方向相加的简化规则给总角动量零。 | 铅有 +2、+4。资料采用另一套角动量耦合记号，这里只核对总量。 |
| 83 [Bi 铋](https://periodic-table.rsc.org/element/83/bismuth) | [Xe] 4f¹⁴ 5d¹⁰ 6s² 6p³ | 3<br>4S° 3/2 | ✓ / ✓ | 长链<br>固 | 6p 的三个方向恰好半满。若保留 s 对便有三份可动，若一并参与则有五份。 | 铋有 +3 和 +5。半满这个几何事实并不能确定氧化反应是否发生。 |
| 84 [Po 钋](https://periodic-table.rsc.org/element/84/polonium) | [Xe] 4f¹⁴ 5d¹⁰ 6s² 6p⁴ | 2<br>3P 2 | ✓ / ✓ | 长链<br>固 | 6p 四份留下两份净差，沿用氧族的两个接触方向。下面的 f、d 都已填满。 | 钋有 +2、+4、+6。把氧的双原子气体图景照搬过来会失效。 |
| 85 [At 砹](https://periodic-table.rsc.org/element/85/astatine) | [Xe] 4f¹⁴ 5d¹⁰ 6s² 6p⁵ | 1<br>2P° 3/2 | ✓ / ✓ | 长链<br>固 | 6p 仅余一个空位，与碘同列。补一份可以闭合，单独移走一份则留下两个空位。 | 砹可以有正、负氧化态。仅由最短补齐路径不能判断实际的反应方向。 |
| 86 [Rn 氡](https://periodic-table.rsc.org/element/86/radon) | [Xe] 4f¹⁴ 5d¹⁰ 6s² 6p⁶ | 0<br>1S 0 | ✓ / ✓ | 分离<br>气 | 6p 合拢，第一段含完整 f 的长周期结束。总净差为零，外部下一份将进入 7s。 | 氡在 20 °C 为气体且有放射性。外层闭合和内部能否衰变是彼此独立的问题。 |

## 第七周期

87 至 118 号，共 32 个位置。占用核对 16 / 22。

| Z 与元素 | 模型占用与重排 | 净差与光谱项 | 核对 | 连接与物态 | 该位置改变了什么 | 现实对照与限制 |
|---|---|---|---|---|---|---|
| 87 [Fr 钫](https://periodic-table.rsc.org/element/87/francium) | [Rn] 7s¹ | 1<br>2S 1/2 | ✓ / ✓ | 长链<br>— | 氡式背景上单独开启 7s。绕数增至 87，最外面的差额却又回到一份。 | 钫常见 +1。单独一份不能保证它在整列中最容易电离。 |
| 88 [Ra 镭](https://periodic-table.rsc.org/element/88/radium) | [Rn] 7s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>— | 7s 补成一对，尚未占用 5f。外部去掉两份即回到第六周期末。 | 镭常见 +2。外层与钡类似，不足以推断两者的内部寿命。 |
| 89 [Ac 锕](https://periodic-table.rsc.org/element/89/actinium) | [Rn] 6d¹ 7s²<br>5f¹ → 6d¹ | 1<br>2D 3/2 | ✓ / ✓ | 长链<br>— | 5f 第一份的角向代价偏高，模型将它送到 6d，重现镧的 d¹s²。 | 锕常见 +3。中性排布符合，初次电离后的分配却不符合，三份并非等价。 |
| 90 [Th 钍](https://periodic-table.rsc.org/element/90/thorium) | [Rn] 5f² 7s² | 2<br>3H 4 | × / × | 长链<br>— | 模型把两份留在 5f，预测有两个未配对方向，沿用了给铈的局部答案。 | 参考为 6d²7s²。两份都要搬走，f 与 d 虽有相同净差，方向投影却不同。 |
| 91 [Pa 镤](https://periodic-table.rsc.org/element/91/protactinium) | [Rn] 5f³ 7s² | 3<br>4I° 9/2 | × / × | 长链<br>— | 5f 在模型里积到三份，6d 仍空。它无法感知上一周期相同位置与这里的差别。 | 参考为 5f²6d¹7s²。只交换一份就能改变角分布的奇偶性。 |
| 92 [U 铀](https://periodic-table.rsc.org/element/92/uranium) | [Rn] 5f⁴ 7s² | 4<br>5I 4 | × / × | 长链<br>— | 四份全留在 5f 时，净差与把一份移到 6d 后一样，模型只保留了第一种分配。 | 参考为 5f³6d¹7s²。角动量和奇偶性可以区分这两个候选，单纯总数做不到。 |
| 93 [Np 镎](https://periodic-table.rsc.org/element/93/neptunium) | [Rn] 5f⁵ 7s² | 5<br>6H° 5/2 | × / × | 长链<br>— | 模型先填满五个 f 方向。若让其中一份转去 d，未配对数仍是五。 | 参考为 5f⁴6d¹7s²。镎是这段连续错配中最后一个，不能拿钚的符合掩盖它。 |
| 94 [Pu 钚](https://periodic-table.rsc.org/element/94/plutonium) | [Rn] 5f⁶ 7s² | 6<br>7F 0 | ✓ / ✓ | 长链<br>— | 5f 增至六份时，重排到 d 的收益仍不足。六个单占方向给出较大净差，合成总角动量却为零。 | 中性排布重新符合。总量为零与每个方向都配对是两件事。 |
| 95 [Am 镅](https://periodic-table.rsc.org/element/95/americium) | [Rn] 5f⁷ 7s² | 7<br>8S° 7/2 | ✓ / ✓ | 长链<br>— | 5f 七份同向，达到半满。总方向投影可以相互抵消，两个副本的差却最大。 | 镅的这组计数与铕相似。不同层号仍可能有不同的化合行为。 |
| 96 [Cm 锔](https://periodic-table.rsc.org/element/96/curium) | [Rn] 5f⁷ 6d¹ 7s²<br>5f¹ → 6d¹ | 8<br>9D° 2 | ✓ / ✓ | 长链<br>— | 第八份从 5f 转往 6d，保留七个同向的 f 记录。再加 d 的一份，模型净差达到八。 | 锔与钆都保住了半满的 f。转到一价正离子时，钆的占用符合参考，锔的却不符合。 |
| 97 [Bk 锫](https://periodic-table.rsc.org/element/97/berkelium) | [Rn] 5f⁹ 7s² | 5<br>6H° 15/2 | ✓ / ✓ | 长链<br>— | 5f 九份，若想恢复半满须把两份移入 6d。代价过大，因而 d 再次空出。 | 锫可呈 +3 和 +4。与铽的相似性在这里来自 f 的配对进程。 |
| 98 [Cf 锎](https://periodic-table.rsc.org/element/98/californium) | [Rn] 5f¹⁰ 7s² | 4<br>5I 8 | ✓ / ✓ | 长链<br>— | 5f 的第二个副本已有三份，两个副本相差四。随着总数增加，净差继续缩小。 | 锎可呈 +3 和 +4。两种形式价之间的选择需要外界结合能。 |
| 99 [Es 锿](https://periodic-table.rsc.org/element/99/einsteinium) | [Rn] 5f¹¹ 7s² | 3<br>4I° 15/2 | ✓ / ✓ | 长链<br>— | 5f 还差三份全满，净差与 5f³ 的候选相同，角动量合成已经换向。 | 锿常见 +3。这个数字与三个空位相同只是巧合，不能将两者定义成同一量。 |
| 100 [Fm 镄](https://periodic-table.rsc.org/element/100/fermium) | [Rn] 5f¹² 7s² | 2<br>3H 6 | ✓ / ✓ | 长链<br>— | 5f 已占十二份，留下两个空位。若 s 对和一份 f 参与，剩下的 f 就有三个空位。 | 镄可呈 +3。已有占用怎样改变与原有空位能接收多少是两个问题。 |
| 101 [Md 钔](https://periodic-table.rsc.org/element/101/mendelevium) | [Rn] 5f¹³ 7s² | 1<br>2F° 7/2 | ✓ / ✓ | 长链<br>— | 5f 的最后一个空位令其净差只剩一份，7s 仍为一对。 | 钔可呈 +3。中性单占一份不等于形式价只能是一。 |
| 102 [No 锘](https://periodic-table.rsc.org/element/102/nobelium) | [Rn] 5f¹⁴ 7s² | 0<br>1S 0 | ✓ / ✓ | 分离<br>— | 5f 的两种次序各占七份，7s 也已配对。下一份在本模型中须开启 6d。 | 锘给出 f 填满的对照。随后的铹正好检验新开通道的顺序。 |
| 103 [Lr 铹](https://periodic-table.rsc.org/element/103/lawrencium) | [Rn] 5f¹⁴ 6d¹ 7s² | 1<br>2D 3/2 | × / × | 长链<br>— | 模型仿照镥，把新增记录放到 6d。这里既不开放 d 与 p 的互换，也不允许 p 提前。 | 参考为 7p¹，6d 为空。调节 d 与 s 的重排强度无论多大都修不回这一项。 |
| 104 [Rf 𬬻](https://periodic-table.rsc.org/element/104/rutherfordium) | [Rn] 5f¹⁴ 6d² 7s² | 2<br>3F 2 | ✓ / ✓ | 长链<br>— | 6d 两份与 7s 两份重新构成四份组合。与铪相比，两个活跃通道都多一级滞后。 | 参考组态相同。第一电离能条目带理论标记，不能把这次对照称为直接测得四份。 |
| 105 [Db 𬭊](https://periodic-table.rsc.org/element/105/dubnium) | [Rn] 5f¹⁴ 6d³ 7s² | 3<br>4F 3/2 | ✓ / ✓ | 长链<br>— | 6d 保持三份，7s 保持两份。模型在相同总数处选择了钒、钽的排列。 | 与参考占用相符。铌在同列的例外说明五份总量还不是充分条件。 |
| 106 [Sg 𬭳](https://periodic-table.rsc.org/element/106/seaborgium) | [Rn] 5f¹⁴ 6d⁵ 7s¹<br>7s¹ → 6d¹ | 6<br>7S 3 | × / —<br>J × | 长链<br>— | 模型尝试把 7s 的一份调入 6d，形成半满的 d 和单独的 s。 | 参考为 6d⁴7s²。它和钨一起反对把铬的重排当成全列通则。 |
| 107 [Bh 𬭛](https://periodic-table.rsc.org/element/107/bohrium) | [Rn] 5f¹⁴ 6d⁵ 7s² | 5<br>6S 5/2 | ✓ / —<br>J ✓ | 长链<br>— | 6d 五份已经半满，7s 不必再借出一份。净差从前一个模型解的六降到五。 | 与参考占用相符。资料只列总角动量，不能把整套光谱项都计成符合。 |
| 108 [Hs 𬭶](https://periodic-table.rsc.org/element/108/hassium) | [Rn] 5f¹⁴ 6d⁶ 7s² | 4<br>5D 4 | ✓ / —<br>J ✓ | 长链<br>— | 6d 的第六份启动第二种次序，净差降为四。与铁、锇处于相同配对阶段。 | 这是本次中性组态核对的最后一项。参考相符仍不等于已经验证四个方向的实体环流。 |
| 109 [Mt 鿏](https://periodic-table.rsc.org/element/109/meitnerium) | [Rn] 5f¹⁴ 6d⁷ 7s² | 3<br>4F 9/2 | — / — | 长链<br>— | 沿 6d 继续填至七份，两个副本相差三份，7s 保持成对。它在这套模型里对应铱。 | 此处起十项只列推演。若像铑那样提前移一份到 d，净差可能不变，须直接查占用。 |
| 110 [Ds 𫟼](https://periodic-table.rsc.org/element/110/darmstadtium) | [Rn] 5f¹⁴ 6d⁸ 7s² | 2<br>3F 4 | — / — | 长链<br>— | 十份局部总数再次提出镍、钯、铂的冲突。模型保留 d⁸s²，预期有两份净差。 | PubChem 的预测与此相同，英国皇家化学学会列 d⁹s¹。两种答案的方向投影不同，不能据此计分。 |
| 111 [Rg 𬬭](https://periodic-table.rsc.org/element/111/roentgenium) | [Rn] 5f¹⁴ 6d¹⁰ 7s¹<br>7s¹ → 6d¹ | 1<br>2S 1/2 | — / — | 长链<br>— | 线性顺序给 d⁹s²，重排后给 d¹⁰s¹。二者都剩一份净差，但分别落在 d 与 s。 | 英国皇家化学学会列重排解，PubChem 预测未重排解。两者总角动量候选不同。 |
| 112 [Cn 鿔](https://periodic-table.rsc.org/element/112/copernicium) | [Rn] 5f¹⁴ 6d¹⁰ 7s² | 0<br>1S 0 | — / — | 分离<br>— | 6d 和 7s 都填满，净差清零。与汞有同型的两组配对，7p 尚空。 | 即使计数相同，也不能据汞的物态断言它在室温下是液体。 |
| 113 [Nh 鿭](https://periodic-table.rsc.org/element/113/nihonium) | [Rn] 5f¹⁴ 6d¹⁰ 7s² 7p¹ | 1<br>2P° 1/2 | — / — | 长链<br>— | 7p 开始占一份。只动这一份或连同 7s 对都动，给出一份和三份两种形式候选。 | 这是对铊的外层类推。模型没有看到伙伴的能量，无法选定更常见的一种。 |
| 114 [Fl 𫓧](https://periodic-table.rsc.org/element/114/flerovium) | [Rn] 5f¹⁴ 6d¹⁰ 7s² 7p² | 2<br>3P 0 | — / — | 长链<br>— | 7p 两份在等价方向假设下分别单占。若某些方向先分裂为较低的一对，这个分配就可能改变。 | 与铅的相似性依赖方向等价。仅见总角动量为零也不能判定内部已全部配对。 |
| 115 [Mc 镆](https://periodic-table.rsc.org/element/115/moscovium) | [Rn] 5f¹⁴ 6d¹⁰ 7s² 7p³ | 3<br>4S° 3/2 | — / — | 长链<br>— | 7p 的三个方向各占一份，角分布补齐第一副本。若保留 7s 对，可有三个共享接触。 | 这是把铋的方向计数延续到下一层。实际能否保持同向次序仍待检验。 |
| 116 [Lv 𫟷](https://periodic-table.rsc.org/element/116/livermorium) | [Rn] 5f¹⁴ 6d¹⁰ 7s² 7p⁴ | 2<br>3P 2 | — / — | 长链<br>— | 7p 的第四份开始反向配对，留下两份净差。与氧具有相同的空位数，背景已多出一百多份。 | 两个潜在方向无法单独预言它也组成像氧气那样的双原子气体。 |
| 117 [Ts 鿬](https://periodic-table.rsc.org/element/117/tennessine) | [Rn] 5f¹⁴ 6d¹⁰ 7s² 7p⁵ | 1<br>2P° 3/2 | — / — | 长链<br>— | 7p 差一份闭合。若再引入一份且绕数不变，计数上达到 118 份，成为负离子的候选。 | 正离子程序没有计算负离子能否束缚。与卤素同列不能决定它的电子亲和能。 |
| 118 [Og 鿫](https://periodic-table.rsc.org/element/118/oganesson) | [Rn] 5f¹⁴ 6d¹⁰ 7s² 7p⁶ | 0<br>1S 0 | — / — | 分离<br>— | 7p 最后一份完成两个副本的抵消。第七周期由 2、14、10、6 四段组成，到这里合计 118 份。 | 这既不保证它是气体，也不保证它化学惰性。线性次序再往后出现 8s 与 5g 并列，模型没有给出自然终点。 |

若某些新元素的汉字无法显示，可按符号或序数辨认。[怎么看 119 以后的排序](mechanism.md#第八周期的岔路) · [回到专题入口](README.md)
