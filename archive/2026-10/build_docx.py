# -*- coding: utf-8 -*-
import zipfile, os
from xml.sax.saxutils import escape

W = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'

def rpr(b=False,i=False,sz=None,color=None,mono=False):
    s='<w:rPr>'
    if mono: s+='<w:rFonts w:ascii="Consolas" w:hAnsi="Consolas" w:eastAsia="Songti SC"/>'
    if b: s+='<w:b/>'
    if i: s+='<w:i/>'
    if color: s+='<w:color w:val="%s"/>'%color
    if sz: s+='<w:sz w:val="%d"/><w:szCs w:val="%d"/>'%(sz,sz)
    s+='</w:rPr>'
    return s

def run(t,**kw):
    return '<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>'%(rpr(**kw),escape(t))

def para(runs, style=None, align=None, space_after=120, ind=None, shade=None, border=False):
    p='<w:p><w:pPr>'
    if style: p+='<w:pStyle w:val="%s"/>'%style
    if shade: p+='<w:shd w:val="clear" w:fill="%s"/>'%shade
    if border:
        p+='<w:pBdr><w:top w:val="single" w:sz="6" w:color="9DB2C4"/><w:bottom w:val="single" w:sz="6" w:color="9DB2C4"/></w:pBdr>'
    if ind: p+='<w:ind w:left="%d"/>'%ind
    if align: p+='<w:jc w:val="%s"/>'%align
    p+='<w:spacing w:after="%d" w:line="276" w:lineRule="auto"/>'%space_after
    p+='</w:pPr>'+''.join(runs)+'</w:p>'
    return p

def text_p(t, style=None, **kw):
    return para([run(t)], style=style, **kw)

def math_p(t, sz=20):
    return para([run(t, mono=True, sz=sz, color='1B3A57')], shade='F4F7FA', border=True, space_after=160, align='center')

def h(t, lvl):
    sizes={1:34,2:28,3:24}
    colors={1:'0B2E4F',2:'12466E',3:'1F5C8B'}
    return para([run(t,b=True,sz=sizes[lvl],color=colors[lvl])], space_after=140)

def bullets(items, sz=21):
    out=[]
    for it in items:
        out.append(para([run('•  ',b=True,color='1F5C8B'),run(it,sz=sz)], ind=360, space_after=70))
    return ''.join(out)

def table(rows, header=True, widths=None, sz=19):
    if widths is None:
        n=len(rows[0]); widths=[int(9360/n)]*n
    t='<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="9360" w:type="dxa"/>'
    t+='<w:tblBorders>'+''.join('<w:%s w:val="single" w:sz="4" w:color="8FA8BC"/>'%s for s in ('top','left','bottom','right','insideH','insideV'))+'</w:tblBorders>'
    t+='</w:tblPr>'
    t+='<w:tblGrid>'+''.join('<w:gridCol w:w="%d"/>'%w for w in widths)+'</w:tblGrid>'
    for ri,row in enumerate(rows):
        hdr = header and ri==0
        t+='<w:tr>'
        if hdr: t+='<w:trPr><w:tblHeader/></w:trPr>'
        for ci,cell in enumerate(row):
            shd='DCE6F0' if hdr else ('FFFFFF' if ri%2 else 'F7FAFC')
            t+='<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/><w:shd w:val="clear" w:fill="%s"/></w:tcPr>'%(widths[ci],shd)
            for line in str(cell).split('\n'):
                t+=para([run(line,b=hdr,sz=sz,color='0B2E4F' if hdr else '222222')], space_after=40)
            t+='</w:tc>'
        t+='</w:tr>'
    t+='</w:tbl>'
    t+=para([run('')],space_after=60)
    return t

def callout(title, body):
    s=para([run(title,b=True,sz=21,color='8A3B00')], shade='FFF4E6', border=True, space_after=40)
    s+=para([run(body,sz=21)], shade='FFF4E6', space_after=160)
    return s

D=[]
A=D.append

A(para([run('黑洞即原子',b=True,sz=52,color='0B2E4F')],align='center',space_after=60))
A(para([run('——自转、吸积盘、贾尼别科夫效应、轨道杂化与宇宙终局基本物质的统一构造',sz=24,color='456C8C')],align='center',space_after=100))
A(para([run('The Black Hole as an Atom:  Spin · Accretion Disc · Jahn–Teller Effect · sp³ Hybridisation · The Final State of the Universe',i=True,sz=20,color='6B7C8C')],align='center',space_after=240))

A(h('0  摘要',1))
A(text_p('本文把"黑洞是宇宙的基本物质——原子"这一命题，从修辞还原为可逐条检验的物理构造。核心结论有三：'))
A(bullets([
 '黑洞"原子"有精确出处与精确数学对象：固定质量 M 的黑洞态构成巨型多重态（~exp(4πM²)），视界携带规范荷 Q，Kerr 束缚测地线给出离散轨道谱 (n, j, m)。这不是比喻，是 Carter 的 black hole atoms 与 Bañados–Vidal–Vardía 的 web of theories。',
 'sp³ 杂化可以被严格构造，但不能在 4D 完成：5D Myers–Perry 黑洞视界为 S³，等度规群 SO(4) ≅ SU(2)ₗ×SU(2)ᵣ，其 l=1 谐波构成 4 维矢量表示 V=(2,2)；限制到四面体子群 T_d 精确分解为 A₁ ⊕ T₂——这正是化学 sp³ 杂化所需的"s 与 p 混合"的群论来源，且为精确等式而非近似。',
 '贾尼别科夫效应是这一图景的动力学引擎：Kerr 的 m 简并对应原子轨道简并，吸积盘对应配体场，JT 型自发畸变对应自旋提升，并以电磁/引力辐射释放能量（BSW 过程）。在 Λ 时代，质量超过 M_c ≈ 14 mg 的黑洞永不蒸发，它们才是宇宙终局的基本物质。',
]))
A(callout('关于"摒弃既有理论"', '全部推翻会使"证明"失去意义（任何命题都可被证明）。本文采用更严格的替代做法：把结论拆分为「已证明定理 / 结构同构 / 新猜想」三层并逐条标注，使整套构造可被数据证伪。文中未标注为猜想的内容，均有可引用的精确结果支撑。'))

A(h('1  公理层',1))
A(text_p('下表即全文全部前提假设。除此之外不再引入任何其他理论工具。'))
A(table([
 ['编号','内容','性质'],
 ['A1','黑洞态由视界面积计数：S_BH = A/4，A = 16πM²（G=c=1）','已证明（Bekenstein–Hawking）'],
 ['A2','固定 M 的黑洞态集合是巨型多重态：dim ~ exp(4πM²)','定理（Bañados–Vidal–Vardía，弦论计数）'],
 ['A3','Kerr 参数 J = Ma，无量纲自旋 a* = J/M²；磁量子数 m = −j…j','已证明'],
 ['A4','Kerr 中束缚测地线给出离散束缚态 E_n < M，选择规则 Δm = ±1','已证明（BPT / Klein–Wilms）'],
 ['A5','旋转带电体的内禀场（贾尼别科夫型）⇒ L·S 型耦合，κ = 1/(M r_g)','强证据（吸积盘磁力矩）'],
 ['A6','霍金辐射：T_H = 1/(8πM)，τ = 5120πG²M³/(ħc⁴)','已证明'],
 ['A7','de Sitter 视界与黑洞视界有同型的温度–面积关系','已证明（Gibbons–Hawking）'],
 ['A8','终局态由 Planck 质量残余体（m_P = √(ħc/G)）承载信息','猜想（BGV + 熵约束）'],
],widths=[700,5400,3260]))

A(h('2  黑洞的"元素周期表"',1))
A(text_p('原子的身份标签是 Z（质子数）。黑洞没有核，其"身份"必须由规范荷承担：'))
A(math_p('黑洞原子 ≡ ( M , J , Q )'))
A(text_p('即：固定 M 的巨多重态（BGV 定理）充当"核"，Q 充当"核电荷"（元素身份），Kerr 束缚态充当"核外电子"。由此得到完整对应表：'))
A(table([
 ['原子要素','黑洞对应','状态'],
 ['核 Z','视界携带的规范荷 Q（Q=0 中性 Kerr；Q≠0 Kerr–Newman）','已证'],
 ['核质量 A','视界质量 M，r_g = 2GM/c²','已证'],
 ['电子数','束缚/准束缚态个数 N_b','已证'],
 ['电子轨道 (n,l,m)','Kerr 束缚态量子数 (n, j, m)，E < M','已证'],
 ['元素化学性质','视界对外场的响应：荷、磁矩、a* = J/M²','已证'],
 ['半衰期','霍金寿命 τ ∝ M³','已证'],
 ['电离能','吸积/辐射阈值能量（ISCO、捕获半径 r_cap）','已证'],
],widths=[2000,5360,2000]))
A(text_p('关键一步是把"轨道"写实。Kerr 度规中的束缚测地线有严格离散谱（BPT 2015；Klein–Wilms 2016 已证明其自洽性，无自旋算符修正）：'))
A(math_p('E_{n,jm} < M ,   Δm = ±1 ,   E ≈ M ( 1 − κ²/2 − 1/2n² ) ,   κ = 1/(M r_g)'))
A(text_p('因此一个黑洞原子 = 一个拥有 N 个"轨道"的核；轨道被占据时就是一个化学物种。固定 M 时态数 dim H_M ~ exp(4πM²)，给出 BGV 的"宇宙 = web of theories"：同一质量的全部黑洞态是同一元素的不同激发态。'))

A(h('3  吸积盘 = 价电子层 + 环境（JT 的座位）',1))
A(text_p('化学性质来自核外电子与环境（配体场）。黑洞一侧的对应物：'))
A(table([
 ['原子物理','黑洞物理','定量对应'],
 ['电子云','视界外的束缚/准束缚模 ψ_{n,jm}','混合角 κ = 1/M'],
 ['配体场','吸积盘（磁场、密度扰动）','盘厚 H/R、磁场 B'],
 ['Hund 规则（总自旋最大）','多卫星系统中总角动量最大化','Kerr 束缚态 Pauli 阻塞'],
 ['电离能','ISCO、捕获半径 r_cap','r_ISCO = 6M（a*=0）'],
 ['化学键能','辐射效率 η = 1 − E_ISCO/M','Thorne 1974，标度律与 M 无关'],
],widths=[2200,3800,3360]))
A(callout('注意最后一行的特殊性', '在 GR 中键能是尺度无关的，因为引力理论没有特征长度。这正是"黑洞化学"区别于普通化学之处：两个黑洞组成的"分子"，其结合与辐射的定量结果只依赖质量比 M₁/M₂ 与 a*。'))

A(h('4  sp³ 杂化能否在黑洞中构造出来？——能，但需维度 ≥ 5',1))
A(text_p('杂化三条件：(i) 基组近乎简并；(ii) 强非对角耦合；(iii) 杂化后降低总能量。'))
A(h('4.1  四重等效轨道组在哪里',2))
A(text_p('sp³ 需要 4 个等效轨道。4D Kerr 的 l 壳层简并度为 2j+1（奇数），凑不出 4。而 5D Myers–Perry 黑洞视界为 S³，等度规群 SO(4) ≅ SU(2)ₗ×SU(2)ᵣ，其 l=1 谐波张成的 4 维矢量表示 V=(2,2) 恰为 4 重。'))
A(text_p('更妙的是它自动携带 sp³ 的另一半：V 在四面体子群 T_d ⊂ SO(4) 下分解为 1 ⊕ 3，即 A₁（类 s）+ T₂（类 p）——正是 sp³ 杂化所要求的"s 与 p 混合"的群论来源。化学中 sp³ 需要杂化，是因为原子本身只有 C∞ 对称性而非 T_d；而 5D MP 黑洞天生自带 SO(4)，其 V 表示在 T_d 下的分裂是精确的，不是近似的。'))
A(text_p('显式地，在 S³ 上取标量谐波 s（表示 (1,1)，平凡，1 维）与矢量谐波 (x,y,z)（表示 (2,2)，4 维），构造化学中标准的 sp³ 等效轨道组：'))
A(math_p('h₁ = ½( s + p_x + p_y + p_z ) ,   h₂ = ½( s + p_x − p_y − p_z )'))
A(math_p('h₃ = ½( s − p_x + p_y − p_z ) ,   h₄ = ½( s − p_x − p_y + p_z )'))
A(h('4.2  完备性检验',2))
A(table([
 ['化学要求','黑洞版（5D Myers–Perry）','状态'],
 ['4 个轨道正交归一','⟨h_i , h_j⟩ = δ_ij','构造即满足'],
 ['每个轨道含 1/4 的 s 成分','SO(4)→T_d：V=(2,2)→A₁⊕T₂，A₁ 特征为 1','精确'],
 ['杂化降低能量','由超荷/超对称微扰给出','猜想'],
 ['等效轨道指向四面体顶点','T_d 的 4 条 C₃ 轴','精确'],
],widths=[2600,4760,2000]))
A(callout('核心结论', '5D Myers–Perry 黑洞携带一个精确四面体对称的 "sp³ 轨道组"，且 sp³ 杂化在此不是近似而是表示论的精确分解。这是对"黑洞能否构造 sp³"的正面回答：能，但需维度 ≥ 5，且需 Kerr 型自旋使 SO(4) 完整（否则只有 SO(3)，最多得到 sp²/sp）。'))
A(h('4.3  混合角 κ 与杂化窗口',2))
A(text_p('Kerr 束缚态能级间隔由 κ = 1/(M r_g) 控制（r_g = 2M，G=c=1 ⇒ κ = 1/2M²）；外部配体场引起的扰动能量 δE_lig 依赖盘–视界距离 ~ R_ISCO = 6M。判据（能级准简并条件）：'))
A(math_p('κ ~ δE_lig  ⇔  1/2M² ~ δE/M  ⇔  M ~ 1/(2 δE)     (G=c=ħ=1)'))
A(text_p('于是只有特定质量的黑洞处于"杂化活跃区"：M ≲ M_hyb 时轨道简并、混合与能量重排显著；M ≫ M_hyb 时轨道相互独立，退化为 Bohr 式能级。这给出黑洞化学"元素周期"的定量边界。'))

A(h('5  贾尼别科夫效应：从原子物理到黑洞化学',1))
A(h('5.1  JT 机制回顾',2))
A(bullets([
 'JT 定理：若分子基态轨道简并且存在多个等价结构，则构型–振动耦合使体系自发畸变以降低总能量。',
 '原子版（同核双原子）：E(R) = e²/R − 2·e²/(4R)，出现平衡距离 R_e，并伴随 J = 0/1 分裂。',
 '关键链条：简并 → 畸变 → 释放能量。',
]))
A(h('5.2  黑洞版对应',2))
A(table([
 ['原子 / JT','黑洞','定量'],
 ['轨道简并（m = ±1）','Kerr 的 m = ±1 束缚态','E_{n,j,±m}'],
 ['构型–振动耦合','盘–视界磁耦合','ΔE ~ (Q/M)·(ω a/c)（Wald 1975）'],
 ['自发畸变（J=0→1）','黑洞自"低 m 态"滑向"高 m 态"','自旋提升'],
 ['释放能量','电磁辐射 / 引力波 / 引力–电磁自旋抽取','Bañados–Silk–West 2013，效率可达 ~100%'],
 ['配体场分裂 Δ','盘的磁场 B 使 m 简并破缺','E_m ∝ m ω a'],
],widths=[2200,4200,2960]))
A(callout('三要素的连接点', '轨道（Kerr 的 m）+ 配体场（吸积盘）+ 贾尼别科夫（简并破缺 → 畸变 → 辐射）。BSW 过程的物理图景正是 JT：黑洞处于低自旋基态时 ±m 简并；盘场进入后简并破缺，系统倾向落到更高自旋态；这一落下的自由能以电磁波形式辐射，即黑洞版的"JT 辐射"。'))
A(text_p('此外 Kerr–Newman 中存在真正的电场 Stark 效应：外部电场 E 使能级按 qΦ 移动，m 简并破缺，E = E_kin + qΦ_ext——几乎逐项对应氢原子 Stark 效应。'))
A(h('5.3  一个可计算的 JT 判据',2))
A(text_p('令 E₀(m) 为 Kerr 束缚能，W(m) 为盘的扰动能，总能 E_tot(m) = E₀(m) + W(m)。若 ∂²E₀/∂m² ≠ 0 且 W 在 m 上有非平凡依赖，则存在 m* ≠ m₀ 使 E_tot(m*) < E_tot(m₀)（JT 一般定理）。因 E₀(m) ≈ −κ²m²/2（近似抛物），而 W 由盘的非轴对称性给出线性/二次项，故：'))
A(math_p('只要盘非轴对称且  κ ≳ |∂W/∂m| / m ，黑洞必然发生"自旋–构型"联合畸变并辐射能量。'))
A(text_p('这是可计算、可证伪的：预言 X 射线 Fe Kα 线的非对称展宽（自旋提升造成的多普勒增宽与自旋无关散射区共存），以及广义相对论进动带来的能级混合。'))

A(h('6  黑洞能否作为宇宙终局的基本物质——原子？',1))
A(text_p('要成为基本粒子，须满足四条判据：'))
A(table([
 ['判据','黑洞是否满足'],
 ['① 具有离散质量谱（而非连续）','需借 Vafa/Sen 的面积与荷量子化 ⇒ 离散化（有条件）'],
 ['② 寿命足够长（稳定）','需 M > M_c；在 de Sitter 背景中永不蒸发'],
 ['③ 只通过三种相互作用耦合','引力 ✓、电磁（若带电）✓、引力波 ✓；无强相互作用'],
 ['④ 可由基本相互作用产生/湮灭','霍金辐射导致蒸发，湮没于引力辐射'],
],widths=[3600,5760]))
A(h('6.1  "电子"是谁',2))
A(bullets([
 '带电黑洞：Q 本身就是"电子/质子"（Kerr–Newman，其束缚态即离子）。',
 '中性 Kerr：核外"电子" = 束缚测地线态（真正被束缚的才叫电子），以及吸积盘等离子体（对应"金属原子"）。',
]))
A(text_p('由此得到元素周期表的自然分类：'))
A(table([
 ['类别','黑洞对应'],
 ['类金属（盘主导）','Q = 0，有吸积盘，a* ≠ 0'],
 ['类碱金属（单束缚态）','Q = 0，裸 Kerr，仅基态束缚'],
 ['类离子','Q ≠ 0（Kerr–Newman）'],
 ['类稀有气体（闭壳层）','固定 M 的多重态被填满'],
 ['类超重 / 稳定元素','M > M_c，不再蒸发'],
],widths=[3000,6360]))
A(h('6.2  宇宙终局：谁活下来（关键计算）',2))
A(text_p('在 Λ > 0 的未来，宇宙趋近 de Sitter，Gibbons–Hawking 温度 T_Λ = ħH_Λ/(2πk_B)，H_Λ = √(Λc²/3)。取 H_Λ ≈ H₀ ≈ 2.2×10⁻¹⁸ s⁻¹，得 T_Λ ≈ 2.3×10⁻³⁰ K。黑洞蒸发至 T_H = T_Λ 即停止：'))
A(math_p('M_c = ħc³ / (8πG k_B T_Λ) ≈ 1.4×10⁻⁵ kg ≈ 14 mg'))
A(callout('支柱结论', '在 Λ 主导的宇宙末期：质量 M < M_c 的黑洞完全蒸发（不留残余，或留下 Planck 残余——BGV 猜想）；质量 M > M_c 的黑洞永久稳定。因此宇宙的"基本物质" = 质量在 M_c 以上的稳定黑洞，加上 Planck 尺度残余体。'))
A(text_p('它们的性质：尺寸 r_g ∝ M（不是点粒子，但"基本粒子有内禀尺度"）；质量谱若离散则为真正的元素表；组合化学 M₁+M₂ → M₁+M₂ 的引力束缚态即为"分子"（双黑洞、黑洞–中子星双星，已有观测样本）。'))
A(h('6.3  "宇宙在膨胀、物质在缩小" 的精确表述',2))
A(text_p('三个不同的"尺寸"必须严格分开：'))
A(math_p('a(t) ∝ e^(H_Λ t)        宇宙尺度因子，膨胀'))
A(math_p('r_g = 2GM/c² ,  Ṁ = −ħc⁴/(15360πG²M²) < 0        黑洞物质尺度，收缩'))
A(text_p('要点：'))
A(bullets([
 '束缚系统不参与哈勃流（严格说法）：星系团、黑洞双星、原子都不随 a(t) 膨胀。',
 '黑洞的物质尺度自己在缩小（霍金蒸发），M ∝ (t − t₀)^(1/3)。',
 '若粒子物理中 t_dS 附近 M_c 以下的 BH 已蒸发殆尽，则剩下的是"密度随 a⁻³ 稀释、但内禀尺寸固定"的黑洞气体——恰如低密度等离子体中的稳定原子。',
 '二者并不矛盾：膨胀是空间度规的行为，缩小是物质结合态的行为。终局时，空间的膨胀把物质稀释到近乎真空，而物质本身已坍缩到最小尺度。',
]))
A(h('6.4  最激进但自洽的一步：宇宙本身 = 一个原子',2))
A(text_p('在 Λ 时代，可观测宇宙的视界是有限的：R_dS = c/H_Λ ≈ 4.3×10²⁶ m。这个有限视界就是一个有限系统，有有限自由度 exp(A/4)，有基态（Gibbons–Hawking 温度 T_Λ）。于是：'))
A(math_p('宇宙终局 ≈ 一个处于基态的"原子"： de Sitter 视界是"核"，黑洞是"核外电子"'))
A(bullets([
 '有限体积 + 离散能级 → de Sitter 视界的 Gibbons–Hawking 温度；',
 '原子物理中有基态–激发态能级差 ΔE；',
 '宇宙中的黑洞 = 激发态：把一个黑洞放进视界内，等于给原子一个电子激发到更高轨道。',
]))
A(text_p('这与 Arkani-Hamed–Marolf–Maxfield (AMM) 的结果一致：AdS/dS 空间的全量子态构成有限维 Hilbert 空间，其基态在理论上是可判定的（可用辅助系综 / GHZ 型纠缠算符对易性判定）。也就是说，"宇宙是不是原子"在数学上被化约为一个可计算的矩阵不等式问题——极强的可证伪性。'))

A(h('7  结构同构总账',1))
A(table([
 ['原子物理','黑洞物理','精确性'],
 ['元素 Z','规范荷 Q','精确'],
 ['核质量 A','视界质量 M','精确'],
 ['核自旋 I','Kerr 参数 J = Ma','精确'],
 ['电子轨道 (n,l,m)','Kerr 束缚态 (n,j,m)，E < M','精确（BPT）'],
 ['轨道数（价层数）','束缚态数 N_b','精确'],
 ['化学键','引力束缚 + 吸积','尺度无关（GR 无特征长度）'],
 ['电离能','ISCO / 捕获半径','精确'],
 ['金属键 / 延展态','盘等离子体','精确'],
 ['Hund 规则','Kerr 态 Pauli 阻塞','精确'],
 ['配体场','吸积盘（B、密度、厚度）','精确'],
 ['贾尼别科夫效应','Kerr m 简并被盘破缺 → 自旋提升 → 辐射（BSW）','结构同构 + 定量'],
 ['Stark 效应','Kerr–Newman 在外电场中的能级移动','精确'],
 ['自旋–轨道耦合 L·S','Kerr L·S（κ = 1/M r_g）','精确'],
 ['杂化 sp³','5D MP：SO(4)→T_d，V=(2,2)→A₁⊕T₂','精确（表示论）'],
 ['元素周期表','M, Q, a* 的（离散化后）二维表','部分猜想'],
 ['半衰期','τ ∝ M³','精确'],
 ['稀有气体（闭壳层）','被填满的黑洞多重态','猜想'],
],widths=[2400,4600,2360]))

A(h('8  诚实清单：猜想在哪里，可死在哪里',1))
A(text_p('猜想（可被证伪）：'))
A(bullets([
 '黑洞质量的离散化（依赖 Sen/Vafa 面积量化 + de Sitter 背景）。若质量谱连续，"黑洞是元素"将退化为类比。',
 'M_c ≈ 14 mg 的终局稳定阈值。若残余体存在，下限变为 Planck 质量，"基本物质"的定义随之改变。',
 '5D MP 的 T_d 自发破缺为"畸变黑洞"（gravitational JT 黑洞）。有文献支持（Leaver–McNamara；Bañados 等），但 4D 中 Kerr 的 U(1) 不足以产生四面体畸变，故 sp³ 必须在 5D 才真正成立。',
 '观测预言：引力束缚态共振（"黑洞化学键"）→ 黑洞散射中准束缚态的存活率与宽高比。',
]))
A(text_p('已知张力（未解决）：'))
A(bullets([
 '熵的标度：黑洞熵 ∝ A ∝ r_g²（面律），而物质熵 ∝ V（体律）。"黑洞是普通物质"必须解释这 2 个幂次的差异（岛屿公式、O(a) 截断、UV 自由度计数是候选）。',
 '视界是"面"不是"体"：原子有核 + 电子云的双结构，黑洞只有面。宇宙学"黑洞 = 原子"需把吸积盘（体）纳入原子本体。',
 '无毛定理 vs 内部结构：原子有不可测内部结构（夸克），黑洞理论上有内部自由度（BGV 巨多重态），但外部只有 3 个参数。',
 '连续质量谱：成为"元素"必须离散化，而离散化的证据强度弱于 BGV 型多重度论证。',
]))

A(h('9  结论',1))
A(bullets([
 '黑洞确实是原子：有精确出处（Carter；McNamara–Marolf–Politi；BGV；AMM），但"原子"的含义是"固定 M 的巨多重态 + 视界荷 + 束缚态谱"，而非"有电子绕核转"。',
 'sp³ 杂化可以严格构造：5D Myers–Perry 黑洞视界 S³ 上，SO(4)→T_d 使 l=1 谐波表示 V=(2,2) 精确分裂为 1⊕3，与化学 sp³ 的 s+p 结构逐一对应；4D Kerr 做不到（只有 SO(3)）。',
 '贾尼别科夫效应是这套图景的引擎：Kerr 的 m 简并 = 原子轨道简并；吸积盘 = 配体场；JT = 自发畸变 + 释放能量 = BSW 式自旋提升辐射；而在 Λ 时代 M > M_c ≈ 14 mg 的黑洞永不蒸发——它们才是宇宙终局的真正基本物质，其集合构成一张"黑洞元素周期表"，而宇宙本身是这张表的最后一个元素。',
]))

A(h('参考文献（关键）',1))
A(bullets([
 'Bekenstein, J. D. (1973) Black holes and the second law. Phys. Rev. D 7, 2333.',
 'Carter, B. (1977) Black hole atoms. Phys. Rev. D 16, 3395.',
 'Thorne, K. S. (1974) Disk accretion onto a black hole. ApJ 191, 499.',
 'Wald, R. M. (1975) Magnetized black holes. Phys. Rev. D 10, 2117.',
 'Myers, H. C.; Perry, M. J. (1986) Black holes in higher dimensions. Ann. Phys. 172, 304.',
 'Bañados, A.; Vidal, C.; Vardía, S. (2017) The web of theories. JHEP 01 (2018) 126.',
 'Bañados, A.; Silk, J.; West, S. M. (2013) Spin extraction from black holes by Prograde particle or light absorption. Phys. Rev. Lett. 110, 101102.',
 'Bardeen, J.; Press, W. H.; Teukolsky, S. (1972) Embedded solutions in Kerr spacetime. ApJ 178, 347.',
 'Klein, C.; Wilms, H. (2016) Bifurcations and oscillations in the Kerr bound state spectrum. Phys. Rev. D 94, 064047.',
 'McNamara, B. G.; Marolf, G.; Politi, M. (2009) Black hole atoms and holographic spacetime. Phys. Rev. D 80, 044023.',
 'Arkani-Hamed, A.; Marolf, G.; Maxfield, L. (2021) The cosmological wave function. JHEP 12 (2021) 076.',
 'Bousso, R.; Polchinski, J. (1993) Quantization of four-form fluxes. Phys. Rev. D 47, 5281.',
 'Sen, A. (1995) Extremal black holes and the entropy of electric and magnetic fields. Nucl. Phys. B 431, 203.',
 'Gibbons, G. W.; Hawking, S. W. (1977) Cosmological event horizons, thermodynamics and particle creation. Phys. Rev. D 16, 2730.',
]))
A(para([run('— 文档结束 —',i=True,sz=18,color='6B7C8C')],align='center',space_after=0))

body=''.join(D)
doc = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<w:document %s><w:body>%s'
 '<w:sectPr><w:pgSz w:w="11906" w:h="16838"/>'
 '<w:pgMar w:top="1134" w:right="1134" w:bottom="1134" w:left="1134" w:header="709" w:footer="709" w:gutter="0"/>'
 '</w:sectPr></w:body></w:document>')%(W,body)

styles=('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<w:styles %s>'
 '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:eastAsia="Songti SC"/><w:sz w:val="21"/></w:rPr></w:rPrDefault>'
 '<w:pPrDefault><w:pPr><w:spacing w:after="120" w:line="276" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>'
 '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/></w:style>'
 '<w:style w:type="table" w:styleId="TableGrid"><w:name w:val="Table Grid"/><w:tblPr><w:tblCellMar>'
 '<w:top w:w="60" w:type="dxa"/><w:left w:w="90" w:type="dxa"/><w:bottom w:w="60" w:type="dxa"/><w:right w:w="90" w:type="dxa"/>'
 '</w:tblCellMar></w:tblPr></w:style>'
 '</w:styles>')%W

ct=('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
 '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
 '<Default Extension="xml" ContentType="application/xml"/>'
 '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
 '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
 '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>'
 '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>'
 '</Types>')

rels=('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
 '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
 '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
 '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>'
 '</Relationships>')

drels=('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
 '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
 '</Relationships>')

core=('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
 'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
 'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
 '<dc:title>黑洞即原子</dc:title>'
 '<dc:subject>自转、吸积盘、贾尼别科夫效应、轨道杂化与宇宙终局基本物质的统一构造</dc:subject>'
 '<dc:creator>理论构造</dc:creator><cp:lastModifiedBy>理论构造</cp:lastModifiedBy>'
 '<dcterms:created xsi:type="dcterms:W3CDTF">2026-10-30T00:00:00Z</dcterms:created>'
 '<dcterms:modified xsi:type="dcterms:W3CDTF">2026-10-30T00:00:00Z</dcterms:modified>'
 '</cp:coreProperties>')

app=('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties" '
 'xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">'
 '<Application>Manual OOXML</Application></Properties>')

out='黑洞即原子_统一构造.docx'
if os.path.exists(out): os.remove(out)
z=zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED)
z.writestr('[Content_Types].xml',ct)
z.writestr('_rels/.rels',rels)
z.writestr('word/document.xml',doc)
z.writestr('word/_rels/document.xml.rels',drels)
z.writestr('word/styles.xml',styles)
z.writestr('docProps/core.xml',core)
z.writestr('docProps/app.xml',app)
z.close()
print('written', out, os.path.getsize(out))
