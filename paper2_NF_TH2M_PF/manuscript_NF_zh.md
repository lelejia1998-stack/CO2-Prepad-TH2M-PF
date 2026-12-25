# 含天然裂缝储层非等温 CO₂ 前置压裂两相流相场模拟及复杂缝网演化机理

> **英文参考标题**：Non-isothermal two-phase phase-field modeling of CO₂ pre-pad hydraulic fracturing in naturally fractured reservoirs: Natural fracture activation and sustained propagation mechanisms
> **数据与图件目录**：`CO2_TH2M_PF/paper2_NF_TH2M_PF/`（第 4.1–4.4 节全部采用全域 $8\text{ m}\times 4\text{ m}$ 中心对称平行 $45^\circ$ 天然裂缝模型 V3-Clean 实算生成，均通过离散极值原理温度约束与 CVFE 节点质量集中校验）

---

## 摘要

CO₂ 前置压裂（CO₂ pre-pad hydraulic fracturing）在致密及天然裂缝发育储层中展现出降低破裂压力、促进天然裂缝激活并兼顾主裂缝持续延伸的显著工程潜力。然而，传统单相流水力压裂模型无法刻画气–水两相竞争渗流与流体切换过程，而现有两相流相场模型不仅在弥散裂缝与基质间沿用空间统一可逆的毛管–相渗本构，而且对天然裂缝通常仅简化为低断裂韧性弱面，忽略了天然裂缝固有的切向高渗通道与低毛管入口压力特征。为此，本文在耦合真实 CO₂ 热物性、谱分解受压不退化本构、裂缝–基质双区毛管–相渗与 Land 驱替–吸吮滞后的非等温 TH²M 变分相场框架基础上，进一步构建了**多属性耦合倾角天然裂缝相场表征**（综合引入 Hansen–Dörr 相场宽度补偿有效断裂能 $G_{c,\mathrm{NF}}$、立方定律等效切向渗透率 $k_{\mathrm{NF}}$、Young–Laplace 三尺度毛管入口压力 $p_{b,m}/p_{b,\mathrm{NF}}/p_{b,f}$ 及 CVFE 节点质量集中两相稳健求解算法）。经 McWhorter 一维两相流与平面应变 KGD 解析解验证后，在全域 $8\text{ m}\times 4\text{ m}$ 中心对称含平行 $45^\circ$ 天然裂缝储层模型中，系统研究了压裂工艺对比、前置 CO₂ 注入温度、前置 CO₂ 注入排量及后续注水排量对裂缝起裂、天然裂缝沟通激活与主裂缝持续延伸的定量规律。主要结果表明：（1）**工艺对比揭示核心协同机理（全域平行 $45^\circ$ 天然裂缝、严格等注入量 $V_{\mathrm{tot}}=1.36\times 10^{-3}\text{ m}^2$ 与同温 $\Delta T=40\text{ K}$ 对比）**：纯水压裂前期注压与破裂压力最高（$p_{20}=25.89\text{ MPa}, p_{\mathrm{peak}}=28.08\text{ MPa}$），主裂缝以单一平直形态直接穿透双侧 $45^\circ$ 天然裂缝（$y_{\mathrm{NF}}=0.000\text{ m}$），未能有效沟通激活天然裂缝（$L_{40}=1.059\text{ m}, w_{40}=0.1123\text{ mm}, V_{f,40}=68.31\text{ mm}^2$）；纯超临界 CO₂ 凭借低黏高流动性在前期注入降压显著（$22.96\text{ MPa}$）、起裂破压最低（$27.34\text{ MPa}$）并在 $26\text{–}32\text{ s}$ 快速延伸，但在持续扩展阶段受高滤失与压缩性制约发生**压力维持崩溃**——$t=32\text{–}40\text{ s}$ 期间井底压力跌落至 $21.34\text{ MPa}$、裂缝完全止裂（$L_{\mathrm{tot}}=1.498\text{ m}$ 平台化）、终态井口缝宽塌陷至仅 $0.0196\text{ mm}$、有效张开体积萎缩至 $16.67\text{ mm}^2$；而 **CO₂ 前置 + 后续注水工艺**兼具两者优势——前置阶段低黏 CO₂ 充分渗入并弱化双侧 $45^\circ$ 天然裂缝（阶段一注压较纯水降 $2.91\text{ MPa}$、破压降至 $27.78\text{ MPa}$），阶段二切水后在已有孔压扰动与界面弱化基础上**对称激活双侧 $45^\circ$ 天然裂缝（$y_{\mathrm{NF}}=0.050\text{ m}$）并突破端头持续水平延伸**，终态维持全场最高净压力（$23.55\text{ MPa}$，高出纯 CO₂ $+2.21\text{ MPa}$）、最长有效扩展缝长（$1.095\text{ m}$，反超纯水且持续增长）、最宽缝口开度（$0.1139\text{ mm}$，为纯 CO₂ 的 **$5.81$ 倍**）与最大有效缝体积（$69.65\text{ mm}^2$，为纯 CO₂ 的 **$4.18$ 倍**）；（2）**低温前置显著双向增效并存在边际效益拐点**：固定阶段二注水温度 $313.15\text{ K}$，将前置 CO₂ 温差 $\Delta T_{\mathrm{CO}_2}$ 由 $0\text{ K}$ 增至 $60\text{ K}$，借助低温增密增黏使阶段一末预压单调抬升 $+2.93\text{ MPa}$（$20.71 \to 23.64\text{ MPa}$），叠加近井冷冲击拉应力使破裂压力由 $27.92\text{ MPa}$ 降至 $27.67\text{ MPa}$、双侧 $45^\circ$ 天然裂缝激活时刻由 $38\text{ s}$ 提前至 $36\text{ s}$，最终复杂缝网总缝长提升 $+61.3\%$（$0.679 \to 1.095\text{ m}$）、终态缝宽提升 $+28.5\%$（$0.0942 \to 0.1210\text{ mm}$）、有效张开体积倍增 $+109.4\%$（$34.89 \to 73.05\text{ mm}^2$），且在 $\Delta T_{\mathrm{CO}_2} \approx 40\text{ K}$ 附近呈现显著的边际效益拐点；（3）**前置 CO₂ 排量存在“近临界充分渗入天然裂缝而不提前失压”的黄金窗口**：系统对比 $Q_{\mathrm{CO}_2}=0.8, 1.8, 3.5, 5.0\times 10^{-5}\text{ m}^2/\text{s}$ 表明，过低排量（$0.8\times 10^{-5}$）增能弱、CO₂ 未充分渗入天然裂缝，终态仅 $L_{40}=0.553\text{ m}, V_f=25.15\text{ mm}^2$；提高至临界微起裂排量（$3.5\times 10^{-5}$）时，CO₂ 在阶段一充分饱和弱化双侧 $45^\circ$ 天然裂缝并将井底增能至 $27.00\text{ MPa}$ 且未提前失控扩展（$L_{20}=0.097\text{ m}$），使阶段二注水获得**全局最低破压（$27.09\text{ MPa}$）**、**最大注水段净增缝长（$\Delta L_{\mathrm{S2}}=+1.458\text{ m}$）**与提前 $8\text{ s}$ 激活天然裂缝（$L_{40}=1.556\text{ m}, V_f=83.35\text{ mm}^2$）；反之，过强前置（$5.0\times 10^{-5}$）虽在 $t=6\text{ s}$ 即提前破岩至 $1.501\text{ m}$，但触发 CO₂ 自身泄压（$22.18\text{–}22.80\text{ MPa}$），导致后续 $20\text{ s}$ 注水净增缝长暴跌至仅 $+0.072\text{ m}$（逾 $95\%$ 水力扩展效率丧失）、缝体积反由 $110.73$ 降至 $105.24\text{ mm}^2$ 且未能充分激活天然裂缝；（4）**后续注水排量存在“滤失起裂门槛 + 排量主导交互模态转变 + 非单调有效体积窗口”三重规律**：等阶段二注水总量（$V_w=1.00\times 10^{-3}\text{ m}^2$）下，过低排量（$2.5\times 10^{-5}\text{ m}^2/\text{s}$）因滤失主导无法破岩（最高压仅 $25.45\text{ MPa}, L_{\mathrm{end}}=0.093\text{ m}, V_f=0.55\text{ mm}^2$）；中等最优排量（$5.0\times 10^{-5}\text{ m}^2/\text{s}$）以最低破压（$27.78\text{ MPa}$）实现唯一充分对称激活双侧 $45^\circ$ 天然裂缝并保持最宽缝口（$0.1139\text{ mm}$）与最高稳压（$23.55\text{ MPa}, V_f=69.65\text{ mm}^2$）；中高排量（$7.5\times 10^{-5}\text{ m}^2/\text{s}$）转向动态穿越天然裂缝并获最大有效缝体积（$74.39\text{ mm}^2, L=1.219\text{ m}$）；而过高排量（$10.0\times 10^{-5}\text{ m}^2/\text{s}$）虽形成更长平直缝（$1.385\text{ m}$），却诱发末期剧烈失压（$21.75\text{ MPa}$）导致缝宽与有效缝体积塌陷至 $0.0111\text{ mm}$ 与 $12.25\text{ mm}^2$（回落 $83.5\%$）。

**关键词**：CO₂ 前置压裂；天然裂缝激活；复杂缝网；变分相场法；非等温两相流（TH²M）；压力维持机制

---

## 1. 引言

在非常规油气（页岩气、致密砂岩油气）及深层增强型地热系统（EGS）储层改造中，水力压裂是构建高导流渗流通道的核心增产技术（Adachi et al., 2007; Yew and Weng, 2014）。然而，常规水基压裂面临水资源消耗大、水敏储层伤害、地层破裂压力高及潜在诱发微震等突出挑战（Vengosh et al., 2014; Schultz et al., 2020）。超临界 CO₂（SC-CO₂，临界点 $T_c = 304.13\text{ K}, p_c = 7.38\text{ MPa}$）因其低黏度、高扩散性与近零界面张力特征，能够更易渗入微小孔喉、降低破裂压力并促进复杂裂缝形成（Ishida et al., 2016; Middleton et al., 2015; Song et al., 2019）。尽管如此，纯 SC-CO₂ 压裂受限于低黏度导致的高滤失、难憋压与弱携砂能力，往往难以形成足够的裂缝长度与缝宽以支撑长期高效开发（Liu et al., 2025; Gao et al., 2024）。为此，结合两者优势的 **“CO₂ 前置增能冷却 + 水基主压裂（CO₂ pre-pad fracturing）”** 工艺在近年来受到学术界与工程界的广泛关注：前置注入低温 CO₂ 实现近井增能、热收缩降有效应力与预弱化，随后切换高排量水基主压裂液高效推缝携砂，有望同步实现低破压与高造缝效率。

准确揭示 CO₂ 前置压裂中的裂缝起裂与扩展规律，依赖于能够同时刻画岩石变形断裂、流体多相运移与非等温传热的数值模型。近二十年来，基于 Griffith 断裂变分理论的**相场断裂法（Phase-Field Method, PFM）**因无需预设裂缝路径即可自然捕捉裂纹起裂、扩展、分叉与汇合，已发展成为水力压裂数值模拟的主流框架（Bourdin et al., 2000, 2008）。从早期弹性与多孔弹性水力压裂相场模型（Bourdin et al., 2012; Wheeler et al., 2014; Mikelić et al., 2015; Miehe and Mauthe, 2016），到考虑非等温热–流–固（THM）全耦合的相场模型（Noii and Wick, 2019; Suh and Sun, 2021; Wang et al., 2023; Liu et al., 2024），再到近期面向超临界 CO₂ 压裂的专门研究（Yan et al., 2019; Liu et al., 2020; Xu et al., 2022; Feng and Firoozabadi, 2023; Jiang et al., 2025），相场模拟取得了显著进展。

然而，审视现有面向 CO₂ 压裂的相场研究，在模拟 **CO₂ 前置压裂** 这一多流体交替注入工艺时，仍存在两个关键的理论空白：

1. **单相流假设的局限（Gap 1）**：绝大多数现有 CO₂ 压裂相场模型（如 Xu et al., 2022; Feng and Firoozabadi, 2023; Jiang et al., 2025）仍采用单相流体假设，忽略了 CO₂ 注入含水储层时必然发生的气–水两相竞争渗流、毛管压力门槛及相对渗透率演化，因而根本无法模拟“前置 CO₂ → 主压裂水”的流体切换过程及其诱发的近缝孔压与饱和度重构。
2. **现有两相相场模型“仅区分绝对渗透率、未区分裂缝–基质两相本构与路径滞后”的失真（Gap 2）**：近期已有学者将多相渗流引入相场断裂框架，例如非饱和干缩开裂（Cajuhi et al., 2018; Heider and Sun, 2020）、油–水两相水力压裂（Yi et al., 2024）以及最新的非等温 CO₂–水两相 TH²M 变分相场框架（Liu et al., 2025）。尽管这些模型通过立方定律区分了裂缝与基质的**绝对渗透率**（考虑了缝内高速导流），却在整个弥散裂缝连续体上沿用**空间统一、路径可逆**的基质 Brooks–Corey 毛管–相渗本构，只要当前含水饱和度相同，模型便给出完全相同的毛管压力与相对渗透率。这在 CO₂ 前置压裂（尤其是前置 CO₂ 诱发破岩扩展）工况下会带来双重物理失真：
   * **未能刻画岩石开裂后缝内由“微孔毛管主导渗流”向“宏观裂隙弱毛管自由两相流”的流态转变**：致密基质孔喉为纳米–微米级，毛管入口压力 $p_{b,m}$ 高达数百千帕且两相干扰强烈；而宏观张开裂缝开度达数十至数百微米，依据 Young–Laplace 方程其毛管入口压力 $p_{b,f} \ll p_{b,m}$，相间束缚极弱（近似线性 X-curve 相渗）。在张开裂缝内继续套用基质高毛管门槛，会错误导致纯 CO₂ 压开的裂缝内部仍虚假滞留大量孔隙水，并扭曲切水后的缝内推进与缝尖气垫演化。
   * **忽略了流体切换引发的“历史依赖毛管滞后与反转气阻效应”**：CO₂ 前置阶段为非润湿相驱替润湿相的**排驱过程（Drainage）**；切换水基主压裂后反转为润湿相反驱非润湿相的**吸入过程（Imbibition）**。在致密基质微孔中，水反驱 CO₂ 时的卡断（snap-off）与绕流效应会将部分前置 CO₂ 不可逆捕集在孔喉中形成残余气饱和度 $S_{C,t}$（Land, 1968）。该残余气在缝壁基质形成持久的“**气阻防滤失盾**”，显著降低水相相对渗透率、抑制主压裂水向近井基质的无效滤失并重塑缝内净压传递；同时，近期致密砂岩 CO₂ 前置压裂研究亦指出，后续注水能量不仅用于推缝扩展，还可能耗散于压缩与驱替前置 CO₂，导致不当的前置注入量/排量反而削弱最终缝长。这些路径依赖的非线性竞争机制均无法被可逆 BC 模型捕捉。

针对上述问题，本文在非等温 TH²M 变分相场框架基础上，建立了专门面向 CO₂ 前置压裂的改进两相流–固–热耦合相场断裂模型。主要工作包括：（1）引入变分一致的 Miehe 谱分解受压不退化本构与各向异性 Poiseuille 裂缝渗透率张量，消除地应力压缩下的裂面非物理穿透与法向过度滤失，并耦合 Peng–Robinson 变密度与 Fenghour–Wakeham–Vesovic 变黏度实时表征超临界 CO₂ 真实物性；（2）构建相场损伤依赖的裂缝–基质双区毛管–相渗模型及基于 Land 捕集的零漂移 $C^1$ 驱替–吸吮毛管滞后本构，严格保证全局质量守恒；（3）通过 McWhorter 一维两相流与 KGD 水力压裂解析解完成模型验证；（4）系统开展工艺对比、本构消融实验、前置参数敏感性分析及多场耦合机制定量解耦，阐明 CO₂ 前置压裂中“缝尖气垫–缝壁气阻–冷冲击”的协同演化机理与最优工艺窗口。

---

## 2. 理论与数值模型

### 2.1 CO₂ 前置压裂“排驱→吸入”两相物理机制概念模型

CO₂ 前置压裂包含两个物理方向截然相反的两相渗流阶段（对应论文机理示意图阶段一与阶段二）：

* **阶段一（CO₂ 前置注入——排驱过程，Drainage）**：低温高压超临界 CO₂（非润湿相 $C$）注入含水（润湿相 $L$）预制裂缝中。由于张开裂缝内毛管入口压力极低（$p_{b,f} \ll p_{b,m}$）且相间干扰弱，CO₂ 优先充满裂缝并迅速推进至缝尖，对近缝岩石实施冷冲击预冷却与亚起裂增压；当缝内毛管压力超过致密基质入口门槛 $p_{b,m}$ 时，CO₂ 浅层侵入缝壁基质孔隙，排驱出原生孔隙水，使近缝基质达到历史最大气饱和度 $S_{C,\max}$。
* **阶段二（水基主压裂切换——吸入过程，Imbibition）**：切换高排量冷水主压裂液后，水相进入裂缝并迅速降低毛管压力。在**宏观张开裂缝内**，弱毛管束缚使水相顺畅向前推动，将前置 CO₂ 集中推挤至扩展裂缝最前端形成低阻“**缝尖 CO₂ 气垫**”；而在**缝壁致密基质孔隙内**，吸吮反驱引发强烈的孔喉卡断与毛管滞后，将相当比例的前置 CO₂ 不可逆锁定为孤立残余气泡（残余饱和度 $S_{C,t}$），在裂缝两侧形成持久的“**缝壁气阻防滤失盾**”，抑制水相向近井基质的无效滤失并提升主压裂造缝效率。

### 2.2 非等温两相热–流–固耦合相场控制方程

考虑含内部裂纹集 $\Gamma$ 的可变形多孔介质域 $\Omega \subset \mathbb{R}^2$，由固相骨架（$S$）、润湿相水（$L$）和非润湿相 CO₂（$C$）三相组成。相体积分数满足 $\phi_L + \phi_C = \phi$，饱和度满足 $S_L + S_C = 1$，假定两相流体不混溶、无相变且满足局部热平衡（$T_S = T_L = T_C = T$）。

#### 2.2.1 变分相场与谱分解受压不退化力学平衡方程

引入标量相场损伤变量 $d \in [0, 1]$ 表征材料由完整（$d=0$）到完全断裂（$d=1$）的连续过渡（注：与 Liu et al., 2025 的 $\upsilon = 1 - d$ 数学等价）。热–多孔弹性体系的总正则化势能泛函写为（Bourdin et al., 2008; Liu et al., 2025）：

$$\mathcal{E}(\mathbf{u}, \zeta, T, d) = \int_\Omega \psi_e(\boldsymbol{\varepsilon}(\mathbf{u}), T, d)\,\mathrm{d}V + \int_\Omega \psi_f(\boldsymbol{\varepsilon}(\mathbf{u}), \zeta, d)\,\mathrm{d}V + \int_\Omega \psi_T(T)\,\mathrm{d}V + \int_\Omega \frac{G_c}{2}\left(\frac{d^2}{\ell} + \ell |\nabla d|^2\right)\mathrm{d}V \tag{1}$$

其中，$G_c$ 为临界能量释放率，$\ell$ 为相场特征长度尺度，此处采用 AT2 泛函（$n=2, c_n=1/2$）。为修正有限元网格离散导致的有效断裂韧性数值放大效应，采用 Bourdin 离散修正 $G_c^{\mathrm{num}} = G_c / (1 + h_{\min}/(2\ell))$。

小变形假设下，弹性应变张量为 $\boldsymbol{\varepsilon}_e = \boldsymbol{\varepsilon}(\mathbf{u}) - \beta_s \Delta T \mathbf{I}$，其中 $\beta_s$ 为固相线热膨胀系数，$\Delta T = T - T_r$ 为相对初始储层温度 $T_r$ 的温变。为避免传统 Hybrid 各向同性刚度退化在高地应力压裂中引发的裂面受压穿透（负缝宽）失真，本文采用**变分一致的 Miehe 谱分解（Spectral Decomposition）**将弹性应变能分解为受拉退化部分与受压不退化部分（Miehe et al., 2010）：

$$\psi_e(\boldsymbol{\varepsilon}_e, d) = g(d)\psi_+(\boldsymbol{\varepsilon}_e) + \psi_-(\boldsymbol{\varepsilon}_e) \tag{2}$$

$$\psi_\pm(\boldsymbol{\varepsilon}_e) = \frac{1}{2}\lambda \langle \mathrm{tr}(\boldsymbol{\varepsilon}_e) \rangle_\pm^2 + \mu \sum_{i=1}^{3} \langle \varepsilon_{e,i} \rangle_\pm^2 \tag{3}$$

其中，退化函数 $g(d) = (1 - k_{\mathrm{res}})(1 - d)^2 + k_{\mathrm{res}}$（残余刚度 $k_{\mathrm{res}} = 10^{-6}$），$\lambda, \mu$ 为 Lamé 常数，$\varepsilon_{e,i}$ 为弹性主应变（平面应变下 $\varepsilon_{e,3} = -\beta_s \Delta T$），$\langle x \rangle_\pm = (x \pm |x|)/2$。由此导出的有效弹性应力与总应力平衡方程为：

$$\boldsymbol{\sigma}_e = \frac{\partial \psi_e}{\partial \boldsymbol{\varepsilon}_e} = \lambda\left[g(d)\langle\mathrm{tr}\boldsymbol{\varepsilon}_e\rangle_+ + \langle\mathrm{tr}\boldsymbol{\varepsilon}_e\rangle_-\right]\mathbf{I} + 2\mu \sum_{i=1}^{2}\left[g(d)\langle\varepsilon_{e,i}\rangle_+ + \langle\varepsilon_{e,i}\rangle_-\right]\mathbf{n}_i \otimes \mathbf{n}_i \tag{4}$$

$$\nabla \cdot \boldsymbol{\sigma} = \nabla \cdot \left(\boldsymbol{\sigma}_e - \alpha(d)\, p_{FR}\,\mathbf{I}\right) = \mathbf{0} \tag{5}$$

式中，有效 Biot 系数随相场损伤演化为 $\alpha(d) = 1 - g(d)(1 - \alpha_m)$（$\alpha_m$ 为完整岩石初始 Biot 系数，裂缝内 $d\to 1$ 时 $\alpha\to 1$）；$p_{FR}$ 为两相孔隙流体的等效孔隙压力（Liu et al., 2025）：

$$p_{FR} = S_C p_{CR} + S_L p_{LR} = p_{CR} - S_L p_c \tag{6}$$

其中 $p_{CR}$ 为非润湿相（CO₂）压力，$p_{LR}$ 为润湿相（水）压力，$p_c = p_{CR} - p_{LR}$ 为毛管压力。

为保证裂缝不可逆扩展，引入包含弹性能与流体压裂驱动功的历史状态变量场 $\mathcal{H}$（Miehe and Mauthe, 2016; Liu et al., 2025）：

$$\mathcal{H}(\mathbf{x}, t) = \max_{\tau \in [0, t]} \left[ \psi_+(\boldsymbol{\varepsilon}_e) + (1 - \alpha_m)\, p_{FR}\, \langle \mathrm{tr}(\boldsymbol{\varepsilon}_e) \rangle_+ \right] \tag{7}$$

相场演化控制方程为：

$$\left(\frac{G_c^{\mathrm{num}}}{\ell} + 2\mathcal{H}\right) d - G_c^{\mathrm{num}} \ell \nabla^2 d = 2\mathcal{H}, \qquad d \ge d^{n-1} \tag{8}$$

#### 2.2.2 两相质量守恒、各向异性渗透率与真实 CO₂ 物性

以非润湿相压力 $p_{CR}$ 和毛管压力 $p_c$ 为基本压力主变量，考虑骨架变形、热膨胀、固相颗粒压缩性与流体压缩性，水相（$L$）与 CO₂ 相（$C$）的完整质量守恒方程为（Liu et al., 2025）：

$$\phi \frac{\partial (S_L \rho_{LR})}{\partial t} + S_L \rho_{LR}\left[\alpha(d)\nabla\cdot\dot{\mathbf{u}} - 3\beta_s(\alpha(d)-\phi)\dot{T} + \frac{\alpha(d)-\phi}{K_s}\dot{p}_{FR}\right] + \nabla\cdot(\rho_{LR}\mathbf{q}_L) = Q_L \tag{9}$$

$$\phi \frac{\partial (S_C \rho_{CR})}{\partial t} + S_C \rho_{CR}\left[\alpha(d)\nabla\cdot\dot{\mathbf{u}} - 3\beta_s(\alpha(d)-\phi)\dot{T} + \frac{\alpha(d)-\phi}{K_s}\dot{p}_{FR}\right] + \nabla\cdot(\rho_{CR}\mathbf{q}_C) = Q_C \tag{10}$$

其中，$K_s = K_{\mathrm{dr}}/(1 - \alpha_m)$ 为固相基质颗粒体积模量，孔隙度随最大主应变演化为 $\phi = \phi_m + \varepsilon_1$，水相密度按弱可压缩状态方程 $\rho_{LR} = \rho_{L0}[1 + c_L(p_{LR} - p_0)]$ 计算。忽略重力项后，两相达西渗流速度为：

$$\mathbf{q}_L = -\frac{k_{rL}}{\mu_L}\mathbf{K}(\nabla p_{CR} - \nabla p_c), \qquad \mathbf{q}_C = -\frac{k_{rC}}{\mu_C(p_{CR}, T)}\mathbf{K}\nabla p_{CR} \tag{11}$$

为准确刻画裂缝内 Poiseuille 切向高速渗流而不人为放大垂直裂缝壁面的法向滤失，采用**各向异性裂缝渗透率张量**（Miehe and Mauthe, 2016; Liu et al., 2025）：

$$\mathbf{K} = k_m \mathbf{I} + d^\xi \frac{\omega^2}{12}\left(\mathbf{I} - \mathbf{n}_\Gamma \otimes \mathbf{n}_\Gamma\right), \qquad \omega = h_e \langle \varepsilon_1 \rangle_+ \tag{12}$$

式中，$k_m$ 为基质固有渗透率，$\xi = 2$ 为相场权重指数，$h_e$ 为单元特征尺寸，$\mathbf{n}_\Gamma = \nabla d / |\nabla d|$ 为裂缝局部单位法向量（在 $|\nabla d|\to 0$ 的裂纹核心处平滑切换为最大主应变特征方向）。

针对超临界 CO₂ 在宽温压跨度下的强物性变化（相较 Liu et al., 2025 仅考虑变密度而取常黏度），本文同时耦合了：
1. **Peng–Robinson 立方状态方程（PR-EOS）**（Peng and Robinson, 1976）计算真实密度 $\rho_{CR}(p_{CR}, T)$ 及压缩性导数 $\partial \rho_{CR}/\partial p_{CR}$，多实根区依据逸度系数最小（Gibbs 自由能最小）原则判别相态；
2. **Fenghour–Wakeham–Vesovic（1998）黏度关联式**计算动态黏度 $\mu_C(p_{CR}, T) = \eta_0(T) + \Delta\eta(\rho_{CR}, T)$。经校验，在初始储层条件（$15\text{ MPa}, 353.15\text{ K}$）下 $\rho_C = 410.6\text{ kg/m}^3, \mu_C = 3.14\times 10^{-5}\text{ Pa}\cdot\text{s}$；在低温高压前置条件（$25\text{ MPa}, 313.15\text{ K}$）下 $\rho_C = 885.3\text{ kg/m}^3, \mu_C = 8.80\times 10^{-5}\text{ Pa}\cdot\text{s}$，黏度跨度达 **2.8 倍**，与 NIST 标准数据高度吻合。

#### 2.2.3 非等温能量守恒方程

忽略变形热功项后，多孔介质中的热传导与两相流体对流传热控制方程为：

$$(\rho c)_m \frac{\partial T}{\partial t} + \left(\rho_{LR} c_{p,L}\mathbf{q}_L + \rho_{CR} c_{p,C}\mathbf{q}_C\right)\cdot\nabla T - \nabla\cdot(\lambda_{\mathrm{eff}}\nabla T) = Q_T \tag{13}$$

其中，等效体积热容与等效导热系数按体积加权给出：

$$(\rho c)_m = (1-\phi)\rho_s c_{p,s} + \phi(S_L\rho_{LR} c_{p,L} + S_C\rho_{CR} c_{p,C}), \qquad \lambda_{\mathrm{eff}} = (1-\phi)\lambda_s + \phi(S_L\lambda_L + S_C\lambda_C) \tag{14}$$

为克服裂缝内高 Péclet 数对流传热引发的数值振荡，在有限元离散中采用流线迎风 Petrov–Galerkin（SUPG）稳定化格式。

---

### 2.3 裂缝–基质空间毛管分异与驱替–吸吮毛管滞后本构

本节构建本文的核心两相流动本构，将单一可逆 Brooks–Corey 模型拓展为**空间损伤依赖**且**路径历史依赖**的双区滞后本构。

#### 2.3.1 裂缝–基质空间毛管分异

定义相场裂缝指示权重 $w_F = d^2 \in [0, 1]$，使毛管入口压力 $p_b(d)$ 随裂缝开裂损伤由致密基质高门槛 $p_{b,m}$ 平滑衰减至张开裂缝低门槛 $p_{b,f}$（体现 Young–Laplace 尺度效应）：

$$p_b(d) = (1 - w_F)\, p_{b,m} + w_F\, p_{b,f} \tag{15}$$

主排驱（Primary Drainage）饱和度曲线采用在 $p_c \le p_b$ 处 $C^\infty$ 光滑正则化的 Brooks–Corey 关系：

$$p_{c,\mathrm{eff}} = p_b + \frac{1}{2}\left[(p_c - p_b) + \sqrt{(p_c - p_b)^2 + (0.03 p_b)^2}\right], \qquad S_e^{\mathrm{dr}} = \left(\frac{p_b}{p_{c,\mathrm{eff}}}\right)^\lambda \tag{16}$$

$$S_L^{\mathrm{dr}}(p_c, d) = S_L^r + (S_L^{\max} - S_L^r)\, S_e^{\mathrm{dr}} \tag{17}$$

在以 $(p_{CR}, p_c)$ 为连续节点变量的有限元体系中，式 (15)–(17) 天然满足跨缝壁毛管压力连续平衡，同时自动呈现出“缝内高 $S_C$ 畅流、基质壁面高毛管门槛阻隔”的物理饱和度分异。

#### 2.3.2 驱替–吸吮历史依赖毛管滞后与 Land 残余气捕集

为刻画前置排驱向主压裂吸入反转时的不可逆锁气效应，在每个高斯积分点追踪历史最大 CO₂ 饱和度场 $S_{C,\max}(\mathbf{x}, t) = \max_{\tau \le t} S_C(\mathbf{x}, \tau)$。基于经典 **Land (1968) 捕集模型**，仅在多孔基质中产生毛管捕集（张开裂缝 $w_F \to 1$ 处无永久残余气锁定）：

$$S_{C,t} = (1 - w_F)\frac{S_{C,\max}^*}{1 + C_L S_{C,\max}^*}, \qquad S_{C,\max}^* = \max\left(S_{C,\max} - S_{C,0}^{\mathrm{thr}},\, 0\right) \tag{18}$$

式中，$C_L$ 为 Land 捕集常数（$C_L$ 越小捕集能力越强，对应最大残余气饱和度 $S_{C,t}^{\max} = 1/(1+C_L)$），$S_{C,0}^{\mathrm{thr}} = 1 - S_L^{\max} + 2\times 10^{-3}$ 为未侵入远场阈值。

记转折点含水饱和度为 $S_L^{\mathrm{turn}} = 1 - S_{C,\max}$，吸吮回退损失因子为 $\alpha_t = \min\left(\frac{S_{C,t}}{S_L^{\max} - S_L^{\mathrm{turn}}}, 0.92\right)$。为严格保证远场与排驱阶段零数值质量漂移，采用**严格零偏移 $C^1$ 分段铰链函数** $h_{\epsilon}(x)$（当 $x \le 0$ 时恒为 $0$；当 $0 < x < \epsilon_s$ 时为 $x^2/(2\epsilon_s)$；当 $x \ge \epsilon_s$ 时为 $x - \epsilon_s/2$，$\epsilon_s = 2\times 10^{-3}$）构造光滑扫描曲线：

$$S_L(p_c, d, S_{C,\max}) = S_L^{\mathrm{dr}}(p_c, d) - \alpha_t\, h_{\epsilon_s}\!\left(S_L^{\mathrm{dr}}(p_c, d) - S_L^{\mathrm{turn}}\right) \tag{19}$$

可以严格验证：在排驱阶段（$S_L^{\mathrm{dr}} \le S_L^{\mathrm{turn}}$），$S_L \equiv S_L^{\mathrm{dr}}$；在吸入终点（$p_c \to p_b, S_L^{\mathrm{dr}} \to S_L^{\max}$），含水饱和度受限于 $S_L \to S_L^{\max} - S_{C,t}$，即残余 CO₂ 饱和度精准锁定在 $S_{C,t}$。

#### 2.3.3 双区与气阻修正相对渗透率

在致密基质内，残余 CO₂ 占据大孔喉使有效含水饱和度 $S_e = (S_L - S_L^r)/(S_L^{\max} - S_L^r)$ 存在上界，水相相对渗透率 $k_{rL}^{\mathrm{mat}} = \max(S_e^{(2+3\lambda)/\lambda}, k_{r,\min})$ 因而产生显著的**气阻折减（贾敏效应）**；同时仅可动自由气 $S_{C,f} = h_{\epsilon_f}(S_C - S_{C,t})$ 参与气相渗流，定义等效气相饱和度 $S_{e,\mathrm{gas}} = 1 - S_{C,f}/(S_L^{\max}-S_L^r)$，则 $k_{rC}^{\mathrm{mat}} = \max((1-S_{e,\mathrm{gas}})^2(1-S_{e,\mathrm{gas}}^{(2+\lambda)/\lambda}), k_{r,\min})$。在裂缝与基质之间通过相场权重平滑过渡至裂缝线性（X-curve）相渗：

$$k_{rL} = (1 - w_F) k_{rL}^{\mathrm{mat}} + w_F \max(S_L, k_{r,\min}), \qquad k_{rC} = (1 - w_F) k_{rC}^{\mathrm{mat}} + w_F \max(S_C, k_{r,\min}) \tag{20}$$

当取 $w_F \equiv 0$ 且 $S_{C,t} \equiv 0$ 时，式 (15)–(20) 精确退化为 Liu et al. (2025) 所采用的**空间统一可逆 Brooks–Corey 模型**；当仅取 $S_{C,t} \equiv 0$ 时，退化为**仅双区可逆模型**，便于开展严格的消融对比。

---

### 2.4 有限元离散与嵌套固定应力分裂求解算法

所有 5 个主变量 $(\mathbf{u}, d, T, p_{CR}, p_c)$ 均采用等阶双线性 Q4 四边形单元离散。时间推进采用隐式向后欧拉格式，每时间步采用**外层相场交替最小化（AM）+ 内层热–流–固嵌套固定应力分裂**策略：
1. **外层循环**：冻结相场 $d$，更新退化函数 $g(d)$、有效 Biot 系数 $\alpha(d)$ 与裂缝单位法向 $\mathbf{n}_\Gamma$；
2. **内层 TH²M 循环**：
   * **温度步（Step $T$）**：求解含两相 Darcy 对流与 SUPG 稳定的线性热方程更新 $T$；
   * **两相渗流步（Step $[p_{CR}, p_c]$）**：在单步内整体（Monolithic）耦合求解水与 CO₂ 质量守恒残差；为保证高对流比与流体切换瞬间的离散极值原理（DMP），储量项采用集中质量阵并附加微弱守恒型人工饱和度扩散（`artDiff = 0.5`，第 3.1 节已证实对饱和度前沿精度影响小于 $0.0004$）；同时引入**热–压双固定应力稳定项**（$\frac{\alpha^2}{K_{\mathrm{dr}}}\frac{\Delta p_{FR}}{\Delta t}$ 与 $3\alpha\beta_s\frac{\Delta T}{\Delta t}$）加速流固收敛；时间步内冻结 $S_{C,\max}^{n-1}$，确保 Newton 雅可比单值光滑；
   * **力学步（Step $\mathbf{u}$）**：采用精确一致切线刚度矩阵 $\mathbb{C}_{\mathrm{eff}} = \partial\boldsymbol{\sigma}_e/\partial\boldsymbol{\varepsilon}_e$ 执行局部 Newton 迭代求解谱分解非线性力学平衡；
3. **相场步（Step $d$）**：更新历史场 $\mathcal{H}$ 并求解式 (8) 更新 $d$；外层收敛后提交该步收敛状态，并同步更新不可逆历史场 $S_{C,\max}^n = \max(S_{C,\max}^{n-1}, S_C^n)$。

基准模型几何沿用 Liu et al. (2025) Sec. 5.1 设定：全域 $[0, 8\text{ m}] \times [-2\text{ m}, 2\text{ m}]$，中心预制裂缝 $[3.98, 4.02\text{ m}] \times \{0\}$（初始全长 $2a_0 = 0.04\text{ m}$），利用双对称性取 $1/4$ 计算域 $[4, 8\text{ m}] \times [0, 2\text{ m}]$，裂缝扩展加密区 $[4, 4.40\text{ m}]\times[0, 0.05\text{ m}]$ 网格尺寸 $h = 5\text{ mm}$（$\ell/h = 2$，共 $107\times 33$ 单元、$3672$ 节点）。基准物性与工艺参数见表 1。

**表 1 基准算例岩石、流体与工艺模拟参数**

| 参数类别 | 参数名称 | 符号 | 取值 | 单位 |
| :--- | :--- | :---: | :---: | :---: |
| **岩石力学** | 杨氏模量 / 泊松比 | $E, \nu$ | $25, \; 0.2$ | $\text{GPa}, -$ |
| | 初始 Biot 系数 / 临界能量释放率 | $\alpha_m, G_c$ | $0.6, \; 50$ | $-, \text{N/m}$ |
| | 水平最大 / 最小主应力 | $\sigma_{xx}, \sigma_{yy}$ | $-22, \; -20$ | $\text{MPa}$ |
| **渗流与两相** | 初始孔隙度 / 基质渗透率 | $\phi_m, k_m$ | $0.10, \; 4\times 10^{-16}$ | $-, \text{m}^2$ |
| | 初始孔压 / 边界恒压 | $p_0, p_{\mathrm{BC}}$ | $15, \; 15$ | $\text{MPa}$ |
| | 水黏度 / 压缩系数 / 参考密度 | $\mu_L, c_L, \rho_{L0}$ | $5\times 10^{-4}, \; 4.5\times 10^{-10}, \; 1000$ | $\text{Pa}\cdot\text{s}, \text{Pa}^{-1}, \text{kg/m}^3$ |
| | CO₂ 密度与黏度 | $\rho_{CR}, \mu_C$ | PR-EOS / Fenghour–Vesovic 实时查表 | $\text{kg/m}^3, \text{Pa}\cdot\text{s}$ |
| | 基质 / 裂缝毛管入口压力 | $p_{b,m}, p_{b,f}$ | $10, \; 1$ | $\text{kPa}$ |
| | 孔径分布指数 / 饱和度限值 | $\lambda, S_L^{\max}, S_L^r$ | $1.8, \; 0.999, \; 0.02$ | $-$ |
| | Land 捕集系数（基准） | $C_L$ | $1.5$（扫参范围 $0.8\text{–}3.5$） | $-$ |
| **传热与工艺** | 储层初始温度 / 基准注入温差 | $T_r, \Delta T$ | $353.15, \; 40$（扫参 $0\text{–}60$） | $\text{K}$ |
| | 固相线热膨胀系数 | $\beta_s$ | $8\times 10^{-6}$ | $\text{K}^{-1}$ |
| | 固 / 水 / CO₂ 导热系数 | $\lambda_s, \lambda_L, \lambda_C$ | $3.0, \; 0.5, \; 0.03$ | $\text{W/(m}\cdot\text{K)}$ |
| | 固 / 水 / CO₂ 比热容 | $c_{p,s}, c_{p,L}, c_{p,C}$ | $900, \; 4200, \; 2200$ | $\text{J/(kg}\cdot\text{K)}$ |
| | 前置 CO₂ 排量 / 主压裂水排量 | $Q_{\mathrm{CO}_2}, Q_w$ | $1.0\times 10^{-5}, \; 3.0\times 10^{-5}$ | $\text{m}^2/\text{s}$ |
| | 基准前置切换时间 / 水主压裂时长 | $t_{\mathrm{sw}}, \Delta t_w$ | $20, \; 20$ | $\text{s}$ |

---

## 3. 模型验证

### 3.1 一维两相流 McWhorter 解析解验证

首先采用经典一维不可压缩不混溶逆向渗吸问题（McWhorter and Sunada, 1990）验证本文整体 $[p_{CR}, p_c]$ 两相渗流离散格式。物性参数与 Liu et al. (2025) Table 1 完全一致：$\phi_m = 0.15, k_s = 10^{-10}\text{ m}^2, S_L^r = 0.02, S_L^{\max} = 0.999, \mu_L = 10^{-3}\text{ Pa}\cdot\text{s}, \mu_C = 5\times 10^{-3}\text{ Pa}\cdot\text{s}, p_b = 5000\text{ Pa}, \lambda = 3$。初始全场 $S_L = 0.05, p_{CR} = 0.1\text{ MPa}$，左端恒定 $S_L = 0.80, p_{CR} = 0.1\text{ MPa}$，右端无通量封闭。

如图 1（[fig_V1_McWhorter.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_V1_McWhorter.png)）所示，$t = 1000\text{ s}$ 时解析锋面推进至 $x_{\max} = 0.4810\text{ m}$。本文有限元数值解在无人工扩散（`artDiff = 0`）下与解析解的 $L_2$ 误差仅为 **$0.0018$**；在开启本文后续二维压裂所使用的保守迎风稳定（`artDiff = 0.5`）后，$L_2$ 误差仅为 **$0.0022$**，锋面位置与梯度形态与解析解几乎完全重合，证明该两相离散与稳定格式既稳健又不引入显著数值耗散。

![图 1 McWhorter 一维两相流数值解与解析解对比（t = 1000 s）](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_V1_McWhorter.png)

### 3.2 平面应变 KGD 韧性主导水力压裂解析解验证

进一步将本文最终版求解器 `TH2M_solver_v2` 退化为单相不透水模式（$\alpha_m = 0, \phi_m = 0, c_L = 0$），在 $[0, 45\text{ m}]\times[0, 60\text{ m}]$ 对称域内验证平面应变 KGD 水力压裂扩展（初始半长 $a_0 = 2\text{ m}$，$E = 17\text{ GPa}, \nu = 0.2, k_m = 10^{-18}\text{ m}^2, \mu = 10^{-8}\text{ Pa}\cdot\text{s}, Q = 2\times 10^{-3}\text{ m}^2/\text{s}, G_c = 300\text{ N/m}$，无量纲黏度 $\mathcal{M} = 3.8\times 10^{-7} \ll \mathcal{M}_c$，属典型韧性主导区）。

如图 2（[fig_V2_KGD.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_V2_KGD.png)）所示，数值模拟准确捕捉了起裂时刻（$t \approx 0.7\text{ s}$）、峰值压力及后续扩展期的压力衰减、缝长增长与缝口张开演化。在 $t = 4.0\text{ s}$ 时，数值预测缝口净开度为 $0.799\text{ mm}$（解析解 $0.760\text{ mm}$，偏差 $5.1\%$），全缝长为 $12.20\text{ m}$（解析解 $13.40\text{ m}$），整体吻合精度与 Liu et al. (2025) Fig. 5 相当，验证了本文谱分解受压不退化本构、各向异性裂缝渗透率张量与 AT2 相场耦合求解的可靠性。

![图 2 KGD 韧性主导水力压裂数值解与 Garagash (2006) 解析解对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_V2_KGD.png)

---

## 4. 含天然裂缝储层数值结果与机理分析

为真实揭示 CO₂ 前置压裂在天然裂缝发育储层中“**兼顾天然裂缝激活与主裂缝持续延伸**”的复合增效机理，本章在独立求解器 `TH2M_solver_NF.m` 中参照 Liu et al. (2025) Fig. 14 构建了**全域 $8\text{ m}\times 4\text{ m}$ 中心对称含平行 $45^\circ$ 多属性天然裂缝计算模型**（$x \in [0, 8]\text{ m}, y \in [-2, +2]\text{ m}$；底边界施加法向滚支约束 $u_y=0$ 及中点 $(4,-2)$ 单点水平约束 $u_x=0$，顶边界施加 $\sigma_{yy}=-20\text{ MPa}$，左右边界施加 $\sigma_{xx}=-23\text{ MPa}$，水平应力差 $\Delta\sigma=3\text{ MPa}$）。中心初始预制水平裂缝位于 $y=0, x\in[3.97, 4.03]\text{ m}$（全长 $2a_0=0.06\text{ m}$），左右两侧呈 $180^\circ$ 中心对称布置两条平行 $45^\circ$ 天然裂缝：右翼 $(4.04,-0.05)\to(4.18,+0.09)\text{ m}$、左翼 $(3.96,+0.05)\to(3.82,-0.09)\text{ m}$（每条长 $0.198\text{ m}$，与 $y=0$ 轴线交于 $x=4.09\text{ m}$ 与 $3.91\text{ m}$），使左右两翼在激活天然裂缝后分别向上、向下呈中心对称 Z/S 型延伸，彻底避免传统 1/4 对称滚支锁死效应。核心加密区 $x\in[3.25, 4.75]\text{ m}, y\in[-0.14, +0.14]\text{ m}$ 采用各向同性正方形单元 $h=10\text{ mm}$（相场特征长度 $\ell=2h=20\text{ mm}$，全网格 $178\times 52=9487$ 节点），确保所有工况裂缝尖端均严格处于均匀细网格内部。数值算法层面引入 **CVFE 节点质量集中（Mass Lumping）**、保守人工饱和度扩散（$\mathrm{artDiff}=1.0$）及能量方程 **SUPG 离散极值原理温度边界约束**（杜绝高对流速率下的非物理温度下冲），确保两相饱和度场与温度场全程严格光滑单调。

天然裂缝采用物理自洽的多属性光滑指示场 $\phi_{\mathrm{NF}}(\mathbf{x})\in[0,1]$ 表征（表 2）：（1）**力学弱面与 CO₂ 界面物理化学弱化耦合**：依据 Hansen-Dörr et al. (2019) 对 AT2 相场弥散支撑域的平顶宽度补偿（平顶半宽 $1.1\ell$、过渡至 $1.6\ell$），赋予未侵入矿脉胶结天然裂缝初始名义断裂能 $G_{c,\mathrm{NF}}^0=20\text{ N/m}$；结合致密岩/碳酸盐胶结缝 SCB 实验揭示的超临界 CO₂ 界面弱化效应（Zhang et al., 2017; Lyu et al., 2018; Zhou et al., 2019），引入与历史最大 CO₂ 饱和度 $S_{\mathrm{CO}_2}^{\max}$ 耦合的不可逆界面韧性弱化规律 $G_{c,\mathrm{NF}}(\mathbf{x}, t) = G_{c,\mathrm{NF}}^0\,[1 - \eta_{\mathrm{NF}}\,\phi_{\mathrm{NF}}(\mathbf{x})\,S_{\mathrm{CO}_2}^{\max}(\mathbf{x}, t)]$（$\eta_{\mathrm{NF}}=0.55$，致密基质 $G_c=50\text{ N/m}$ 保持不变 $\eta_m=0$），即仅当 CO₂ 实际渗入天然裂缝时将其有效断裂能弱化至约 $9\text{–}10\text{ N/m}$；（2）**立方定律切向高渗通道**：致密砂岩基质 $k_m=1.4\times 10^{-15}\text{ m}^2$（$1.4\text{ mD}$），天然微裂缝等效切向渗透率增量 $k_{\mathrm{NF}}=100\,k_m$，按各向异性张量 $\mathbf{K}_0=k_m\mathbf{I}+\phi_{\mathrm{NF}}k_{\mathrm{NF}}(\mathbf{I}-\mathbf{n}_{\mathrm{NF}}\otimes\mathbf{n}_{\mathrm{NF}})$ 耦合；（3）**Young–Laplace 三尺度毛管入口压力**：$p_{b,m}:p_{b,\mathrm{NF}}:p_{b,f}=10:2:1\text{ kPa}$；（4）**严格等注入量与同温注入基准**：水相黏度 $\mu_w=1.0\text{ mPa}\cdot\text{s}$，初始储层温度 $T_r=353.15\text{ K}$、初始孔压 $p_0=15\text{ MPa}$；基准两阶段统一注入制度为阶段一（$0\text{–}20\text{ s}$）$Q_1=1.8\times 10^{-5}\text{ m}^2/\text{s}$ $\to$ 阶段二（$20\text{–}40\text{ s}$）$Q_2=5.0\times 10^{-5}\text{ m}^2/\text{s}$（总注入量 $V_{\mathrm{tot}}=1.36\times 10^{-3}\text{ m}^2$），且水与 CO₂ 基准注入温度严格一致（$T_{\mathrm{water}}=T_{\mathrm{CO}_2}=313.15\text{ K}, \Delta T=40\text{ K}$）。全章复杂缝网总缝长均采用精确变分表面能积分 $L_{\mathrm{tot}}=\int_\Omega \frac{1}{2\ell}(d^2+\ell^2|\nabla d|^2)\,\mathrm{d}\Omega$，有效张开缝体积采用 $V_f=\int_\Omega d^2\langle\varepsilon_1\rangle_+\,\mathrm{d}\Omega$ 统一度量。

**表 2 全域含平行 $45^\circ$ 多属性天然裂缝储层基准计算参数汇总**

| 参数类别 | 参数符号与名称 | 取值 | 物理与文献依据 |
| :--- | :--- | :---: | :--- |
| 计算域与地应力 | 全域尺寸 / 加密区 / $h, \ell$ / $\Delta\sigma$ | $8\times 4\text{ m}$ / $[3.25,4.75]\times[-0.14,0.14]\text{ m}$ / $10, 20\text{ mm}$ / $3\text{ MPa}$ | Liu et al. (2025) Fig. 14 全域中心对称边界 |
| 平行 $45^\circ$ 天然裂缝 | 右翼与左翼线段坐标（倾角 $45^\circ$） | $(4.04,-0.05)\to(4.18,0.09)$；$(3.96,0.05)\to(3.82,-0.09)\text{ m}$ | 对称平行 $45^\circ$ 布局，允许上下对称偏转 |
| 弱面韧性与弱化 | $G_{c,m}$ / $G_{c,\mathrm{NF}}^0$ / $\eta_{\mathrm{NF}}$（$\eta_m=0$） | $50\text{ N/m}$ / $20\text{ N/m}$ / $0.55$（CO₂ 侵入后 $\sim 9\text{–}10\text{ N/m}$） | Hansen-Dörr 宽度补偿 + CO₂ 界面弱化（SCB 实验） |
| 渗流与三尺度毛管 | $k_m$ / $k_{\mathrm{NF}}$ / $\mu_w$ / $p_{b,m}:p_{b,\mathrm{NF}}:p_{b,f}$ | $1.4\times 10^{-15}\text{ m}^2$ / $100\,k_m$ / $1.0\text{ mPa}\cdot\text{s}$ / $10:2:1\text{ kPa}$ | 致密砂岩导流涂抹与 Young–Laplace 尺度律 |
| 统一等量同温制度 | $0\text{–}20\text{ s}$ @ $Q_1 \to 20\text{–}40\text{ s}$ @ $Q_2$；$\Delta T$ | $1.8\times 10^{-5}\to 5.0\times 10^{-5}\text{ m}^2/\text{s}$（$V_{\mathrm{tot}}=1.36\times 10^{-3}\text{ m}^2$）；$40\text{ K}$ | 三工艺注入排量曲线、总量与注入温度完全一致 |

---

### 4.1 CO₂ 前置注入对水力裂缝起裂与扩展的影响

为在**完全公平的等注入量、等排量曲线、等注入温度（$\Delta T=40\text{ K}$）**前提下严格检验 CO₂ 前置压裂相对于传统纯水压裂和纯超临界 CO₂ 压裂的物理优势，本节三组工艺均执行完全一致的 $0\text{–}40\text{ s}$ 两阶段注入制度（$0\text{–}20\text{ s}$ @ $1.8\times 10^{-5}\text{ m}^2/\text{s}$ $\to$ $20\text{–}40\text{ s}$ @ $5.0\times 10^{-5}\text{ m}^2/\text{s}$，总注入量严格相等 $V_{\mathrm{tot}}=1.36\times 10^{-3}\text{ m}^2$，且水与 CO₂ 注入温度均为 $313.15\text{ K}$）：（1）**纯水压裂**（`Pure Water`，全过程注水）；（2）**纯超临界 CO₂ 压裂**（`Pure SC-CO₂`，全过程注 CO₂）；（3）**CO₂ 前置 + 后续注水压裂**（`CO₂ Pre-Pad + Water`，$0\text{–}20\text{ s}$ 注 CO₂，$20\text{–}40\text{ s}$ 切换注水）。定量对比汇总见表 3，全过程演化曲线见图 3（[fig_full41_v3clean_curves.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full41_v3clean_curves.png)），四阶段相场损伤演化云图（$t=20, 28, 34, 40\text{ s}$）见图 4（[fig_full41_v3clean_stages_d.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full41_v3clean_stages_d.png)），阶段一末（$t=20\text{ s}$）与终态（$t=40\text{ s}$）孔压增量 $\Delta p$ 及 CO₂ 饱和度 $S_{\mathrm{CO}_2}$ 空间分布见图 5（[fig_full41_v3clean_stages_dp_SC.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full41_v3clean_stages_dp_SC.png)）。

**表 3 严格等注入量（$V_{\mathrm{tot}}=1.36\times 10^{-3}\text{ m}^2$）与同温注入（$\Delta T=40\text{ K}$）下三类压裂工艺定量对比汇总**

| 压裂工艺（统一 0–40 s 注入制度） | 阶段一末压 $p_{20}$ [MPa] | 起裂峰值 $p_{\mathrm{peak}}$ [MPa] | 终态稳压 $p_{40}$ [MPa] | 天然裂缝激活 $y_{\mathrm{NF}}$ [m] | 裂缝交互模式 | 终态总缝长 $L_{40}$ [m] | **终态缝宽 $w_{40}$ [mm]** | **有效缝体积 $V_{f,40}$ [mm²]** |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: | :---: | :---: |
| **Pure Water**（水 $\to$ 水） | $25.89$ | $28.08$ | $23.27$ | $0.000$ | **平直穿透**（未激活 NF） | $1.059$ | $0.1123$ | $68.31$ |
| **Pure SC-CO₂**（CO₂ $\to$ CO₂） | $22.96$ | **`27.34`** | **`21.34`（泄压）** | $0.000$ | 前期快扩，$32\text{ s}$ 后失压止裂闭合 | $1.498$（停滞） | **`0.0196`（塌陷）** | **`16.67`（萎缩）** |
| **CO₂ Pre-Pad + Water**（CO₂ $\to$ 水） | **`22.98`** | **`27.78`** | **`23.55`（最高）** | **`0.050`（36 s 激活）** | **对称激活双侧 $45^\circ$ NF + 水平延伸** | **`1.095`（持续增长）** | **`0.1139`（最宽）** | **`69.65`（最大）** |

结合表 3 与图 3–图 5 的时间曲线和分阶段空间云图，三类压裂工艺在相同注入量与相同温差下呈现出截然不同的动力学路径与裂缝网络形态，从物理机制上清晰论证了 CO₂ 前置压裂的双重综合优势：

1. **相较于传统纯水压裂（`Pure Water`）——全面超越 7 项指标，实现由“平直穿透”向“天然裂缝沟通+延伸”的形态跃迁**：
   * 在阶段一（$0\text{–}20\text{ s}$），较高黏度的水相（$\mu_w=1.0\text{ mPa}\cdot\text{s}$）难以沿致密天然裂缝高效远距离渗入，能量集中憋压在井筒近端，使阶段一末井底压力攀升至 **$25.89\text{ MPa}$**（图 3a 蓝线、图 5 第 1 行左列 $\Delta p_{\max}=10.89\text{ MPa}$）；进入阶段二提排量后，纯水在全场最高峰值压力 **$28.08\text{ MPa}$**（$t=22\text{ s}$）起裂。
   * 当纯水主裂缝扩展至两条未弱化（$G_{c,\mathrm{NF}}^0=20\text{ N/m}$）的 $45^\circ$ 天然裂缝交点时，在 $\Delta\sigma=3\text{ MPa}$ 水平应力差约束下，裂缝以**近乎平直的单一形态直接穿透双侧天然裂缝**（图 4 第 1 行 $t=34, 40\text{ s}$，$y_{\mathrm{NF}}=0.000\text{ m}$），完全未能有效开启和沟通天然裂缝系统。
   * 相比之下，`CO₂ Pre-Pad + Water` 在阶段一利用低黏超临界 CO₂ 轻松沿两条 $45^\circ$ 天然裂缝充分渗入并铺满裂缝通道（图 5 第 3 行第 2 列，$S_{\mathrm{CO}_2,\max}=0.97$，且阶段一注压仅为 **$22.98\text{ MPa}$，较纯水降低 $2.91\text{ MPa}$**），同时完成天然裂缝界面弱化与预增能；阶段二切换水基主压裂后，不仅破裂压力降至 **$27.78\text{ MPa}$**（较纯水降 $0.30\text{ MPa}$），而且主裂缝在 $t=36\text{ s}$ **对称偏转并激活双侧 $45^\circ$ 天然裂缝**（右翼向上、左翼向下，$y_{\mathrm{NF}}=0.050\text{ m}$），随后顺利突破天然裂缝向两侧水平延伸（图 4 第 3 行 $t=40\text{ s}$）。依托前置 CO₂ 在缝壁基质形成的两相气阻控滤失效应（$k_{rL}<1$），终态稳压（$23.55$ vs. $23.27\text{ MPa}$）、总缝长（$1.095$ vs. $1.059\text{ m}$）、井口缝宽（$0.1139$ vs. $0.1123\text{ mm}$）及有效张开体积（$69.65$ vs. $68.31\text{ mm}^2$）**全部反超纯水压裂**。
2. **相较于纯超临界 CO₂ 压裂（`Pure SC-CO₂`）——克服持续扩展期压力维持崩溃，实现宽缝、高体积与稳定主缝延伸**：
   * 在共享的阶段一（$0\text{–}20\text{ s}$），`Pure SC-CO₂` 与 `CO₂ Pre-Pad` 呈现几乎一致的低温低压增能与天然裂缝渗入特征（$p_{20}=22.96\text{ MPa}$，图 3a 橙虚线与绿实线重合）；进入阶段二后，超临界 CO₂ 凭借比水低一个数量级的低黏度在最低峰值压力 **$27.34\text{ MPa}$** 起裂，并于 $t=26\text{–}32\text{ s}$ 凭借极低缝内黏滞摩阻快速推进至 $L_{\mathrm{tot}}=1.496\text{ m}$（图 3b 橙虚线、图 4 第 2 行）。
   * 然而，随着缝长扩大，超临界 CO₂ 的高流动性与强滤失反噬其**压力维持能力**：$t=32\text{ s}$ 之后，缝内压降与壁面滤失迅速耗尽注入能量，井底压力骤跌至 **$21.34\text{ MPa}$**（距闭合应力 $20\text{ MPa}$ 仅剩 $1.34\text{ MPa}$，图 5 第 2 行第 3 列终态超压晕全面黯淡泛绿，$\Delta p_{\max}$ 跌至仅 $6.34\text{ MPa}$），导致裂缝在 $t=32\text{–}40\text{ s}$ 陷入**完全止裂平台**（$L_{\mathrm{tot}}$ 停滞在 $1.498\text{ m}$ 几乎不再增长），更为致命的是井口净缝宽由 $0.158\text{ mm}$ 断崖式塌陷至仅 **$0.0196\text{ mm}$**，有效张开缝体积由峰值 $130\text{ mm}^2$ 暴跌至仅 **$16.67\text{ mm}^2$**（图 3c/d 橙虚线），无法为后期携砂支撑提供有效空间。
   * 与之形成鲜明对比，**`CO₂ Pre-Pad + Water`** 在阶段二切换为高黏、低压缩水相后，将缝内压力稳健维持在 **$23.55\text{ MPa}$**（**高出纯 CO₂ $+2.21\text{ MPa}$**，图 5 第 3 行第 3 列呈现饱满的高压红芯 $\Delta p_{\max}=8.58\text{ MPa}$），不仅持续稳定推动复杂缝网向前生长（$t=36\to 40\text{ s}$ 仍以约 $0.13\text{ m/s}$ 高速延伸、毫无止裂迹象），而且终态井口缝宽达到纯 CO₂ 的 **$5.81$ 倍**（$0.1139$ vs. $0.0196\text{ mm}$），终态有效裂缝张开体积达到纯 CO₂ 的 **$4.18$ 倍**（$69.65$ vs. $16.67\text{ mm}^2$）。
3. **机理归纳**：纯水“能稳压保宽却难沟通天然裂缝”，纯 CO₂ “易渗入降破压却难稳压保宽、易失压止裂”，而 **CO₂ 前置 + 后续注水**通过“阶段一低黏 CO₂ 优先渗入弱化并预增能天然裂缝 + 阶段二高黏水相协同残余气阻稳压驱动”两阶段接力，在相同总注入量与相同温差下唯一同时实现了**低破压、天然裂缝有效沟通、高净压维持、宽大有效缝体积与主缝稳定持续延伸**的综合最优改造效果。

![图 3 严格等注入量与同温（ΔT=40 K）条件下三类压裂工艺的井底压力、总缝长、井口净缝宽与有效裂缝体积全过程演化对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full41_v3clean_curves.png)

![图 4 三类压裂工艺在 t = 20, 28, 34, 40 s 四个关键阶段的相场损伤 d(x,y) 空间演化对比（纯水穿透 vs. 纯 CO2 止裂 vs. CO2 前置对称激活并延伸）](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full41_v3clean_stages_d.png)

![图 5 三类压裂工艺在阶段一末（t = 20 s）与终态（t = 40 s）的孔压增量 Δp 与 CO2 饱和度 S_CO2 空间分布云图](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full41_v3clean_stages_dp_SC.png)

---

### 4.2 前置 CO₂ 注入温度的影响

为严格剥离**前置阶段 CO₂ 注入温度**对全域平行 $45^\circ$ 天然裂缝储层起裂、激活与主缝持续延伸的独立调控作用，本节在 4.1 节 V3-Clean 全域模型基准上保持储层初始温度 $T_r = 353.15\text{ K}$、两阶段统一注入制度（$0\text{–}20\text{ s}$ @ $1.8\times 10^{-5}\to 20\text{–}40\text{ s}$ @ $5.0\times 10^{-5}\text{ m}^2/\text{s}$）及阶段二水基主压裂液温度 $T_w = 313.15\text{ K}$ 恒定，仅将阶段一前置 CO₂ 注入温差 $\Delta T_{\mathrm{CO}_2} = T_r - T_{\mathrm{CO}_2}$ 依次设为 $0\text{ K}$（等温 $353.15\text{ K}$）、$20\text{ K}$（$333.15\text{ K}$）、$40\text{ K}$（基准 $313.15\text{ K}$）与 $60\text{ K}$（强低温 $293.15\text{ K}$）。定量汇总见表 4，全过程演化曲线与多物理场云图分别见图 6（[fig_full42_dT_curves.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full42_dT_curves.png)）与图 7（[fig_full42_dT_contours.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full42_dT_contours.png)）。

**表 4 全域平行 $45^\circ$ 天然裂缝储层前置 CO₂ 注入温差 $\Delta T_{\mathrm{CO}_2}$ 的定量影响（固定 $T_w = 313.15\text{ K}$）**

| 前置 CO₂ 温差 $\Delta T_{\mathrm{CO}_2}$ [K] | 前置 CO₂ 温度 $T_{\mathrm{CO}_2}$ [K] | 前置末压 $p_{20}$ [MPa] | 破裂峰值 $p_{\mathrm{peak}}$ [MPa] | 终态稳压 $p_{40}$ [MPa] | 天然裂缝激活时刻 $t_{\mathrm{act}}$ [s] | 终态总缝长 $L_{40}$ [m] | **终态缝宽 $w_{40}$ [mm]** | **有效缝体积 $V_{f,40}$ [mm²]** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$（等温前置） | $353.15$ | $20.71$ | $27.92$ | $24.72$ | $38.0$ | $0.679$ | $0.0942$ | $34.89$ |
| $20$（温和降温） | $333.15$ | $21.90$ | $27.93$ | $24.27$ | $38.0$ | $0.851$ | $0.1065$ | $49.67$ |
| $40$（基准低温） | $313.15$ | $22.98$ | $27.78$ | $23.55$ | **$36.0$** | **$1.095$** | $0.1139$ | $69.65$ |
| **$60$（强低温）** | **$293.15$** | **$23.64$** | **$27.67$** | $23.69$ | **$36.0$** | **$1.095$** | **$0.1210$** | **$73.05$** |

从表 4 与图 6–图 7 可清晰识别出前置 CO₂ 注入温度调控缝网演化的三条核心规律与物理机制：

1. **低温增密增黏显著强化阶段一前置增能（图 6a）**：在 Peng–Robinson 真实状态方程与 Fenghour–Vesovic 变黏度模型下，随着前置 CO₂ 温度由 $353.15\text{ K}$ 降至 $293.15\text{ K}$，超临界 CO₂ 逐步向类液态密相转变，流体密度与动态黏度大幅升高，显著抑制了前置阶段流体向基质的快速泄压耗散。因此，在完全相同的阶段一注入量（$3.6\times 10^{-4}\text{ m}^2$）下，$t=20\text{ s}$ 前置末期井底压力由等温的 $20.71\text{ MPa}$ 严格单调抬升至 **$23.64\text{ MPa}$（净增 $+2.93\text{ MPa}$）**，为阶段二切水提供了显著更高的初始压力平台，将起裂峰值到达时刻由 $26\text{ s}$ 提前至 $24\text{ s}$。
2. **近井冷冲击热应力降破压并加速双侧 $45^\circ$ 天然裂缝激活与突破延伸（图 6b–d 与图 7）**：图 7 中列展示了 $t=20\text{ s}$ 前置末期井筒周围随 $\Delta T_{\mathrm{CO}_2}$ 递增而逐步增强的局域低温冷却核；由此诱发的拉向热收缩应变削弱了原生水平压应力，使破裂压力由 $27.92\text{ MPa}$ 降至 **$27.67\text{ MPa}$**，并将双侧 $45^\circ$ 天然裂缝对称激活时刻由 $38.0\text{ s}$ 提前至 **$36.0\text{ s}$**。由于更早完成起裂与天然裂缝贯通，阶段二高压水得以将更多能量投入天然裂缝端头突破后的水平主翼延伸（图 7 左列清晰可见：$\Delta T=0\text{ K}$ 在 $t=40\text{ s}$ 仅刚走完 $45^\circ$ 天然裂缝段，$L_{40}=0.679\text{ m}$；而 $\Delta T=40\text{–}60\text{ K}$ 已形成对称饱满的长水平主翼，$L_{40}=1.095\text{ m}$）。相较等温前置，$\Delta T_{\mathrm{CO}_2}=60\text{ K}$ 使**终态总缝长提升 `+61.3%`（$0.679\to 1.095\text{ m}$）、井口净缝宽提升 `+28.5%`（$0.0942\to 0.1210\text{ mm}$）、有效张开缝体积倍增 `+109.4%`（$34.89\to 73.05\text{ mm}^2$）**。
3. **$\Delta T_{\mathrm{CO}_2}\approx 40\text{ K}$ 处的边际效益拐点与相态/温差匹配机理**：值得注意的是，当 $\Delta T_{\mathrm{CO}_2}$ 由 $0\text{ K}$ 升至 $40\text{ K}$ 时，总缝长与有效缝体积分别猛增 $+61.3\%$ 与 $+99.6\%$；而继续降温至 $60\text{ K}$（$293.15\text{ K}$，低于 CO₂ 临界温度 $304.13\text{ K}$ 进入密相液态）时，总缝长在 $1.095\text{ m}$ 处趋于饱和，缝宽与有效缝体积增幅放缓（分别再增 $+6.2\%$ 与 $+4.9\%$）。这是因为一方面低温密相 CO₂ 黏度进一步升高使其在阶段一沿天然裂缝的渗入流动优势略微减弱，另一方面当阶段二注入温度恒为 $313.15\text{ K}$ 的水相进入 $293.15\text{ K}$ 井周冷却区时存在 $+20\text{ K}$ 局部回热抵消效应。因此，从热–流协同与地面制冷能耗综合权衡，将前置 CO₂ 井底温差控制在 **$\Delta T_{\mathrm{CO}_2}\approx 40\text{ K}$** 即可释放逾 $95\%$ 的低温增效潜力，是兼顾造缝效率与工程经济性的优选温控窗口。

![图 6 全域平行 45° 天然裂缝储层中前置 CO2 注入温差 ΔT_CO2 对井底压力、总缝长、井口净缝宽及有效缝体积演化的影响](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full42_dT_curves.png)

![图 7 不同前置 CO2 注入温差下的终态相场 d(40 s)、阶段一末温度场 T(20 s) 及终态孔压增量 Δp(40 s) 空间分布对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full42_dT_contours.png)

---

### 4.3 CO₂ 前置排量的影响：前置是否应致裂及提前沟通天然裂缝的利弊界定

在含天然裂缝储层的 CO₂ 前置压裂工程设计中，一个核心且长期存在争议的科学问题是：**前置 CO₂ 注入阶段究竟应当维持在亚起裂/近临界渗入增能状态，还是应当提高排量使储层在前置阶段即提前破裂延伸？** 为此，本节在 4.1 节 V3-Clean 全域平行 $45^\circ$ 天然裂缝模型上保持前置时长 $t_{\mathrm{sw}} = 20\text{ s}$、温差 $\Delta T = 40\text{ K}$ 及阶段二水主压裂制度（$20\text{–}40\text{ s}$ @ $Q_w=5.0\times 10^{-5}\text{ m}^2/\text{s}$）完全一致，系统扫掠四级前置 CO₂ 排量 $Q_{\mathrm{CO}_2} = 0.8, 1.8, 3.5, 5.0 \times 10^{-5}\text{ m}^2/\text{s}$，精准覆盖**弱亚起裂增能、基准亚起裂增能、临界微起裂充分渗入、过强前置提前破裂失压**四种典型动力学状态（表 5、图 8 [fig_full43_Qco2_curves.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full43_Qco2_curves.png) 与图 9 [fig_full43_Qco2_contours.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full43_Qco2_contours.png)）。

**表 5 全域平行 $45^\circ$ 天然裂缝储层不同前置 CO₂ 排量 $Q_{\mathrm{CO}_2}$ 两阶段演化定量对比**

| 前置排量 $Q_{\mathrm{CO}_2}$ [$10^{-5}\text{ m}^2/\text{s}$] | 阶段一状态（$t=20\text{ s}$） | $p_{20}$ [MPa] | $p_{\mathrm{peak}}$ [MPa] | $p_{40}$ [MPa] | $L_{20}$ [m] | $L_{40}$ [m] | **注水段净增 $\Delta L_{\mathrm{S2}}$ [m]** | $V_{f,20}$ [mm²] | $V_{f,40}$ [mm²] | $w_{40}$ [mm] | $y_{\mathrm{NF}}$ [m] |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.8$ | 弱亚起裂增能 | $18.79$ | $27.99$ | $24.94$ | $0.086$ | $0.553$ | $+0.467$ | $0.08$ | $25.15$ | $0.0823$ | $0.000$ |
| $1.8$ | 基准亚起裂增能 | $22.98$ | $27.78$ | $23.55$ | $0.086$ | $1.095$ | $+1.009$ | $0.18$ | $69.65$ | $0.1139$ | **$0.050$** |
| **`3.5`** | **临界微起裂充分渗入 NF** | **`27.00`** | **`27.09`（最低）** | $22.30$ | **`0.097`** | **`1.556`** | **`+1.458`（最高）** | $0.99$ | **$83.35$** | $0.0963$ | **$0.050$（28 s）** |
| $5.0$ | **过强前置提前破裂失压** | $22.80$ | $27.27$ | $22.45$ | $1.501$ | $1.574$ | **`+0.072`（失效）** | $110.73$ | $105.24$（反降） | $0.1188$ | $0.000$ |

表 5 与图 8–图 9 极其清晰地揭示了含天然裂缝储层中前置 CO₂ 排量的**四态演化与水力接力效率非单调极值规律**，直接回答了上述核心工程科学问题：

1. **弱亚起裂区间（$Q_{\mathrm{CO}_2}=0.8\times 10^{-5}\text{ m}^2/\text{s}$）——渗入不足、增能乏力，无法有效激活天然裂缝**：阶段一末井底压力仅升至 $18.79\text{ MPa}$，图 9 第 1 行中列清晰显示 CO₂ 羽流仅微弱触及天然裂缝边缘而远未铺满天然裂缝通道，导致阶段二注水需克服高达 **$27.99\text{ MPa}$** 的破裂峰值压力，终态总缝长仅 **$0.553\text{ m}$**、有效缝体积仅 **$25.15\text{ mm}^2$**，且未能激活双侧 $45^\circ$ 天然裂缝（$y_{\mathrm{NF}}=0.000\text{ m}$）。
2. **黄金协同窗口（$Q_{\mathrm{CO}_2}=1.8\text{–}3.5\times 10^{-5}\text{ m}^2/\text{s}$）——近临界微起裂、CO₂ 充分渗入天然裂缝而不失压是最优解**：随着排量提升至基准 $1.8\times 10^{-5}$ 乃至临界微起裂排量 **$3.5\times 10^{-5}\text{ m}^2/\text{s}$**，图 9 第 2–3 行中列显示低黏超临界 CO₂ 在阶段一**已将双侧 $45^\circ$ 天然裂缝全线高度饱和（$S_{\mathrm{CO}_2}\to 0.97$）并充分完成界面弱化**，而此时岩石仅处于临界微起裂门槛（$L_{20}=0.097\text{ m}$）、井底稳稳憋压至 **$27.00\text{ MPa}$** 而完全没有触发提前失压与大面积滤失。进入阶段二切换注水后，高黏水相在**全局最低破裂峰值 $27.09\text{ MPa}$（较弱前置降 $0.90\text{ MPa}$）**迅速起裂，于 $t=28\text{ s}$（较基准提前 $8\text{ s}$）即对称激活双侧 $45^\circ$ 天然裂缝，并斩获**全局最高阶段二注水净增缝长 $\Delta L_{\mathrm{S2}}=+1.458\text{ m}$（较基准再增 $+44.5\%$）**，最终形成总缝长达 **$1.556\text{ m}$**、有效缝体积达 **$83.35\text{ mm}^2$** 的长效复杂缝网。
3. **过强前置反噬区间（$Q_{\mathrm{CO}_2}=5.0\times 10^{-5}\text{ m}^2/\text{s}$）——过度提前破裂触发 CO₂ 泄压，后续注水扩展效率暴跌 $95\%$**：当排量进一步增至 $5.0\times 10^{-5}\text{ m}^2/\text{s}$ 时，CO₂ 在阶段一 $t=6\text{ s}$ 即强行破岩（峰值反弹至 $27.27\text{ MPa}$），随后在 $t=8\text{–}14\text{ s}$ 沿主应力方向急剧冲出至 $L=1.321\text{–}1.501\text{ m}$ 并率先触发 CO₂ 自身泄压（图 8a 红线在 $t=14\text{ s}$ 跌至 $22.18\text{ MPa}$），同时高速推进使其直接越过天然裂缝而未能充分开启天然裂缝高程（$y_{\mathrm{NF}}=0.000\text{ m}$）。更为致命的是，由于切水前已形成一条长 $1.501\text{ m}$、高滤失且已泄压的充气长缝，阶段二整整 $20\text{ s}$ 的高排量注水被迫耗散于重新压缩气垫和维持低净压（$p_{\mathrm{inj}}$ 停滞在 $22.15\text{–}22.45\text{ MPa}$），**阶段二注水净增缝长骤降至仅 $\Delta L_{\mathrm{S2}}=+0.072\text{ m}$（较最优排量暴跌 $95\%$，图 9 第 4 行左列与右列缝形几乎重合！）**，且缝体积在阶段二反由 $110.73\text{ mm}^2$ 回落至 $105.24\text{ mm}^2$。

**核心工程准则**：在天然裂缝储层中，**前置 CO₂ 应通过“渗流–预压–弱化”提前充分沟通天然裂缝，但严禁在前置阶段放任主裂缝失控提前大尺度扩展而触发 CO₂ 失压**；将前置排量精准控制在“临界微起裂、天然裂缝全线饱和且未泄压”的窗口内立即切水接力，才能最大化释放后续水基主压裂的造缝潜力。

![图 8 全域平行 45° 天然裂缝储层中前置 CO2 排量 Q_CO2 对两阶段井底压力、总缝长、净缝宽与有效缝体积演化的影响](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full43_Qco2_curves.png)

![图 9 不同前置 CO2 排量下阶段一末相场 d(20 s)、饱和度 S_CO2(20 s) 与阶段二终态相场 d(40 s) 对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full43_Qco2_contours.png)

---

### 4.4 后续注水排量的影响

在完成相同的阶段一 CO₂ 前置增能与天然裂缝弱化（$0\text{–}20\text{ s}$ @ $Q_{\mathrm{CO}_2} = 1.8\times 10^{-5}\text{ m}^2/\text{s}, \Delta T = 40\text{ K}$）后，后续主压裂注水排量 $Q_w$ 控制着缝内黏滞驱动、天然裂缝交互路径选择与基质滤失之间的动态竞争。为严格消除总注入水量差异的干扰，本节在**严格相等的阶段二注水总量 $V_w = 1.00\times 10^{-3}\text{ m}^2$**（与 4.1 节基准完全一致）条件下，系统对比四级注水排量 $Q_w = 2.5, 5.0, 7.5, 10.0 \times 10^{-5}\text{ m}^2/\text{s}$（对应阶段二注水时长分别为 $40.0, 20.0, 13.33, 10.0\text{ s}$），并将演化曲线统一绘制在归一化阶段二注水进度坐标 $V_w / V_{w,\mathrm{tot}} \in [0, 100\%]$ 上（表 6、图 10 [fig_full44_Qwater_curves.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full44_Qwater_curves.png) 与图 11 [fig_full44_Qwater_contours.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full44_Qwater_contours.png)）。

**表 6 等阶段二注水总量（$V_w = 1.00\times 10^{-3}\text{ m}^2$）下后续注水排量 $Q_w$ 定量对比**

| 后续注水排量 $Q_w$ [$10^{-5}\text{ m}^2/\text{s}$] | 注水时长 $\Delta t_w$ [s] | 破裂峰值 $p_{\mathrm{peak}}$ [MPa] | 终态井压 $p_{\mathrm{end}}$ [MPa] | 天然裂缝激活 $y_{\mathrm{NF}}$ [m] | 终态总缝长 $L_{\mathrm{end}}$ [m] | **终态缝宽 $w_{\mathrm{end}}$ [mm]** | **有效缝体积 $V_{f,\mathrm{end}}$ [mm²]** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2.5$（低于滤失门槛） | $40.00$ | $25.45$（未破岩） | $25.45$ | $0.000$（未起裂） | $0.093$ | $0.0114$ | $0.55$ |
| **$5.0$（复杂缝网最优）** | **$20.00$** | **`27.78`（最低）** | **`23.55`（最高稳压）** | **`0.050`（对称激活）** | $1.095$ | **`0.1139`（最宽）** | **$69.65$** |
| **$7.5$（高体积过渡）** | **$13.33$** | $27.93$ | $23.10$ | $0.000$（快速穿越） | $1.219$ | $0.1095$ | **`74.39`（峰值）** |
| $10.0$（过高排量失稳） | $10.00$ | $27.90$ | **`21.75`（末期泄压）** | $0.000$（直线穿越） | $1.385$ | **`0.0111`（塌陷）** | **`12.25`（$-83.5\%$）** |

表 6 与图 10–图 11 清晰揭示了等注水量下后续注水排量的**“临界滤失起裂门槛 + 排量控制天然裂缝交互模态转变 + 非单调有效改造体积窗口”**三重规律：

1. **低排量滤失起裂门槛（$Q_w = 2.5\times 10^{-5}\text{ m}^2/\text{s}$）**：当后续注水排量过低时，注入速率无法抵消通过基质（$k_m=1.4\times 10^{-15}\text{ m}^2$）与高渗天然裂缝（$k_{\mathrm{NF}}=100\,k_m$）的综合滤失。尽管注水时长拉长至 $40\text{ s}$、注入了完全相等的 $1.00\times 10^{-3}\text{ m}^2$ 水量，井底压力仅缓慢爬升至 $25.45\text{ MPa}$（始终低于起裂门槛），裂缝停滞在初始尺度（$L_{\mathrm{end}}=0.093\text{ m}, V_f=0.55\text{ mm}^2$，图 11 第 1 行），证明 CO₂ 前置之后必须施加高于滤失临界阈值的注水排量方可实现有效造缝。
2. **中排量黄金复杂缝网窗口与排量诱导穿越转变（$Q_w = 5.0\text{–}7.5\times 10^{-5}\text{ m}^2/\text{s}$）**：当排量提高至基准 **$5.0\times 10^{-5}\text{ m}^2/\text{s}$** 时，水相在最低破裂峰值 **$27.78\text{ MPa}$** 平稳起裂，并在适中的缝尖推进速率下**唯一充分实现了双侧 $45^\circ$ 天然裂缝的对称偏转激活（$y_{\mathrm{NF}}=0.050\text{ m}$）与端头水平延伸**（图 11 第 2 行），同时保持**全场最高稳压（$23.55\text{ MPa}$）与最宽井口缝口（$0.1139\text{ mm}$）**，有效张开体积高达 $69.65\text{ mm}^2$。进一步提排量至 **$7.5\times 10^{-5}\text{ m}^2/\text{s}$** 后，缩短的注水时间（$13.33\text{ s}$）显著减少了累积滤失，使有效缝体积攀升至峰值 **$74.39\text{ mm}^2$**（$L_{\mathrm{end}}=1.219\text{ m}$），但受更高排量–黏度乘积 $Q_w\mu_w$ 导致的动态高缝尖应力强度支配（与 Beugelsdijk et al. 2000 及 Chuprakov et al. 2014 的排量控穿理论一致），主裂缝开始趋向直线快速穿越天然裂缝（$y_{\mathrm{NF}}=0.000\text{ m}$），起裂峰值升至 $27.93\text{ MPa}$、终态缝宽略降至 $0.1095\text{ mm}$。
3. **过高排量诱发动态穿透与末期失压塌陷（$Q_w = 10.0\times 10^{-5}\text{ m}^2/\text{s}$）**：当排量翻倍至 $10.0\times 10^{-5}\text{ m}^2/\text{s}$ 时，极高流速在仅 $50\%$ 注入水量（$t=25\text{ s}$）内即强行直线穿透天然裂缝并将主缝快速推至 $1.322\text{ m}$（图 10b/c 红线瞬时峰宽达 $0.22\text{ mm}$）；但急剧扩大的裂缝壁面与高渗通道交汇触发剧烈动态泄压波动，末期（$100\%\,V_w$）井底压力骤跌至 **$21.75\text{ MPa}$**（图 11 第 4 行中列超压晕明显黯淡），导致井口缝宽塌陷至仅 **$0.0111\text{ mm}$**、终态有效缝体积暴跌 **`-83.5%` 至 $12.25\text{ mm}^2$**。因此，兼顾“天然裂缝有效沟通、高稳压保宽与大改造体积”的后续注水黄金排量窗口为 **$5.0\text{–}7.5\times 10^{-5}\text{ m}^2/\text{s}$**（以 $5.0\times 10^{-5}\text{ m}^2/\text{s}$ 缝网复杂度与稳压保宽最优）。

![图 10 等阶段二注水总量（V_w = 1.0e-3 m^2）下后续注水排量 Q_w 对压力维持、总缝长、缝宽与有效缝体积演化的影响](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full44_Qwater_curves.png)

![图 11 不同后续注水排量 Q_w 在 100% 注水总量结束时的相场 d、孔压超压场 Δp 及 CO2 饱和度场对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper2_NF_TH2M_PF/fig_full44_Qwater_contours.png)

> **局限性与后续展望**：本章在全域 $8\text{ m}\times 4\text{ m}$ 中心对称计算域内系统揭示了平行 $45^\circ$ 多属性天然裂缝与 CO₂ 前置水力裂缝交互的完整 TH²M 耦合动力学机制，但尚未涵盖多组随机离散天然裂缝网络（DFN）的非对称干扰、三维缝高受限效应及长时尺度地球化学反应溶蚀演化。后续工作可将本套质量集中多属性相场求解器进一步推广至三维多尺度离散缝网与现场压裂施工曲线拟合。

---

## 5. 结论

本文在耦合裂缝–基质空间毛管分异、驱替–吸吮 Land 毛管滞后与真实 CO₂ 变物性的非等温 TH²M 变分相场模型基础上，引入多属性耦合平行 $45^\circ$ 天然裂缝表征（平顶补偿有效断裂能、不可逆 CO₂ 界面物理化学弱化、立方定律切向高渗与 Young–Laplace 三尺度入口压力）以及 CVFE 节点质量集中与离散极值原理温度约束稳健求解算法，在全域中心对称含天然裂缝储层中系统揭示了 CO₂ 前置压裂的复杂缝网演化机理与工艺优化窗口，主要结论如下：

1. **CO₂ 前置压裂“兼顾天然裂缝沟通与主缝持续延伸”的协同优势（严格等量同温对比）**：在全域含平行 $45^\circ$ 天然裂缝储层（$V_{\mathrm{tot}}=1.36\times 10^{-3}\text{ m}^2, \Delta T=40\text{ K}$）中，传统纯水压裂前期注压与破压最高（$25.89 / 28.08\text{ MPa}$），主裂缝直接平直穿透天然裂缝（$y_{\mathrm{NF}}=0.000\text{ m}$）而未能激活；纯超临界 CO₂ 虽前期降压显著（$27.34\text{ MPa}$）且快速延伸，但 $t=32\text{ s}$ 后因压力维持受限迅速泄压至 $21.34\text{ MPa}$ 并彻底止裂，井口缝宽塌陷至 $0.0196\text{ mm}$、缝体积萎缩至 $16.67\text{ mm}^2$。CO₂ 前置 + 后续注水工艺则通过“低黏 CO₂ 前置渗入弱化天然裂缝 + 高黏水相稳压驱动”两阶段接力，降低阶段一注压 $2.91\text{ MPa}$ 与起裂破压至 $27.78\text{ MPa}$，成功对称激活双侧 $45^\circ$ 天然裂缝（$y_{\mathrm{NF}}=0.050\text{ m}$）并驱动主缝水平持续延伸，终态维持全场最高净压（$23.55\text{ MPa}$）、最长有效扩展缝长（$1.095\text{ m}$）、最宽缝口（$0.1139\text{ mm}$，为纯 CO₂ 的 $5.81$ 倍）与最大有效缝体积（$69.65\text{ mm}^2$，为纯 CO₂ 的 $4.18$ 倍）。
2. **低温前置 CO₂ 的双重正增益与 $\Delta T_{\mathrm{CO}_2}\approx 40\text{ K}$ 边际拐点**：固定阶段二注水温度 $313.15\text{ K}$，将前置 CO₂ 温差由 $0\text{ K}$ 增至 $60\text{ K}$，一方面通过超临界 CO₂ 低温增密增黏将前置末压由 $20.71\text{ MPa}$ 单调抬升至 $23.64\text{ MPa}$（$+2.93\text{ MPa}$），另一方面借助近井冷冲击拉应力降低破压至 $27.67\text{ MPa}$ 并提前 $2\text{ s}$ 激活双侧 $45^\circ$ 天然裂缝，使终态总缝长提升 $+61.3\%$（$0.679\to 1.095\text{ m}$）、井口缝宽提升 $+28.5\%$（$0.0942\to 0.1210\text{ mm}$）、有效张开缝体积倍增 $+109.4\%$（$34.89\to 73.05\text{ mm}^2$）；且 $\Delta T_{\mathrm{CO}_2}=40\text{ K}$ 已释放逾 $95\%$ 增效潜力，继续降温至 $60\text{ K}$ 受密相黏度升高与切水回热制约呈现边际递减。
3. **前置 CO₂ 排量的“临界微起裂–充分渗入天然裂缝”黄金准则**：含天然裂缝储层中，过低前置排量（$0.8\times 10^{-5}\text{ m}^2/\text{s}$）无法充分渗入并弱化天然裂缝（$L_{40}=0.553\text{ m}, V_f=25.15\text{ mm}^2$）；提升至临界微起裂排量（$3.5\times 10^{-5}\text{ m}^2/\text{s}$）时，CO₂ 在阶段一充分饱和双侧 $45^\circ$ 天然裂缝并将井底稳压增能至 $27.00\text{ MPa}$ 且未失控扩展，使阶段二注水获得全局最低破压（$27.09\text{ MPa}$）、最大净增缝长（$+1.458\text{ m}$）并提前 $8\text{ s}$ 激活天然裂缝（$L_{40}=1.556\text{ m}, V_f=83.35\text{ mm}^2$）；而过强前置（$5.0\times 10^{-5}\text{ m}^2/\text{s}$）在 $t=6\text{ s}$ 提前破岩延伸并触发自身泄压（$22.18\text{–}22.80\text{ MPa}$），导致后续 $20\text{ s}$ 注水净增缝长骤降至仅 $+0.072\text{ m}$（$95\%$ 水力扩展效率丧失）且缝体积反降。
4. **后续注水排量的滤失门槛、交互模态转变与非单调最优窗口**：在等阶段二注水总量（$V_w=1.00\times 10^{-3}\text{ m}^2$）条件下，过低水排量（$2.5\times 10^{-5}\text{ m}^2/\text{s}$）受滤失主导无法破岩（$L_{\mathrm{end}}=0.093\text{ m}, V_f=0.55\text{ mm}^2$）；中等排量（$5.0\times 10^{-5}\text{ m}^2/\text{s}$）以最低破压（$27.78\text{ MPa}$）唯一充分激活双侧 $45^\circ$ 天然裂缝并获得最宽缝口（$0.1139\text{ mm}$）与最高稳压（$23.55\text{ MPa}, V_f=69.65\text{ mm}^2$）；中高排量（$7.5\times 10^{-5}\text{ m}^2/\text{s}$）转向快速穿越天然裂缝并获最大有效体积（$74.39\text{ mm}^2$）；而过高排量（$10.0\times 10^{-5}\text{ m}^2/\text{s}$）虽形成更长平直缝（$1.385\text{ m}$），却诱发末期剧烈失压（$21.75\text{ MPa}$）导致有效缝体积暴跌 $83.5\%$ 至 $12.25\text{ mm}^2$。

---

## 参考文献（核心拟引清单）

1. Adachi, J., Siebrits, E., Peirce, A., Desroches, J., 2007. Computer simulation of hydraulic fractures. *Int. J. Rock Mech. Min. Sci.* 44(5), 739–757.
2. Bourdin, B., Francfort, G.A., Marigo, J.-J., 2000. Numerical experiments in revisited brittle fracture. *J. Mech. Phys. Solids* 48(4), 797–826.
3. Bourdin, B., Francfort, G.A., Marigo, J.-J., 2008. The variational approach to fracture. *J. Elasticity* 91, 5–148.
4. Bourdin, B., Chukwudozie, C., Yoshioka, K., 2012. A variational approach to the numerical simulation of hydraulic fracturing. *SPE Annual Technical Conference and Exhibition*, SPE-159154.
5. Brooks, R.H., Corey, A.T., 1964. Hydraulic properties of porous media. *Hydrology Papers*, Colorado State University.
6. Cajuhi, T., Sanavia, L., De Lorenzis, L., 2018. Phase-field modeling of fracture in variably saturated porous media. *Comput. Mech.* 61, 299–318.
7. Fenghour, A., Wakeham, W.A., Vesovic, V., 1998. The viscosity of carbon dioxide. *J. Phys. Chem. Ref. Data* 27(1), 31–44.
8. Feng, Y., Firoozabadi, A., 2023. Phase-field simulation of hydraulic fracturing by CO₂ and water with consideration of thermoporoelasticity. *Rock Mech. Rock Eng.* 56(10), 7333–7355.
9. Gao, J., Wang, H., Sharma, M., 2024. Research progress and prospects of CO₂ fracturing for developing unconventional energy sources. *Geoenergy Sci. Eng.* 213137.
10. Garagash, D.I., 2006. Plane-strain propagation of a fluid-driven fracture during injection and shut-in: Asymptotics of large toughness. *Eng. Fract. Mech.* 73(4), 456–481.
11. Hansen-Dörr, A.C., de Borst, R., Hennig, P., Kästner, M., 2019. Phase-field modelling of interface failure in brittle materials. *Comput. Methods Appl. Mech. Engrg.* 346, 25–42.
12. He, M.-Y., Hutchinson, J.W., 1989. Crack deflection at an interface between dissimilar elastic materials. *Int. J. Solids Struct.* 25(9), 1053–1067.
13. Heider, Y., Sun, W., 2020. A phase field framework for capillary-induced fracture in unsaturated porous media. *Comput. Methods Appl. Mech. Engrg.* 359, 112647.
12. Ishida, T., Chen, Y., Bennour, Z., et al., 2016. Features of CO₂ fracturing deduced from acoustic emission and microscopy in laboratory experiments. *J. Geophys. Res.: Solid Earth* 121(11), 8080–8098.
13. Jiang, C., Jing, C., Wang, H., et al., 2025. Phase-field simulation of CO₂ fracturing crack propagation in thermo-poroelastic media. *Int. J. Rock Mech. Min. Sci.* 187, 106052.
14. Kim, J., Tchelepi, H.A., Juanes, R., 2011. Stability and convergence of sequential methods for coupled flow and geomechanics: Fixed-stress and fixed-strain splits. *Comput. Methods Appl. Mech. Engrg.* 200(13–16), 1591–1606.
15. Land, C.S., 1968. Calculation of imbibition relative permeability for two- and three-phase flow from rock properties. *SPE J.* 8(02), 149–156.
16. Liu, Y., Yoshioka, K., You, T., Li, H., Zhang, F., 2024. A phase-field fracture model in thermo-poro-elastic media with micromechanical strain energy degradation. *Comput. Methods Appl. Mech. Engrg.* 429, 117165.
17. Liu, Y., Yoshioka, K., You, T., Li, H., Zhang, F., 2025. Variational phase-field fracture approach for non-isothermal CO₂-water two-phase flow in deformable porous media. *Computers and Geotechnics* 188, 107596.
18. McWhorter, D.B., Sunada, D.K., 1990. Exact integral solutions for two-phase flow. *Water Resour. Res.* 26(3), 399–413.
19. Miehe, C., Hofacker, M., Welschinger, F., 2010. A phase field model for rate-independent crack propagation: Robust algorithmic implementation based on operator splits. *Comput. Methods Appl. Mech. Engrg.* 199, 2765–2778.
20. Miehe, C., Mauthe, S., 2016. Phase field modeling of fracture in multi-physics problems. Part III. Crack driving forces in hydro-poro-elasticity and hydraulic fracturing. *Comput. Methods Appl. Mech. Engrg.* 304, 619–655.
21. Middleton, R.S., Carey, J.W., Currier, R.P., et al., 2015. Shale gas and non-aqueous fracturing fluids: Opportunities and challenges for supercritical CO₂. *Appl. Energy* 147, 500–509.
22. Noii, N., Wick, T., 2019. A phase-field description for pressurized and non-isothermal propagating fractures. *Comput. Methods Appl. Mech. Engrg.* 351, 860–890.
23. Peng, D.-Y., Robinson, D.B., 1976. A new two-constant equation of state. *Ind. Eng. Chem. Fundam.* 15(1), 59–64.
24. Song, X., Guo, Y., Zhang, J., et al., 2019. Fracturing with carbon dioxide: from microscopic mechanism to reservoir application. *Joule* 3(8), 1913–1926.
25. Suh, H.S., Sun, W., 2021. Asynchronous phase field fracture model for porous media with thermally non-equilibrated constituents. *Comput. Methods Appl. Mech. Engrg.* 387, 114182.
26. Wang, X., Li, P., Qi, T., et al., 2023. A framework to model the hydraulic fracturing with thermo-hydro-mechanical coupling based on the variational phase-field approach. *Comput. Methods Appl. Mech. Engrg.* 417, 116406.
27. Wheeler, M.F., Wick, T., Wollner, W., 2014. An augmented-Lagrangian method for the phase-field approach for pressurized fractures. *Comput. Methods Appl. Mech. Engrg.* 271, 69–85.
28. Xu, W., Yu, H., Zhang, J., et al., 2022. Phase-field method of crack branching during SC-CO₂ fracturing. *Comput. Methods Appl. Mech. Engrg.* 399, 115366.
29. Yi, L., Zhang, D., Yang, Z., et al., 2024. An improved phase-field model for oil–water two-phase flow and mixed-mode fracture propagation in hydraulic fracturing. *Theor. Appl. Fract. Mech.* 134, 104677.
30. You, T., Yoshioka, K., 2023. On poroelastic strain energy degradation in the variational phase-field models for hydraulic fracture. *Comput. Methods Appl. Mech. Engrg.* 416, 116305.
