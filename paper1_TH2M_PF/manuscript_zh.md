# 考虑裂缝–基质毛管分异与驱替–吸吮滞后的非等温 CO₂ 前置压裂两相流相场模拟

> **英文参考标题**：Non-isothermal phase-field modeling of CO₂ pre-pad hydraulic fracturing incorporating fracture–matrix capillary contrast and drainage–imbibition hysteresis
> **数据与图件目录**：`CO2_TH2M_PF/paper1_TH2M_PF/`（全部结果均由正式版求解器 `TH2M_solver_v2.m` 实算生成，质量守恒与解析基准已闭环验证）

---

## 摘要

CO₂ 前置压裂（CO₂ pre-pad hydraulic fracturing）兼具降低地层破裂压力与提升造缝效率的显著优势。然而，传统单相流水力压裂模型忽略了气–水两相相对渗透率阻滞与毛管效应，无法模拟 CO₂ 前置与水基主压裂交替注入过程中的孔压重构与相界面运移；现有两相流相场模型虽通过立方定律区分了裂缝与基质的绝对渗透率，却在弥散裂缝与致密基质间沿用空间统一、路径可逆的 Brooks–Corey 毛管–相渗本构，未能刻画岩石开裂后缝内由微孔毛管主导渗流向宏观裂隙弱毛管自由两相流的流态转变，亦无法反映流体切换引发的驱替–吸吮历史依赖毛管滞后气阻效应。为此，本文建立了耦合真实 CO₂ 热物性（Peng–Robinson 变密度状态方程与 Fenghour–Wakeham–Vesovic 变黏度模型）、变分一致谱分解受压不退化本构、各向异性裂缝渗透率张量及非等温传热的 TH²M 变分相场断裂模型；并引入相场损伤依赖的裂缝–基质双区毛管–相渗本构与基于 Land 模型的零漂移驱替–吸吮毛管滞后关系。通过 McWhorter 一维两相流解析解（$L_2$ 误差 $0.0018$）和平面应变 KGD 韧性主导水力压裂解析解验证了模型的准确性与全局质量守恒。系统对比了纯水、纯超临界 CO₂ 与 CO₂ 前置压裂的起裂扩展规律，并在 CO₂ 前置破裂工况下直接对比了传统单相流、传统两相流与本文模型，进一步揭示了前置注入参数敏感性与多场耦合增效机制。结果表明：（1）与纯水压裂相比，亚起裂 CO₂ 前置压裂（$t_{\mathrm{sw}}=20\text{ s}, \Delta T=40\text{ K}$）使地层破裂压力降低 $1.44\text{ MPa}$，等注水量下最终缝长增加 $34.9\%$（由 $0.610\text{ m}$ 增至 $0.823\text{ m}$）、裂缝体积增大 $53.8\%$（由 $45.44\text{ mm}^2$ 增至 $69.87\text{ mm}^2$）；（2）在致密储层（$p_{b,m}=0.3\text{ MPa}$）CO₂ 前置破裂工况下，传统单相流因忽略两相相渗阻滞与毛管门槛，前置 20 s 井底压力仅升至 $18.47\text{ MPa}$、完全无法破岩（$2L=0.040\text{ m}$）且切水后彻底丢失 CO₂ 相追踪；传统两相流模型（Rev BC）虽能算得前置破岩，但在张开裂缝内强行施加基质高毛管门槛，导致纯 CO₂ 压开的裂缝内虚假滞留约 $65\%$ 水，切水后丢失高饱和“缝尖 CO₂ 气垫”（缝尖饱和度仅 $0.115$ vs. 本文 $0.903$）并错误高估最终缝长 $+25.7\%$（$0.880\text{ m}$ vs. 本文 $0.700\text{ m}$）；（3）亚起裂前置条件下，前置注入量在 $t_{\mathrm{sw}}=20\text{ s}$（$V_{\mathrm{CO}_2}=2.0\times 10^{-4}\text{ m}^2$）处达到裂缝体积峰值（$70.25\text{ mm}^2$）与造缝效率拐点，而前置排量呈显著非单调规律——过高的前置排量（$2.0\times 10^{-5}\text{ m}^2/\text{s}$）会诱发前置提前破岩，导致后续主压裂水能量大量耗散于压缩与驱替缝内可压缩 CO₂ 气柱，最终缝长反而较最优亚起裂排量（$1.0\times 10^{-5}\text{ m}^2/\text{s}$）缩短 $14.9\%$；（4）因子解耦分析表明，快节奏纯水压裂中冷冲击效应几乎失效，而 CO₂ 前置滞留窗口充分解锁了冷冲击与两相渗流的协同作用，其中裂缝–基质毛管分异与滞后气阻效应主导了破裂压力降幅与切水初期加速起裂。

**关键词**：CO₂ 前置压裂；变分相场法；非等温两相流（TH²M）；裂缝–基质毛管分异；驱替–吸吮毛管滞后；气阻防滤失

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

## 4. 数值结果与机理分析

### 4.1 压裂工艺对比与三类数值模型必要性论证

本节分两部分展开：首先在基准亚起裂前置条件下对比纯水、纯超临界 CO₂ 与 CO₂ 前置+水三种工艺的综合改造效果（4.1.1 节）；随后聚焦**致密储层真实高毛管门槛（$p_{b,m}=0.3\text{ MPa}, p_{b,f}=5\text{ kPa}$）下的 CO₂ 前置破裂工况（$Q_{\mathrm{CO}_2}=2.0\times 10^{-5}\text{ m}^2/\text{s}$）**，直接对比**传统单相流前置模型、传统两相流模型（Liu et al., 2025 通用可逆 BC）与本文改进模型**的曲线与双时刻二维多物理场云图，全面揭示忽略两相流或沿用空间统一可逆本构所引发的本质失真（4.1.2 节）。

#### 4.1.1 纯水、纯 SC-CO₂ 与 CO₂ 前置压裂三工艺对比

表 2 与图 3（[fig_41a_process_compare.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_41a_process_compare.png)）汇总了三种工艺在等主压裂时长（$\Delta t_m = 20\text{ s}$，主压裂排量均为 $3.0\times 10^{-5}\text{ m}^2/\text{s}$，注入温差 $\Delta T = 40\text{ K}$）下的定量对比：

**表 2 三种压裂工艺定量对比汇总（基准亚起裂前置工况 $Q_{\mathrm{CO}_2}=1.0\times 10^{-5}\text{ m}^2/\text{s}$）**

| 压裂工艺 | 破裂压力 $p_{\mathrm{peak}}$ [MPa] | 最终缝长 $2L$ [m] | 峰值净缝宽 $w_{\max}$ [mm] | 峰值缝体积 $V_{f,\max}$ [mm²] | 缝尖 CO₂ 饱和度 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| 纯水基准（Pure Water, 20 s） | $30.64$ | $0.610$ | $0.0914$ | $45.44$ | $0.001$ |
| 纯 SC-CO₂（Pure CO₂, 20 s） | $29.96$ | $0.690$ | $0.0994$ | $55.34$ | $0.845$ |
| **CO₂ 前置 + 水（Proposed）** | **$29.20$** | **$0.823$** | **$0.1082$** | **$69.87$** | **$0.634$** |

* **纯水压裂**表现为典型的“高破压、慢起裂、窄短缝”特征：破裂压力高达 $30.64\text{ MPa}$，20 s 结束时全缝长仅 $0.610\text{ m}$，缝体积 $45.44\text{ mm}^2$。
* **纯 SC-CO₂ 压裂**在初期凭借低黏度迅速起裂（破压降至 $29.96\text{ MPa}$），但因 CO₂ 高压缩性与易滤失特征，扩展中后期（$t > 10\text{ s}$）缝内净压难以维持（$20\text{ s}$ 降至 $22.56\text{ MPa}$），裂缝在 $2L = 0.690\text{ m}$ 处停滞且缝宽收缩至 $0.0732\text{ mm}$，表现出稳压造长缝能力不足的固有局限。
* **CO₂ 前置 + 水主压裂**兼具两者优势：前置 20 s 低温低排量 CO₂ 将缝内压力平稳预升至 $26.65\text{ MPa}$；切换水相后仅需 $0.5\text{ s}$ 即在 **$29.20\text{ MPa}$**（较纯水降低 **$1.44\text{ MPa}$**）起裂，等注水量下最终缝长达 **$0.823\text{ m}$（$+34.9\%$）**、缝宽达 **$0.1082\text{ mm}$（$+18.4\%$）**、裂缝体积达 **$69.87\text{ mm}^2$（$+53.8\%$）**。

![图 3 纯水、纯 SC-CO2 与 CO2 前置+水压裂工艺对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_41a_process_compare.png)

#### 4.1.2 三类模型对比：传统单相流 vs. 传统两相流（Rev BC） vs. 本文模型（CO₂ 前置破裂工况）

为充分暴露不同渗流本构在**前置 CO₂ 起裂扩展与后续水相驱替反转**全过程中的本质分歧，本节采用致密砂岩真实毛管入口压力（基质 $p_{b,m}=0.3\text{ MPa}$、张开裂缝 $p_{b,f}=5\text{ kPa}$、$C_L=1.0$），在前置 CO₂ 破裂工况（$Q_{\mathrm{CO}_2}=2.0\times 10^{-5}\text{ m}^2/\text{s}$ 持续 $20\text{ s}$ $\to$ $Q_w=3.0\times 10^{-5}\text{ m}^2/\text{s}$ 持续 $20\text{ s}$，$\Delta T=40\text{ K}$，$115\times 32 = 3828$ 节点）下直接对比三类模型（表 2b 与图 4–图 5）。

**表 2b CO₂ 前置破裂工况下三类数值模型定量对比（$Q_{\mathrm{CO}_2}=2.0\times 10^{-5}\text{ m}^2/\text{s}, p_{b,m}=0.3\text{ MPa}$）**

| 数值模型 | 前置末压 $p(20\text{ s})$ [MPa] | 破裂压力 $p_{\mathrm{peak}}$ [MPa] | 前置末缝长 $2L(20\text{ s})$ [m] | 最终缝长 $2L(40\text{ s})$ [m] | 峰值缝体积 $V_{f,\max}$ [mm²] | 缝尖 CO₂ 饱和度（40 s） |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **传统单相流模型**（Single-Phase THM） | **`18.47`** | $30.12$ | **`0.040`（不起裂）** | $0.670$ | $51.68$ | — |
| **传统两相流模型**（Rev BC, Liu 2025） | $23.61$ | **$30.66$** | $0.530$ | **$0.880$（高估 $+25.7\%$）** | $80.88$ | **`0.115`（失真）** |
| **本文模型**（DualCap + Land Hyst） | **$23.80$** | **$29.64$** | **$0.470$** | **$0.700$** | $53.58$ | **$0.903$（清晰气垫）** |

结合 6 联演化曲线（图 4 [fig_3m_curves.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_3m_curves.png)）、三类模型共有的真实相场与孔压超压场（$\Delta p = p_{FR} - p_0$）及一维孔压剖面曲线（图 5a [fig_3m_pressure_and_d.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_3m_pressure_and_d.png)），以及两类两相流模型的饱和度、相渗与残余捕集云图对比（图 5b [fig_2ph_saturation_contours.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_2ph_saturation_contours.png)），三类模型的差异在宏观曲线、孔压剖面与两相场演化上均呈现极为鲜明的分化：

1. **传统单相流模型与本文模型在孔隙压力场上的本质分歧（Gap 1 实证）**：
   * **注入 CO₂ 确实引起增压，但增压幅度与范围被严重低估（图 5a 第二排与底排曲线 a–b）**：在传统单相流模型中，注入的 $4.0\times 10^{-4}\text{ m}^2$ CO₂ 并非凭空消失，而是沿井周呈径向渗流扩散进入致密基质孔隙，在 $t = 20\text{ s}$ 时将井底孔压由 $15.0\text{ MPa}$ 抬升至 **$18.47\text{ MPa}$（$\Delta p = +3.47\text{ MPa}$，图 5a 第二排左列井口清晰可见径向浅蓝增压晕）**。然而，由于单相模型忽略了含水基质对非润湿相 CO₂ 的两相相对渗透率阻滞（恒取 $k_r \equiv 1$，而真实含水基质中 CO₂ 初始相渗 $k_{rC} \sim 10^{-4}\text{–}10^{-2}$）与 $0.3\text{ MPa}$ 毛管入口门槛，低黏度（$\mu_C \approx 7\times 10^{-5}\text{ Pa}\cdot\text{s}$）、高压缩性（$c_C \sim 1.5\times 10^{-8}\text{ Pa}^{-1}$）的单相 CO₂ 得以无阻向基质快速滤失泄压，其径向达西稳态超压估算值 $\Delta p \approx \frac{Q_{\mathrm{CO}_2}\mu_C}{2\pi k_m}\ln(R/a_0) \approx 3.5\text{ MPa}$ 与模拟结果及 Liu et al. (2025) Fig. 12(a)（$\sim 17\text{ MPa}$）高度吻合。
   * **一维轴向与法向孔压剖面定量对比（图 5a 底排 a–b）**：在 $t = 20\text{ s}$ 时刻，单相流轴向孔压由缝口 $18.47\text{ MPa}$ 陡降至 $x - x_c = 0.10\text{ m}$ 处的 $\sim 15.6\text{ MPa}$，全程位于最小主应力线 $|\sigma_{yy}| = 20\text{ MPa}$ 下方，故**前置阶段完全无法破岩（$2L = 0.040\text{ m}$）**；反观本文两相模型，在定排量注入条件下，毛管门槛与相渗阻滞虽将 **CO₂ 物质本身**牢牢阻挡在裂缝与极窄缝壁内（图 5b 第一排右列），却因增大渗流阻力在缝内憋出高达 **$23.80\text{ MPa}$ 的平顶高压**（较单相高出 **$+5.33\text{ MPa}$**）并压开 $0.470\text{ m}$ 长缝，继而依托基质中近不可压缩的**原生孔隙水**（压缩系数仅为 CO₂ 的 $1/35$，水压扩散系数 $D_w \approx 0.011\text{ m}^2/\text{s}$）将高压波迅速向外传导，使垂直裂缝法向剖面 $y = 0.00, 0.10, 0.25\text{ m}$ 处的孔压分别达 **$23.80, 21.65, 18.75\text{ MPa}$**，全面高于单相模型的 **$18.47, 15.63, 15.17\text{ MPa}$**。切换单相水后（图 5a 第四排与底排 c），单相模型因完全丢失前置气体记忆，在 $t = 40\text{ s}$ 需维持更高缝内净压（$\Delta p_{\max} = 8.17\text{ MPa}, p_{FR} = 23.17\text{ MPa}$）以纯水推缝，而本文模型受缝尖可压缩 CO₂ 气垫缓冲，缝内超压平稳维持在 $6.91\text{ MPa}$（$p_{FR} = 21.91\text{ MPa}$）。
2. **传统两相流模型（Rev BC, Liu 2025）的三重物理失真（Gap 2 实证，图 5b）**：
   * **失真一：张开裂缝内出现非物理高含水（图 5b 第一排左列 vs. 右列）**——在 $t = 20\text{ s}$ 纯 CO₂ 压裂结束时刻，传统两相模型虽按立方定律提高了裂缝绝对渗透率，却仍在张开裂缝内强行沿用致密基质的 $0.3\text{ MPa}$ 高毛管门槛与强非线性相渗，导致正在被纯 CO₂ 撑开的 $0.530\text{ m}$ 裂缝内部 CO₂ 饱和度竟然仅有 **$0.35$**（即错误预测 $65\%$ 的裂缝空间仍被水占据），且前置初期破裂压力被高估至 **$30.66\text{ MPa}$**（较本文 $29.64\text{ MPa}$ 高出 **$1.02\text{ MPa}$**）；而本文双区模型在张开裂缝内平滑切换至弱毛管自由槽流（$p_{b,f} = 5\text{ kPa}$），清晰呈现出**深红高饱和（$S_{\mathrm{CO}_2,\max} = 0.97$）的纯 CO₂ 充气裂缝**与锐利的基质毛管壁面。
   * **失真二：切水后丢失缝尖 CO₂ 气垫并严重高估最终缝长（图 4b/e、图 5a 底排 c 与图 5b 第二排）**——切换水主压裂后，传统可逆 BC 模型中的 CO₂ 被水迅速冲稀（$t = 40\text{ s}$ 缝尖 $S_{\mathrm{CO}_2}$ 跌至 **$0.115$**，图 5b 第二排左列一片淡蓝），几乎由不可压缩水直接推缝（图 5a 底排 c 蓝线孔压平台高达 $22.79\text{ MPa}$），从而**非物理地高估了最终缝长 $+25.7\%$（$0.880\text{ m}$ vs. 本文 $0.700\text{ m}$）与缝体积 $+51.0\%$（$80.88$ vs. $53.58\text{ mm}^2$）**；而本文模型完整捕捉到**高饱和缝尖 CO₂ 气垫（$S_{\mathrm{CO}_2,\mathrm{tip}} = 0.903$，图 5b 第二排右列深红缝尖）**因高压缩性吸收后续注水能量而引起的**气垫缓冲止裂效应**（$2L$ 稳定于 $0.700\text{ m}$），与现场观测到的“前置 CO₂ 过早造长缝消耗后续水压能量”现象高度一致。
   * **失真三：缝壁滤失与残余气阻带预测失真（图 4f 与图 5b 第三、四排）**——传统可逆两相模型在裂缝内强行施加基质高毛管门槛，致使前置 CO₂ 大量向缝壁基质无效扩散滤失（图 4f 蓝线近壁面 $S_{\mathrm{CO}_2}$ 持续攀升至 $0.16$），且切水后无法形成不可逆残余气阻（$S_{C,t} \equiv 0$）；而本文双区滞后模型将 CO₂ 高度约束在张开裂缝内部（缝壁滤失稳定在 $\sim 0.04$），并在切水反驱阶段于缝壁形成对称的**残余气阻带（$S_{C,t,\max} = 0.22$）与局域水相相渗 $k_{rL}$ 骤降屏蔽区**。

![图 4 CO2 前置破裂工况下三类模型（传统单相流 vs 传统两相流 Rev BC vs 本文模型）的 6 联定量演化曲线对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_3m_curves.png)

![图 5a CO2 前置破裂工况下三类模型的真实相场、等效孔压超压场（t = 20 s 与 40 s）及一维轴向/法向孔隙压力剖面曲线对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_3m_pressure_and_d.png)

![图 5b 传统两相流（Rev BC, Liu 2025）与本文双区滞后模型的 CO2 饱和度、水相相对渗透率及缝壁残余气阻分布对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_2ph_saturation_contours.png)

---

### 4.2 前置 CO₂ 注入量（前置时长 $t_{\mathrm{sw}}$）的两阶段影响分析

前置注入量是现场 CO₂ 前置压裂设计中最直接的可控参数。本节保持**亚起裂增能前置排量** $Q_{\mathrm{CO}_2} = 1.0\times 10^{-5}\text{ m}^2/\text{s}$ 与温差 $\Delta T = 40\text{ K}$ 不变，采用**两阶段控制变量设计**：**阶段一**先注入不同前置量的 CO₂（$t_{\mathrm{sw}} = 0, 5, 10, 20, 30\text{ s}$，对应前置注入量 $V_{\mathrm{CO}_2} = 0, 0.5, 1.0, 2.0, 3.0\times 10^{-4}\text{ m}^2$，且所有工况共用完全一致的前置时间步长以确保前置段响应严格重合）；**阶段二**切换水相后，全部工况均以相同排量 $Q_w = 3.0\times 10^{-5}\text{ m}^2/\text{s}$ 注入**完全相同的 $20\text{ s}$ 主压裂水**（等注水量 $V_w = 6.0\times 10^{-4}\text{ m}^2$，总时长分别为 $20, 25, 30, 40, 50\text{ s}$）。定量汇总与两阶段曲线、云图分别见表 3 与图 6a–6c。

**表 3 不同前置 CO₂ 注入量（阶段一）+ 等水量主压裂（阶段二）定量对比**

| 前置时长 $t_{\mathrm{sw}}$ [s] | 前置量 $V_{\mathrm{CO}_2}$ [$10^{-4}\text{ m}^2$] | 阶段一末压 $p(t_{\mathrm{sw}})$ [MPa] | 破裂压力 $p_{\mathrm{peak}}$ [MPa] | 阶段二末缝长 $2L$ [m] | 峰值净缝宽 $w_{\max}$ [mm] | 峰值缝体积 $V_{f,\max}$ [mm²] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$（纯水基准） | $0.0$ | $15.00$ | $30.64$ | $0.610$ | $0.0914$ | $45.44$ |
| $5$ | $0.5$ | $24.34$ | $29.72$ | $0.680$ | $0.0960$ | $52.10$ |
| $10$ | $1.0$ | $25.16$ | $29.57$ | $0.730$ | $0.1006$ | $58.38$ |
| **$20$（最优窗口）** | **$2.0$** | **$26.57$** | **$29.17$** | **$0.823$** | **$0.1084$** | **$70.25$（峰值）** |
| $30$ | $3.0$ | $27.43$ | $28.73$ | $0.857$ | $0.1071$ | $68.72$ |

结合两阶段演化曲线（图 6a [fig_42_tsw_curves.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_42_tsw_curves.png)）、阶段一末期云图（图 6b [fig_42_tsw_stage1_contours.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_42_tsw_stage1_contours.png)）与阶段二末期云图（图 6c [fig_42_tsw_stage2_contours.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_42_tsw_stage2_contours.png)），可清晰揭示前置 CO₂ 注入量的阶段性作用规律与最优工艺窗口：
1. **阶段一（前置 CO₂ 亚起裂增能与近井浸润，图 6a–b）**：在共享前置时段内，各工况井底压力曲线严格重合（$t \le 5\text{ s}$ 最大偏差为 $0.000\text{ Pa}$），由于处于亚起裂排量，阶段一末期均未发生破岩（$2L = 0.040\text{ m}$）。但随着 $t_{\mathrm{sw}}$ 由 $5\text{ s}$ 增至 $30\text{ s}$，井周**等效孔压超压晕持续膨胀强化**（$\Delta p_{\max}$ 由 $9.34\text{ MPa}$ 升至 $12.43\text{ MPa}$，井底预压达 $27.43\text{ MPa}$），且**井周 CO₂ 浸润带**与低温冷却区同步外扩，为阶段二起裂做好了充分的应力与渗流预处理。
2. **阶段二（等水量主压裂降破压与造缝响应，图 6a/c）**：切换等量水主压裂后，破裂压力随前置量由 $30.64\text{ MPa}$ 单调降至 $28.73\text{ MPa}$（最大降幅 **$1.91\text{ MPa}$**），且起裂时刻大幅提前；阶段二末期云图（图 6c）清晰呈现随前置量增长而逐步加长的裂缝（$0.610 \to 0.680 \to 0.730 \to 0.823 \to 0.857\text{ m}$）及被水相推至两侧缝尖的高饱和 CO₂ 气垫（$S_{\mathrm{CO}_2,\mathrm{tip}} \approx 0.64\text{–}0.71$）。
3. **造缝综合效率在 $t_{\mathrm{sw}} = 20\text{ s}$（$V_{\mathrm{CO}_2} = 2.0\times 10^{-4}\text{ m}^2$）处达到最优窗口**：在 $t_{\mathrm{sw}} \in [0, 20\text{ s}]$ 区间内，最终缝长迅速提升 **$+34.9\%$（$0.610 \to 0.823\text{ m}$）**，峰值净缝宽与峰值缝体积分别攀升至 **$0.1084\text{ mm}$** 与 **$70.25\text{ mm}^2$（$+54.6\%$）**；而继续将 CO₂ 用量增加 $50\%$ 至 $t_{\mathrm{sw}} = 30\text{ s}$ 后，缝长边际增益骤降至仅 $+4.1\%$（$0.857\text{ m}$），且受缝内过量可压缩 CO₂ 缓冲与孔压略降（$\Delta p_{\max}: 7.82 \to 7.50\text{ MPa}$）影响，峰值缝宽与缝体积反而小幅回落（$70.25 \to 68.72\text{ mm}^2$）。因此，以综合造缝体积与单方 CO₂ 增效最大化为准则，$t_{\mathrm{sw}} = 20\text{ s}$ 为最优前置注入量窗口。

![图 6a 不同前置 CO2 注入量的全过程两阶段压力/缝长曲线与拐点规律](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_42_tsw_curves.png)

![图 6b 阶段一末期（t = t_sw，切水前）不同前置 CO2 注入量的相场、孔压超压、CO2 饱和度与温降云图](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_42_tsw_stage1_contours.png)

![图 6c 阶段二末期（t = t_sw + 20 s，注完等量主压裂水后）不同前置 CO2 注入量的相场、孔压超压、CO2 饱和度与温降云图](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_42_tsw_stage2_contours.png)

---

### 4.3 前置 CO₂ 注入排量（$Q_{\mathrm{CO}_2}$）的影响与非单调峰值机制

本节保持前置时长 $t_{\mathrm{sw}} = 20\text{ s}$ 与温差 $\Delta T = 40\text{ K}$ 不变，对比低排量（$0.5\times 10^{-5}\text{ m}^2/\text{s}$）、中等亚起裂排量（$1.0\times 10^{-5}\text{ m}^2/\text{s}$）与高排量（$2.0\times 10^{-5}\text{ m}^2/\text{s}$）三组前置排量工况（表 4 与图 7 [fig_43_Qco2.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_43_Qco2.png)），揭示了极具工程警示价值的**非单调峰值现象**。

**表 4 前置 CO₂ 注入排量 $Q_{\mathrm{CO}_2}$ 对起裂模式与造缝效率的影响**

| 前置排量 $Q_{\mathrm{CO}_2}$ [$\text{m}^2/\text{s}$] | 前置末态特征（$t=20\text{ s}$） | 破裂压力 $p_{\mathrm{peak}}$ [MPa] | 最终缝长 $2L$ [m] | 峰值缝体积 $V_{f,\max}$ [mm²] |
| :---: | :--- | :---: | :---: | :---: |
| $0.5\times 10^{-5}$（低排量） | 未起裂（$p=21.70\text{ MPa}, 2L=0.040\text{ m}$） | $29.63$ | $0.700$ | $55.62$ |
| **$1.0\times 10^{-5}$（最优亚起裂）** | **亚起裂充分增能（$p=26.65\text{ MPa}, 2L=0.040\text{ m}$）** | **$29.20$** | **$0.823$** | **$69.87$** |
| $2.0\times 10^{-5}$（过排量） | **提前起裂（$t=4\text{ s}$ 破岩，$2L=0.470\text{ m}$）** | $29.60$ | **$0.700$** | **$55.00$** |

如图 7 所示，最终裂缝长度与峰值缝体积均并非随 $Q_{\mathrm{CO}_2}$ 单调增长，而是在 **$Q_{\mathrm{CO}_2} = 1.0\times 10^{-5}\text{ m}^2/\text{s}$** 处呈现显著峰值；将排量翻倍至 $2.0\times 10^{-5}\text{ m}^2/\text{s}$ 后，最终缝长反而**大幅回落 $14.9\%$（由 $0.823\text{ m}$ 跌至 $0.700\text{ m}$）**，缝体积缩水 $21.3\%$（$69.87 \to 55.00\text{ mm}^2$）。其深层物理机制可由图 7(a)–(d) 清晰阐明：

1. **低排量区间（$0.5\times 10^{-5}\text{ m}^2/\text{s}$）——增能与缝壁气阻不足**：前置末压仅升至 $21.70\text{ MPa}$，近缝壁面 CO₂ 饱和度仅发育至 $0.050$（图 7d 蓝线），气阻防滤失屏障薄弱，导致后续水主压裂增缝幅度有限（$0.700\text{ m}$）。
2. **过排量区间（$2.0\times 10^{-5}\text{ m}^2/\text{s}$）——提前起裂与“可压缩气柱能量耗散”**：高排量使 CO₂ 在前置第 $4\text{–}6\text{ s}$ 即突破破裂压力（$29.60\text{ MPa}$，图 7a 绿线）并诱发**提前起裂**，至 $t = 20\text{ s}$ 切水前已造出长达 $0.470\text{ m}$ 的充气裂缝（图 7b 绿线）。这带来了双重负面后果：其一，CO₂ 顺着过早张开的长缝快速前窜稀释，未能集中在近井壁面形成致密气阻带（图 7d 绿线，$S_{C,\mathrm{wall}}$ 仅 $0.074$，不足最优排量工况 $0.160$ 的一半）；其二，切换主压裂水后，注入的水力能量并非高效转化为缝尖破岩驱动力，而是大量耗散于**压缩和驱替这条 $0.470\text{ m}$ 长缝内的高压缩性 CO₂ 气柱**，致使井底净压徘徊在 $22.6\text{–}23.2\text{ MPa}$ 低位，裂缝在 $t = 26\text{ s}$ 即早早停滞在 $0.700\text{ m}$ 且缝体积出现回落（图 7c 绿线）。
3. **最优亚起裂增能原则**：唯有将前置排量控制在“**低于地层起裂排量、又足以充分憋压渗滤**”的亚起裂窗口内（本文为 $1.0\times 10^{-5}\text{ m}^2/\text{s}$），才能同步实现高预增能、厚实缝壁气阻带与主压裂零能量浪费，从而使造缝效率达到最优。这一机理直接解释了近期致密砂岩研究中“不当 CO₂ 前置工况消耗后续注水能量反而降低缝长”的工程现象。

![图 7 前置 CO2 注入排量对井底压力、全过程缝长、缝体积与近缝壁面气阻带的影响（揭示过排量提前起裂耗散机制）](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_43_Qco2.png)

---

### 4.4 注入温差（$\Delta T$）的双重增效机制

深层储层温度较高（本文 $T_r = 353.15\text{ K}$），注入低温液态/超临界 CO₂ 与冷水会产生显著冷冲击效应。本节对比 $\Delta T = 0\text{ K}$（等温）、$20\text{ K}$、$40\text{ K}$ 与 $60\text{ K}$ 四组温差工况（表 5 与图 8 [fig_44_dT.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_44_dT.png)）。

**表 5 注入温差 $\Delta T = T_r - T_{\mathrm{inj}}$ 对前置增能与裂缝扩展的影响**

| 注入温差 $\Delta T$ [K] | 前置末压 $p(20\text{ s})$ [MPa] | 破裂压力 $p_{\mathrm{peak}}$ [MPa] | 最终缝长 $2L$ [m] | 峰值缝体积 $V_{f,\max}$ [mm²] |
| :---: | :---: | :---: | :---: | :---: |
| $0$（等温） | $24.11$ | $29.24$ | $0.750$ | $61.57$ |
| $20$ | $25.50$ | $29.17$ | $0.790$ | $65.82$ |
| $40$（基准） | $26.65$ | $29.20$ | $0.823$ | $69.87$ |
| **$60$（强冷冲击）** | **$27.56$** | **$28.23$** | **$0.838$** | **$73.44$** |

图 8 清晰揭示了增大注入温差在 CO₂ 前置压裂中的**“热力学收缩 + 流体物性增密增黏”双重增效机制**：
1. **力学层面——热收缩降低缝尖有效压应力**：在 $20\text{ s}$ 亚起裂前置窗口内，低温 CO₂ 对近缝岩石形成充分冷却，产生显著拉向热应变（$-3\beta_s K_{\mathrm{dr}}\Delta T$ 削弱原生 $-20\text{ MPa}$ 垂直压应力），使裂缝在更低压力下提前张开并加速扩展——$\Delta T = 60\text{ K}$ 时切水仅 $0.5\text{ s}$ 即在 $28.23\text{ MPa}$ 起裂，较纯水降破压 **$2.41\text{ MPa}$**，主压裂最终缝长由等温的 $0.750\text{ m}$ 增至 **$0.838\text{ m}$（$+11.7\%$）**，缝体积由 $61.57\text{ mm}^2$ 增至 **$73.44\text{ mm}^2$（$+19.3\%$）**。
2. **流体物性层面——低温增密增黏强化前置憋压**：得益于本文耦合的 PR-EOS 变密度与 Fenghour–Vesovic 变黏度模型，温差由 $0\text{ K}$ 增至 $60\text{ K}$ 时，低温 CO₂ 向高密度类液态超临界区移动（密度翻倍以上、动态黏度升高近 $3$ 倍），有效降低了前置阶段的基质滤失速率，将 $t = 20\text{ s}$ 井底预增能压力由 $24.11\text{ MPa}$ 大幅抬升至 **$27.56\text{ MPa}$（$+3.45\text{ MPa}$）**（图 8a/d），为阶段二主压裂提供了更高的初始静水能量基底。

![图 8 注入温差对井底压力、缝长、缝体积与前置增能的双重增效作用](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_44_dT.png)

---

### 4.5 储层毛管滞后强度（Land 系数 $C_L$）对缝壁气阻与初期起裂的调控

不同岩性储层（如致密砂岩、碳酸盐岩与页岩）的孔喉结构纵横比差异极大，其非润湿相毛管滞后强度由 Land 系数 $C_L$ 表征（$C_L$ 越小，切水反驱时的残余气阻上限 $S_{C,t}^{\max} = 1/(1+C_L)$ 越高）。本节对比强滞后（$C_L = 0.8$）、中等滞后（$C_L = 1.5$）、弱滞后（$C_L = 3.5$）与无滞后可逆极限（$C_L \to \infty$）四组工况（表 6 与图 9 [fig_45_CL.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_45_CL.png)）。

**表 6 Land 毛管滞后系数 $C_L$ 对起裂初期扩展速度与缝壁气阻的影响**

| Land 滞后强度 | 破裂压力 $p_{\mathrm{peak}}$ [MPa] | 切水 $2\text{ s}$ 初期缝长 $2L(t_w=2\text{ s})$ [m] | 最终缝长 $2L$ [m] | 峰值缝体积 $V_{f,\max}$ [mm²] |
| :--- | :---: | :---: | :---: | :---: |
| 强滞后（$C_L = 0.8$） | $29.05$ | **$0.280$** | $0.823$ | $70.18$ |
| 中等滞后（$C_L = 1.5$） | $29.20$ | $0.260$ | $0.823$ | $69.87$ |
| 弱滞后（$C_L = 3.5$） | $28.79$ | $0.220$ | $0.811$ | $69.67$ |
| 无滞后（可逆极限） | $29.12$ | **$0.130$** | $0.823$ | $70.33$ |

图 9 清晰区分了毛管滞后气阻在裂缝扩展**前期与后期**的差异化作用：
1. **显著加速切水初期起裂与扩展（$t_w \in [0, 8\text{ s}]$）**：图 9(a) 放大了切换水相后前 $8\text{ s}$ 的裂缝长度曲线，结合图 9(c) 井底压力演化可见，强滞后储层（$C_L = 0.8$）因近缝残余气阻滞降低了前置滤失、在前置末期憋出更高静压（$27.21\text{ MPa}$），使切水后 $t_w = 2\text{ s}$ 缝长迅速推进至 **$0.280\text{ m}$**，是无滞后可逆工况（$0.130\text{ m}$）的 **$2.15$ 倍**！
2. **中后期向新鲜基质延伸后趋于收敛（$t_w > 10\text{ s}$）**：随着主裂缝冲出近井 CO₂ 浸润区、继续向远端未侵入的新鲜含水基质延伸（图 9b），四组曲线的最终缝长与缝体积逐渐趋同，说明近井缝壁毛管滞后气阻的核心力学贡献精准集中在**前置憋压增能、切水起裂与近井加速造缝阶段**。

![图 9 Land 毛管滞后系数对切水初期起裂速度、全过程缝长与井底压力演化的影响](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_45_CL.png)

---

### 4.6 多场耦合增效机制定量解耦与工程启示

为严格厘清 CO₂ 前置压裂中 **（a）热冲击收缩**、**（b）前置孔压增能** 与 **（c）裂缝–基质毛管分异与滞后气阻** 三大物理机制的各自贡献，本节构建了 6 组控制变量因子剥离算例（表 7 与图 10 [fig_46_decoupling.png](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_46_decoupling.png)）。

**表 7 六工况多场耦合机制因子剥离定量对比**

| 编号 | 工况 | 热冲击 $\Delta T$ | 前置增能 | 双区毛管+滞后 | $p_{\mathrm{peak}}$ [MPa] | $2L$ [m] | $V_{f,\max}$ [mm²] |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 等温纯水（Iso Water） | ✗ | ✗ | ✗ | $30.65$ | $0.610$ | $45.45$ |
| 2 | 冷水纯水（Cold Water） | ✓ | ✗ | ✗ | $30.64$ | $0.610$ | $45.44$ |
| 3 | 等温可逆前置（Iso Pre RevBC） | ✗ | ✓ | ✗ | $30.34$ | $0.760$ | $62.31$ |
| 4 | 等温完整前置（Iso Pre Full） | ✗ | ✓ | ✓ | $29.24$ | $0.750$ | $61.57$ |
| 5 | 冷可逆前置（Cold Pre RevBC） | ✓ | ✓ | ✗ | $29.85$ | $0.811$ | $69.96$ |
| 6 | **冷完整前置（Cold Pre Full）** | ✓ | ✓ | ✓ | **$29.20$** | **$0.823$** | **$69.87$** |

从表 7 与图 10 可提炼出三项核心耦合机理结论：

1. **热冲击效应必须由 CO₂ 前置滞留窗口“解锁”（强热–流协同）**：对比工况 1 与 2 可见，在快节奏纯水压裂中，冷水在不到 $2\text{ s}$ 内即憋压起裂，岩石来不及发生有效热传导冷却，因此 $\Delta T = 40\text{ K}$ 单独引起的破压降幅仅 $0.01\text{ MPa}$、缝长增益为 **$0.000\text{ m}$**；而一旦引入 $20\text{ s}$ CO₂ 前置窗口（对比工况 4 与 6），充分的传热滞留时间叠加冷 CO₂ 增密增黏效应，使 $\Delta T = 40\text{ K}$ 额外贡献了 **$+0.073\text{ m}$ 的缝长增益（占总增缝量 $0.213\text{ m}$ 的 $34.3\%$）** 与 $+8.30\text{ mm}^2$ 的缝体积增益。
2. **双区毛管分异与滞后效应主导破裂压力降低**：以等温纯水（$30.65\text{ MPa}$）为绝对基准，完整冷前置压裂总计降破压 **$1.45\text{ MPa}$**。对比工况 1 → 3 → 4 可见，等温条件下传统可逆前置仅降破压 $0.31\text{ MPa}$（$21.4\%$），而加入裂缝–基质毛管分异与 Land 滞后后破压骤降 **$1.10\text{ MPa}$（占总降幅 $75.9\%$）**；即便在非等温条件下（工况 5 → 6），本文两相本构依然贡献了 **$0.65\text{ MPa}$（$44.8\%$）** 的额外破压降幅，并消除了传统可逆模型在注入初期的虚假憋压。
3. **造缝增益的多机制分工协同**：在总增缝量 $+0.213\text{ m}$（$+34.9\%$）中，**前置孔压预增能**贡献约 $65.7\%$（$+0.140\text{ m}$），**前置解锁的热收缩协同效应**贡献约 $34.3\%$（$+0.073\text{ m}$）；而**双区毛管分异与 Land 滞后气阻**在降低破裂压力、倍增切水初期起裂速度（$+115\%$）以及真实维持缝尖 CO₂ 气垫（$0.634$ vs $0.064$）方面发挥着不可替代的决定性作用。

![图 10 六工况多场耦合机制定量解耦对比](file:///D:/PHD/2.博士/9.模型/CO2%20pre-fracture%20propagation/CO2_TH2M_PF/paper1_TH2M_PF/fig_46_decoupling.png)

> **局限性与后续展望**：本研究聚焦于均质储层单主缝尺度下的多相毛管分异与驱替–吸吮滞后耦合机理，尚未考虑 CO₂ 在水相中的溶解传质、近缝尖气液相变以及多条天然裂缝/层理弱面下的非对称转向与分叉。后续工作将把本套验证完备的改进 TH²M 相场求解器拓展至全场非对称网格与含多属性离散天然裂缝网络（DFN），深入揭示 CO₂ 前置压裂诱发远程多点起裂与复杂缝网沟通的动力学机理。

---

## 5. 结论

本文建立并验证了考虑裂缝–基质空间毛管分异、驱替–吸吮毛管滞后与真实 CO₂ 变物性的非等温 TH²M 变分相场模型，系统揭示了 CO₂ 前置压裂的多相流–固–热耦合机理，主要结论如下：

1. **模型可靠性**：采用变分一致 Miehe 谱分解受压不退化本构、各向异性 Poiseuille 裂缝渗透率张量与零漂移 $C^1$ Land 滞后扫描曲线，彻底消除了高地应力下的裂面穿透负开度与远场质量漂移；模型在 McWhorter 一维两相流（$L_2 = 0.0018\text{–}0.0022$）和 KGD 韧性主导水力压裂解析基准上均获得高精度验证。
2. **传统单相流与传统可逆两相模型的显著局限**：在致密储层真实高毛管门槛（$p_{b,m}=0.3\text{ MPa}$）下的 CO₂ 前置破裂工况中，传统单相流模型因忽略两相相渗阻滞，前置末期井底孔压仅升至 $18.47\text{ MPa}$（较本文 $23.80\text{ MPa}$ 低 $5.33\text{ MPa}$）且全程无法破岩，并在切水瞬间丢失前置 CO₂ 记忆；传统空间统一可逆 BC 两相模型则在张开裂缝内产生非物理高含水（纯 CO₂ 裂缝内 $S_{\mathrm{CO}_2}$ 仅 $0.35$ vs 本文 $0.97$）、高估破裂压力 $+1.02\text{ MPa}$，切水后丢失缝尖“CO₂ 气垫”（$0.115$ vs 本文 $0.903$）而高估最终缝长 $+25.7\%$，且无法刻画缝壁气阻防滤失效应。
3. **CO₂ 前置压裂的综合增效**：在等水主压裂注入量下，低温 CO₂ 前置压裂（$t_{\mathrm{sw}} = 20\text{ s}, \Delta T = 40\text{ K}$）克服了纯水破压高缝短和纯 CO₂ 稳压难缝窄的双重缺陷，使破裂压力较纯水降低 $1.44\text{ MPa}$，最终缝长增加 $34.9\%$（$0.823\text{ m}$）、裂缝体积增加 $53.8\%$（$69.87\text{ mm}^2$）。
4. **最优工艺窗口与过排量耗散机制**：在亚起裂增能前置模式下，前置注入量在 $t_{\mathrm{sw}} = 20\text{ s}$（$V_{\mathrm{CO}_2} = 2.0\times 10^{-4}\text{ m}^2$）处达到峰值缝体积（$70.25\text{ mm}^2$）与造缝效率拐点；前置排量呈显著非单调规律——超过亚起裂排量（如 $2.0\times 10^{-5}\text{ m}^2/\text{s}$）会诱发前置提前造缝，导致后续主压裂水能量大量耗散于压缩与驱替缝内可压缩 CO₂ 柱，最终缝长反而较最优排量（$1.0\times 10^{-5}\text{ m}^2/\text{s}$）缩短 $14.9\%$。
5. **多场耦合增效分工**：快节奏纯水压裂中热收缩效应几乎失效，而 CO₂ 前置滞留窗口充分解锁了冷冲击协同效应（贡献 $34.3\%$ 的总增缝量）；前置增能主导缝长增长（$65.7\%$），而裂缝–基质毛管分异与驱替–吸吮滞后则主导了破裂压力降低、缝壁气阻防滤失及缝尖气垫维持。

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
11. Heider, Y., Sun, W., 2020. A phase field framework for capillary-induced fracture in unsaturated porous media. *Comput. Methods Appl. Mech. Engrg.* 359, 112647.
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
