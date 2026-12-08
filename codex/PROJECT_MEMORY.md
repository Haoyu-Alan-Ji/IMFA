# Project Memory

> IMFA / RS-IMIFA — migration snapshot, 2026-12-07. 本文件是研究记忆而非代码版本证明。证据标签：[U] 用户明确陈述或决策；[R] 历史对话报告的实验结果（未重新运行或核对原始输出）；[L] 原始文献；[D] 数学推导或解释；[H] 待验证假设/建议。未标明版本的实现均须与仓库核对。

## 1. Project Overview

本项目由高维 Bayesian model-based clustering 出发，在 Murphy, Viroli & Gormley (2020) 的 Infinite Mixtures of Infinite Factor Analysers (IMIFA) 基础上发展 row-sparse feature selection。研究与 UMN Thierry Chekouo Tekougang 合作。长期目标是联合学习分区、簇内潜在因子维度及簇特异性相关变量，而不是先聚类再对固定结果筛变量。

核心问题是如何同时处理三个不同的结构：未知簇数 G、簇内因子数 q_g、变量行支持 S_g。连续 MGP 收缩不等于精确变量选择；变量相关性、均值差异与协方差差异都可能提供分簇信息。项目目前最主要的障碍已经从构造稀疏先验转为高维联合后验的稳定探索。不能把高训练 ARI、单链稳定或漂亮的 PIP 当成联合模型成功的充分证据。

## 2. Research Evolution

### 2.1 原始 IMIFA 与因子维度选择（2026 年初至 3 月）

最初探索如何替换 MGP 的簇内因子数选择机制。3 月 19 日用户明确区分这一目标与 feature selection；MIFA/IMIFA 是未知 q 的目标模型，MFA/IMFA 是固定 q 对照。曾提出 cumulative spike-and-slab / CUSP，用有序列活动状态替代 MGP+AGS。没有证据表明该方案成为当前主线。随后研究重心转向观测变量行稀疏。

### 2.2 Post-hoc row sparsity（4–6 月）

在原始 IMIFA 拟合后，使用 `Rsparse_imifa`、`fs_RS`、`Rsparse()` 做 spike-and-slab 行选择。该方法条件于固定 `zMAP` 和 `q_g`，原始 loadings/uniquenesses 作为初值。它能解释已得到的簇，但不能让选择反过来影响分区。

[R] 4 月 olive oil 早期结果：8 个变量，六簇大小 (196,42,98,61,48,127)，q=(6,3,3,4,2,6)；选择数为 (8,6,5,6,7,8)。与 IMIFA 原生 relevance/communality 的比较只能反映一致性，不能作为真实支持恢复的证明。不同簇的比较结果不一致，进一步促使使用有已知支持的模拟。

### 2.3 从后处理转向联合 Group-ReLU 模型（5–7 月，FS4–FS7）

[U] 5 月提出潜变量阈值表达 $\beta_j=H_\lambda(V_j)G_t(U_j)$，及 group activation：$x_{ij}=\mu_{0j}+s_{jg}(a_{jg}+\lambda_{jg}^\top\eta_i)+\epsilon_{ijg}$。用户认为全局阈值的表达与学习是当时最有价值的思想，组结构与聚类的联系最有潜力；曾考虑从近世代数的群结构寻找数学基础，但未形成定理。不要把该灵感描述为已完成理论。

6 月明确要求 feature indicator 进入 allocation likelihood，且在均值分离的模拟中必须同时处理均值和 loading。有限固定 G/q 的 sparse MFA、未知 q、未知 G 是诊断层级，而不是要求最终模型退化为有限模型。

[U] FS6 曾因错误 simulation 设计付出代价：仅移动截距的所谓循序渐进实验没有真正隔离目标机制，误导开发。后续必须从完整科学 DGP 出发，再通过明确控制条件隔离机制，不得用形式化的阶段安排替代有识别力的实验。

7 月发展 truncated hierarchical MGP slab、cluster/global threshold 模式及 ESS.GIBBS。出现不同种子下某个簇没有潜变量的问题；q=0 在模型中合法，但在真 q>0 的模拟中可能代表信号未恢复，不能直接认定为代码 bug。

### 2.4 FS8：因子数、初始化、门控与 warmup（7–8 月）

[R] 原始 IMIFA 在真标签初始化下 ARI 仍仅 .244–.380；quadratic initialization 下最佳 MIFA ARI .438。决定保留 IMIFA 作为 baseline，而不把其分区作为 `z_init` 或 ARI gate。固定 q 对照显示 q 过估计有害但不是唯一原因。详细数值见第 5 节。

[U] 代码基线应为优化后的 494 行模型，而非旧 1251 行 `group_sparse_mifa`。探索 sigmoid annealing 与 warmup 后保留 warmup、拒绝 annealing（历史报告）；warmup 仅冻结 allocation。此结论是该实验版本的决策，不是普遍否定退火。

### 2.5 高维 nuisance 与大规模审计（11 月）

研究转向解释 RS-IMIFA 极端不稳定的根本原因：新增无信息变量为何破坏分区？11 月 11 日前后曾实现 learned residual pooling/NIG、mean-collapsed allocation 及组合核；随后 Astra 对 R0 与 V2–V7 进行较广泛审计。用户 11 月 14 日明确指出绕了很大一圈仍未解决不稳定性。

11 月 15 日形成新的研究取舍：保留 cluster-local Group-ReLU 模型和先验，不采用跨簇共享作为主线；接受 V6 为后续探索基线，优先后验耦合 C 与有限跨模态探索 B，暂缓 A（后验偏好错误分区）。这不是 V6 已验证成功的声明。

### 2.6 Olive 实际数据比较（11 月 16–20 日）

原始 RS-IMIFA 在 olive 数据上的 region ARI 高于 area ARI，提示必须区分粗粒度地理区域与细粒度产区。11 月 20 日形成四模型 QMD 对照：RS-MIFA、RS-IMIFA、MIFA、IMIFA。该报告生成的历史记录晚于审计，但没有证据说明它解决了高维 mixing 问题。

## 3. Established Research Foundation

### 3.1 原始文献模型 [L]

Murphy, K., Viroli, C., & Gormley, I. C. (2020). Infinite Mixtures of Infinite Factor Analysers. Bayesian Analysis 15(3), 937–963. DOI: 10.1214/19-BA1179. 项目附有原文 PDF。重点为 §2.1–2.4、Table 1、§4。原文中 IMFA 指无限混合、有限因子；IMIFA 才是两者均无限。项目名称 IMFA 不应造成模型术语混淆。

$$x_i\mid z_i=g,\eta_i\sim N_p(\mu_g+\Lambda_g\eta_i,\Psi_g),\quad \eta_i\sim N(0,I_{q_g}),\quad \Psi_g=\operatorname{diag}(\psi_{jg}).$$

积分掉因子得到 $\Sigma_g=\Lambda_g\Lambda_g^\top+\Psi_g$。PYP stick breaking：

$$v_g\sim\operatorname{Beta}(1-d,\alpha+gd),\quad \pi_g=v_g\prod_{l<g}(1-v_l),\quad 0\le d<1,\ \alpha>-d.$$

$d=0$ 为 DP。独立 slice sampler 使用 $\xi_g=(1-\rho)\rho^{g-1}$，$u_i\mid z_i=g\sim U(0,\xi_g)$；allocation 的权重包含 $\pi_g/\xi_g$ 和 $1(u_i<\xi_g)$。不能把 slice-active components 与 occupied clusters 混同。原文 $\rho=.75$。

MGP shape-rate 参数化：

$$\lambda_{jkg}\mid\phi,\tau,\sigma\sim N(0,(\phi_{jkg}\tau_{kg}\sigma_g)^{-1}),\quad \tau_{kg}=\prod_{h=1}^k\delta_{hg}.$$

$$\phi_{jkg}\sim Ga(\nu_1,\nu_2),\quad \delta_{1g}\sim Ga(\alpha_1,\beta_1),\quad \delta_{hg}\sim Ga(\alpha_2,\beta_2),\ h\ge2.$$

原文 Table 1：均值 precision .01；uniqueness prior 的 (shape, ridge hyperparameter)=(2.5,3)；local (3,2)，first column (2.1,1)，later columns (3.1,1)，cluster shrinkage (3,2)；PYP concentration hyperprior (2,4)，discount spike-and-slab (1,1,.5)。这些不是当前 RS 模型默认值。原文 AGS adaptation probability $\exp(-.1-5\times10^{-5}t)$，零邻域 .1，冗余比例 $\lfloor .7p\rfloor/p$；允许 q=0。原文讨论小簇因子过多、PYP 簇数一致性问题，并提出额外全局 shrinkage 作为未来工作。

[D] $E(\delta^{-1})=\beta/(\alpha-1)$（shape>1），所以 later-column prior variance 在期望上递减要求 $\alpha_2>\beta_2+1$。这不保证每次 draw 都单调，也不保证 posterior q 正确。

### 3.2 Row-sparse 扩展的数学核心

历史 Group-ReLU 表达可写为 $D_g=\operatorname{diag}(s_{1g},\ldots,s_{pg})$，$x_i=\mu_0+D_g(a_g+B_g\eta_i)+\epsilon_{ig}$。由此推导：

$$m_g=\mu_0+D_ga_g,\qquad \Sigma_g=D_gB_gB_g^\top D_g+\Psi_g.$$

这是对历史公式的代数整理，并非对 V6 源代码的确认。$s_{jg}=0$ 时该行均值偏移和共同因子贡献均消失，但若 $\psi_{jg}$ 仍簇特异，该变量仍可能通过 residual variance 参与分簇。因此 row support 与全部判别信息并不天然等价。需要明确 selection estimand：均值/共同因子活动，还是全部簇判别相关性。

7 月历史 slab 版本：

$$b_{jkg}\mid\phi,\tau,\sigma,\omega\sim N(0,(\omega\phi_{jkg}\tau_{kg}\sigma_g)^{-1}).$$

$\omega$ 为额外全局 shrinkage；与共享 gate、共享 nuisance 或共享簇参数并非同一概念。11 月不跨簇共享的决策下是否仍保留该参数必须查代码，不能擅自合并不同版本。

### 3.3 后验汇总与识别

PIP 是活动事件的后验概率；若 gate 为连续 ReLU，活动事件应由其实际定义确定，不应把连续 gate 数值直接当 PIP。历史上讨论过 PIP 参与 relabel，但具体 assignment cost 和权重未恢复。标签交换与因子旋转是不同问题；PSM 对簇标签置换不变，适合先诊断分区。行支持在正交旋转下不变，但逐 loading 的解释通常不具此性质。

Post-hoc 输出约定（5 月）：feature-level `cluster`, `feature`, `p_inclusion`, `selected`, `mean_row_l2`；cluster summary `cluster`, `n_features`, `n_selected`, `mean_pip_selected`。不保留冗余 communality/row squared-sum 汇总列。此约定可能早于当前输出格式。

## 4. Current Research State

截至可恢复的最新记录，模型主线仍是 cluster-local RS-IMIFA；V6 是用户选择继续研究的审计分支，不是已证实稳定的最终 sampler。FS8 的 494 行实现是更早的代码基线，不能直接视为 V6。11 月 20 日四模型 olive QMD 是最新已知报告工作，未核对 Git commit。

主要困难：高维 nuisance overfitting、门控与因子/均值/分区的后验耦合、跨分区模态探索不足、q 自适应与精确行门控的冲突，以及如何判断是目标后验本身错误还是采样器未探索到目标。现有证据不足以宣布解决。

[R] 7 月长任务曾在约九小时后传输超时。用户要求保留 66 initialization-screening fits、small-model posterior validation、joint parent–child split diagnostics、已完成 independent-seed validation；检查长链进程、RDS/CSV、日志，优先完成 multichain partition R-hat/PSM 与 local vs pooled spectral initialization 独立验证。当前无法确认这些文件是否仍存在或后续是否完成；不得重跑已完成任务。

## 5. Ongoing Research Directions

### 5.1 分析实验报告：RS-IMIFA 不稳定性与 V6 主线（最高优先级）

#### Research Question

为什么高维 RS-IMIFA 在真实信号维数不变时仍会产生极端不稳定的分区？如何在不牺牲 cluster-local 独立稀疏结构的条件下，改善联合后验探索？

#### Motivation

若增加纯噪声变量就破坏 clustering，即使 feature selection 看似成功，联合模型也不能可靠用于高维数据。需要区分统计目标与计算问题，而非无休止调先验或更换初始化。

#### Current Understanding

11 月审计将问题区分为 A：后验本身偏好错误分区；B：不同分区模态之间探索不足；C：后验参数耦合。A/B/C 的完整原始定义未恢复，此处保留可确认的含义。用户选择先解决 C、有限探索 B，暂缓 A。

[R] R0 covariance-only DGP：oracle 增维最大 log-odds 变化 2.27e-13。说明在该受控真参数设置中，纯噪声不改变分类信息；不能推广为任何未知参数模型都不受维度影响。

[R] p=240 独立 nuisance 参数：训练 ARI=1，测试 ARI=.4904。独立测试对照：均值方差共享 .7664；仅共享均值 .6532；仅共享方差 .5305；均独立 .4904。支持 nuisance 参数估计导致过拟合的解释，但不意味着共享参数应成为最终模型。历史均值提议损失约 -.540541/维，235 维约 -127.0。

[D] 若两个簇在新增变量上有完全相同的条件密度且与信号部分独立，则新增变量的 likelihood ratio 为 1，log-odds 不变。若拟合中为每簇估计独立 nuisance 参数，则该抵消不再必然成立。许多弱惩罚累加可导致 proposal acceptance 指数级下降。

#### Proposed Approaches

审计版本映射（仅恢复部分，不补造缺失版本）：

| 版本 | 可恢复的核心创新 | 状态 |
|---|---|---|
| R0 | covariance-only DGP 与 oracle 对照 | 已报告诊断证据 |
| V2 | Gaussian collapse | 未建立可信多链分区一致性 |
| V3 | threshold interweaving / PGAS | 同上；完整 transition 未恢复 |
| V4–V5 | 未恢复具体对应关系 | 不推测 |
| V6 A | augmented tempering | 多链失败 |
| V6 C | global bridge | 一例 PSM 接近但主要单簇 |
| V7 | Count-DP / guided bridge / joint covariance | split–merge 接受率极低 |

11 月 11 日另有 learned residual pooling/NIG、mean-collapsed allocation 及组合核；与 V2–V7 的精确版本映射未知。NIG pooling 关闭旧 split–merge。局部正确性测试已报告完成，但不是完整 sampler 的全局正确性证明。

[H] 后续可从条件化与边缘化的差别、gate/score/loading 的联合几何、阈值坐标的可逆重参数化理解 C。任何新 transition 必须证明或检验其目标不变性。V6 的具体 bridge/tempering 目标、辅助变量和接受率公式需从报告或代码恢复后再推导；不应凭名字重建。

#### Latest Progress

[R] V2–V7 均未建立可信多链分区一致性。V6 A p60/data200：PSM RMS .4085，四链 G=3/3/3/3，FAIL；p60/data201：.5404，G=1/1/1/2，FAIL。V6 C p60/data201：PSM RMS .008335，但主要单簇，不能据此证明正确探索。V7 208 次仅一次反向 merge 接受；典型 split log MH≈-213.08，对应接受概率约 2.9e-93。不能把该典型值当所有提议的平均接受率。

[R] 11 月 11 日历史记录称正式 p150/p240 长链及 132 项实验尚未运行；后续审计是否覆盖其中部分未知。不要直接认定现在仍全部未运行，也不要直接重启。

#### Unresolved Issues

- A/B/C 的相对贡献尚未分离；一致的错误单簇可能是后验目标问题，也可能是共同陷入同一模态。
- V6 的确切目标密度、bridge 构造、温度路径、局部正确性验证及最新实现未恢复。
- V7 split 拒绝的各 log-MH 项分解、Count-DP 的精确含义与适用范围待原文核对。
- 是否存在能保留 cluster-local prior 且改善 C 的低复杂度 kernel？B 的有限探索能否提供真正的跨模态证据？

#### Research Continuation

[U] 保持 cluster-local Group-ReLU/模型/先验；不做跨簇共享、复杂 split–merge 或广泛先验调参；以 V6 为主线，先 C 后有限 B，暂缓 A；若 split–merge 持续拒绝则放弃。这里的优先级是研究决策，不是要求立即启动新计算。先恢复审计报告和 V6 实现，理解现有创新的数学机制及失败原因，再决定是否有必要进行小规模针对性验证。不要用单簇 PSM 一致性作为成功标准。

### 5.2 FS8：联合行稀疏、因子维度与门控

#### Research Question

精确行稀疏如何与 MGP/AGS、cluster allocation 以及 cluster-specific factor structure 共存？为什么部分簇无法恢复真因子和 active features？

#### Motivation

Post-hoc `Rsparse()` 不改变 z 或 q；联合模型必须让 gate 参与分簇，并保留均值与协方差的信号。原始 IMIFA 连续 shrinkage 不能直接实现精确行选择。

#### Current Understanding

[R] 历史模拟配置 n=50、p=60、q=(2,2,3)、active=5、loading strengths=(2,3,4)、psi=1、seed=200；n 是每簇还是总数需查 `simfun`。另有 `simfun1(n_g,p,q_g,cluster_id,active_features=1:5,mu_active,loading_strength=.5,psi=.5,feature_names=NULL,seed=NULL)` 片段。不能将这两套默认值混用。

[R] 固定 q=(2,2,3) ARI=.323–.354，高 q=.144，AGS=.231，oracle=.612。q 过估计有害但非唯一原因。exact row gate 与原 MIFA 列冗余判据不兼容：大量被 gate 关闭的行可能使有效列被误判冗余（机制解释，需核对实际判据）。collapsed MGP 仅降至约 (5,7,7)，加强先验约 (5,4,5)，未替换 494 行主模型。

[D] 若 AGS 对有效 loading 的全部 p 行计数，精确零行比例可能主导列冗余统计；若对未门控 slab 计数，又可能把未参与 likelihood 的参数视为活跃。如何定义有效因子仍是问题，不能把改分母当已验证解决方案。

#### Proposed Approaches

历史讨论包含 fixed-z/fixed-psi selection 诊断、固定 q 与 AGS 对照、SVD/谱初始化、default/threshold 模式、cluster/global threshold、ESS.GIBBS、sigmoid annealing。用户要求检验并拒绝不成立的假设，不依赖原始 IMIFA 分区初始化。保留原始模型作为 baseline。

#### Latest Progress

[R] warmup=350 使 ARI .2011→.2839；退火仅升至 .2974，却使 active PIP 恶化（C1 .8128→.1888，C3 .0896→.0248）。历史正式版本保留 warmup（仅冻结 allocation）而拒绝 sigmoid annealing。交付线索：`group_sparse_mifa_sigmoid.R`, `compare_indicator_sigmoid.R`, `SIGMOID_WARMUP_DIAGNOSIS.md`。这些文件未实际检查。

#### Unresolved Issues

当前 gate 函数精确定义、threshold prior/default、PIP relabel cost、MGP 参数与 q adaptation 逻辑、warmup 结束后的 kernel 是否与 V6 一致均需恢复。不能仅从 FS8 摘要断定当前版本。应区分真实 q=0 与误删因子；区分支持恢复、分区恢复、协方差恢复和 posterior mixing。

#### Research Continuation

FS8 的价值是保留模型设计及失败诊断，而非回到旧版重复调参。后续围绕 V6 的实际 gate 和 factor representation 重新连接这些问题。用户仍对全局阈值表达与 group structure 的数学潜力感兴趣；跨簇共享限制下，历史 global threshold 模式是否保留需确认，不能擅自启用。

### 5.3 Olive oil 四模型实际数据比较

#### Research Question

RS 模型与原始 MIFA/IMIFA 在真实数据中是否给出可解释的分区及簇特异变量选择？粗细两级真实标签下表现如何？

#### Motivation

原始论文 olive oil 有 572 样本、8 fatty acids、3 areas 和 9 regions；不同地理层级可能对应不同合理分区，不能只看 area ARI。原文 IMIFA G=4、area ARI=.94，进一步按北部细分的四类 ARI=.994（原文 Table 2–3，非本项目复现结果）。

#### Current Understanding

[U/R] 11 月 16 日原始 RS-IMIFA：area ARI=.4944、region ARI=.7922、modal G=10，G=10 占 85.2%，G=11 占 14.7%。与 4 月六簇 post-hoc 结果属于不同版本，不合并。

#### Proposed Approaches

四模型并列比较，固定簇数与自动簇数分开：RS-MIFA/MIFA 固定 9 components；RS-IMIFA/IMIFA 从 7 簇初始化并推断簇数。历史记录另有 K=3，含义待核对。旧超参数 `a_psi=20`, `bpsi_shape=38`, `bpsi_rate=2`，不能未经代码确认解释为原文参数或全项目默认。

#### Latest Progress

[R] 11 月 20 日已报告生成 `test/olive_four_models_visual_diagnostic.qmd`，包含文献背景、比较表、PCA、RS PIP heatmap、四模型最终分簇图。用户要求移除 split–merge、slice ceiling 及末尾 Interpretation 等诊断输出；报告开头说明 3 Areas/9 Regions 的意义。未取得四模型完整最终数值。

#### Unresolved Issues

QMD 是否实际完整运行、各模型的 seed/预处理/链长、固定 9 与 K=3 的关系、四模型最终 ARI/PIP 与 posterior uncertainty 尚未核对。真实数据无已知 feature support，不应以 PIP 热图证明选择正确。

#### Research Continuation

先核对报告及缓存结果；保留简洁的真实数据比较，不把它当成 V6 mixing 已解决的证据。若后续需要多链诊断，应作为科学验证与展示报告的不同任务处理。

## 6. Important Research Decisions

- 联合学习而非固定 zMAP/q 后处理；均值与 loading 均需纳入选择结构。[U]
- 区分列因子选择与行变量选择；MGP 连续收缩不等于 exact sparsity。[L/U]
- 不用失败的 IMIFA baseline 作为 z_init 或 ARI gate；保留其对照价值。[R/U]
- 保留 warmup，历史 sigmoid annealing 因 PIP 损害未采纳；不要无证据重复该实验。[R]
- V6 为研究基线，C/B 优先，A 暂缓；cluster-local 独立结构为当前硬约束，禁止擅自改为共享 nuisance 主模型。[U]
- split–merge 持续拒绝则放弃；不要因为提议复杂就认定创新有效。[U]
- 不把 q 过估计视为唯一病因，不把 PSM 接近或训练 ARI=1 当成功。[R/D]
- 不重复已完成实验；先查存档、进程和 checkpoint，再继续未完成工作。[U]
- simulation 必须从完整科学问题出发；仅移动截距的错误分阶段设计不得重演。[U]

## 7. User Research Preferences

Chat 用于开放数学讨论、理论探索、研究灵感、方法创新及结果解释；Codex 承担实现、实验与仓库维护。不要自动把每个数学讨论转成工程计划。允许保留未成熟的想法，明确其假设与潜在数学困难。

解释模型时不仅给公式，还要对应实际函数头参数、当前默认值、增减影响、代码路径和数值证据；未知默认值必须标未知。区分数学目标、实际 transition、实验表现。对于代码要求简洁可读、少 helper/安全函数、避免过度换行；以真实 494 行优化版本为历史基线而不是恢复旧 1251 行版本。不要为形式化的防御式编程牺牲核心逻辑。

实验设计应有可识别的机制对照、已知真值、独立 seed、训练/测试区分、多链分区诊断；优先检查已有结果而非盲目扩大网格。用户曾要求固定 z/psi 先隔离 selection，再研究联合 clustering。报告保留科学必要的表图和参数说明，删除无关冗余列及展示型诊断。论文式表达应接近用户自己的数学草稿，避免繁杂堆砌。

AI 可自主整理证据、推导条件分布、提出开放假设和诊断建议；改变模型目标、跨簇共享约束、采纳新主线、启动昂贵实验或重跑已完成实验需用户明确同意或已有授权。不得用 AI 建议替代用户决策。

## 8. Repository Reconciliation References

仓库 owner/name、branch、commit、实际目录尚未取得；以下均为历史搜索线索，不是已确认存在的文件清单。

| 线索 | 用途 |
|---|---|
| `RS_IMIFA_complete_research_audit.html` | 11 月 Astra 完整审计，优先恢复；Library 中找到约 72 MB 文件，但原始字节无法授权复制，本次未读取正文 |
| `group_sparse_mifa` | 历史模型名称；区分旧 1251 行与优化 494 行 |
| `group_sparse_mifa_sigmoid.R` | FS8 warmup/annealing 历史交付 |
| `compare_indicator_sigmoid.R` | 门控比较 |
| `SIGMOID_WARMUP_DIAGNOSIS.md` | FS8 诊断报告 |
| `test/olive_four_models_visual_diagnostic.qmd` | 11 月 20 日四模型报告 |
| `Rsparse()`, `Rsparse_imifa`, `fs_RS` | 早期 post-hoc 选择 |
| `simfun1`, `dominant_true_for_est_cluster`, `eval_support` | 模拟、真簇匹配、支持评价线索 |
| `factorControl()`, `Gibbs_MIFA.R`, `Gibbs_IMIFA.R`, `FullConditionals.R` | 3 月 CUSP 提案涉及的原始包接口；不是已实现 CUSP 的证据 |
| R0, V2–V7, V6 A, V6 C | 审计实验名称 |
| 66 initialization-screening fits, small-model posterior validation, joint parent–child split diagnostics | 7 月 checkpoint 结果检索关键词 |
| local vs pooled spectral initialization, partition R-hat/PSM, p150/p240, 132 experiments | 未完成或状态待核对的实验线索 |

建议 Codex 先读取实际仓库状态、Git log、研究文档（如存在 `research/PROJECT.md`, `THEORY.md`, `STATE.md`, `ONGOING.md`, `DECISIONS.md`, `REPORT.md`），定位上述文件、RDS/CSV/log 与 V6 sampler，核对公式和参数默认值；确认当前 branch/commit 后更新本文件的版本信息。历史环境中的长链 R 进程不能假设仍存在。不要因找不到旧路径而自动重跑。

## 9. Knowledge Gaps and Migration Notes

本次依据：项目上下文中的 FS4–FS7 摘录、7 月 checkpoint 请求、历史记忆检索返回的 FS8 与 11 月审计摘要/用户决策，以及完整可读的 Murphy et al. (2020) 原文。原文用于确认基线模型，不用于填补自研实现。

指定 Ongoing Chat「分析实验报告」已恢复关键审计数值、V2/V3/V6/V7 名称和 11 月 15 日用户决策，但未获得完整聊天逐字记录。指定 FS8 已恢复 post-hoc→联合模型、494 行版本、q 诊断、warmup/annealing、olive 四模型等多段摘要，未获得完整原始聊天。部分检索结果将不同日期归入 FS8，本文按实际内容与日期组织，不宣称精确聊天归属。

审计 HTML 已找到准确文件名，但检索返回的是嵌入式编码片段，原始字节 materialization 被拒绝，故未直接读取正文；所有审计数值均标为历史报告 [R]，未独立复核。V4/V5、V6 完整公式、FS1–FS3 细节、最新代码与实验文件、PIP relabel 算法、完整四模型结果仍是重要缺口。其他项目的 RAT/flow、临床预测、farm 等检索结果已排除，避免混入。

迁移后优先恢复审计 HTML 或其纯文本版本、FS8 原始聊天关键段落和真实 Git repository。若新证据与本文冲突，以用户确认和实际版本化证据为准，保留冲突来源。本文未执行任何新实验、未修改仓库、未确定最终研究方案，也未包含凭据或受限原始数据。
