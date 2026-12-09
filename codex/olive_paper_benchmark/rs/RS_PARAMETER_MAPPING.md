# Olive 原论文参数在当前 RS-IMIFA 中的对应关系

原论文给出 572 个样本、8 种脂肪酸，地理分层是 3 个 Area 和 9 个 Region。本表使用 Murphy、Viroli 与 Gormley (2020) 的模型公式、Table 1、Section 3.1 及同时期 IMIFA 2.1.0 的源码。Table 2 给出的 4 簇、维数 6/3/6/2、Area ARI 约 0.94，以及 α 和 d 的后验均值属于原作者结果。[原论文](https://doi.org/10.1214/19-BA1179) · [原版 R 包](https://cran.r-project.org/src/contrib/Archive/IMIFA/IMIFA_2.1.0.tar.gz)

| 项目 | 原论文与 2.1.0 | 当前 Olive RS-IMIFA |
|---|---|---|
| 数据 | 历史版剔除 2 个非数值地理标签，用样本均值和样本标准差变换 8 列 | 直接读原版初始化计算中的同一 572×8 矩阵。与 R 的 `scale` 最大差约 1.83×10⁻¹³。训练时 `truth=NULL` |
| 迭代 | 50,000 次，10,000 burn-in，thinning 2，20,000 个保留样本 | `n_iter=10000, burn=2000, thin=2`。用户指定的 RS 预算为 4,000 个保留样本。两种采样器消耗随机数的次序不同 |
| 均值 | μ_g∼N(全体样本均值, 100 I)，φ=.01 为精度 | 标准化后均值为数值精度内的零，`mu_sd=10`。RS 更新中先验精度确为 1/mu_sd² |
| Uniqueness | 各组各变量可有自己的 ψ_jg。IG(2.5,β_j)，β_j=1.5/(S⁻¹)_jj。Olive 的 S 可逆，β₀=3 只涉及备用 ridge 构造 | 各组各行也有各自的 ψ_jg，但共享随机 b_j∼Ga(38,2)，ψ_jg∣b_j∼IG(20,b_j)。这是已验证的 Olive 设定 `a_psi=20,bpsi_shape=38,bpsi_rate=2`。不同于裸函数的 3/4/2。**This component has no one-to-one parameter mapping.** |
| 元素与簇收缩 | φ_jkg∼Ga(3,2)，σ_g∼Ga(3,2)。2.1.0 的先验采样器接收原始 shape、rate，Gamma 参数不再除以二。条件分布中的平方项含 ½ | `nu1=3,nu2=2,rho1=3,rho2=2`。RS slab 精度为 ω σ_g φ_jkg τ_kg，多出的跨簇 ω∼Ga(3,2) 保留 `omega1=3,omega2=2` |
| 列收缩 | δ₁∼Ga(2.1,1)，δ_h∼Ga(3.1,1)，h≥2；τ_k 是连乘。历史与论文的后续 δ 支持整个正半轴 | `alpha1=2.1,beta1=1,alpha2=3.1,beta2=1`。原 RS 核对 h≥2 条件于 δ_h>1，故只有基础 shape/rate 和 δ₁ 可共享 |
| 因子数 | 历史初始 Q=6，AGS 在各簇加减列，最终按原生 posterior Q 显示；作者的 6/3/6/2 是结果 | 维持已验证的 Olive 固定工作列数 `K=3`。有效秩从白化载荷的奇异值平方中按 `rank_abs=1.5,rank_prop=.99` 计算，再取 conditional posterior mode。因此 RS 能报告的范围为 0–3。**This component has no one-to-one parameter mapping.** |
| PYP 与截断 | V_g∼Beta(1−d,α+gd)，独立 slice ξ_g=(1−ρ)ρ^{g−1}，ρ=.75；历史实现数值上限 50 | `mixture="PYP", slice_rho=.75,G_max=50`。这个上限会截去超出 50 的 slice 前缀；若成为限制，报告保留抽样的触界率与 posterior tail mass |
| α 与 d | (a,b)=(2,4)，d 的先验是 .5δ₀+.5Beta(1,1)。§2.6 规定 α+d∼Ga(2,4)，允许 α>−d；2.1.0 学习 α 的 MH 密度含 dgamma(α+d)。其单独的 d 更新以 partition 项及 spike/slab 项计算，代码中没有单列 dgamma(α+d) 项 | 两者均学习，`alpha_hyper=c(2,4),d_hyper=c(1,1),kappa=.5`。RS 使用独立 α∼Ga(2,4)，α>0。d=0 时两项吻合；d>0 时不同。不能称联合超先验相同。0.48/.01 不作输入 |
| 无监督初始分区 | 原版设置 G_init=25。用全部 8 个标准化变量运行 mclust 的 HC，VVV、VARS、minclus=25。原文未给作者 RNG 起始状态 | `G_init=25,z_init=z_start` 共享本次 2.1.0 的 HC 起点，已与完成的 2.1.0 原始链的 Z.init 逐样本核对，572/572 完全相同；训练 X 逐元素最大差为 0（shared_start_check.csv）。保留 `init_projection=TRUE,spectral_init="pooled"` 的原有载荷初始化。种子 700 的原版初始化在 Gibbs 前给 α=1、d=0，RS 采用同值 |
| 行选择与提案 | native 对载荷连续收缩，没有簇特异的精确零行指标 | RS 的 A_jg∼N(0,1)，T=1.28+0.5T₀，T₀∼N(0,1)，载荷为 max(A_jg−T,0)×slab，`pip_cut=.5`。沿用 Olive 入口原有 `label_moves=TRUE,empty_label_moves=TRUE,split_merge=TRUE`。不改变这个核或比较其它提案 |

2.1.0 的源位置为 `R/MainFunction.R:175, 231, 253, 266, 371, 405, 480, 554, 565, 862`，以及 `R/FullConditionals.R:66, 75, 189, 229, 290, 1475, 1502, 1630`。RS 依据提交 `50d38a9c739c3484d67d4774f2feb3b4e6a26c61` 中的 `R/rs_imifa.R:93, 170, 194, 216, 233, 502`、`R/rs_imifa_mcmc.R:152, 168, 180, 239, 261, 292, 322, 333, 844` 与既有 `test/olive_four_models.qmd`。固定 seed 700 是本次复核选择。原作者未发布原始 RNG 状态，历史 reduced RDA 也没有逐样本 HC 初始向量。

### 统计汇总

分区随抽样记录所有 572 份油样的归属。RS 代表分区使用原实现的 modal-G 条件 Dahl 代表抽样。通过最大重叠对齐各 draw 后，簇 PIP、有效秩、均值、协方差均以 modal-G 中该簇存在的样本计算。单链不同时段的 PIP 和成员重叠可反映链内稳定性。附地理交叉表可区分一个 Area 的进一步分裂与跨 Area 合并。Olive 没有真实的活跃脂肪酸标签。

### 本次 RS 计算预算

按本次用户确认，RS 使用 10,000 次迭代、2,000 次 burn-in、thinning 2 和 4,000 个保留抽样。原版 native 已用 50,000 次作独立复现。下次如需解释差异，应同时考虑两者的 Monte Carlo 预算与模型结构。主链 K=3、一次容量对照 K=6 的拟合时长见[实测汇总](../comparison.csv)。
