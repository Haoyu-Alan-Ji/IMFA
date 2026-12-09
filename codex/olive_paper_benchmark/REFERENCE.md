# 原论文 Olive benchmark 的复现口径

参照 Murphy、Viroli 与 Gormley (2020) 的 Section 3.1 和 Tables 1–3。Table 2 的原生 IMIFA 报告 G=4、Q=(6,3,6,2)，主评价是与 **3 个 Area** 的 ARI。Table 3 给出 Southern Italy 全部 323 份油样同组，Sardinia 全部 98 份油样同组，Northern Italy 151 份油样分为 103 和 48。9 Region 仅作描述。论文同时给出了将北部细分后的四类标签结果；它不是主评价。[论文正式版](https://doi.org/10.1214/19-BA1179) · [全文及 Tables 1–3](https://mural.maynoothuniversity.ie/id/eprint/15557/1/KM-Infinite-Mixtures-2020.pdf)

## 原文、复算与软件版本

- 论文参考文献指明 IMIFA 2.1.0。同版本 vignette 的原生模型调用使用 Olive 数据、默认参数和 50,000 次迭代。原作者另外保留了包括 572 个 MAP 标签的编辑版后验对象。该对象可以逐项核验已发表结果，和在本机运行一条新链分开记录。[原始源包](https://cran.r-project.org/src/contrib/Archive/IMIFA/IMIFA_2.1.0.tar.gz)
- 本轮的独立原生链沿用这版设置，并以当前 2.2.0 显式映射参数另运行一条；二者使用同一盲数据及预先固定的 R、Rfast 种子 700。原文与历史 vignette 都未给出参考链完整 RNG 状态。R 版本为 4.5.1，依赖为本机版本；原始硬件和依赖快照不可据此还原。这些链检验统计结果能否重现，不要求逐抽样轨迹与作者相同。
- 前一轮使用的项目四模型 QMD 在软件清理复现和分辨率研究中仍是该实验的输入记录。其 6,000 次链、G_init=7、原生 Q_init=3、κ=0 与原论文有实质差异。原生 Olive 论文对照统一以本文列出的原作者规格为准。
- 主比较采用各包的无监督代表分区，原生按 modal G 对齐抽样后逐样本取后验众数。论文所谓 MAP 是该包的这一输出。作者对象记录在报告阶段传入 Area 标签用于排列成分与外部评价。这里所有输入分区均不含地理标签，结果同时保留原序和对齐信息。重排不改变任何 ARI。原生 Q 按报告簇匹配后比较，RS 的有效 q 另述。

## 参数怎样对应

| 项目 | 论文与历史原生包 | 原生 2.2.0 | 当前 RS 对应规格 |
|---|---|---|---|
| 观测与预处理 | Olive，572×8；八种脂肪酸全样本中心化、单位样本标准差 | 从原数据取八个数值列，再由原包中心化、缩放 | 相同数据与缩放；地理字段只用于事后打分 |
| 迭代 | 50,000 次，前 10,000 次预热，间隔 2，保留 20,000 次 | `n.iters=50000,burnin=10000,thinning=2` | 按用户最终决定执行 `n_iter=10000,burn=2000,thin=2`，保留 4,000 次。采样预算有意不同 |
| 均值 | 标准化后先验中心 0，精度 φ=.01，方差 100 | `prec.mu=.01` | `mu_sd=10`，此处接口接受标准差 |
| 独特方差 | 各组、各变量独立的 IG(2.5, βⱼ)，Olive 用 βⱼ=1.5/(S⁻¹)ⱼⱼ，S 是标准化后的样本协方差 | `psi.alpha=2.5`、`uni.type=uni.prior="unconstrained"`，让包计算 βⱼ。论文表中的 β₀=3 是备用构造；显式传入会触发另一分支 | 既有共享随机率 bⱼ∼Gamma(38,2)，ψⱼg∣bⱼ∼IG(20,bⱼ)。This component has no one-to-one parameter mapping. |
| MGP | 局部 Gamma(3,2)，第一列 Gamma(2.1,1)，后续 Gamma(3.1,1)，组层 Gamma(3,2)；shape/rate | `phi.hyper=c(3,2)`，`alpha.d1/beta.d1=2.1/1`，`alpha.d2/beta.d2=3.1/1`，`sigma.hyper=c(3,2)`，使用原版无截断的后列先验 | 同名角色共享 shape/rate；RS 的后列增量截断在 1 以上，另有全局尺度 ω 与 row gate，沿用 RS 层级 |
| 因子维度 | 原生自适应，工作上限 6；各簇可在此范围增减列；G 条件下报告各簇的因子数众数 | `range.Q=6,adapt=TRUE`；超出上限的提议会截回 6 | 已验证 Olive 用 K=3 个载荷列，按选行后的谱规则计算有效 q。另做一次 K=6 容量对照。有效 q 按 RS 的谱规则解释 |
| 混合与 slice | 从 25 组起始，截断保护上限 50，独立 slice，ρ=.75 | `range.G=25,trunc.G=50,ind.slice=TRUE,rho=.75` | `G_init=25,G_max=50,slice_rho=.75`，占据 G 仍由抽样产生 |
| 初始分配 | 标准化的八维数据上用 mclust 基于高斯模型的层次聚类；25 组 | 原生 `z.init="hc"`，核对实际入链标签 | 直接传入同一无监督 HC 标签；RS 的谱载荷起点仍按既有 pooled 设置 |
| PYP | §2.6 写 Gamma 作用于 α+d，shape/rate=2/4；d 的先验是 0 点质量 .5 与 Beta(1,1) 各半 | `alpha.hyper=c(2,4),d.hyper=c(1,1),kappa=.5`，两者均学习；本机入口初值 α=1、d=0 | 学习 α、d；同样的 2/4、1/1、κ=.5 与本机原生初值。RS 对正 α 本身给 Gamma；d>0 时与原生参数化不相同 |
| 行门、阈值及谱判据 | 原生没有精确的行零约束 | 原生 MGP 连续收缩 | 沿用已验证的 Group-ReLU、全局随机阈值、slab 和 PIP=.5 的报告口径 |

原生更新 α 时以 α+d 计算 Gamma 密度，d>0 时建议区间允许 α>−d；更新 d 的程序以 spike/slab 和分区项构造接受比，未单独加一项随 d 变化的 Gamma(α+d) 密度。RS 更新正 α 时对 α 本身计算 Gamma 密度。共享先验参数的数值不等同于共享完整的联合分布或转移核。两条原生新链都从实现出发，不对原包作修补。[2.1.0 的公式与更新](https://github.com/cran/IMIFA/blob/2.1.0/R/FullConditionals.R) · [原生 2.2.0 源码](https://github.com/cran/IMIFA/tree/2.2.0/R) · [RS 实际更新](../../R/rs_imifa_mcmc.R)

## 本轮采用的研究口径

原生 Olive 的外部参照是原论文在三个 Area 上的结果。RS 保持 learned PYP 为主规格。历史模拟中已观察到的高维过度拆簇继续作为局限。按用户后续决定，论文原生 IMIFA 使用 50,000 次迭代，当前 RS 使用 10,000 次迭代；两者同为 20% 预热、间隔 2，实际保留量分别为 20,000 与 4,000。它们能在同一经验 benchmark 上比较，耗时不能解释成等预算的速度比。固定三组的有限 MIFA 属另一项研究问题，未纳入本轮无限混合模型比较。
