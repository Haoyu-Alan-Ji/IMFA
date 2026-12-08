# 研究状态 · 2026-12-07

## Git 与本地版本

项目主工作树及文档交付位置为 `E:/positron/IMFA`。文档交付前该工作树干净，`main` 和本地记录的 `origin/main` 均指向 `4dac05f`（2026-12-07，`codex clean`）。`origin` 的 fetch/push URL 均为 `https://github.com/Haoyu-Alan-Ji/IMFA.git`，核验使用本地 Git 引用。首次核验用的是 `C:/Users/Alan/.codex/worktrees/0351/IMFA` 的 detached `48a0325ba3850a5f84eea7ea1c1c7c8d79bdb9a3`（2026-11-11，`ultra`）；当时 E 盘两份模型改动、研究记忆、Phase 1 与 Olive 产物尚未提交，现已在 `4dac05f` 入库。下文提到的主工作树路径均相对 `E:/positron/IMFA`。

| 版本或来源 | 与当前研究的关系 |
|---|---|
| `4b6213b`（03-31），`bde63ee`（03-06） | 早期行筛选与 MGP compression 诊断，两个旧 Olive RDS 在 `bde63ee` 入库。 |
| `56cc12d`（08-02），`0aef594`（09-14） | 从早期 post-hoc 和 sparse MFA 到固定 G 的 group-sparse MIFA 以及 PYP 实现。Git 历史保有 `R/RS.R`、`R/group_sparse_mifa.R`、`R/group_sparse_imifa.R` 和相关 notebook。 |
| `48a0325`（11-11） | 提交版为 PYP second-round 后端，曾用的单文件路径已拆成 `R/rs_imifa.R`、`R/rs_imifa_mcmc.R`。研究包 `baseline_attached` 中三份 R 源与主工作树 Phase 1 的 `original/` 三份字节相同；按 Git 换行规范比较，均分别对应该提交的 wrapper、backend 和 DGP。 |
| `4dac05f` 的 `R/rs_imifa*.R` | 两份文件分别与 `RS_IMIFA_OLIVE_4way/` 对应源文件一致。在同一入口新增 `mixture = "PYP"/"finite"` 和 `group_sparse_mifa()` 别名。有限支路以 `G` 固定候选组件数，支持 Dirichlet 更新或固定等权，停用 PYP slice 与 PYP 专用 moves；occupied G 可小于候选数。默认 uniqueness 改为 `(3,4,2)`，`test/olive_four_models.qmd` 显式覆盖成 `(20,38,2)`。 |
| 主工作树 `RS_IMIFA_Phase1_V6/` | 从 `original/` 的 second-round 基础独立延伸，含 augmented tempering A、Cstar 和本地修改。原始 Astra V6 checkpoint 压缩包未找到。A 的本地代码已改为积分掉 `eta` 的四项换温 MH 比，接收后在新温度下重抽 `eta`；README 仍描述 complete-data swap。现有 RDS 的实际执行源码缺少可核对指纹。`SOURCE_MANIFEST.tsv` 的 backend、runner 与当前文件不匹配，`run_phase1.R` 当前禁用保存和恢复。 |

## `48a0325` 的基础模型与代码核对

详细模型及历史推导沿用 [方法整合文档](../file/RS_IMIFA_methods_integrated.qmd) 的 Current model 和 Stage 6。已静态核对下列模型与转移，另用 R 4.5.1 解析了当前三份 R 源及主工作树对应模型和 Phase 1 的 `R/` 源。保存的局部检查与本次静态核对的范围均有限，全局不变性、数值正确性和混合仍需各自的证据。

| 模型部分 | 在 `48a0325` 中的含义与定位 |
|---|---|
| 观测与精确行稀疏 | $x_i=\mu_g+\Lambda_g\eta_i+\epsilon_{ig}$，$\Lambda_g=D_gB_g$，$D_{g,jj}=(\alpha_{jg}-t)_+$。$\Sigma_g=\Lambda_g\Lambda_g^\top+\operatorname{diag}(\psi_g)$。gate 为零精确关闭 loading 行，`mu[,g]` 和 `psi[,g]` 仍为簇特定，分配似然能从二者获得信息。历史 $\mu_0+D_ga_g$ 的均值门仍未接入。见 [初始化](../RS_IMIFA_Phase1_V6/original/rs_imifa.R#L213)、[行更新和均值更新](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L204)、[allocation](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L394)。 |
| 阈值与 MGP | `t = threshold_mean + threshold_sd * threshold_z`，默认 `(1.28,0.5)`，各簇行激活局部、阈值全局。坐标 ESS 从积分掉该 slab 行的似然更新激活量，接着重抽 slab。slab precision 为 $\omega\sigma_g\phi_{jkg}\tau_{kg}$，$\tau_{kg}=\prod_{h\le k}\delta_{hg}$，$h\ge2$ 的增量截断在 1 以上；active rows 用于学习 shrinkage。返回阈值和全局 `omega`，还有按变量共享的 `psi_rate` 超参数。簇内 atom 的独立结构需在给定共同超参数的意义下说明。见 [默认值](../RS_IMIFA_Phase1_V6/original/rs_imifa.R#L92)与[收缩和阈值更新](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L236)。 |
| PYP 与 slice | $v_g\sim\operatorname{Beta}(1-d,a+gd)$，利用独立 slice 前缀和 $\pi_g/\xi_g$ 加权的 MFA 边缘似然。`G_max` 是索引上限，slice 前缀和 occupied G 为不同计量；默认 `a=.5,d=.1,rho=.75`，学习 a/d 的超先验分别为 `c(2,4)` 和 `c(1,1)`，`kappa=0`。默认开启 indexed label moves、empty-label moves 和单侧 split–merge。后者边缘化 sticks、分数及子簇局部精度，保留父 atom 并为子簇提议参数。见 [stick/slice](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L129)、[indexed moves](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L434)、[split–merge](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L532)。 |
| 因子维度 | `K` 固定于链开始（默认 `round(3*log(p))`，限制在 `p-1`、`N-1`）。对 $\Psi_g^{-1/2}\Lambda_g$ 的奇异值平方先取 `> rank_abs`（1.5），再取累计有效能量达到 `rank_prop`（.99）的最小阶数；无保留值时 q=0。这里的 q 是逐抽样的谱有效维度，AGS/CUSP 不在该转移中。见 [谱统计](../RS_IMIFA_Phase1_V6/original/rs_imifa_mcmc.R#L820)。 |
| 标签与汇总 | modal-G draws 建 PSM 并选 Dahl 代表分区，Hungarian 分配使用与参考分区的样本重叠；PIP 没进入 relabel cost。PIP 是保留的 modal-G、该簇占据且已对齐抽样中 `alpha > threshold` 的比例，默认 `>= .5` 选中。同时保留 G、q、行范数和协方差汇总。见 [relabel](../RS_IMIFA_Phase1_V6/original/rs_imifa.R#L5)、[条件汇总](../RS_IMIFA_Phase1_V6/original/rs_imifa.R#L487)、[行表](../RS_IMIFA_Phase1_V6/original/rs_imifa.R#L617)。 |

Uniqueness 使用 $\psi_{jg}\mid b_j\sim\operatorname{InvGamma}(a_\psi,b_j)$ 和 $b_j\sim\operatorname{Gamma}(b_{\rm shape},b_{\rm rate})$（shape–rate），`48a0325` 默认 `(20,38,2)`。初始化默认 HC、投影和 pooled spectral；这里的 pooled spectral 共享初始化信息。wrapper 允许注入 `mcmc_backend` 和 `ess_sampler`。该基础版函数头没有 FS8 的 `warmup`、sigmoid 或 cluster/global threshold 开关。

## 实验脚本与已有结果

整合实验 notebook 的 setup 仍硬编码旧 `second_round/group_sparse_imifa.R` 和 `pilot_sparse_imifa_simulation.R`，两文件在当前工作树均缺。其默认 `selected_case: none` 仍会进入 setup，因此现存 QMD 可读作配置和结果档案，直接渲染缺源文件。两个 `test/` 手工 QMD 的 `source()` 已指向拆分后的三份 `R/` 文件。

- [DGP](../R/simfun.R) 的 `simfun_study()` 默认每簇 `n=50`（默认总计 150）、`p=60`、`q=(2,3,4)`、前 5 行、loading strengths `(2,4,6)`、`psi=1`、seed 200。兼容入口 `simfun()` 的 q 和 strengths 分别为 `(2,2,3)`、`(2,3,4)`，与记忆中 FS8 的一套配置吻合。Study DGP 为零均值，嵌套实验从一个 p240 master 取列前缀。真值用于评价，`test_sparse_imifa_simulation()` 提供可选的原生 IMIFA 对照。
- [整合实验 notebook](../file/RS_IMIFA_tests_integrated.qmd) 保存默认用例、同初始 z 的 kernel 对照、PYP 灵敏度、谱初始化、开簇和原生基线等入口。末尾的历史表报告第二轮 73 行比较及失败案例，包括 p60/G10 的 ARI `.316`、延长链 `.366`，以及旧 `p150/p240` stress 的 ARI 约 `0`。当前工作树未见这些表对应的完整原始 checkpoint/CSV；已有历史记录足以定位，无法据此清点逐条原始链。[手工消融](../test/rs_imifa_failed_case_ablation.qmd)覆盖 PYP、label、split；[参数试查](../test/sen_check.qmd)保留手工入口。[10 月报告](../file/RS_IMIFA_report.html) 有已渲染的 PYP 消融表和诊断图，强调单链 ARI、标量诊断和分区混合的区别。
- `RS_IMIFA_research.zip` 内的 `results/reference/` 有真实 CSV、日志和参考对象，`results/smoke/` 有 7 个成功短链的 CSV/RDS；`reports/` 含 nuisance 和先验几何图、模型与 kernel 推导、验证记录。`provenance/delivery_status.json` 记有 8 个参考测试、18 个高维 debug runs、4 个 raw-HC 高维 debug runs、7 个最终多进程 smoke；最终 smoke 的 cap-hit 为 `.70–1.00`。该交付包的 A–E 132 任务中正式执行 0 个。更晚审计的覆盖范围及部分正式长链的去向仍未知。[静态交付报告](../RS_IMIFA_research_report.html)由静态 Markdown/KaTeX 渲染；`provenance/report_render_check.json` 记录图和公式，没有 Quarto 实验执行。
- 同包 `results/reference/oracle_invariance.csv` 核实三 seed、七种维数的 oracle 最大 log-odds 误差 `2.274e-13`。在 p240、使用真训练分组与真信号块的 plug-in 诊断中，独立 nuisance 均值/方差的训练 ARI `1.0000`、测试 `0.4904`，仅共享均值 `0.6532`，仅共享方差 `0.5305`，两者共享 `0.7664`。`atom_mean_penalty.csv` 的 hierarchical beta 条件下，235 个 nuisance 维度均值通道的模拟平均 log gap `-127.216`，解析值 `-127.027`，独立记录于 `reports/07_diagnostic_results.md`。这些对照隔离 nuisance 机制，完整联合模型仍面临目标、初始化和混合等问题。
- [旧 Olive 拟合](../data/simIMIFA_olive.rds)可读为 `IMIFA`；[旧 Olive 后验汇总](../data/resIMIFA_olive.rds)为 `Results_IMIFA`，含六簇 `(196,42,98,61,48,127)`、`q=(6,3,3,4,2,6)`。它们对应早期原生模型。选中行数 `(8,6,5,6,7,8)` 来自历史记忆，本次未定位独立的 post-hoc 输出对象。
- 主工作树 `RS_IMIFA_Phase1_V6/results/` 的 `A_p20_d200_pilot_s700.rds` 和 `A_p60_d200_pilot_s700.rds` 均有同名 `_checkpoint.rds`，其 `done=600`、`b=70`。两条链均为 data seed 200、fit seed 700、`K=8/G_init=6/G_max=80`、`600/250/5`、8 个温度、`beta_min=.2`；p20 的 G=3/4/5 各 38/28/4 draws，p60 的 70 draws 均 G=3。两者分别有 24/210 和 10/210 次交换接受，roundtrips 均为 0。没有找到配套多独立链或 Cstar 输出；短链里的 G 只能描述占据数。

## Olive 四模型实证

主工作树 `test/olive_four_models.html` 含四模型结果、初始 PCA、RS PIP 热图和共享 PCA 空间上的最终分簇图。对应 `test/olive_four_models.qmd` 读取本地有限/PYP 改版，标准化 572×8 数据，`6000/2000/4`，seed 700，RS 的工作因子维数 `K=3`，原生模型启动 `range.Q=3`，有限模型 9 个候选组件，PYP 从 7 个组件开始，`G_max=80`。同数据和迭代预算下各模型仍有不同先验。主工作树 `RS_IMIFA_OLIVE_4way/olive_four_models.qmd` 则设无限模型 G_init=9、uniqueness `(3,4,2)`，应作为另一份配置看待。HTML 未附四模型原始 chains 或完整 source fingerprint。

| 模型 | 报告分区的 occupied G | 3-Area ARI | 9-Region ARI | 4-group ARI | Area purity |
|---|---:|---:|---:|---:|---:|
| RS-MIFA | 8 | .4920 | .6787 | .4836 | 1.0000 |
| MIFA | 9 | .3875 | .6836 | .4264 | .9983 |
| RS-IMIFA | 10 | .4944 | .7922 | .5390 | 1.0000 |
| IMIFA | 5 | .5965 | .7491 | .6440 | .9983 |

该次 RS-IMIFA 的组内 Area purity 与较低 Area ARI 同时出现，与较粗 Area 内存在多个分簇相容。RS-IMIFA 的 Region ARI 数值与原始记忆一致，历史占据频率 `85.2%/14.7%` 仍缺对应原始轨迹。主工作树 `file/RS_IMIFA_ASTRA_OLIVE_extended.qmd` 另有基于真实地理标签事后合并的诊断，与上述无监督结果分别解读。现有 Olive 证据来自单 seed，真实 feature support 未知。
