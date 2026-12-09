# 研究决策

## 当前方法名称与直接基线

当前论文研究 **Row-Sparse IMIFA** 在 mixture clustering 中学习簇特异性 loading 行支持。直接基线是 `IMIFA::mcmc_IMIFA(X, method="IMIFA", ...)`。稀疏边界以原生 IMIFA 的同数据、多链结果定义；协方差约束的比较仅在已确认的实用范围内开展。有限 MIFA 与有限 RS-MIFA 继续作为辅助证据。此前 p150/240 错误大簇中选对五个共享信号行的结果来自有限 RS-MIFA。论文分别评价行选择和分区恢复，采样器重构留给独立项目。[原生 IMIFA 稀疏边界](NATIVE_IMIFA_CEILING.md)

## 2026-12-08 · 此前记录的有限 MIFA 研究口径

在已有实现和软件包的 MIFA 方法基础上构造 Row-Sparse MIFA（RS-MIFA），使模型在 mixture clustering 的框架内为每个推断簇学习各自的 feature support。论文用已有模拟检验这一能力，以已有真实数据展示拟合出的簇特异性模式。此决定取代历史研究记忆中关于 V6 优先级和继续开发采样器的安排。

- **方法贡献。** 一个簇内行激活量控制完整的 loading row。令 $\Lambda_g=D_gB_g$，其中 $D_g=\operatorname{diag}(a_{1g},\ldots,a_{pg})$，$a_{jg}=(\alpha_{jg}-t)_+$。以 $\gamma_{jg}=\mathbf{1}\{a_{jg}>0\}$ 定义 $S_g=\{j:\gamma_{jg}=1\}$。各簇可得到不同的 $S_g$，因此可在拟合 mixture 时联合估计分区与簇特异性 loading 行支持。MGP slab 提供连续载荷收缩，谱统计量给出有效因子维度的后验汇总。该行门定义的是簇内共同因子结构的变量活动。
- **两类推断目标。** 对每个推断簇都可定义并估计支持，occupied $G$ 与模拟真值相等并非机制成立的条件。已知真支持的模拟用清楚的簇匹配规则报告逐簇 TPR、FPR、F1 和 PIP，另列 ARI、占据簇数及所需分区指标。出现合并、拆分或无法匹配的簇时，如实说明哪些真支持恢复量可解释。真实数据用来展示估计模式。
- **已有证据收束。** 从已完成的实验中选取可追溯的小组案例，优先选择真支持随簇变化的模拟、可比的原始 MIFA 对照，以及能同时报告选择与分区结果的案例。需要应用示例时使用已有 Olive 结果。原始 MIFA 的连续载荷收缩缺少对应的簇特异性行选择机制，其作用是说明 RS-MIFA 增加了何种能力。当前范围以现有数据和输出为限。
- **计算局限。** 高维 nuisance 场景中可能出现参数耦合和联合后验分区混合困难。V6、V7、tempering、bridge、Cstar 和 split–merge 保留为历史探索，只有直接关系到论文解释的结果才用于诊断、局限或补充材料。当前论文的工作限于模型说明和已有证据整理，采样器的新开发、验证与优化留给独立后续项目。高 ARI、正确占据簇数或稳定 PSM 均不能单独支持行支持恢复或高维混合的结论。
- **独立后续项目。** 本论文完成后，另立 MCMC/Gibbs inference 研究，处理高维场景的混合与计算稳定性。该项目可研究 allocation、折叠或边缘化更新、参数分块、提议和跨模态探索，包括 split–merge、tempering 与 bridging。

## 仍适用的研究与报告约定

| 决策 | 理由与适用范围 |
|---|---|
| 在 mixture 内估计行支持 | 固定 `zMAP/q` 后处理属于早期历史。当前 gate 作用在 loading 行，均值及残差方差仍可携带分簇信息。联合均值门控留在历史理论记录。 |
| 将行选择、列维度、协方差、分区和混合分别解释 | 连续 MGP shrinkage、谱维度和精确行零代表不同统计对象。q=0 在模型中合法，已知真 q>0 的模拟中须解释为何未恢复。 |
| 原生 IMIFA 为直接对照 | 报告混合类型、初始化、预算与输出摘要。有限 MIFA 原有证据按原模型名称引用。 |
| 保留 cluster-specific 行活动 | 簇各有 gate 状态。实现中的共同超参数与跨簇共用 nuisance atom 是两类参数安排。共享 nuisance 的存档数值用于机制对照。 |
| 区分 Olive 的地理标签与拟合结果 | Area、Region 和四组地理层级各有含义。真实标签引导的事后合并属于诊断。PIP 展示各簇拟合的行活动，真实支持未知。 |

历史 warmup、annealing 和采样器取舍保留在 [原始研究记忆](PROJECT_MEMORY.md) 与 [在研记录](ONGOING.md)。

## Olive 原论文对照与 RS 预算 · 2026-12-09

Olive 的原生 IMIFA 参照采用 Murphy、Viroli 与 Gormley 的论文设置和作者 572 个 MAP 标签。主指标为 3 个 Area 的 ARI，9 个 Region 描述更细的地理结构。原生历史版使用 50,000 次迭代。用户指定 RS-IMIFA 使用 10,000 次，保留原有行门、独特方差层级与 learned PYP。沿用 RS 工作列数 3 为主配置，参照论文 Olive 的工作上限 6 做一次单参数对照。历史固定 G=3 的分析归入有限 MIFA。本轮只比较由模型自行推断占据数的 IMIFA 与 RS-IMIFA。[原生复现与 RS 结果](OLIVE_PAPER_BENCHMARK.md)

## Olive 的科学分辨率 · 2026-12-09

按用户确定的口径，PIP 阈值只定义报告的行支持；父簇用拟合化学分布选择，Area、Region 及地理 Group4 在选择完成后才用于评价。整体 3、4、9 簇解释须同时得到预测相容性与现实结构支持。本轮保留原始 learned-PYP 分区，所有合并在仓库内标为反事实。[后处理证据](olive_paper_benchmark/POSTPROCESSING.md)
