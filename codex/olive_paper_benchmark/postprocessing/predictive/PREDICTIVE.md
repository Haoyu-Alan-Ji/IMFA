# 微簇的无标签预测与合并收益

父组按八种脂肪酸的联合密度选自 C1–C7。使用 K=6、G=9 的 2,934 个保留 draw；输入文件只含脂肪酸、RS 估计分区和数值后验字段。不读取 Area、Region、作者分区或目标簇数。所有预测值都在拟合所用的油样上评估，因此描述已有分布的相容性，不能视为留出预测或 Bayes factor。

| 候选 | 联合密度最高的大组 | 父组相对本组的平均 log 密度差 | 矩匹配后总 Δ | 微簇／父组贡献 | 所有 572 个样本原混合的 Δ |
|---|---:|---:|---:|---:|---:|
| C8，样本 299、307 | C6 | −16.09 | −23.43 | −17.94 / −5.49 | −22.30 |
| C9，样本 522 | C7 | −26.15 | −32.35 | −7.91 / −24.44 | −32.07 |

各把 C8 或 C9 并入七个大组的 14 个方案，局部收益均为负。C8 的两份油在首选诊断方案下各损失 10.14 和 7.79 nats，C9 单份油损失 7.91。C8→C5 的局部 Δ=−23.55，与 C8→C6 接近；忽略变量相关且仅聚合八个真实边际预测时，C5 成为 C8 最接近的大组，因此 C6 作为唯一化学父组的证据也有限。C9 的各预测定义均将 C7 排在大组首位。以上三个样本在所有 2,934 次条件抽样中都分给了各自原簇。保持两个微簇为 unresolved small components；单项与联合重标可以作为冻结后的诊断分区。此处理不赋予微簇独立科学亚群的含义。

**主得分。** 用对齐后的后验均值 μ̄_g、Σ̄_g 计算八维高斯 log 密度；对候选所有样本取平均。权重 π̄_g 先在每个 draw 的已占据簇中归一再取后验均值。每一对 g、h 的原局部分布是两成分条件混合，u=π̄_g/(π̄_g+π̄_h)。合并分布用一份高斯保留该混合的前两阶矩：μ*=uμ_g+(1−u)μ_h，Σ*=uΣ_g+(1−u)Σ_h+u(1−u)(μ_g−μ_h)(μ_g−μ_h)ᵀ。Δ 等于参考分区内 g∪h 各观测合并后与原混合 log 密度之差的总和，单位为 nats。另算对所有样本保留其余七个成分与全部原权重的整体混合变化。单纯重标而完整保留两份混合密度会使似然恒等，本项比较检验把它们解释成一个高斯父组的代价。

**后验不确定性。** 公共原始拟合返回各 draw 的 μ、ψ、载荷行范数、权重及谱，完整对齐的协方差由内核逐次累加为 Σ̄ 后即未导出；最终 Λ 不是逐 draw Λ。各维边际方差 v_jgb=ψ_jgb+‖Λ_jgb‖² 可逐次精确重建，因此单变量正态密度可精确逐 draw 平均。八个边际 log 得分之和是复合评分，未计入变量依赖。多元敏感性采用真实 μ_b、v_b、π_b，固定 R_g=cor(Σ̄_g)，设 Σ̃_gb=diag(√v_gb) R_g diag(√v_gb)。对每个 draw 分别矩匹配，并先逐观测在保留 draw 上平均密度，再取 log。此相关矩阵近似不能当作完整多元 posterior predictive。两次总 Δ 分别 −24.19、−20.71；六个有 modal-G 抽样的时间块内，范围分别为 [−24.68,−23.04]、[−28.48,−15.42]。它们是同链分段敏感性，不能充当独立区间。

### 文件与复算

以下均用 Rscript --vanilla；全部计算均为读取既有拟合的后处理。

```text
Rscript --vanilla prepare_predictive.R <olive_start.rds> <full_K6_checkpoint.rds> predictive_inputs.rds
Rscript --vanilla score_posterior_mean.R predictive_inputs.rds <output-dir>
Rscript --vanilla score_saved_draws.R predictive_inputs.rds <output-dir>
Rscript --vanilla freeze_choices.R <output-dir>
```

如已有 `predictive_inputs.rds`，从第二条开始。协方差在原实现 `R/rs_imifa.R` 的约 740–755 行计算并跨 draw 平均；约 947–995 行是返回对象。`R/rs_imifa_mcmc.R` 的约 834–855 行记录占据簇的行门、ψ、μ 与行范数。输入构建脚本独立验证每个维度重建的 v 后验均值与 Σ̄ 对角一致、μ 均值与原摘要一致、每 draw 权重和等于 1。

`parent_choices.csv` 为冻结的判断。`posterior_mean_parent_scores.csv` 与 `saved_draw_parent_scores.csv` 各有 2×9 行，含原组、另一个微簇及七个大组。`posterior_mean_merge_gains.csv` 为完整 14 项比较。`saved_draw_merge_gains.csv` 增加了时间块和半链。`*_pointwise.csv` 保存每对方案在候选和父组观测上的逐点损失。`exact_univariate_predictives.csv` 保留各小簇样本在九个成分下的八个真实边际 log 预测。

