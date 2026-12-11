# RS-IMIFA 模拟拟合与复算

现有公共入口为 `R/rs_imifa.R` 的 `group_sparse_imifa`，采用 `R/rs_imifa_mcmc.R` 的原转移。主链为 seed 700，1,200 次迭代、400 次 burn-in、每 4 次保留一次，共 200 个后验抽样。B12、B60 和 B240 的第二条链在相同训练集、设置、确定性初值上使用 seed 1700。训练与预测直接使用 DGP 原尺度。所有链仅以 `X[train,]` 估计，训练和测试标签都不进入采样、初始化、重标号或预测。

主设定为 working K=8（公共入口自动限制至 min(p−1,n−1)，所以 A 的 p=6 实用 K=5）、起始5组、slice 上限80、ρ=.75。α 初值 .5、d 初值 .1，两个量均学习；α∼Ga(2,4)、d∼Beta(1,1)，κ=0。保留 label moves；本报告所有拟合均关闭 split–merge。初始化采用训练集投影上的模型式 HC，初始载荷用 pooled spectral。未投影 HC 对照共用载荷初始化。有限预算的单链适用于讨论方法行为；诊断表保留链间差异。

### 先验与工作列数

默认阈值 T∼N(1.28,.5²)，另检查均值 .8 和 1.8。单行边际激活概率为 Φ(−E[T]/√(1+Var(T)))，三者分别为 .1261、.2371、.0537。`prior_implications.R` 对共享阈值数值积分给出 p=12 时单组 0–12 条激活行的精确先验分布。MGP 后续乘子 δ_k∼Ga(a₂,1) 条件于 δ_k>1，弱/默认/强取 2.1/3.1/4.1；对应相邻列的条件平均方差比 E[1/δ] 约 .490/.390/.305。特异方差用 b_j∼Ga(B,2)，ψ_jg∣b_j∼IG(a,b_j)。弥散/默认/集中分别取 (a,B)=(8,14)/(20,38)/(40,78)。三者边际均值皆1，标准差 .500/.289/.199。K=2/4/6/8 仅在 B12、B60 比较；两者 K8 即已有主链。

### 归档内容

`rs_<condition>_<variant>.rds` 包含参考分配、真实训练初始分区、所有保留分配与所有 draw 的 PSM。参考分区使用 modal-G 内 Dahl；μ、Σ、PIP、q 在 modal-G 且组占据的 draw 上按训练分配重排。矩阵的组顺序为 `g_labels`。`common_diag[[g]]` 为逐行因子载荷能量 E diag(ΛΛᵀ)，由 EΣ−diag(Eψ) 计算。每个测试观测的混合 log predictive 使用每个 modal-G draw 的真正 Λ/ψ、μ 和原始 stick 权重，按已占据组归一。在训练分配的映射下对各组预测**联合**密度逐 draw 平均，再对组求和与归一。每个抽样的 Woodbury 运算只需在活跃行和 K 维上完成；估计和预测不需要第三方预测代理。

`traces$loglik` 为训练观测与当前分配的联合 log 密度 log p(X,z∣θ)，对连续因子积分，分配项使用原始 stick 权重；不包含先验。该量与另一个模型的其他似然定义不直接比较。总 active rows 和 loading energy 对当次所有占据组件求和。`traces$mean_active_fraction` 分母为 p×当次占据 G。完整 PSM 使用所有 200 个保留 draw，包含非 modal-G 时段。每个 case 可用 `train` 和 `test` 索引回连原始数据和真值；测试标签只在汇总程序中使用。

### 计算计时

入口调用至后端接收状态作为初始化；后端分配缓存和前 400 次迭代计 burn-in；其余 800 次计 sampling（含保留状态的记录）。前端原有重标号、后验诊断、所有抽样测试评分及 PSM 计入 post。四段合计为总耗时，文件压缩及磁盘写入在该计时外。独立 R 进程在保存前读取 Windows PeakWorkingSet64（MiB），包含此前内存峰值。后端的本地内存副本只在第 400 步结束读取进程时钟，不改变转移或 RNG。批次至多 6 个单线程 R 进程并发；wall time 可受同机其他任务影响。

### 复算入口

在 PowerShell 7 中使用 `run_rs_batch.ps1 -Repo <IMFA仓库路径> -DataDir <data目录> -Rscript <Rscript.exe> -Workers 6`。运行清单为同目录 `run_manifest.csv`，每个子进程通过 `run_rs.R`、`posterior_diagnostics.R` 访问原模型。输出目录为 `fits/`，日志在 `logs/`，已保存完整的 RDS 会复用。单项也可用 `Rscript --vanilla run_rs.R <repo> <data> <fits> B12 main`。初值之间的分区/支持对比通过 `Rscript --vanilla initialization_comparison.R <fits> <output.csv>` 复算。

### B240 定向起点检查

B240 的 projected HC 与不投影 HC 在同一训练集得到两份分区，代表分区之间的 ARI 为 .031、全后验 PSM 的非对角 RMS 距离为 .762，支持集合 Jaccard 为 .471。B12 的对应分区 ARI 为 1，PSM 距离 .013。根据附加起点的条件，只在 B240 另外使用 projected k-means（seed 2700）和 projected mclust（seed 3700）；不改变 DGP 或训练/测试划分。变更初始化和链种子后，具体差异不能完全归因于一个因素。原 projected HC 另有 seed 1700、与主链同一确定性开始的对照。设置其他项均一致。

在相同的参数路径下，将批量命令增加 `-Manifest extra_manifest.csv -Workers 2` 即复算两份额外链。然后运行 `Rscript --vanilla b240_multistart.R <fits> <输出目录>` 生成五个拟合的 10 个无序配对以及全部 PSM。任意两链的支持对比按训练观察的最大重叠一对一匹配，无法匹配的组件相对空集计入 Jaccard。该诊断不是按测试集 ARI 选择生产配置。
