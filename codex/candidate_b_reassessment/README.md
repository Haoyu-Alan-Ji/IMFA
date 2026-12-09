# 复核 Candidate B 的历史维数对照

训练样本与每一份独立评分样本均为 N=150，每簇 50 人。数据来自本仓库已校准的 [Candidate B 生成器](../simfun_design/simfun_candidate.R)。[主报告](../FAILURE_REASSESSMENT_CANDIDATE_B.md)及[实验参数](PROTOCOL.md)说明原生 IMIFA 的工作因子上限和 RS 的固定设置。

## 从实际拟合重新计分

在仓库根目录运行下列 PowerShell 命令。使用 R 4.5.1 和本次环境中安装的 `IMIFA` 2.2.0、`Rfast`、`mclust`、`clue`、`digest`。复算程序解包、独立重建十份训练输入并逐对象核对，在新的临时目录生成所有结果，不会调用模型拟合入口。

~~~powershell
$repo = (Get-Location).Path
$src = Join-Path $repo 'codex/candidate_b_reassessment'
$work = Join-Path ([IO.Path]::GetTempPath()) ('candidate-B-replay-' + [guid]::NewGuid().ToString('N'))
Rscript --vanilla "$src/replay.R" $repo $work
~~~

[输入与拟合归档](inputs_and_fits.zip)的 `data/` 保存每种维数与 data seed 的 X、生成参数、真 z、支持、均值、协方差与权重。X 的 SHA-256 使用 R 对象序列化版本 2。[输入与 oracle 表](results/oracle_and_checksums.csv)另给出标签、前 12 列、支持、完整协方差的校验和。归档中 `native/`、`rs/` 是主实验的逐链结果，`q6_clean/native/` 是 12 维的额外因子上限对照。

每个拟合对象保留种子、输入校验和、代表分区、全部 200 份保留分区与占据数、对齐后的后验均值与协方差、占据组分的混合权重、运行配置及警告。RS 另有逐行 PIP。连续参数按模态占据数汇总，未保存每一个连续参数抽样。通过全部分区抽样可重建 PSM 和轨迹。

## 读哪些结果

- [配对结果](results/paired_model_results.csv)按 p、data seed、fit seed 列出两模型的 ARI、簇数、人数、占比、巨簇标记和 RS 的支持成绩。两模型在同一行须具有相同 X 哈希。
- [逐簇、逐真组支持指标](results/rs_truth_support.csv)、[按拟合簇统计的私有块](results/rs_component_support.csv)和[逐行 PIP](results/rs_PIP.csv)区分局部活跃、只在别簇活跃和所有簇都不活跃的变量。按训练真标签总重叠最大作一对一匹配；缺失组不计算逐组指标。惩罚宏 F1 另将每个缺失真簇、额外占据簇记零。跨簇并集的召回率不能充当逐簇特异性。
- [同 X 链间与模型间分区比较](results/paired_agreement.csv)、[各组构成](results/components.csv)、[逐样本分区](results/partitions.csv)、[占据数轨迹](results/G_traces.csv)和[分段抽样](results/chain_quarters.csv)用于判断不同分区是否会得到相似的簇数。
- [协方差分块](results/covariance_blocks.csv)以 $S=1{:}12$、$U=13{:}p$ 比较拟合协方差与所匹配的真协方差，给出 SS、UU 相对 Frobenius 误差，及 SU 对零矩阵的逐元 RMS。G 不一致时保留缺失和额外成分。组件混并会影响这些误差。
- [分配分数](results/score_decomposition.csv)分训练样本与 5 份独立测试样本列出 full、signal-only、signal-only + equal weights 的 ARI、改判比例和条件噪声对数优势的样本标准差。[测试均值](results/score_test_means.csv)是每条链对五个 N=150 测试集的算术平均。G 不等于 3 时，等权评分为在已拟合的 G 个组分上赋予相同权重；它无法补回未学到的真簇。
- [12 维、原生 Q=6 的对照](results/q6_clean/chains.csv)复用对应的 RS 链用于比较。[已知训练分区的样本协方差](results/known_z_test.csv)是监督诊断，只用来评估 50 份已知同组观测在十二维信号上的信息量。

## 从头重跑一对已记录的设置

平时复核读归档即可。以下展示如何在独立的新目录重跑 p=20、3101/700。其他维数的 native `range.Q` 为 p12/20/60/150/240 对应 3/3/5/6/6；额外的原生 12 维敏感性对照用 6。RS 的 K 在所有维数等于 8。

~~~powershell
$fresh = Join-Path $work 'refit'
$nfit = Join-Path $fresh 'native'
$rfit = Join-Path $fresh 'rs'
[void][IO.Directory]::CreateDirectory($nfit)
[void][IO.Directory]::CreateDirectory($rfit)
Rscript --vanilla "$src/make_data.R" $repo $fresh 20
Rscript --vanilla "$src/fit_native.R" "$fresh/data/B_p20_d3101.rds" $nfit 700 3
Rscript --vanilla "$src/fit_rs.R" $repo "$fresh/data" $rfit 20 3101 700
~~~

本次实验所用的原生包、模型实现与抽样方式见[项目研究状态](../STATE.md)。历史有限 MIFA、有限 RS-MIFA 的结果保存在[上一轮失败图谱](../FAILURE_RESOLUTION_MAP.md)。
