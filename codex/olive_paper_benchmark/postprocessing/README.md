# 复算本轮 Olive 后处理

输入是上一级目录归档的 RS 链、标准化数据，以及本目录已保存的数值预测输入。所有步骤只读拟合。R 的基本函数完成主体计算；地理标签的一对一指派使用 `clue`。可选择空目录作为输出位置，以保留原始交付表。

从本目录在 PowerShell 运行下列命令，前两行设定脚本、数据和输出路径。`predictive_inputs.rds` 已从完整拟合提取，含标准化化学观测、分组和预测参数，不含 Area/Region/Group4。父簇确定后，评价脚本才加载地理字段。

```powershell
$bench = (Resolve-Path ..).Path
$out = (New-Item -ItemType Directory -Force (Join-Path $env:TEMP "olive_postprocessing_replay")).FullName
foreach ($name in @("support","predictive","evaluation","analysis")) {
    New-Item -ItemType Directory -Force (Join-Path $out $name) | Out-Null
}
Rscript --vanilla support/pip_sensitivity.R $bench "$out/support"
Rscript --vanilla predictive/score_posterior_mean.R predictive/predictive_inputs.rds "$out/predictive"
Rscript --vanilla predictive/score_saved_draws.R predictive/predictive_inputs.rds "$out/predictive"
Rscript --vanilla predictive/freeze_choices.R "$out/predictive"
Rscript --vanilla predictive/combined_gain.R predictive/predictive_inputs.rds "$out/predictive/parent_choices.csv" "$out/predictive/combined_gain.csv"
Rscript --vanilla evaluation/evaluate_coarsenings.R $bench "$out/predictive/parent_choices.csv" "$out/evaluation"
Rscript --vanilla analysis/predictive_matrix.R $bench "$out/analysis"
Rscript --vanilla analysis/membership_check.R "$bench/rs_k6/rs_paper_compact.rds" "$out/analysis"
Rscript --vanilla analysis/plot_olive_summary.R $bench "$out/analysis/support_and_regions.png"
```

`candidate_partitions.rds` 保存原 4,000 次分配和每个反事实操作的映射。合并后的支持及秩按原子簇汇总；任何单高斯投影都只用于检验统计相容性。表中的组号沿用原 K=6 编号，移除一个微簇后保留其余编号以便比较。K=3 的组号属于另一条链。[最终科学判断](../POSTPROCESSING.md)
