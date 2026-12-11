# 复算 Olive 主要成分诊断

在本目录运行。下例使用已归档的 K=6 全局拟合和 20 条局部拟合，只重算摘要。脚本所需 R 环境与已有 Olive 基准一致，原始链与局部链的配置、种子和软件环境可从 RDS 读取。

```powershell
$bench = (Resolve-Path ../olive_paper_benchmark).Path
$out = (New-Item -ItemType Directory -Force (Join-Path $env:TEMP "olive_major_replay")).FullName
foreach ($sub in @("geometry","capacity","posterior","local")) {
    New-Item -ItemType Directory -Force -Path "$out/$sub" | Out-Null
}
Rscript --vanilla geometry/olive_region_geometry.R $bench "$out/geometry"
Rscript --vanilla capacity/diagnose_capacity.R "$bench/rs/olive_start.rds" "$bench/rs_k6/rs_paper_compact.rds" "$out/capacity"
Rscript --vanilla capacity/region_residual_contrasts.R "$out/capacity"
Rscript --vanilla posterior/diagnose_draws.R $bench "$out/posterior"
Rscript --vanilla posterior/parent_geometry_plot.R $bench "$out/posterior"
Get-ChildItem -Path local/*.rds | Copy-Item -Destination "$out/local"
Rscript --vanilla local/analyse_local.R "$out/local" $bench
Rscript --vanilla posterior/regional_predictive_scores.R "$out/local" $bench "$out/posterior"
```

需要重建局部链时，使用[局部诊断说明](local/LOCAL_DIAGNOSTIC.md)中的命令，采用单独输出目录。脚本先从已存分区确定父簇，局部拟合输入不含地区标签。标签只在监督式的留一／五折诊断及无监督拟合结束后的评估中读取。

[地区几何与分类](geometry/REGIONAL_GEOMETRY.md) · [K=6 后验谱与残差](capacity/K6_CAPACITY.md) · [最终方法判断](../OLIVE_MAJOR_CLUSTER_MERGE_DIAGNOSIS.md)
