# 复核原生 IMIFA 的边界结果

[稀疏边界报告](../NATIVE_IMIFA_CEILING.md)中的六条链使用原包 `method="IMIFA"`。本目录保留一次实际运行的六条原始后验和三份输入，存放在 `baseline_chains.zip`。另有一个 7,116 字节 的 `native_scoring_inputs.rds`，保留从原始抽样提取的六套条件化权重、均值、协方差、独特方差及映射，便于独立重评分。

在仓库根目录执行以下 PowerShell 命令可以直接复核结果。输出写到单独的临时目录。Rscript 需能加载 IMIFA 2.2.0、mclust、Rfast、clue、digest。模拟器来自本仓库的 `R/simfun.R`。

~~~powershell
$repo = (Get-Location).Path
$src = Join-Path $repo 'codex/native_imifa_ceiling'
$tmp = Join-Path ([IO.Path]::GetTempPath()) ('IMIFA-ceiling-' + [guid]::NewGuid().ToString('N'))
Expand-Archive -LiteralPath "$src/baseline_chains.zip" -DestinationPath $tmp
Rscript --vanilla "$src/summarize_native.R" $tmp
Rscript --vanilla "$src/native_block_diagnostic.R" $tmp $repo $tmp
~~~

只复核测试集评分时，最后一行的第一个参数也可替换为 `"$src/native_scoring_inputs.rds"`。从原始链开始还会输出逐分量协方差误差、几何诊断、未匹配真簇表。逐链输入哈希列的定义是 R 对象序列化版本 2 的 SHA-256。按占据数众数汇总的 MAP 标签来自 `get_IMIFA_results()`；Dahl 代表分区单列。ARI 对簇标签的重新编号不敏感。交付时已从压缩包中的抽样重新生成七张 CSV 及紧凑 RDS，逐文件 SHA-256 均一致。

如需从头复现实验，另建一个空输出目录，然后运行下列相同配置。此步骤会重新拟合六条链；平时读数使用上面的归档即可。

~~~powershell
$run = Join-Path $tmp 'fresh'
[IO.Directory]::CreateDirectory($run) | Out-Null
foreach ($case in @('200,5','201,5','200,10')) {
    $ds, $dim = $case.Split(',')
    Rscript --vanilla "$src/native_ceiling.R" prepare $repo $run $ds $dim
    foreach ($fitSeed in @(700,1700)) {
        Rscript --vanilla "$src/native_ceiling.R" fit $repo $run $ds $dim $fitSeed
    }
}
Rscript --vanilla "$src/summarize_native.R" $run
Rscript --vanilla "$src/native_block_diagnostic.R" $run $repo $run
~~~

旧版原生 IMIFA 汇总可用 `git show 7021604:file/RS_IMIFA_tests_integrated.qmd` 查阅。历史单链未提供的最大簇、稳定性均保留为未知。上一轮的 `codex/failure_evidence` 使用有限模型，不与本分区表合并。
