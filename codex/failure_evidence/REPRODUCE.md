# 分区诊断的复核

[Failure Resolution Map](../FAILURE_RESOLUTION_MAP.md) 给出结果和适用范围。CSV 可直接读取。这里的脚本用于重现已报告的数据及分析。中间链和生成的观测矩阵可写到任意空临时目录，无须放进仓库。

以下 PowerShell 示例从仓库根目录运行，假定 Rscript 已在 PATH。所用包为 IMIFA 2.2.0、Rfast 2.1.5.2、mclust 6.1.2，以及 clue、digest。测试 seed 和初始化在脚本中显式设置。源码版本为 Git 7021604 上两个未动的模型文件与当前精简的生成器。两份有限模型输入共享同一个 R 序列化版本 2 的 SHA-256，保存在 `finite_same_X.csv`。输出含真值仅用于事后计分；`restart.R ... truth` 是唯一主动供给真分区的诊断。

~~~powershell
$repo = (Get-Location).Path
$src = Join-Path $repo 'codex/failure_evidence'
$out = Join-Path ([IO.Path]::GetTempPath()) ('imfa-recheck-' + [guid]::NewGuid().ToString('N'))
$three = Join-Path $out 'three'
$five = Join-Path $out 'five'
$olive = Join-Path $out 'olive'
foreach ($dir in @($three,$five,$olive)) { [IO.Directory]::CreateDirectory($dir) | Out-Null }
foreach ($step in @('prepare','native','rs')) {
    Rscript --vanilla "$src/paired.R" $step $repo $three 3 5 20 60 150 240
    Rscript --vanilla "$src/paired.R" $step $repo $five 5 240
}
Rscript --vanilla "$src/summarize.R" $three 3 5 20 60 150 240
Rscript --vanilla "$src/summarize.R" $five 5 240
Rscript --vanilla "$src/block_scores.R" $repo $three "$out/block_scores.csv"
Rscript --vanilla "$src/default_psi.R" $repo $three "$out/default_psi.csv"
Rscript --vanilla "$src/restart.R" $repo $out 150 mclust
Rscript --vanilla "$src/restart.R" $repo $out 150 truth
~~~

三候选组分表在此目录，五候选组分表在 `five_components/`。逐观测表的 `native`、`rs` 是使用同一 Dahl 规则的代表分区，`native_MAP` 和 `rs_reported` 是各自软件输出。簇编号只在同一次拟合内有意义。`restarts.csv` 拼接两次初值试验各自生成的摘要。耗时依机器而异。`block_scores.csv` 同时给出末次抽样和模态占据数下对齐参数均值两种 plug-in 计算；各项都在同一个拟合上重新评分。`full_sizes` 等列记录 plug-in MAP 的预测计数，与实际抽样代表分区的簇大小分别使用。

Olive 用两个已验证的有限模型入口恢复后验分量矩和逐次分配。已有两个压缩摘要时，只需执行最后两行即可复算表。分量的载荷、PIP 及协方差的统计定义见 [Olive 几何说明](olive/OLIVE_GEOMETRY.md)。

~~~powershell
Rscript --vanilla "$src/olive/recover.R" $olive $repo
Rscript --vanilla "$src/olive/analyse.R" $olive
Rscript --vanilla "$src/olive/stability.R" $olive
~~~

历史证据无需启动采样。例如在仓库根目录执行 `git show 7021604:file/RS_IMIFA_tests_integrated.qmd` 可读冻结的实验表。用 `git archive -o <临时归档路径> 7021604 RS_IMIFA_research.zip RS_IMIFA_Phase1_V6` 可在临时目录展开放在 Git 中的原始 CSV、RDS 及 checkpoint。原 `RS_IMIFA_research.zip` 的 Git blob 为 `d3ec0071f552312d08adba8062a49959849fd6fc`。
