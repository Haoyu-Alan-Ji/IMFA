# Olive RS-IMIFA 复算

`olive_start.rds` 保存 572×8 输入、HC 的 25 个起始组和本次原版初值 α=1、d=0。拟合只读取 X 及起点。地理标签在估计之后用于评分。历史 IMIFA 2.1.0 的已跑原始链与该输入的逐元素最大差为 0，572 个起始组编号逐一相同，详见 `shared_start_check.csv`。

在包含下列 R 脚本的目录运行。示例把主链和工作列数对照分别放在两个目录中。两种设置均用同一公共模型代码，commit `50d38a9c739c3484d67d4774f2feb3b4e6a26c61`，seed 700、10,000 次迭代、2,000 次 burn-in、thinning 2，K 分别为 3 与 6。运行时需能加载 mclust、clue 与 digest。变量 `$ref` 指本轮历史版 2.1.0 的逐油 MAP 表，其 `aligned_to_author` 列已与作者 572 个标签逐一核对。

```powershell
$repo = 'E:/positron/IMFA'
$rscript = 'C:/Program Files/R/R-4.5.1/bin/Rscript.exe'
$ref = '../historical/refit_partition.csv'
foreach ($k in @(3,6)) {
    $out = (New-Item -ItemType Directory -Force -Path "K$k").FullName
    & $rscript --vanilla run_rs_olive.R $repo olive_start.rds $out $k
    & $rscript --vanilla compact_rs_olive.R "$out/rs_paper_fit.rds" "$out/rs_paper_compact.rds"
    & $rscript --vanilla summarize_rs_olive.R olive_start.rds "$out/rs_paper_compact.rds" $out
    & $rscript --vanilla compare_native_rs.R "$out/rs_paper_compact.rds" $ref $out
}
```

已有 compact 时，最后两条命令即可重建全部 15 个 CSV 和 1 张 PIP 图。为避免重复采样，已有连续拟合的目录会由拟合脚本直接提示。`rs_paper_fit.rds` 是整个公共拟合对象。compact 移除连续载荷等大型诊断，保留所有 4,000 次分配（每次均有 572 行）、所有曾占据的对齐标签在每次抽样的组件均值 μ、行门与有效秩、参数、PYP、PSM 和簇内协方差后验均值。由这两个工件独立生成的 CSV 和 PNG 散列记录在对应的 `compact_verification.csv`。

两半链的分界在保留的第 2,000 次抽样后。簇 PIP、有效秩和协方差根据 modal G 时的抽样汇总。`rs_clusters.csv` 的全链占据率利用全部抽样的重标号结果，数值 1 也可能由对齐方式以及 G 每次均足够大产生；成员 Jaccard 与 PSM 另给出对参考分区的稳定性。`rs_ARI_distribution.csv` 的 all 行对全部抽样计算 ARI，并给出条件 Dahl 代表分区的点估计。耗时从原公共模型入口开始计至其后处理返回，另写 RDS 和导表的时间不计入。

若要重算输入，`prepare_olive.R <2.1.0 library> <原作者 reduced RDA> <olive_start.rds>` 从归档包按历史版源码重建 X 和初值。`check_native_inputs.R <olive_start.rds> <native_210_raw.rds> <refit_partition.csv> <shared_start_check.csv>` 将其与成功复现的 native 输入、初始组和作者标签核对。

`rs_spectrum.csv` 直接对每次保留的白化载荷奇异值平方汇总，并列出 1.5 阈值的超过概率以及有效秩至少达到该列的概率。`eigen_of_whitened_mean_signal` 则先取各簇的 Σ 和 ψ 后验均值，再求白化信号矩阵的特征值。两种运算次序会产生不同数值。后处理脚本依赖同目录的 `spectra_rs_olive.R`。

若要直接比较两个工作列数，运行 `Rscript --vanilla compare_working_K.R K3/rs_paper_compact.rds K6/rs_paper_compact.rds ../historical/refit_partition.csv <对照输出目录>`。该脚本逐项核对两份实际参数仅 K 不同，并输出两种代表分区的交叉分配和有效秩大于 3 的频率。
