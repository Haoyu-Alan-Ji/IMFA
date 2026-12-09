# 历史原生链的复算

论文引用 IMIFA 2.1.0（2019-02-04）。在本机 R 4.5.1 下，将该版本安装到独立库，再运行原生 IMIFA。历史包与当前 2.2.0 在不同的 R 进程中加载。下列命令中的 ARCHIVE、LIB、SOURCE、OUT 和 SCRIPTS 为本机路径；先建立空的 LIB 与 OUT 目录，并把官方 tar 包展开到 SOURCE（其下应直接包含 DESCRIPTION、vignettes 等文件）。

```text
R CMD INSTALL --library=LIB ARCHIVE/IMIFA_2.1.0.tar.gz
Rscript --vanilla SCRIPTS/historical_results.R LIB SOURCE OUT archive
Rscript --vanilla SCRIPTS/historical_fit.R LIB OUT
Rscript --vanilla SCRIPTS/historical_results.R LIB SOURCE OUT refit
```

[CRAN 历史源包](https://cran.r-project.org/src/contrib/Archive/IMIFA/IMIFA_2.1.0.tar.gz) 的 SHA-256 为 `1f2aa02f4c4e91cdf257adbfef96511a47d2458082d681d2139354bfe1570c87`。作者保存的 `vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda` 是已裁剪的 posterior result，包含 MAP、占据数与因子数的分布以及 PYP 抽样，可在不拟合时验证论文数字。作者未提供表 2 那条链的完整 RNG 状态。独立重拟合预先固定 R 和 Rfast 的种子 700；使用本机依赖版本。

新链直接调用 `mcmc_IMIFA(olive, method="IMIFA", n.iters=50000, verbose=FALSE, score.switch=FALSE)`。2.1.0 自动排除两个标签列，并对八个数值列中心化、单位缩放。score.switch 控制保存潜因子得分；作者提供的裁剪对象也没有保存它们。公式和默认值见研究报告。临时原始链供原包提取，复算分类与超参数可使用交付的紧凑归档。对 `get_IMIFA_results` 保留 modal G、modal Q 和 MAP 原有规则，省去额外的误差指标和相似度聚类；不传地理标签。各簇的原序、最大重叠对齐至作者 MAP 后的序号，以及每次占据 G 均保存。因子数频率以模态占据数下的抽样为分母。Area/Region 只在拟合完成后打分。

本机旧版摘要首次运行到后验混淆概率矩阵时遇到依赖差异。当前 Rfast 已退役旧接口 sort_mat()，其文档指定用 rowSort()。脚本仅在旧版 post_conf_mat 的报告环境中将逐行降序排序转给 Rfast::rowSort，与 base R 排序逐项检查。MCMC 原始对象已在此之前保存。另独立从原始分区与因子抽样对齐标签，得到相同的 572 个 MAP、G 与 Q，详见 evidence/ 中的独立提取。archive_compact 和 refit_compact 保存对应超参数轨迹；refit_compact 另有分区及因子数抽样。本地保留的 172 MB 连续参数中间文件不属于可分发的最小复算包，可由历史拟合脚本重新生成。
已有紧凑工件时可直接用 base R 核验逐油 MAP、全部非空 Q 频数与分区指标，无需安装历史 IMIFA 或重新抽样：

```text
Rscript --vanilla ../evidence/independent_fresh_210.R refit_compact.rds ARCHIVE/IMIFA_2.1.0.tar.gz CHECK_DIR
```
