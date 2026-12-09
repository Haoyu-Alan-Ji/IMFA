# 复算 SimFun 校准

[设计审计](../SIMFUN_DESIGN_AUDIT.md)给出推荐与证据范围。模型和历史生成器来自 E 盘仓库 `50d38a9`。新生成器与校准代码在本目录。运行环境为 R 4.5.1、IMIFA 2.2.0、Rfast 2.1.5.2、mclust 6.1.2，另需 clue、digest。使用两个数据 seed 的 B 提供三对模型比较，A/C 各一对。所有模型拟合都用无全局噪声的数据。

## 查看结果

- [独立 oracle 与噪声抵消](results/oracle.csv)、[簇对距离](results/pairwise.csv)和[历史参数](results/historical_energy.csv)用于检查可分性和旧设计。
- [同 X 与独立预测](results/paired_models.csv)、[逐观察分区](results/partitions.csv)、[原生与 RS 直接比较](results/rs_paired_results.csv)记录两模型表现。
- [逐行 PIP](results/rs_rows.csv)、[共享与私有行计数](results/rs_support_by_cluster.csv)、[逐簇误差和因子数](results/rs_components.csv)可核查选择结果。校准阈值见[拟合前口径](design_protocol.md)。
- [拟合归档](calibration_fits.zip)含五条原生 IMIFA 原始抽样及五个 RS 推断摘要。RS 摘要保存全部保留时刻的分区、共聚矩阵、组分参数、簇内行 PIP、警告和源码指纹。归档不包含 RS 的每个连续参数抽样。输入由确定性载荷和 data seed 重建，逐模型核对 X 的 SHA-256。

## 直接复算

在 E 盘仓库根目录执行以下 PowerShell 命令。脚本解出原有拟合，重建 X、真参数评分、行选择表、独立测试成绩和历史压力几何，输出到临时目录。整个过程不重新拟合。

~~~powershell
$repo = (Get-Location).Path
$src = Join-Path $repo 'codex/simfun_design'
$check = Join-Path ([IO.Path]::GetTempPath()) ('simfun-replay-' + [guid]::NewGuid().ToString('N'))
Rscript --vanilla "$src/replay.R" $repo $check
Get-ChildItem "$check/results"
~~~

输出的 20 张 CSV 与本目录 `results/` 对应。训练分区包括原生 MAP、原生 Dahl 及 RS Dahl。预测使用两个模型各自代表分区的经验频率，不读取测试真标签来配组。独立 oracle 筛查使用 seed 83101；最后的预测比较使用另一个 seed 93101。单独生成真协方差图可运行 `Rscript --vanilla "$src/plot_truth.R" $src "$check/truth_covariance.png"`。

## 使用新生成器

~~~r
source("codex/simfun_design/simfun_candidate.R")
truth <- candidate_truth("B")
d <- candidate_sample("B", data_seed = 3101, n_per_group = 100)
with_noise <- candidate_sample("B", data_seed = 3101, n_per_group = 100, n_noise = 6)
stopifnot(identical(d$X, with_noise$X[, seq_len(d$p0)]))
~~~

`d$z_true`、`d$gamma_true`、`d$Lambda`、`d$Sigma` 给出真值。只把 `d$X` 传给拟合。可以固定 `row_norm` 来生成另一个强度条件，再改变 `data_seed` 得到相同参数下的新数据。历史函数 `simfun_study()` 的行为和随机流仍按原版本解释。

若需从零复现某条已记录的链，先用 `calibrate_oracle.R` 在新目录生成六份小样本输入，再选择下列案例。原生脚本参数为输入 RDS、输出目录、fit seed；RS 脚本参数依次为 `fit`、仓库根目录、同一份 RDS、fit seed、另一输出目录。两个目录应事先建立。以下只展示 B 的第一对。

~~~powershell
$fresh = Join-Path $check 'fresh'
$nfit = Join-Path $fresh 'native'
$rfit = Join-Path $fresh 'rs'
[void][IO.Directory]::CreateDirectory($nfit)
[void][IO.Directory]::CreateDirectory($rfit)
Rscript --vanilla "$src/calibrate_oracle.R" $src $fresh
$x = Join-Path $fresh 'candidate_B_3101.rds'
Rscript --vanilla "$src/native_calibration.R" $x $nfit 700
Rscript --vanilla "$src/rs_calibration.R" fit $repo $x 700 $rfit
~~~

五个已记录的 (family, data seed, fit seed) 为 (A,3101,700)、(B,3101,700)、(B,3101,1700)、(B,3102,700)、(C,3101,700)。独立测试成绩只需归档和复算脚本。
