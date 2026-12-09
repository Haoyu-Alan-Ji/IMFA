# 复现 Olive 对照

默认 R 版本为 4.5.1；本次使用 IMIFA 2.2.0、Rfast 2.1.5.2、clue、mclust 和 digest。研究数据来自本机 IMIFA 包。代码按 `test/olive_four_models.qmd` 的四个拟合块运行。原生调用同时固定 R 与 Rfast 随机数种子。项目源码来自 `50d38a9` 工作区；两份 RS R 源码、QMD 与基线 HTML 与归档 `7021604` 同文件内容。每个拟合的 RDS 内含实际包版本、输入 SHA-256 和源码 MD5 校验值。

将下方 `<repo>` 替换为含 `R/rs_imifa.R`、`R/rs_imifa_mcmc.R` 的项目根目录。拟合结果写入传给脚本的输出目录。

```
Rscript --vanilla reproduce_olive.R <repo> <output-directory>
```

指定已有十份同名 RDS 的目录可直接重建表和热图。指定一个新的空目录会重跑本次记录的十个设置，依次为四条基线、四个固定先验格和两条直接的三组拟合。G=3 用作三大 Area 的研究分辨率。合并后评分或外部标签在这个流程中不用于选择先验格。

逐项重跑可使用以下标签。原生 G=3 通过包的 `method="MIFA",range.G=3`，有限 RS 通过仓库入口 `mixture="finite",G=3`。

```
Rscript --vanilla fit_olive.R <repo> <output-directory> native_IMIFA
Rscript --vanilla fit_olive.R <repo> <output-directory> RS_IMIFA
Rscript --vanilla fit_olive.R <repo> <output-directory> native_MIFA9
Rscript --vanilla fit_olive.R <repo> <output-directory> RS_MIFA9
Rscript --vanilla fit_olive.R <repo> <output-directory> fixed_025_0
Rscript --vanilla fit_olive.R <repo> <output-directory> fixed_05_0
Rscript --vanilla fit_olive.R <repo> <output-directory> fixed_025_01
Rscript --vanilla fit_olive.R <repo> <output-directory> fixed_05_01
Rscript --vanilla fit_olive.R <repo> <output-directory> native_MIFA3
Rscript --vanilla fit_olive.R <repo> <output-directory> RS_MIFA3
Rscript --vanilla summarise_olive.R <output-directory>
Rscript --vanilla plot_olive.R <output-directory>
```

原生程序在运行时保存 `_raw_*.rds` 作为耗时抽样的临时检查点。本地归档中的十份简化拟合已足够复算汇总表和图；其中的原生协方差保留各次原始抽样的载荷外积和独特方差平均，包含因子数发生变化的抽样。每次按原生包的对齐分区确定组分索引，并逐次核对权重和均值。RS 的 PIP、协方差及权重使用占用数众数与对应已占组分条件下的对齐抽样。RS 的谱有效秩与原生 MGP 的因子数众数各依模型定义。已保留每次的分区和 G 轨迹，按 Area、Region 和 Group4 的交叉表也可直接重算。

