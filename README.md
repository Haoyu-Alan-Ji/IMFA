# Row-Sparse IMIFA

本仓库研究 Row-Sparse IMIFA 的簇特异性 loading 行选择。直接基线为 IMIFA 包的原生无限混合模型。有限 RS-MIFA 的模型定义和历史模拟结果见[方法与模拟证据](file/RS_MIFA_methods.qmd)。研究范围见[论文决策](codex/DECISIONS.md)。

| 文件 | 用途 |
|---|---|
| [R/rs_imifa.R](R/rs_imifa.R) | PYP 混合 RS-IMIFA、有限混合 RS-MIFA 及后验行支持汇总 |
| [R/rs_imifa_mcmc.R](R/rs_imifa_mcmc.R) | 上述两个 RS 模型实际使用的采样更新 |
| [主模拟设计与校准](codex/SIMFUN_DESIGN_AUDIT.md) | 固定载荷、部分重叠簇支持的候选 B，以及同一 X 的原生 IMIFA 和 RS-IMIFA 结果 |
| [R/simfun.R](R/simfun.R) | 历史协方差压力设计与早期异质支持配置，保留原函数入口 |
| [Olive 逐步探索](test/olive_mfa_steps.qmd) | 三个固定维数的 MFA 对照、原生 MIFA 的载荷筛选与有限 RS-MIFA 的簇内行选择 |
| [Olive QMD](test/olive_four_models.qmd) · [原始 HTML](test/olive_four_models.html) | 相同标准化数据上的 RS-MIFA、MIFA、RS-IMIFA 与 IMIFA |

在仓库根目录运行下列命令，将新报告写到原报告旁边。QMD 从 R 包 `IMIFA` 读取 Olive 数据。所需 R 包包括 `IMIFA`、`mclust`、`clue`、`here`、`knitr` 和 `rmarkdown`。

```sh
quarto render test/olive_four_models.qmd --output olive_replay.html
```

QMD 中的两个原生模型还使用 Rfast 的独立随机数流。复查清理前后是否等效时，在每个原生拟合前同时设定 R 与 Rfast 的种子，具体设置见研究状态。原始 HTML 记录了四模型的聚类结果、逐簇支持摘要和三张图。历史项目树可用 `git ls-tree -r --name-only 7021604` 查看，单个文件可用 `git show 7021604:<路径>` 读取。原生 IMIFA 的适用范围见[稀疏边界报告](codex/NATIVE_IMIFA_CEILING.md)，历史配置与数值分别收录在[研究状态](codex/STATE.md)。
