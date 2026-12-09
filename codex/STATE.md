# 研究状态

## 当前论文 · 2026-12-08

用户已确认论文聚焦 **Row-Sparse MIFA 的簇特异性 loading 行选择**。仓库的有限混合入口是 `group_sparse_mifa(X, G, ...)`，调用 `group_sparse_imifa(..., mixture = "finite")`。当前代码保留 PYP 对照，Phase 1 原型可从清理前的 Git 提交读取，引用结果时标明混合版本。V6/V7 与 split–merge 等采样器结果保留作历史诊断。论文从已完成的模拟和真实数据结果中选择证据，分开报告行支持与分区表现。 [有限混合入口](../R/rs_imifa.R#L1008) · [最终范围决定](DECISIONS.md) · [论文证据候选](ONGOING.md)

## 当前源码与实验证据

工作树位于 `E:/positron/IMFA`，清理前提交为 `7021604`。主论文使用有限混合，Olive 四模型对照还使用当前 PYP 支路及原生 R 包。QMD 实际调用的两个本地模型文件与清理前逐字节一致。有限分支关闭 PYP 专用 moves；PYP 分支沿用原先实际参与抽样的更新，包括 split–merge。

- [模型入口](../R/rs_imifa.R)提供初始化、Dahl 参考分区、Hungarian 标签对齐、行 PIP 与谱有效维度。PIP 的事件是行激活量超过全局阈值，按已对齐的模态占据数抽样汇总。有限混合和 PYP 对照共用[采样后端](../R/rs_imifa_mcmc.R)。
- [模拟生成器](../R/simfun.R)保留 `simfun_study()` 与 `simfun()` 及其原参数。两函数的默认设定、共享、部分重叠和不等支持的前后比较共八组，返回对象与最终 R 随机状态均相同。
- [方法与模拟结果](../file/RS_MIFA_methods.qmd)区分有限混合共享真支持、PYP 异质支持和仅有设计的案例。固定 G 历史结果使用真分区作初值并允许更新 z，逐簇 F1 均为 1，ARI 为 .5295。有限混合异质真支持的完整数值证据仍待从已有结果核实。
- 原后处理 RDS、V6 原型与检查点、重复的 Olive 独立包、旧压力测试与消融报告已按 Git 版本归档。清理前目录用 `git ls-tree -r --name-only 7021604` 查阅。原始研究记忆与迁移文档保留当时的文件名。

## Olive 四模型实证

主工作树 `test/olive_four_models.html` 含四模型结果、初始 PCA、RS PIP 热图和共享 PCA 空间上的最终分簇图。对应 `test/olive_four_models.qmd` 读取本地有限/PYP 改版，标准化 572×8 数据，`6000/2000/4`，seed 700，RS 的工作因子维数 `K=3`，原生模型启动 `range.Q=3`，有限模型 9 个候选组件，PYP 从 7 个组件开始，`G_max=80`。同数据和迭代预算下各模型仍有不同先验。旧版 `7021604:RS_IMIFA_OLIVE_4way/olive_four_models.qmd` 则设无限模型 G_init=9、uniqueness `(3,4,2)`，应作为另一份配置看待。HTML 未附四模型原始 chains 或完整 source fingerprint。

| 模型 | 报告分区的 occupied G | 3-Area ARI | 9-Region ARI | 4-group ARI | Area purity |
|---|---:|---:|---:|---:|---:|
| RS-MIFA | 8 | .4920 | .6787 | .4836 | 1.0000 |
| MIFA | 9 | .3875 | .6836 | .4264 | .9983 |
| RS-IMIFA | 10 | .4944 | .7922 | .5390 | 1.0000 |
| IMIFA | 5 | .5965 | .7491 | .6440 | .9983 |

该次 RS-IMIFA 的组内 Area purity 与较低 Area ARI 同时出现，与较粗 Area 内存在多个分簇相容。RS-IMIFA 的 Region ARI 数值与原始记忆一致，历史占据频率 `85.2%/14.7%` 仍缺对应原始轨迹。历史 `7021604:file/RS_IMIFA_ASTRA_OLIVE_extended.qmd` 另有基于真实地理标签事后合并的诊断，与上述无监督结果分别解读。现有 Olive 证据来自单 seed，真实 feature support 未知。

## 仓库精简与 Olive 复现 · 2026-12-08

用待保留的代码、未经改动的 [Olive QMD](../test/olive_four_models.qmd) 和完整迭代预算，在独立目录从头渲染。环境为 Quarto 1.8.25、R 4.5.1、IMIFA 2.2.0、Rfast 2.1.5.2。用[原始 HTML](../test/olive_four_models.html)逐项比较模型表、行选择表和三张图。下表给出 9-Region ARI；耗时不作为模型结果比较。

| 模型 | 原 HTML | 按原 QMD 在精简版渲染 | 原 HTML 与本次渲染的占据簇数 |
|---|---:|---:|---|
| RS-MIFA | .6787 | .6787 | 8 → 8 |
| MIFA | .6836 | .6097 | 9 → 9 |
| RS-IMIFA | .7922 | .7922 | 10 → 10 |
| IMIFA | .7491 | .6101 | 5 → 6 |

两个 RS 模型的全部表列结果（除耗时）一致。18 个簇的样本数、选中行数和总行数逐项相同。PCA、两个模型的行 PIP 热图，以及最终分簇图中的两个 RS 面板逐像素相同。原生 MIFA 和 IMIFA 的指标、因子数向量及分簇面板有差异。

在**清理前**的完整仓库执行原 QMD 的两个原生拟合代码块，Region ARI 已分别变为 .6807 和 .7764。原 QMD 的 `set.seed(700)` 只固定 R 的随机数流。另做配对对照，在完整仓库与精简版分别启动 R 进程，每次执行原生拟合代码块之前都先执行 `invisible(Rfast::matrnorm(0L, 1L, seed = 700))`，并沿用块内的 `set.seed(700)`。同一模型清理前后的 572 个样本标签、各簇因子数向量、Area ARI 与 Region ARI 完全相同。两份对照 RDS 的 SHA-256 均为 `CE25E486FE10DBCA2EB0F7A50825AA923D6CF5080F75295D7C9C5236D5E0CD3A`。

按用户确认的以上对照精简工作树。原始 HTML 的 SHA-256 为 `7B48265E638F4C3F2C837E4E95032139BB736E49AB89520D190D7A99A49198EC`。QMD 和两个 RS 模型源文件保留原字节。43 个移出的文件都与清理前 Git 提交 `7021604` 中的版本相符，可按原路径从该提交读取。

## Olive 逐步探索 · 2026-12-08

[可运行的探索笔记](../test/olive_mfa_steps.qmd)从早期 MFA 网格取 $(G,q)=(3,1),(3,2),(6,2)$，每次只改一个参数，继而比较原生有限 MIFA 的事后载荷筛选与当前有限 RS-MIFA 的联合行选择。已在 572 份油、八种脂肪酸上执行全部五个拟合。三个 MFA 配置的 Region ARI 依次为 .4779、.4664 和 .4807。原生 MIFA 固定 R 与 Rfast 两个随机数流后为 .6158。用公开入口关闭 PYP 的 RS-MIFA 得到 8 个占据簇、Region ARI .6787。Area ARI、簇大小和逐簇选择数也与原四模型 HTML 一致。第 1、4 簇同选七种脂肪酸，具体支持相差 linolenic 与 eicosenoic。各步参数、原生包的因子数提示、实际 PIP 与所选变量均可在笔记中查阅。

## 最后一轮分区失败核查 · 2026-12-08

[Failure Resolution Map](FAILURE_RESOLUTION_MAP.md)记录已尝试的修复、同数据的原生有限 MIFA 基线、受控 nuisance 反事实与 Olive 几何证据。p=150/240 时两模型均严重误分，真参数分类在同一模拟训练集的 ARI 都为 .9025。p=60 的部分恢复依赖配置。Olive 可以在给定三个大区粒度时恢复粗尺度分组。逐样本分区、条件化方式和复算入口随图保存。
