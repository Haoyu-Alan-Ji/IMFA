# IMFA / RS-IMIFA 项目概览

项目与 UMN 的 Thierry Chekouo Tekougang 合作，以 Murphy、Viroli 与 Gormley（2020）及其软件实现为背景。当前论文聚焦 **Row-Sparse IMIFA（RS-IMIFA）**，即在已有 IMIFA 的 mixture clustering 内加入簇特异性特征选择，使每个推断簇都可估计自己的 loading 行支持 $S_g$。论文用已有模拟检验支持恢复，用原生 IMIFA 作为直接对照说明新增能力，酌用 Olive 展示真实数据的拟合支持。分区恢复与特征恢复分别评价。本轮以原生 IMIFA 标定可用噪声维数，有限模型的证据按原名称归档。 [论文范围决定](DECISIONS.md)

RS-IMIFA 的 Group-ReLU gate 控制整行 loading。MGP slab 提供收缩，谱统计量汇总有效因子维度。仓库同时保存有限混合 RS-MIFA 和 PYP 混合 RS-IMIFA 版本。原论文的 IMFA 指无限混合、有限因子，IMIFA 指两层均无限。V6、V7 和相关采样器探索留作历史诊断与必要的局限说明。采样器重构在本论文完成后另立项目。 [研究状态](STATE.md) · [原始研究记忆](PROJECT_MEMORY.md)

## 研究演进

| 阶段 | 进展与留下的问题 |
|---|---|
| 2026 年初，原始 IMIFA 与因子数 | 原生 IMIFA、MGP 和 AGS 形成基线。3 月明确把因子列选择与变量行选择区分开。CUSP 是替换 MGP+AGS 的探索，当前提交版未见这一实现。可追溯到 `7f59a75`、`bde63ee` 和方法文档 Stage 1。 |
| 3–6 月，固定分区后的行选择 | `4b6213b:test/fs2.qmd` 及 `56cc12d:R/RS.R` 的 `Rsparse_imifa` 在原始 IMIFA 的 `zMAP`、`q_g` 下做后处理。旧版 Olive 六簇及各簇 q 可由 Git 历史里的 RDS 追溯。选择无法反馈到分区，推动了联合建模。 |
| 5–8 月，联合 Group-ReLU | FS4–FS8 讨论阈值学习、组门、均值与协方差共同提供分簇信息，并用有限 G/q 对照隔离问题。历史代码及方法文档记录了 neuronized sparse MFA、行 MGP/AGS、固定 G 的 Group-ReLU 和以谱统计量替换 AGS。门控均值仍是保留的理论方向。 |
| 9–10 月，从固定 G 到 PYP | `0aef594` 曾同时保有有限和 PYP 源文件。第二轮增加 indexed moves、部分折叠及新的单侧 split 提议，后在 `48a0325` 拆分入口和后端。特定有利模拟能开簇，困难模拟仍高度依赖初值且存在错误合并。 |
| 11 月，高维 nuisance 与分区混合 | `48a0325` 的研究包保留受控反事实、变体、参考检查和短链结果。Astra 的 V6/V7 与独立的 Phase 1 原型探索参数耦合和跨分区混合，保留为历史诊断。 |
| 11 月，Olive 四模型 | `4dac05f` 收录四模型 QMD、渲染表图和有限混合实现。该例可展示 RS-MIFA 的簇特异性 loading 行 PIP，并分别比较细粒度 Region 与粗粒度 Area 的分区关系。 |
| 12 月，论文范围确认 | 收束到已有 MIFA 上的簇特异性 feature-selection contribution，使用已有证据组织论文。高维混合和采样器重构作为已知局限与独立后续研究。 |

## 文档入口

- [原生 IMIFA 的稀疏边界](NATIVE_IMIFA_CEILING.md)记录双链与独立数据检查、协方差诊断以及本轮可支持的模拟范围。

- [模型与模拟证据](../file/RS_MIFA_methods.qmd)集中说明有限混合、行门、MGP slab、支持汇总和论文可引用的既有模拟。
- [Olive 四模型报告](../test/olive_four_models.html)保留有限混合与 PYP 两组实证对照。旧采样器原型和历史实验可按提交 `7021604` 的原路径追溯。
- [在研记录](ONGOING.md)与[研究状态](STATE.md)记录证据范围和已核对的输出。[迁移核验报告](RECONCILIATION_REPORT.md)记录首次清点时的仓库布局。
