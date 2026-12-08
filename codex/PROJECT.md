# IMFA / RS-IMIFA 项目概览

项目与 UMN 的 Thierry Chekouo Tekougang 合作，从 Murphy、Viroli 与 Gormley（2020）的高维 Bayesian model-based clustering 出发，探索对未知分区、簇内有效因子维度及簇特异性变量支持的联合学习。原论文的 IMFA 指无限混合、有限因子，IMIFA 指两层均无限；本仓库沿用 `IMFA` 名称，当前提交版 RS-IMIFA 在混合层使用 Pitman–Yor，在因子层以有限工作维数 `K` 加谱统计量汇总有效维度。原论文出处与研究动机见 [原始研究记忆 §1、§3](PROJECT_MEMORY.md)。

## 研究演进

| 阶段 | 进展与留下的问题 |
|---|---|
| 2026 年初，原始 IMIFA 与因子数 | 原生 IMIFA、MGP 和 AGS 形成基线。3 月明确把因子列选择与变量行选择区分开。CUSP 是替换 MGP+AGS 的探索，当前提交版未见这一实现。可追溯到 `7f59a75`、`bde63ee` 和方法文档 Stage 1。 |
| 3–6 月，固定分区后的行选择 | `4b6213b:test/fs2.qmd` 及 `56cc12d:R/RS.R` 的 `Rsparse_imifa` 在原始 IMIFA 的 `zMAP`、`q_g` 下做后处理。Olive 的六簇及各簇 q 在旧 RDS 中可读。选择无法反馈到分区，推动了联合建模。 |
| 5–8 月，联合 Group-ReLU | FS4–FS8 讨论阈值学习、组门、均值与协方差共同提供分簇信息，并用有限 G/q 对照隔离问题。历史代码及方法文档记录了 neuronized sparse MFA、行 MGP/AGS、固定 G 的 Group-ReLU 和以谱统计量替换 AGS。门控均值仍是保留的理论方向。 |
| 9–10 月，从固定 G 到 PYP | `0aef594` 曾同时保有有限和 PYP 源文件。第二轮增加 indexed moves、部分折叠及新的单侧 split 提议，后在 `48a0325` 拆分入口和后端。特定有利模拟能开簇，困难模拟仍高度依赖初值且存在错误合并。 |
| 11 月，高维 nuisance 与分区混合 | `48a0325` 的研究包保留 nuisance 反事实、变体、参考检查和短链实际结果。后续 Astra 讨论把困难分为目标后验偏好 A、跨分区探索 B 和参数耦合 C。11 月 15 日记忆记录了 cluster-local 约束和 V6 优先级。本地主工作树还保有独立写成的 Phase 1 原型和两条短链。 |
| 11 月，Olive 四模型 | 主工作树保有四模型 QMD、完整的渲染表图和有限混合补丁。细粒度 Region 与粗粒度 Area 表现不同。另有本地备忘录提出收束采样器研究，研究方向的授权状态仍待确认。 |

## 文档入口

- [方法与推导](../file/RS_IMIFA_methods_integrated.qmd)沿用现有整合文档，其开头和 Stage 6 对应提交版，Stage 1–5 保留历史。版本差异和静态核对见 [研究状态](STATE.md)。
- [实验配置与历史结果表](../file/RS_IMIFA_tests_integrated.qmd)、[第二轮实验报告](../file/RS_IMIFA_report.qmd)和 [11 月研究包报告](../RS_IMIFA_research_report.html)继续承载配置、表图和实验解释。最新可查的结果及来源汇总在[研究状态](STATE.md)。
- [在研问题](ONGOING.md)保存尚未解决的思想、假设和现有讨论停点。[研究决策](DECISIONS.md)记录约束和待确认取舍。[迁移核验报告](RECONCILIATION_REPORT.md)记录这次核对及证据边界。
