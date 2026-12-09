# 当前论文工作与后续研究

## 当前论文 · 用已有证据支持簇特异性选择

按 [最终范围决定](DECISIONS.md)，当前工作是整理已有 RS-MIFA 模型与结果，写清整行 Group-ReLU gate 如何让每个推断簇拥有自己的 $S_g$。先核对候选证据的代码版本、混合类型、DGP、seed、支持定义、簇匹配规则和输出位置，再用少量可追溯的案例组织论文。

| 论文要回答的问题 | 已有证据与待核实之处 |
|---|---|
| 能否从已知真支持中识别活跃行？ | 固定 G 的 Group-ReLU spectral MIFA 已有结果使用真标签初始化，随后更新分区。三个簇的逐簇 F1 均为 `1.000`，ARI 为 `.5295`，三簇共用前 5 个真活跃变量。可用于说明行选择和分区准确度各回答一个问题。 [固定 G 模拟与结果](../file/RS_MIFA_methods.qmd) |
| 能否恢复随簇变化的真支持？ | 优先在已有产物中核实部分重叠或大小不等的支持设计（`geometry_partial`、`geometry_unequal`），当前可定位它们的 DGP 与配置，完整拟合输出尚未核实。已有 `strong3_G2` 报告使用三组不重叠真支持，逐簇 F1 为 `1/1/1`，但这是 PYP 分支、强信号单 seed 的历史结果。引用时标明版本，并优先寻找有限混合 RS-MIFA 的异质支持结果。 [异质支持设置与历史结果](../file/RS_MIFA_methods.qmd) |
| 相较原始 MIFA，增加了什么？ | 配对展示已有 RS-MIFA 与原始 MIFA 的共同数据和配置，单列原始 MIFA 缺少的簇内行选择输出。常规载荷收缩、有效 q、PIP 和阈值化的 $\widehat S_g$ 分别解释。Olive 已有同数据、同迭代预算的有限混合对照，先验和占据数仍有差异。 [四模型配置和对照](../test/olive_four_models.qmd) |
| 真实数据能否展示不同的估计支持？ | Olive 用已有 RS-MIFA PIP 热图或簇特异性行表展示变量模式，ARI 与地理标签比较单列。真实支持未知。RS-IMIFA 结果如被引用，明确标为 PYP 分支。 [Olive 图表](../test/olive_four_models.html) · [结果与配置](STATE.md#olive-四模型实证) |

模拟结果按推断簇与真簇的匹配报告逐簇 TPR、FPR、F1 或 PIP，ARI 和 occupied $G$ 单列。$G$ 与真值不等时仍能描述估计支持；只有在匹配有明确含义时才把它与真支持比较，记录无法匹配、合并或拆分的情况。案例取舍以它能支持的主张和证据完整性为准，保留影响所选结论的限制。论文先使用现有数据和输出。

## 已知局限与后续研究

高维 nuisance 场景中，行门、载荷、均值、残差和分区的联合后验探索可能困难。历史 V6-A、V6-C 与 V7 等实验记录见迁移时的 `7021604:file/RS_IMIFA_ASTRA_OLIVE_extended.qmd` 和[迁移报告](RECONCILIATION_REPORT.md)。这些诊断用于解释既有局限。平均场景表现、单 seed 有利案例和单簇 PSM 需按证据范围解读。

本论文完成后，独立研究 MCMC/Gibbs inference 的参数分块、边缘化更新及跨模态探索。早期共同均值门、CUSP、warmup 和阈值的讨论保存在[原始研究记忆](PROJECT_MEMORY.md)。

本轮历史分区调查已结束。现有初值、容量和两套已有残差先验未能稳定恢复高维分区；行选择与分区恢复继续分别报告。模型偏好与有限链混合的相对作用留给独立的推断研究。[Failure Resolution Map](FAILURE_RESOLUTION_MAP.md)
