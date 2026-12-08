# 研究决策

| 决策 | 理由与适用范围 |
|---|---|
| 联合学习分区、有效因子维度和行支持 | 固定 `zMAP/q` 的后处理只解释既有分区。均值和 loading 均可携带分簇信息。精确 loading-row gate 已实现，均值与 loading 一起门控的目标保留在理论讨论。 |
| 将行选择、列维度、协方差、分区和混合分别解释 | 连续 MGP shrinkage、谱维度和精确行零代表不同统计对象。q=0 在模型中合法，已知真 q>0 的模拟中须解释为何未恢复。 |
| 原生 IMIFA 保留为对照，初始化独立产生 | FS8 记忆记录了原生初始化分区在困难模拟中表现不足。保留 native baseline 的比较价值，历史上拒绝用其失败分区作为 `z_init` 或 ARI gate。 |
| 保留历史 warmup，早期 sigmoid annealing 未采用 | 历史对照中 warmup 只冻结 allocation；退火的 ARI 增益小且 active PIP 下降。适用于当时的历史版本；本地现有 code 不具备该 warmup 参数。旧版说明以记忆中的优化版为准，494 行精确文件仍未定位。 |
| 11 月 15 日记录采用 cluster-local 结构和 V6 研究基线 | 保留同类局部先验结构，暂缓跨簇共享主线、复杂 split–merge、广泛调先验；如果 split–merge 持续拒绝则放弃。先研究耦合 C、有限探索跨模态 B、暂缓 A。共享 nuisance 的数字是对照结果。当前提交版本已有全局共同超参数，其范围与共享 cluster-specific nuisance atom 参数是两个层次。 |
| 冻结科学问题后设计可识别的对照 | 早期仅移动截距的阶段设计没有隔离研究机制。留存失败、独立种子、训练/测试及多链 partition diagnostics。高训练 ARI 或单簇 PSM 一致不足以支持方法推广。 |
| Olive 保留 Area、Region 和四组地理层级 | 有限候选数和 PYP 推断的占据数分别报告；PIP 描述行活动。原始比较和使用标签后验合并的诊断用途不同。 |

决策来源与原始措辞见 [研究记忆 §2、§5、§6、§7](PROJECT_MEMORY.md)。

## 待确认的方向

主工作树 `file/RS_IMIFA_ASTRA_OLIVE_extended.qmd` 提出停止复杂采样器开发，回到原始 Group-ReLU + MGP + PYP 与 Olive 实证。这与研究记忆中 V6 优先的用户决定冲突。备忘录的 QMD 文本可读，引用的 `file/assets/` 不在该主工作树，未定位已渲染成品或用户确认。因此记录两个研究停点，等待用户确认是否采纳备忘录及其适用范围。
