# 在研问题与讨论停点

## 高维不稳定性、参数耦合与跨模态探索

问题是保持 cluster-local Group-ReLU 的情况下，为什么加入纯噪声维数后联合后验探索急剧恶化。记忆中的 A 是目标后验偏好错误分区，B 是跨分区模态探索不足，C 是 gate、因子、均值、残差和分区的参数耦合。三者的相对贡献仍未分离。`V6-A` 中的 A 是算法版本名，指 augmented likelihood tempering；`V6-C` 是历史 global bridge 的版本名。

- 在真条件分布下，若新增变量对各簇有同一密度且与信号块独立，其似然比抵消。逐簇估计 nuisance 均值和方差以后，这个抵消未必保持。R0 类的受控对照已在存档 CSV 中核实。空 atom 在若干维上的小代价累积，可压低新簇通路和联合提议的接受率。该解释还需与错误 gate、PYP 目标形状、初始化和链的探索范围联系，现有对照未识别各项的相对贡献。
- 本地主工作树的 `file/RS_IMIFA_ASTRA_OLIVE_extended.qmd` 补充了历史证据。V2（Gaussian mean collapse / pair-block）报告 p20 延长链 PSM RMS 约 `.363`；V3（PGAS + threshold interweaving）报告 p60 约 `.747`；V5（原始基线四链）报告 p60/data200、201 分别 `.4055`、`.5388`。V6-A 在两个 p60 数据 seed 上分别为 `.4085`、`.5404`；记忆记录对应链的 G 为 `3/3/3/3` 和 `1/1/1/2`。V6-C p60/data201 的 `.0083` 主要来自单簇，ESS/R-hat 也未达标。V7 记录是 208 次中一次接受，历史记忆补充为反向 merge、典型 split log-MH `-213.08`。这些多链数值来自现存叙述，尚缺原始轨迹。V4 的版本映射、V7 Count-DP 和 log-MH 分解仍待原始记录。
- 当前能检查的是从提交版 second-round 基础独立编写的 Phase 1。A 保留 augmented likelihood-power target，hot allocation 依赖积分掉 `eta` 后的归一化项；本地 backend 又加上积分 `eta` 的换温更新。Cstar 用回文温度路径、固定索引前缀内的随机扫描和路径空间 MH 修正，联动 z、eta、mu、psi 和 slab，保留 gate/超参数。相应公式和限制在主工作树 `RS_IMIFA_Phase1_V6/README.md` 与 `R/phase1_bridge.R`，README 中 A 的 swap 说明需与当前代码区分。Phase 1 两条已保存 A pilot 的结果见 [研究状态](STATE.md)。历史 V6-C 的原始 bridge 目标与完整推导仍未恢复。
- 可保留的开放问题包括条件化与边缘化怎样改变耦合、阈值坐标的可逆重参数化、对 gate/score/loading 做低复杂度的联动、以及保持 target 不变时 B 有限探索是否确实改变分区。11 月 15 日的记忆建议先 C、有限探索 B、暂缓 A；后来本地备忘录建议回到基础模型与实证收束，取舍待确认。参见 [研究决策](DECISIONS.md)。

## 联合行门、均值和有效维度

FS4–FS8 希望用 $\beta_j=H_\lambda(V_j)G_t(U_j)$ 的潜变量阈值表达，以及 $x_i=\mu_0+D_g(a_g+B_g\eta_i)+\epsilon_{ig}$ 的 group activation，将均值偏移和共同因子贡献一起交给门。后者给出 $m_g=\mu_0+D_ga_g$ 和 $\Sigma_g=D_gB_gB_g^\top D_g+\Psi_g$。关闭一行可取消上述两类活动，若残差方差仍簇特定，该行仍可能影响 allocation。选择的对象需继续明确为 loading-row activity、均值/因子共同活动，或更广的判别相关性。提交版与本地 Olive 主体代码实现 loading 门，独立采样的均值没有乘门。全局阈值表达保留了一个可学参数，早期 cluster/global 模式比较和从近世代数群结构寻找理论基础仍是历史想法。

早期免门控实值 slab、有效 loading 和谱有效维度回答不同问题。按全部变量行计数的列冗余判据可能受大量精确零主导；对未门控 slab 计数则可能给未进入似然的系数过高权重。提交版已用固定工作 `K` 加谱 q 统计替代 AGS，精确因子数选择、过度压缩及 q=0 在真 q>0 场景中的区分仍是开放问题。3 月 CUSP 提案和 FS8 的 fixed-z/fixed-psi、固定 q、warmup/annealing 历史诊断保留在 [研究记忆 §2、§5.2](PROJECT_MEMORY.md)。没有证据显示 CUSP 或仅冻结 allocation 的旧 warmup 已接入当前 backend。

原生 IMIFA 在历史模拟的弱表现支持把它留作比较。FS8 报告固定 q 的 ARI `.323–.354`、高 q `.144`、AGS `.231`、oracle `.612`；历史 warmup ARI `.2011→.2839`，退火 `.2974` 且损害 active PIP。这两组数值缺可定位原始输出。后续解释应区分行支持、有效 q、协方差、分区和后验混合，避免仅取其中一个指标。提交版的 PIP 输出及 relabel 定义已经确定，异于早期 `fs_RS` 特征表和讨论中的 PIP relabel cost。

## Olive 与旧检查点

- 四模型 QMD、HTML、参数和结果已定位，见 [研究状态中的实证结果](STATE.md#olive-四模型实证)。待核对原始 chains、包版本、渲染所用源码指纹及后验不确定性。RS 的高 Region ARI、低 Area ARI 和较多簇之间的关系可继续在 Chat 解释；真实标签指导的事后合并只用于诊断。
- 第二轮 notebook 保留了 local vs pooled 单 seed 对照和较早 p150/p240 stress 条目。[10 月报告](../file/RS_IMIFA_report.qmd#L20)明确记载 66 个 initialization-screening fits 已完成，并按仅依赖 X 的规则选出 local spectral 做独立验证；该验证的最终表缺失。报告还记载 small-model 条件分布检查，以及历史 joint parent–child split 通过有限状态检查、在实际 RS 链中包括额外三个数据 seed 都未获接受。当前 Git 中的单侧 split 与该已报告的历史原型是两个版本。上述 66 个原始输出、验证对象、分区轨迹及更晚正式长链的逐条结果未定位。先确认这些产物的目录或清单，再决定哪些科学问题仍需要实验。
