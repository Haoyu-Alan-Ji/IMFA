# IMFA / RS-IMIFA 迁移核验报告

首次核验日期为 2026-12-07（America/Chicago）。知识库交付到主工作树 `E:/positron/IMFA/codex/`。基础模型可追溯到 `48a0325` 的 second-round PYP 实现，首次核验时尚未提交的 Olive 四模型 HTML 和两条 Phase 1 A pilot 短链已由 `4dac05f` 收录。高维联合后验的可靠分区探索仍未得到验证，后续研究方向有一处需要用户确认的记录冲突。

## 仓库、版本与现有产物

- 交付目录所属的 Git 根目录为 `E:/positron/IMFA`。交付前 `main` 和本地记录的 `origin/main` 指向 `4dac05f`（12-07，`codex clean`），工作树干净。`origin` 是 `https://github.com/Haoyu-Alan-Ji/IMFA.git`。未访问远端。首次核验使用会话提供的 `C:/Users/Alan/.codex/worktrees/0351/IMFA`，起始干净，detached `48a0325`。此前提交包括 `48a0325`（11-11，`ultra`）、`0aef594`（09-14，`sparse imifa`）、`56cc12d`（08-02，`sparsemfa`）、`4b6213b`（03-31，`report required`）、`bde63ee`（03-06，`detect mgp compression`）。
- 首次核验时，主工作树有两份未暂存的 `R/rs_imifa*.R` 改动，以及未跟踪的 `codex/PROJECT_MEMORY.md`、`RS_IMIFA_Phase1_V6/`、`RS_IMIFA_OLIVE_4way/`、`test/olive_four_models.{qmd,html}`、`test_rs_imifa_olive.R`、`file/RS_IMIFA_ASTRA_OLIVE_extended.qmd`。交付前核对 Git 历史，以上均已由 `4dac05f` 纳入版本历史。两份模型改动与 Olive 独立包中的源文件对应。
- 提交版的 `R/` 是 wrapper、MCMC backend、DGP 与对照入口，`test/` 是两份手工 QMD，`file/` 是整合方法、实验 notebook 与第二轮实验报告。`data/` 有可读取的两个旧 Olive RDS。根目录的研究 ZIP 和 HTML 交付包含 11 月研究包；内部有参考 CSV、RDS、logs 和 PNG。主工作树额外含四模型 HTML、Phase 1 RDS/checkpoint、独立包及备忘录。核验范围内未发现原论文 PDF、完整 Astra audit HTML 或论文投稿成稿；可继续引用已有方法 QMD 和报告，扩展备忘录 `assets/` 的图与样式仍未定位。两工作树中未找到现有 `AGENTS.md`，根 `README.md` 原只有项目名。
- 证据来自本地 Git 历史、版本对照、源码、存档和输出内容。本次用 R 解析核心 `.R` 并只读打开有关 RDS，读取 HTML 结果表和图的记录。未执行 sampler、Quarto render 或既有实验脚本。检查时未见可识别的本地 R/Rscript/rsession/Quarto 进程；历史任务可能在其他环境。

## 研究记忆逐项核对

| 研究记忆 | 仓库匹配与现状 |
|---|---|
| 原始 IMIFA、因子数和行选择是不同问题（§2.1、§3.1） | Git 早期文档及方法 Stage 1 保留原始 IMIFA/MGP/AGS。当前实现沿用 PYP/独立 slice 与层级 MGP，改为有限工作 K 加谱有效 q。`factorControl()`、原生 Gibbs 脚本和 CUSP 是历史线索，当前未见 CUSP 或 AGS 转移。文献原参数与仓库默认值分别保留。 |
| `Rsparse_imifa`、`fs_RS`、`Rsparse()` 与早期 Olive（§2.2） | `4b6213b:test/fs2.qmd`、`56cc12d:R/RS.R`、`0aef594:R/RS.R` 确认固定分区、固定 q 的后处理。旧 RDS 确认六簇和 q；选中数未找到原始后处理输出。当前联合入口与旧输出字段不同。 |
| 联合 Group-ReLU、两类信号与全局阈值（§2.3、§3.2） | 已实现精确 loading-row gate、可学习全局阈值、active-row MGP 和包含 gate 后协方差的 allocation likelihood。当前 `mu_g` 与 `psi_g` 独立于 gate 更新，历史 `mu0 + D_g a_g` 的均值门尚未实现。残差仍可携带分组信息。群结构的数学灵感也仍待发展。 |
| FS8 的优化版、q 对照、warmup 和退火（§2.4、§5.2） | 固定 G/未知 q 和 AGS 问题能在历史方法与 `0aef594` 代码体系定位；尚不能把该历史文件等同于记忆中的 494 行版。没有找到三份命名的 sigmoid/warmup 交付和对应原始结果。当前函数头没有 warmup 或 sigmoid；只在历史版本语境下引用其 ARI/PIP。当前 `simfun()` 与 FS8 一套参数相符，`simfun_study()` 默认 q/strengths 不同；两个函数的默认标量 n 都表示每簇。`simfun1`、`dominant_true_for_est_cluster`、`eval_support` 的原名未定位。 |
| PIP、q 和 relabel（§3.3） | `48a0325` 的 Hungarian 代价用样本重叠，Dahl 代表分区基于 modal-G PSM。PIP 来自对齐后 modal-G 且簇占据抽样的离散门事件。早期特征级输出约定不对应当前 `row_summary` 等对象。实际全局 threshold、`omega` 和变量级 `psi_rate` 均保留。 |
| 不稳定性、nuisance 与审计（§2.5、§4、§5.1） | 11-11 ZIP 含真实 nuisance 对照、局部测试日志及 7 个 smoke 的 RDS/CSV。R0 的 oracle 误差与 p240 训练/测试数值匹配。ZIP 确认 mean-collapsed kernel、NIG 独立/共享及组合变体的源与测试，它们以实验包形式存在，和 V2–V7 的精确映射未知。Phase 1 原型与两条 A 短链确实存在于主工作树；对应历史 V6 A/C 的原始代码和完整链仍缺。V2/V3/V5/V6/V7 的若干数字得到本地衍生备忘录佐证，证据仍停留在报告级。 |
| 7 月丢失检查点、后续大批测试（§4、§5.1） | [10 月报告](../file/RS_IMIFA_report.qmd#L20)记载完成 66 次初值筛选、小规模 PYP/slice 检查，以及 joint parent–child split 在有限状态通过检查、实际 RS 链零接受（包括额外三个数据 seed）。整合 notebook 载有较早 p150/p240 stress 和 p60 local/pooled 单 seed 对照。上述早期原始结果、local vs pooled 独立验证的最终表及正式 p150/p240 长链未定位。11-11 包里 132 项正式计划的执行数为 0，此数限定在该交付包。 |
| Olive 四模型（§2.6、§5.3） | 实际文件是主工作树 `test/olive_four_models.qmd` 和 `.html`，完整结果、PCA 和 PIP 图均可读。`K=3` 是 RS 工作上限及原生模型的起始因子维数，有限为 9 个候选组件，PYP 初始为 7。配套独立 QMD 的 G_init=9、prior `(3,4,2)` 与已渲染 QMD 的 G_init=7、RS prior `(20,38,2)` 不同。旧单模型脚本又用 G_init=10。RS-IMIFA 的 Area/Region ARI 与记忆一致；旧 G 占据百分比没有匹配到原始链。 |

当前公式、参数、代码定位和输出表详见 [研究状态](STATE.md)。阶段完整推导继续沿用 [方法整合 notebook](../file/RS_IMIFA_methods_integrated.qmd)，报告级历史数据沿用 [历史实验表](../file/RS_IMIFA_tests_integrated.qmd)和 [第二轮报告](../file/RS_IMIFA_report.qmd)。前一版 `group_sparse_imifa.R` 单文件引用、FS8 warmup 说明及原 `olive_four_models_visual_diagnostic.qmd` 文件名均已过时。整合实验 QMD 的 setup 仍硬编码两份缺失的 `second_round` 源文件，直接渲染会在 setup 停下。两个手工 QMD 已引用当前拆分源码。迁移只记录此差异。

## 已确认的最新进度

1. **主工作树的实证结果。** 已渲染 HTML 给出 RS-MIFA、MIFA、RS-IMIFA、IMIFA 的 9-Region ARI `.6787/.6836/.7922/.7491`，3-Area ARI `.4920/.3875/.4944/.5965`。RS-IMIFA 代表分区占据 10 簇。按地理标签事后合并的数字来自另一份备忘录，只能解释细粗层级的关系。四模型的 sampler 原始对象、包版本和源码指纹仍缺，现有结果是单 seed 的探索性实证。
2. **Phase 1 的真实输出。** 同为 data seed 200 和 fit seed 700 的 `p20/p60` A pilot 各完成 600 sweeps，后验各保留 70 draws，交换接受 `24/210` 和 `10/210`，往返为 0。其 RDS 与已完成的 checkpoint 都可读。交付 QA 中“交付环境未运行 R”的记录适用于原交付；当前目录已有后续运行产物。当前 backend、runner 与交付清单不同，确切的 pilot 源码快照仍待追溯。未定位 Phase 1 Cstar 或正式四链输出。
3. **高维机制和实现边界。** 三 seed 的受控 oracle/nuisance 数据支持维数增加后的参数估计过拟合，无法给完整 RS-IMIFA 的高维失败作单一归因。提交版 Group-ReLU、MGP、PYP/slice、谱 q、重标记逻辑与现有方法开头的描述在静态检查中对上。均值门、CUSP、完整原 V6 bridge、可信跨模态混合与 p150/p240 稳健恢复仍是开放问题。

## 需要用户确认与续接位置

1. **研究主线。** 11 月 15 日的研究记忆记录选择 V6、先 C 后有限 B。`4dac05f` 收录的扩展备忘录提出停止复杂采样器开发，回到原始 Group-ReLU + MGP + PYP 与 Olive 实证。请确认备忘录是否代表后续用户决策，以及是结束采样器探索还是收束当期报告。确认前保留两种讨论停点，以 cluster-local 约束和既有证据为共同基础。
2. **原始证据位置。** 请确认完整 Astra audit HTML、原始 V6 source/kernel checkpoint ZIP、7 月工作目录或结果清单是否还有可读本地位置。这决定哪些分区诊断可从旧产物补齐。Phase 1 若继续，先厘清历史 V6 与本地 A/Cstar 的关系、pilot 的确切代码和未完成的独立链，避免根据相同名称续错版本。
3. **Olive 实证口径。** `4dac05f` 已收录 `test/olive_four_models.{qmd,html}`，以 `G_init=7` HTML 为当前可查的四模型数值来源。更完整的原始 chains、包版本和渲染源码指纹仍有待追溯。若研究阶段转向实证收束，可从其分区、PIP 和三层标签解释继续。

更完整的开放问题与假设保存在 [在研问题](ONGOING.md)，已确认约束和待澄清决策见 [研究决策](DECISIONS.md)。迁移核验已完成。后续常规工作记录由 Codex 直接更新到 `codex/`。

## 知识库变更

- 补充根目录 [README](../README.md) 作入口，新建 [AGENTS.md](../AGENTS.md)，记录 Chat/Codex 分工、研究与执行边界、代码、实验、写作和工作记录更新规范。
- 在 `codex/` 维护 [PROJECT](PROJECT.md)、[STATE](STATE.md)、[ONGOING](ONGOING.md)、[DECISIONS](DECISIONS.md) 和本报告。详细方法及实验报告沿用已有 QMD/HTML，`STATE.md` 给出新增证据、关键结果和版本关系。
- 保留主工作树中的原始 [PROJECT_MEMORY.md](PROJECT_MEMORY.md)，SHA-256 为 `0b7d2592934e5d0375971a1e9f3586d6a3c4b876113e0dd1ed4b3de95ec57c2a`。原有程序和输出保持原样。
- 知识库交付仅修改或新增 Markdown。无提交、Push、远程修改、上传或新计算实验。
