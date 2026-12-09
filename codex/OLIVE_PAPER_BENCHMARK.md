# Olive 原生 IMIFA 论文 benchmark 与 RS-IMIFA 对照

**Murphy、Viroli 与 Gormley 的原生 Olive benchmark 已独立复现。** 在论文引用的 IMIFA 2.1.0 中，新跑的 50,000 次链得到四个占据簇。重排簇编号后，572 个 MAP 标签与作者保存的分区逐个相同，各簇因子数众数同为 6、3、6、2。与三个 Area 的 ARI 为 .937080，四舍五入即论文的 .94。与九个 Region 的 ARI 为 .520790，后者由归档标签另行计算。上一轮四模型 QMD 的 6,000 次链只属于那次项目实验。原生论文参照以本次还原的配置为准。[正式论文，§3.1 及 Tables 1–3](https://doi.org/10.1214/19-BA1179) · [作者保存的 Olive 后验](https://github.com/Keefe-Murphy/IMIFA/blob/b38b336d9f9fc27589c79fb06f9040830fe20d12/vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda)

## 同一批油样上的结果

| 模型或结果来源 | Modal G | 簇内因子数 | 3 Area ARI | 9 Region ARI | 采样耗时 |
|---|---:|---|---:|---:|---:|
| 期刊论文 Table 2 | 4 | 6/3/6/2 | .94 | 未报告 | 原刊相对时间 1.00 |
| 作者 2.1.0 存档，重算标签 | 4 | 6/3/6/2 | .937080 | .520790 | 存档未载 |
| 本机 2.1.0，50,000 次 | 4 | 6/3/6/2 | .937080 | .520790 | 376.06 秒 |
| 本机 2.2.0，相同论文参数，50,000 次 | 6 | 6/6/4/3/3/2（包原序） | .561275 | .787876 | 316.94 秒 |
| RS-IMIFA，K=3，10,000 次 | 12 | 1/3/3/3/3/2/3/3/1/1/2/2 | 0.366044 | 0.694021 | 565.69 秒 |
| RS-IMIFA，K=6，10,000 次 | 9 | 1/2/2/3/4/4/3/0/1 | 0.526993 | 0.843293 | 542.80 秒 |

原生 Q 来自包的自适应因子计数。RS 表中各数为其代表分区逐簇的有效秩众数，由载荷的白化谱计算。原生和 RS 均在无地理标签的条件下拟合。按用户最终确定的预算，原生 50,000 次、RS 10,000 次，均预热 20%、每 2 次保留 1 次。原生耗时为采样时间，RS 为公共拟合入口返回的总时间，含该入口自带的后处理。[五个来源的数值对照](olive_paper_benchmark/comparison.csv) · [X 和初始分配逐项核验](olive_paper_benchmark/rs/shared_start_check.csv)

### 作者四个簇怎样对应地理区域

原论文的北部细分有明确含义。第 3 簇是全部 Umbria 50 份、全部 East Liguria 50 份和 3 份 West Liguria。第 4 簇是另外 48 份 West Liguria。对三区与四个推断簇的列联表如下，原文、作者存档和本机 2.1.0 新链逐格相同。

| Area | 簇 1 | 簇 2 | 簇 3 | 簇 4 |
|---|---:|---:|---:|---:|
| Southern Italy | 323 | 0 | 0 | 0 |
| Sardinia | 0 | 98 | 0 | 0 |
| Northern Italy | 0 | 0 | 103 | 48 |

一致的是代表分区与 Q 的众数。链内不确定性有差别，作者的 20,000 个保留抽样中有 17,937/1,918/145 次占据 4/5/6 组，新链为 14,842/5,158/0 次，两者 G 的 95% 区间都为 [4,5]。作者的后验均值 E(α)=.48253、E(d)=.01161，Pr(d=0)=.88695。新链为 .49927、.00951、.89915。这些量均从抽样计算。工作因子上限 6 在作者存档与新链中均被触及。两个 q=6 应按此边界解读。原包对 MAP 采用模态 G 内对齐抽样、按样本取众数的定义。Q 的后验频数按模态 G 的抽样为分母。[作者逐簇 Q 分布](olive_paper_benchmark/historical/archive_Q_distribution.csv) · [本机逐簇 Q 分布](olive_paper_benchmark/historical/refit_Q_distribution.csv) · [逐样本分区](olive_paper_benchmark/historical/refit_partition.csv)

本轮直接核验了版本、数据缩放、双 RNG、迭代预算、预热与间隔、PYP、uniqueness、MGP、初始化和后验提取。原版采样成功后，旧后处理器第一次因当前 Rfast 已废弃 `sort_mat` 而中断。沿用已保存的链，仅让后验混淆概率矩阵的逐行排序走 Rfast 文档给出的替代函数。另用原始 20,000 次分配和 Q 独立重建 MAP、众数和混淆矩阵，得到相同结果。这一兼容问题发生在抽样之后。[版本与参数逐项对应](olive_paper_benchmark/REFERENCE.md) · [历史包复算](olive_paper_benchmark/historical/README.md) · [独立原始抽样核验](olive_paper_benchmark/evidence/independent_fresh_210.R)

### 为什么上一轮原生结果与论文不同

本机 2.1.0 与 2.2.0 的标准化矩阵、572 个初始 HC 标签、25 个初始组、工作上限 6、预算、均值/独特方差/MGP/PYP 的指定值和外部种子均相同。2.2.0 的全部 20,000 次抽样都占据六组：南部 323 份油样被精确拆为 195+128，作者的北部 103 份油样的组拆成 61+42，Sardinia 98 份油样的组与另一北部 48 份油样的组均完整保留。它与作者 MAP 的 ARI 为 .613527。2.2.0 的九区 ARI 较高，三区 ARI 较低。这里的分数变化有具体的细分来源。单次配对可以把差异定位到不同包版本的采样轨迹，现有证据不足以指定哪一行代码或哪个转移造成差异。[成员交叉表](olive_paper_benchmark/native_current/current_confusion_archive.csv) · [现版全后验摘要](olive_paper_benchmark/native_current/CURRENT_RESULTS.md)

旧项目 QMD 改变过预算、G/Q 起点与 κ，不能作为论文参数的替身。此次两个版本都用相同论文设置以后，只有历史版重现论文分区。这同时解释了为什么不能拿安装环境里的任一原生结果直接替代已发表参照。2.2.0 第一次采样结束时，导出程序未识别折扣抽样的稀疏存储类型。修正导出后以同种子、同配置确定性重放。这里只统计成功归档的一条轨迹。[现版参数核对](olive_paper_benchmark/native_current/CURRENT_PROTOCOL.md)

## RS-IMIFA 的分区与行选择

K=3 主配置给出 12 个占据簇。它保留了原论文四组之间的边界，同时将南部 323 份油分成 152/82/54/29/4/2，将 Sardinia 的 98 份分成 64/34，将北部的 103 份分成 48/46/9。北部另一组 48 份完整保留。三个 Area 的 ARI 降至 .3660，对九个 Region 的 ARI 升至 .6940。对照作者原分区，四组的组内油样对分别有 32.0%、54.2%、41.9%、100% 在 RS 中仍同组。[逐油分配](olive_paper_benchmark/rs/rs_partition.csv) · [与作者四组的交叉表](olive_paper_benchmark/rs/rs_overlap_native.csv)

这些拆分的含义并不相同。

- **Sardinia 的两个组有化学与地理对应。** 64 份油均来自内陆，另一个组有 33 份沿海和 1 份内陆。两半链中，跨这两组的平均共聚概率分别为 .010、.008。两组各选同样七种脂肪酸，仅 eicosenoic 的 PIP 低于 .5。内陆组的 linoleic 和 stearic 均值分别低 .87 和 .71 个全样本标准差，oleic 高 .66。在使用两组后验均值参数计算的高斯 Bhattacharyya 距离中，约 95% 来自均值项。这部分细分有独立于二值行选择的化学解释。
- **南部的同一产区内部也被拆开。** 两个南部组分别有 152、54 份油，其中 145、54 份来自 South Apulia。它们都选中全部八种酸，palmitic 与 palmitoleic 的拟合相关却分别为 .81、.39。全链前后两半的跨组共聚由 .316 变成 .181，边界的稳定性弱于 Sardinia。
- **微簇抓住了少数极端观测。** South Apulia 的第 299 和 307 份油在全部 4,000 次保留抽样中始终同组，两者的 palmitic 均处在本 Region 的高端，stearic 和 oleic 在低端。另有 4 份 Calabria 油的 oleic 高于同区其余 52 份。在模态 G 下，它们各自组内均有两种酸的 PIP 分半跨过 .5。这种局部共聚有数据依据。独立品种或独立协方差群的解释仍缺少外部验证。[化学水平、协方差和逐对共聚](olive_paper_benchmark/evidence/RS_CHEMISTRY.md)

K=3 的 96 个簇–酸组合中，82 个达到 PIP ≥ .5。各行 PIP、逐簇选中的脂肪酸和两半链支持变化见逐簇表。这里的选择描述该酸是否进入簇的因子载荷。真实活跃行未知。[逐簇支持和稳定性](olive_paper_benchmark/ROW_SUPPORT.md) · [K=3 PIP 图](olive_paper_benchmark/rs/rs_PIP.png)

K=3 的后验占据数为 12/13/14/15，次数为 2,054/388/1,483/75。前半保留抽样只有 54/2,000 次为 12，后半为 2,000/2,000。因而不能把主链解释成已经充分混合。上述条件 PIP 的前半估计尤其不精确。六个簇（共 411 份油）的有效秩后验众数等于 3，各簇触及工作列上限的频率均至少为 .998。南部 152 份油所在簇的第三个白化信号特征值均值为 17.90，相比有效秩阈值 1.5 仍大。这为只增加工作列数提供了可检验的理由。[占据数分半频表](olive_paper_benchmark/rs/rs_G.csv) · [逐抽样白化谱摘要](olive_paper_benchmark/rs/rs_spectrum.csv)

## 一次有论文依据的参数对照

原文在 Olive 的有限模型中比较 q=0,…,6。论文时期原生 IMIFA 从 6 列起步，限制在至多 6 列，作者四组中两组的 Q 众数为 6。因此把 RS 的 K 从 3 调到 6，保留同一 572×8 输入、25 组起点、种子 700、10,000 次预算、learned PYP 与原 RS 层级。K 同时影响载荷参数维度、协方差先验以及数值初始化，可识别的是此次改变 K 后的整体差异。两条单链不足以分离这些作用。[论文中的参数范围和适用条件](olive_paper_benchmark/evidence/PAPER_SENSITIVITY.md) · [公共设置与模型特有参数](olive_paper_benchmark/rs/RS_PARAMETER_MAPPING.md)

原作者的 MGP 讨论给出收缩的理论范围，未给出通过多组 MGP 或行门超参数提高 Olive Area ARI 的结果。附录在合成数据上比较的固定 α=.5、1、5（d=0），与原始 Olive 的 learned PYP 属不同实验。原文 ρ=.75 是 slice 工作设置。此次沿用 learned PYP，保持行门阈值、残差方差层级及 slice 参数固定。[正式论文](https://doi.org/10.1214/19-BA1179) · [作者附录](https://arxiv.org/pdf/1701.07010v6#page=21)


**多出的载荷列确实被使用。** 模态 G 从 12 降至 9。Area ARI 提高 .1610 至 .5270，与原论文仍相差 .4101。Region ARI 提高 .1493 至 .8433。与作者四组分区本身的 ARI 从 .4052 升至 .5773。南部 323 份油形成 198、123、2 份的三组。198 份组吸收了原 152 份组中的 144 份以及整个 54 份组，123 份组吸收了原 82、29、4 份组和余下 8 份。南部内部仍同簇的样本对从 32.0% 升至 51.9%。两个大组都选中全部八种酸，有效秩众数均为 4。第四个白化特征值后验均值为 4.28、11.49，在模态 G 条件抽样中有效秩至少为 4 的频率为 .9833、.9986。结果支持簇内协方差容量不足是南部过度拆分的部分原因。[逐项配对结果](olive_paper_benchmark/rs_k6/K3_vs_K6_metrics.csv) · [跨 K 成员对应](olive_paper_benchmark/rs_k6/K3_vs_K6_overlap.csv) · [后验谱](olive_paper_benchmark/rs_k6/rs_spectrum.csv)

**Sardinia 的分组比行选择更稳定。** 98 份油在两个设置下有逐一相同的 64/34 划分。均值项在两组高斯距离中均占约 95%–96%。K=3 两组各选同样七行。K=6 两组共同选中 palmitic、oleic、linoleic，内陆组另选 linolenic（PIP=.520），沿海组另选 arachidic（.791）。北部原 103 份分成 52/50/1，原 48 份组保持完整。K=6 的九组全都落在作者四组内部。南部两份极端油仍同组，但没有一行 PIP 达到 .5。北部单样本组同样没有行达 .5，其有效秩众数为 1。逐次谱秩与逐行边际 PIP 是两种不同的统计量。K=6 共选 41/72 个簇–酸组合，3/9 个组有一行 PIP 在分半链时跨过 .5。[逐簇行选择](olive_paper_benchmark/ROW_SUPPORT.md) · [地区交叉表](olive_paper_benchmark/rs_k6/rs_region.csv) · [K=6 PIP 图](olive_paper_benchmark/rs_k6/rs_PIP.png)

K=6 的 4,000 个抽样中，G=9/10/11/12/13 分别出现 2,934/614/308/110/34 次。前后两半 G=9 分别为 934/2,000、2,000/2,000。全链逐抽样 Area ARI 的中间 95% 为 [.480,.533]，Region 为 [.817,.878]。α、d 后验均值为 .994、.081，K=3 时为 .895、.203。两链的保留抽样触及 slice 上限 50 的比例分别为 K=3 的 .525%、K=6 的 .150%。K=6 超出实现对八个变量给出的保守因子可识别界。以上比较使用分区与协方差谱，单个载荷方向不宜作唯一解释。[逐抽样 ARI](olive_paper_benchmark/rs_k6/rs_ARI_distribution.csv) · [运行日志](olive_paper_benchmark/rs_k6/rs_run_10000.log)

**Olive 的结论。** 历史版 native IMIFA 重现了论文的三大 Area 表现和北部细分。RS 的两个设置都保留了这些边界，但在内部拆得更细，未达到原论文的 Area ARI。K=6 改善了南部的大规模拆分，也提高了与九个 Region 的一致性。Sardinia 有可重复的地理与化学对应，同一 Region 内继续分裂及 1–2 份油的微簇应作为过度拆分的局限。Olive 只有八个变量，与高维模拟中观察到的额外小簇应分别表述。单链及不同模型层级尚不足以把剩余差距归因到行门、独特方差、PYP 后验反馈或混合中的某一项。历史固定三组结果属于有限 MIFA，本轮 Olive 调查至此结束。[化学诊断](olive_paper_benchmark/evidence/RS_CHEMISTRY.md) · [复算说明](olive_paper_benchmark/rs/REPRODUCE_RS.md)

## 最终后处理 · 2026-12-09

K=6 的七个较大簇在 PIP .5–.9 的每档均保留两半共同支持的脂肪酸。C8（2 份）与 C9（1 份）始终为空支持。盲选父簇 C6、C7 后，矩匹配高斯投影的局部对数拟合分别损失 23.43、32.35，同时合并在全 572 份油上损失 54.38。保留原始 learned-PYP 九成分作为拟合结果，3、4、9 的整体科学分辨率仍未确立。[最终报告与合并反事实](olive_paper_benchmark/POSTPROCESSING.md)
