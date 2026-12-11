# Olive 主要成分吞并多个 Region 的诊断

**Method modification rejected（本轮不修改方法）。** 在 C6 的 123 份油中，八种脂肪酸足以区分 Sicily 与 North Apulia：留一分类正确 55/60，平衡准确率 .923。两个无地理标签的局部起点也找到相同的 29/94 代表分区。但两成分模型在四个留出折上都比一成分预测差，总对数预测得分差为 −72.46 nats。原版 IMIFA 也合并这两个地区。依照本轮停止条件，保留当前 RS-IMIFA；Sicily/North Apulia 内部确有化学差异，现有比较不足以把未单列为两个成分归因为需要修正的采样失败。

## A. 哪两个地区进入了同一成分

从 K=6 的代表分区取样本量大于 5 的七个成分，共 569 份油。另三份油只保留在原基准中。对每个 Region，找出接纳其样本最多的主要成分，再按各成分接纳了几个 Region 的多数样本计数。**只有 C6 同时接纳三个 Region 的多数样本。** 在这三者中，以 C6 内样本数最多的 Calabria 为参照，次、第三多的 Sicily 和 North Apulia 就是待查的一对。这个命名不赋予 Calabria 潜在类别真值的地位。

| C6 的来源 | C6 内份数 | 占 C6 的 123 份 | 占该 Region 全部油样 |
|---|---:|---:|---:|
| Calabria（最大来源） | 55 | 44.72% | 55/56 |
| Sicily（A） | 35 | 28.46% | 35/36 |
| North Apulia（B） | 25 | 20.33% | 25/25 |
| South Apulia（其余） | 8 | 6.50% | 8/206 |

| Region | C1 | C2 | C3 | C4 | C5 | C6 | C7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| North Apulia | 0 | 0 | 0 | 0 | 0 | 25 | 0 |
| Calabria | 0 | 0 | 0 | 0 | 1 | 55 | 0 |
| South Apulia | 0 | 0 | 0 | 0 | 196 | 8 | 0 |
| Sicily | 0 | 0 | 0 | 0 | 1 | 35 | 0 |
| Inland Sardinia | 0 | 64 | 1 | 0 | 0 | 0 | 0 |
| Coastal Sardinia | 0 | 0 | 33 | 0 | 0 | 0 | 0 |
| Umbria | 0 | 0 | 0 | 49 | 0 | 0 | 0 |
| East Liguria | 0 | 0 | 0 | 0 | 0 | 0 | 50 |
| West Liguria | 48 | 0 | 0 | 3 | 0 | 0 | 0 |

### 相对接近，但化学上可辨

在 569 份主要成分油样的全部 36 对 Region 中，North Apulia–Sicily 的正则化 pooled Mahalanobis 距离为 **2.782，排第 1 近**，留一 LDA 平衡准确率也排第 1 低，但仍有 **92.44%**。这个地区对的标准化均值欧氏距离排第 5 近，对称高斯 KL 排第 4 近，协方差 Frobenius 距离则排第 32 近。小幅改变协方差 ridge 不影响前述 Mahalanobis 与 KL 的排序。以全 572 份进行参照，Mahalanobis 与 KL 仍排第 1、第 4。各距离刻画的几何特征不同。[全部 36 对的距离与名次](olive_major_cluster/geometry/region_pair_distances.csv) · [正则化敏感性](olive_major_cluster/geometry/region_pair_regularization.csv)

只看 C6 内部，North Apulia 相对 Sicily 的 palmitic 均值低 1.15 个全样本标准差，oleic 高 1.11，stearic 低 1.10。下表用同一尺度给出 C6 内三对地区的直接比较。Mahalanobis 与对称 KL 使用样本协方差直接计算，上一段的跨地区名次采用正则化版本。F 距离为两协方差矩阵之差的 Frobenius 范数。LDA 每次只在训练折估算尺度和 pooled covariance，用等类别先验预测留出的油样；Region 只在这个有监督的事后诊断中用作分类标签，RS 的拟合与初始化均不读取它。[各地区八种酸的均值和边际方差](olive_major_cluster/geometry/region_moments.csv) · [完整协方差](olive_major_cluster/geometry/region_covariance.csv) · [逐酸均值差](olive_major_cluster/geometry/region_pair_acid_contrasts.csv)

| C6 内地区对 | 样本数 | 均值距离 | Mahalanobis | 对称 KL | 协方差 F 距离 | 留一准确率 | 平衡准确率 |
|---|---|---:|---:|---:|---:|---:|---:|
| North Apulia / Sicily | 25 / 35 | 2.17 | 2.76 | 44.81 | 2.89 | 91.67% | 92.29% |
| Calabria / Sicily | 55 / 35 | 1.18 | 3.22 | 26.85 | 2.89 | 93.33% | 92.99% |
| North Apulia / Calabria | 25 / 55 | 2.59 | 6.27 | 66.29 | 0.90 | 98.75% | 98.00% |

对 A/B，全地区留一正确 56/61，C6 内正确 55/60。标签给出有用的判别方向；无监督密度模型是否需要两个成分，还取决于样本外预测和重复拟合后成员能否对应。[各对分类结果、召回率与重复五折](olive_major_cluster/geometry/region_pair_lda.csv) · [逐份留出预测](olive_major_cluster/geometry/region_pair_lda_holdouts.csv)

### 原生四簇与当前 C6 的后验

IMIFA 2.1.0 的已复现 MAP 把南部 **323 份油**并在一组，包含全部 North Apulia 25、Calabria 56、Sicily 36 和 South Apulia 206。它也把两个 Sardinia 地区放在同一组。北部则是 East Liguria 50、Umbria 50 及 West Liguria 3 份同组，剩余 West Liguria 48 份另组。当前 RS 的 C6 仍合并 A/B，同时已从南部单独分出主要由 South Apulia 构成的 C5。两模型共有这种 A/B 合并，无法把它归为新增行门的独有效应。[原生与九区列联表](olive_major_cluster/geometry/native_region_contingency.csv) · [历史原生复现](OLIVE_PAPER_BENCHMARK.md)

对固定的 C6 成员，用 K=6 的全部 4,000 次后验分配逐次核对：从 Sicily 和 North Apulia 各取一份油，两者同簇的平均频率在前、后半链分别为 **.678、.979**。两地区各自最多样本所在簇不同的频率，在前半链无并列的抽样中为 .342，后半链为 0。只看 G=9 的 2,934 次，同簇率为 .978。早期全局链访问过较细的分配，代表分区来自后面占主导的合并状态。单链中这种变化不能估计长期模态权重。取代表组参数均值计算无权重的条件高斯密度，C6 的 123 份油中每一份都在 C6 比在其余六个既有大簇有更高得分；这解释了既有大簇之间重新分配为何不足以解决问题。[逐对跨链时段的共聚](olive_major_cluster/posterior/parent_draw_coassignment.csv) · [各地区已有成分的密度差](olive_major_cluster/posterior/parent_component_density_margins.csv)

![左图为固定父簇内的化学 PCA，右图为逐段的 Sicily–North Apulia 共聚频率](olive_major_cluster/posterior/parent_chemistry_and_draws.png)

### 协方差容量与残差

按用户最终决定，此处只读已经保存的 K=6 后验谱和残差。8 个变量的现行接口把载荷列数限制在 p−1；本次没有额外的 K=7 或 K=8 链。原始记录与本轮诊断均沿用相同科研源代码。[实际入口](../R/rs_imifa.R) · [逐阶后验谱](olive_major_cluster/capacity/capacity_posterior_spectrum.csv)

| 白化信号谱的阶数 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 后验均值 | 480.63 | 75.40 | 26.03 | 11.49 | 2.21 | .045 |
| 2.5% 分位 | 299.86 | 45.60 | 16.80 | 7.29 | 1.06 | .001 |
| 97.5% 分位 | 759.38 | 122.23 | 38.42 | 17.82 | 3.83 | .200 |

模态 G 抽样中，C6 的有效秩为 3/4/5 的次数是 4/2,929/1，达到 6 的次数为 0。八种脂肪酸全部入选，七种 PIP 为 1，linolenic 为 .825。父簇的谱与支持均没有显示工作列用尽。原模型的有效秩同时考虑绝对阈值与累计能量，所以第五个特征值的均值超过 1.5，仍很少被计入有效秩。[有效秩分布](olive_major_cluster/capacity/parent_effective_rank.csv) · [八种酸的后验均值与 PIP](olive_major_cluster/capacity/capacity_means_and_PIP.csv)

在相同标准化坐标中，父簇经验协方差的迹为 4.570。拟合协方差的迹为 4.909，其中公共因子贡献 4.270、残差方差贡献 .639。以 `S_emp − E[ΛΛᵀ] − diag(E[ψ])` 计算，残差 Frobenius 范数为 .207，占经验协方差范数 7.96%。若分别在各 Region 内重新中心化，再与同一 C6 拟合协方差比较，Calabria、Sicily、North Apulia 的相对差分别约 210%、41%、186%。归一化分母是各 Region 自身的经验协方差，数值可以超过 100%。以样本二阶矩分解，各 Region 均值之间的差异占 C6 经验总迹的 34.37%。因而一个协方差椭球能较好地容纳总体异质性，即使区域内部的均值、方差和相关明显不同。区域内对比不等于应创建两个新组的预测检验。[残差及分母](olive_major_cluster/capacity/capacity_covariance_diagnostics.csv) · [矩阵](olive_major_cluster/capacity/capacity_covariance_matrices.csv) · [组内与组间分解](olive_major_cluster/capacity/parent_geographic_decomposition.csv)

## B. 只在父簇内，盲拟合一组与两组

用 C6 全部 123 份油比较有限 RS 因子混合 M1（固定 G=1）与 M2（固定 G=2），保持 K=6、同一行门、MGP、均值先验与独特方差层级，M2 对混合权重使用对称 Dirichlet(1,1)。固定 G 是为了诊断局部密度。全局 learned-PYP 后验中的 C6 与单独估计的有限模型有不同的共享参数和分配条件，因子数也应分别解释。

先盲分四折（31/31/31/30，seed 6819），每折每个模型两条链；另在完整 123 份上每个模型拟合两条链以检查成员稳定性，共 20 条局部短链。每条 1,200 次，预热 400 次，每 4 次取一次，保留 200 个抽样。M2 的两个起点分别来自化学数据的层次聚类和 k-means。每折重新计算标准化所需均值与尺度，参考集为 C6 的训练油样和其他六大组的 446 份油；只有 C6 的训练样本进入局部拟合。三份微簇油样始终排除。每份留出油用模型后验的成分权重、均值和完整协方差计算高斯混合密度，在抽样和链之间先平均密度再取自然对数。各模型在同一油样上的分数做配对比较。父簇由此前的全数据全局拟合选定，因此这些分数回答的是**在这个已选父簇内**的预测问题。[折与样本编号](olive_major_cluster/local/heldout_folds.csv) · [局部拟合脚本](olive_major_cluster/local/fit_local.R)

| 留出折 | n | 两组减一组，总 log score（nats） | 每份油的平均差 |
|---|---:|---:|---:|
| 1 | 31 | −32.56 | −1.050 |
| 2 | 31 | −8.40 | −.271 |
| 3 | 31 | −13.37 | −.431 |
| 4 | 30 | −18.13 | −.604 |
| 合计 | 123 | **−72.46** | **−.589** |

32/123 份油在 M2 下改善。只看目标 A/B 的 60 份，14 份改善，合计仍损失 **33.53 nats**。因此结论也适用于目标地区，并非由 C6 中其他来源独自造成。分别只用首链或次链，总差为 −66.49、−81.41。以配对逐样本差作近似，平均差的 95% 区间为 [−.855, −.323]；训练折重叠，不能把它解释为独立外部验证。折均值的描述性 t 区间为 [−1.124, −.054]。[分折分链分数](olive_major_cluster/local/heldout_folds_summary.csv) · [逐油预测](olive_major_cluster/local/local_membership_and_scores.csv) · [分地区预测损益](olive_major_cluster/posterior/heldout_gain_by_region.csv)

**盲分组能部分重现地区差异。** 完整 123 份上的两条 M2 链从不同起点得到同一 29/94 代表分区（起点 ARI=.841，最终 ARI=1，后验共聚矩阵平均绝对差 .018）。小组包含 23 份 North Apulia、6 份 Sicily。大组包含 2 份 North Apulia、29 份 Sicily、55 份 Calabria 及 8 份 South Apulia。两组的化学分界与监督 LDA 有部分重合。仅 A/B 的训练代表分区经最佳方向对齐后平衡准确率 .874，对留出样本的同类事后对应降至 .780，远低于有监督诊断 .923。训练折中的两链代表分区 ARI 为 .914–1.000。第二折是最不稳定的一折，两链对该折留出成员的分区 ARI 为 .533，其中一条链有 84/200 次仅占据一组。[成员稳定性](olive_major_cluster/local/chain_agreement.csv) · [地区成员交叉表](olive_major_cluster/local/membership_region.csv)

**较小的子组没有形成可重现的载荷行支持。** 在完整数据上小组有效秩众数为 0，两链均无 PIP≥.5 的脂肪酸；94 份大组两链均为秩 1，选中 palmitic、palmitoleic、stearic、oleic、linoleic、arachidic 六种酸。按各局部代表组的经验协方差归一化，两链的小组相对 Frobenius 残差为 .77–.80，大组为 .26–.30，M1 为 .187–.188。29/94 的成员相当稳定，但小组 covariance 和行支持、留出预测均未达到把这个拆分升级为方法改进的条件。局部 M1 的秩众数为 1，先前全局 C6 的秩众数为 4，分别属于有限局部拟合和全局联合拟合。[局部簇的协方差及支持](olive_major_cluster/local/child_summary.csv) · [逐行 PIP](olive_major_cluster/local/support.csv)

技术记录。G=1 的现有通用报告函数在 Gibbs 抽样结束后处理单列分配时发生维度退化，局部脚本直接从同一后端已返回的 200 次抽样重建其分区、Q、PIP 和协方差。第二折首条 M2 链有空成分的抽样，以同种子只读重放取得当时的均值、协方差和权重。原分配、PIP 和协方差摘要逐项一致，补入空成分后 123 份样本的对数预测分数在双精度下均未改变。这次重放计作原链的输出核对。正式 20 条链均排除三份微簇油样；此前在调整标准化参考集前做的试跑未计入结果。具体计算与复算入口见[局部诊断说明](olive_major_cluster/local/LOCAL_DIAGNOSTIC.md)。

## C. 方法实验及停止位置

附件将“两个地区可以判别”和“盲局部两成分提高留出预测”列为启动新转移的共同条件。第一项成立，第二项在四个折上均未成立。原生 IMIFA 同样合并这一对地区，也满足单独列出的停止条件。局部有限 G 比较只作密度诊断，其抽样目标与全局 PYP 不同；局部 29/94 的划分没有写回原后验。

| 项目 | 本轮处理 |
|---|---|
| 新转移的目标 | 若启动，必须以现有全局 RS-PYP 的联合后验为不变分布，保留似然、PYP、行门和 MGP。现有证据未达到启动条件。 |
| 数据驱动提案与反向概率 | 没有提出或执行新的 large-component split / reverse move，因而没有可计算的提案比、MH 接受率或新增状态的后验持续时间。局部两组样本的占据率不等于 MH 接受率。 |
| Olive proof-of-concept | 完成独立于采样器修改的局部一组与两组诊断，留出证据支持本次停止。 |
| Candidate B p=12/60/240 | 新转移未进入 Olive 试验，其后的保护性测试未触发，现有 Candidate B 结果仍以[既有配对实验](FAILURE_REASSESSMENT_CANDIDATE_B.md)为准。 |

## D. 七个主要成分的现实解释

表中“偏高／偏低”指该成分的后验均值相对全部 Olive 油样均值，单位为原基准标准差。列出的特征帮助辨认化学轮廓，均值高低与载荷行被选中是两个不同量。[完整轮廓、相关及选中酸](olive_major_cluster/posterior/seven_major_profiles.csv)

| 成分 | n | 秩众数 / 支持酸数 | 地理与化学轮廓 |
|---|---:|---:|---|
| C1 | 48 | 1 / 5 | 全部来自 West Liguria。oleic 偏高 1.59，linoleic 偏低 1.56。 |
| C2 | 64 | 2 / 4 | 全部来自 Inland Sardinia。arachidic 偏高 .72，eicosenoic 偏低 1.02。 |
| C3 | 34 | 2 / 4 | 33 份 Coastal Sardinia、1 份 Inland Sardinia。linoleic 偏高 1.46，与 C2 形成内陆/沿海对照。 |
| C4 | 52 | 3 / 5 | 49 份 Umbria、3 份 West Liguria。oleic 与 linoleic 的拟合相关为 −.83。 |
| C5 | 198 | 4 / 8 | 196 份 South Apulia。palmitoleic 偏高 1.10，oleic 偏低 .96。 |
| C6 | 123 | 4 / 8 | 南部多来源。eicosenoic 偏高 1.17，linoleic 偏低 .68，palmitic 与 oleic 的拟合相关为 −.92。一个成分容纳这批油的共同协方差，同时保留可检测的地区差异。 |
| C7 | 50 | 3 / 7 | 全部来自 East Liguria。arachidic 偏低 2.32。与 C1/C4 的 Liguria 来源和化学轮廓均有区别。 |

七个主要成分提供了部分可信的地理与化学解释。C6 的区域均值和协方差有差别，但两地区处在相对接近的化学空间，并且新增一个局部成分在当前 RS 结构下损失样本外预测。因此可将其解释为一个内部异质的南部油样成分；无法据此断定真实潜在组数、排除其他分布形态，或分清全局后验偏好与有限链混合各自的作用。原分区中另外两个微簇仍按[上一轮结论](olive_paper_benchmark/POSTPROCESSING.md)作为过度拆分局限。Olive 只有八个变量，本例未识别 PYP 或高维度为微簇的单一原因。
复算时使用的主仓库版本为 `b324cc07cdcbbbdb4a498ddc2a2eaca8cd8e1ea0`。从既有 K=6 基准的代码版本 `50d38a9` 到该提交，`R/` 下没有差异。[输入与复算命令](olive_major_cluster/README.md)
