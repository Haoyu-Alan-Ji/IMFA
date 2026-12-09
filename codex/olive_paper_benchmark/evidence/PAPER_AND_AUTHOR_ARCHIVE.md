# Olive 原论文与作者归档的独立核验

## 已发表结果和保存的分区

Murphy、Viroli、Gormley 的正式论文列出 572 个油样的 8 种脂肪酸。Table 2 的主要评价对象是 3 个 Area。论文报告 native IMIFA 的众数 G 为 4，按其簇序列出的众数 Q 为 6、3、6、2，Area ARI 为 0.94、误分率为 8.39%。Table 3 又把北意大利分成 East Liguria 与 Umbria 合并的一类及 West Liguria 一类，在这套四类地理标签上 ARI 为 0.994、误分率为 0.52%。全九个 Region 的 ARI 没有在正文列出。Table 2 的 1.00 是以 IMIFA 为单位的相对时间，无法据此还原绝对秒数。[正式版 §3–3.1、Tables 1–3](https://doi.org/10.1214/19-BA1179)

论文明确把配套 R 包 vignette 作为复现若干结果的入口，参考文献列的是 IMIFA 2.1.0。2019-02-04 发布的该版 CRAN 源码包含作者的精简后处理对象。作者本人 GitHub 在 2019-01-18 的对应文件与 CRAN 2.1.0 文件逐字节相同，SHA-256 为 `438fe1cb2d6fa48ec264b39e940e864a87097e80ad0f85e1db9becff86782fad`。这个对象中的 MAP 对 3 个 Area 和对 4 类地理标签的混淆矩阵均逐格匹配原论文。它可用作分区、因子维数、后验结果的具体参照。源码包本身 SHA-256 为 `1f2aa02f4c4e91cdf257adbfef96511a47d2458082d681d2139354bfe1570c87`。[CRAN 2.1.0 源码](https://cran.r-project.org/src/contrib/Archive/IMIFA/IMIFA_2.1.0.tar.gz) · [作者 Git 历史中的拟合归档](https://github.com/Keefe-Murphy/IMIFA/blob/b38b336d9f9fc27589c79fb06f9040830fe20d12/vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda)

| 量 | 作者 2.1.0 归档核算 |
| --- | ---: |
| G=4 / 5 / 6 | 17,937 / 1,918 / 145 次，共 20,000 次 |
| Pr(G=4)，G 的 95% 区间 | 0.89685，[4,5] |
| Q 众数（条件于 G=4） | 6 / 3 / 6 / 2 |
| 3 Area ARI | 0.937079506 |
| 4 类地理标签 ARI | 0.994264963 |
| 9 Region ARI，由归档 MAP 另算 | 0.520790074 |
| E(α)，E(d)，Pr(d=0) | 0.482531087，0.011609326，0.88695 |
| PPRE 中位数 | 0.102956601 |

原论文图 2 与上述 G 频数一致，Table 2 中 α=0.48、d=0.01 对应后验均值。作者还报告多次随机初始化均得到相同的 G、Q 及等价的聚类表现，主分析所述初始化为模型化凝聚层次聚类。精简归档保留 MAP、逐轮 G、α/d 摘要与抽样、每簇 Q 计数及部分参数摘要。它没有提供原始联合参数链、整份逐轮分配、运行前的随机数状态或此链绝对耗时。因此可以精确复算作者保存的结果；独立重跑用的 seed 必须按本次实际值单独记载。[正式版 §2.4、§3.1](https://doi.org/10.1214/19-BA1179) · [作者 vignette 归档](https://github.com/Keefe-Murphy/IMIFA/blob/b38b336d9f9fc27589c79fb06f9040830fe20d12/vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda)

| 地理标签 | 簇 1 | 簇 2 | 簇 3 | 簇 4 |
| --- | ---: | ---: | ---: | ---: |
| Southern Italy | 323 | 0 | 0 | 0 |
| Sardinia | 0 | 98 | 0 | 0 |
| Northern Italy | 0 | 0 | 103 | 48 |
| 其中 Umbria | 0 | 0 | 50 | 0 |
| 其中 East Liguria | 0 | 0 | 50 | 0 |
| 其中 West Liguria | 0 | 0 | 3 | 48 |

三个北部地区是 Northern Italy 这一行的明细。将 4 个簇对齐到 3 个 Area 时，剩下的 48 个北部样本对应 48/572=8.39%。按四类评价则有 3/572=0.52%，均来自 West Liguria。九地区 ARI 较低与前三个 Area 表现并不矛盾：四个南部地区和两个 Sardinia 地区各自完整地合并在一个簇里。[论文 Table 3](https://doi.org/10.1214/19-BA1179)

## 论文、版本默认值与实际归档三方对应

| 设置 | 原论文与 2.1.0 对应 |
| --- | --- |
| 输入 | 8 个定量列，列均值居中、按样本标准差缩放。vignette 把整个 olive 数据框传入，前端筛除两个非数值地理列。 |
| 迭代 | 50,000，最初 20% burn-in，thin 2，保留 20,000 次。 |
| 均值 | 总样本均值作中心，协方差为 100 I，`prec.mu=.01`、`sigma.mu=1`。 |
| 独特方差 | `uni.type="unconstrained"`、`uni.prior="unconstrained"`，两项在归档均可直接核对。每簇每变量 Ψ 自由、同一变量的先验尺度共享。形状 2.5，正常可逆时 βⱼ=1.5/(S⁻¹)ⱼⱼ，S 为预处理后的样本协方差。β₀=3 是论文给 ridge 支路的超参数。Olive 的 N=572，p=8，S 可逆；在 2.1.0 中显式传 `beta0=3` 会强制进入 ridge，应让默认 β₀ 保持未显式提供或直接提供按论文计算的 `psi.beta`。 |
| MGP | local shape/rate (3,2)，δ₁ (2.1,1)，后续 δ (3.1,1)，簇级 σ (3,2)，与 2.1.0 的 `phi.hyper`、`alpha.d1/beta.d1`、`alpha.d2/beta.d2`、`sigma.hyper` 一致，`cluster.shrink=TRUE`。 |
| 因子截断 | Q 初始化 6，已从归档核验。2.1.0 输入 `prop=.7` 内部转换成 floor(.7×8)/8=5/8；ε=.1，b₀=.1，b₁=.00005。IMIFA 的默认 `start.AGS=0`。列截断是 native 的因子维数规则。 |
| PYP | `learn.alpha=TRUE`，α 超先验 (2,4) 采用 shape/rate 参数；`learn.d=TRUE`，d 的先验对 0 给质量 .5，连续部分 Beta(1,1)。α 的正负支持与 d 的条件处理应由 native 实现负责。独立 slice，默认 ρ=.75，开启标签交换提议。 |
| 初始化 | 经验初始均值和权重，其他参数按相关先验初始化。旧版 `z.init="hc"`、Olive 下 `modelName="VVV"`、`use="VARS"`。归档 G_init=25、Q_init=6。native slice 活跃分量上限默认 50，占用簇数按迭代记录。 |
| 后处理 | 正式表使用众数 G，再在该 G 下匹配标签并按观测求边际 MAP。归档中实际调用还给出 `zlabels=olive$area`，可重排序列并计算评分。模型拟合没有用 Area。 `z.avgsim=TRUE` 另算基于平均邻接矩阵的分区；其结果不能替代表中使用的 `Clust$MAP`。 |

2.1.0 的 vignette 示例只显式设置 native IMIFA、50,000 次、关闭进度打印。源代码用于拟合的块设为 `eval=FALSE`，随后加载上述保存对象。MFA 和 MIFA 的 10,000 次、isotropic 或 k-means 出现在不同的教学示例，不能沿用到原论文 IMIFA。论文明示有限方法候选 G=1,…,9、q=0,…,6；MFA/MIFA 表中报告的是相应信息准则选中的模型，独立于 IMIFA 单次推断的 G=4。§3.1 还指出未经 BICM 选中的固定 G=4 MIFA 的 Area ARI 同样约为 .94，误分率 6.99%。[2.1.0 vignette](https://github.com/cran/IMIFA/blob/7d8610006c7493b14215e4d565f7b46fd6f772e5/vignettes/IMIFA.Rmd#L86-L139) · [参数和处理默认值](https://github.com/cran/IMIFA/blob/7d8610006c7493b14215e4d565f7b46fd6f772e5/R/FullConditionals.R) · [主函数](https://github.com/cran/IMIFA/blob/7d8610006c7493b14215e4d565f7b46fd6f772e5/R/MainFunction.R) · [MAP 与真标签的使用位置](https://github.com/cran/IMIFA/blob/7d8610006c7493b14215e4d565f7b46fd6f772e5/R/Diagnostics.R#L395-L542)

## 补充材料、代码和未公开信息

出版商把补充材料以独立 DOI 登记为 PDF。Crossref 给出的新旧 Project Euclid 地址均返回网页拦截响应，此处没有验证该 PDF 的字节。另检索了作者在 arXiv 发布的带完整技术附录的版本，其附录 A 说明采样，B 为模拟，C 为稳健性，D 给出更多可视化。其附录给出的模拟实验预算、标签初值和具体设计不能外推给 Olive。研究以正式发表版 §3.1、CRAN 2.1.0 原物及其对应源代码确定 Olive 参照。[补充材料 DOI](https://doi.org/10.1214/19-BA1179SUPP) · [带附录的作者全文](https://arxiv.org/pdf/1701.07010v6) · [大学保存的正式版](https://mural.maynoothuniversity.ie/id/eprint/15557/1/KM-Infinite-Mixtures-2020.pdf)

在作者公开 IMIFA Git 历史列举文件及作者同期 CRAN 发行物中找到的结果文件为 vignette 专用的精简后处理对象。该文件最早另名 `vignettes/resIMIFA.rda`，2017 年首次添加时的提交说明已注明为预先计算且经过删减。该版 vignette 和 R 源代码中没有找到指定 Olive 调用的 `set.seed` 或保存的运行前 RNG 状态。论文主文也未给出该值。此结论只涵盖核对的档案范围。[作者 Git 仓库](https://github.com/Keefe-Murphy/IMIFA) · [早期提交](https://github.com/Keefe-Murphy/IMIFA/commit/2b816c4)

## 可复算文件

`verify_author_archive.R` 只用 base R 读取公开源码包中的 Olive 数据和保存对象，按 572 个油样的标签计算三个 ARI，导出完整 MAP、三张混淆矩阵、G 分布、每簇 Q 分布及两种 Ψ 先验尺度的数值对照。运行 `Rscript verify_author_archive.R <输出目录> <IMIFA_2.1.0.tar.gz>`，或省略第三个命令行项由脚本下载公开源码包。所有 `author_*.csv` 都是该脚本的输出。该归档核验没有重跑 MCMC。


## 本次历史版新链的独立交叉检查

从新算的 `native_210_raw.rds` 直接读取所有 20,000 次保留抽样。首先用其第一条 G=4 抽样初始化标签模板，逐次寻找总重叠最大的置换，同时对应重排每簇 Q。在 G=4 的 14,842 次抽样上，按每个油样的边际众数形成 MAP，再按总重叠把新 MAP 的列对齐到作者归档。这样得到的 572 个分类全部与作者原物相同，两个分区 ARI=1，四簇 Q 众数也全部一致。第二种检查直接用作者 MAP 作逐次匹配模板，仍给出相同的 572 个分类以及相同的 Q 众数。独立核验脚本只读取 sampler 已保存的抽样，不调用旧包的后处理函数。

| 来源 | Pr(G=4) | Pr(G=5) | Pr(G=6) | E(α) | E(d) | Q（作者簇序） | Area / 9 Region ARI |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| 作者 2.1.0 存档 | .89685 | .09590 | .00725 | .48253 | .01161 | 6 / 3 / 6 / 2 | .937080 / .520790 |
| 本次 2.1.0 新链，seed 700 | .74210 | .25790 | 0 | .49927 | .00951 | 6 / 3 / 6 / 2 | .937080 / .520790 |

新链用时 376.06 秒，G 的 95% 分位区间同为 [4,5]，d=0 的抽样比例为 .89915。由此确认论文主要分区和 Q 结果可以独立重现；新链对占用 5 簇的后验质量较作者归档高 .162，故不能写作所有后验分布相同。新链日志有因子维数曾超过初始列数的旧版提示，作者保存对象也带有 `Q.big=TRUE`。6 应称为此软件设定的初始列数，且 Q 的公开汇总只针对指定存储规则下的抽样。

`independent_fresh_210.R <native_210_raw.rds> <IMIFA_2.1.0.tar.gz> <输出目录>` 用 base R 枚举此例四簇的 24 种配对。它输出 `fresh_210_metrics.csv`、`fresh_210_partition.csv`、`fresh_210_Q.csv`、`fresh_210_G.csv` 和四张逐格混淆表。
