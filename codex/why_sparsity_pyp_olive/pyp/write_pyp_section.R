# Windows Rscript may inherit a C locale. Use the UCRT UTF-8 code page before
# reading the Chinese string literals below.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  loc <- suppressWarnings(Sys.setlocale("LC_CTYPE",if(.Platform$OS.type=="windows") ".UTF-8" else "C.UTF-8"))
  if (!nzchar(loc)) stop("A UTF-8 locale is required to render this report.")
}
# Build a compact reader-facing report after all posterior fits are available.
args<-commandArgs(TRUE)
root<-normalizePath(args[1],mustWork=TRUE)
rd<-function(n) read.csv(file.path(root,n),check.names=FALSE,stringsAsFactors=FALSE)
prior<-rd("prior_summary.csv");m<-rd("pyp_model.csv");t<-rd("pyp_truths.csv");cpt<-rd("pyp_components.csv")
stopifnot(nrow(m)==20L)
keys<-c("learned","a025_d000","a050_d000","a025_d010","a050_d010")
labels<-c("学习超参数","(.25, 0)","(.50, 0)","(.25, .10)","(.50, .10)")
lines<-c("# PYP 先验与 Candidate B 拆簇复核",
"",
"## 先验确实不同",
"",
"按原后端第 j 根 stick 的参数化，Vⱼ ~ Beta(1−d, a+j d)。代码对正浓度 a 直接使用 Gamma(shape=2, rate=4) 超先验，折扣独立服从 Beta(1,1)，kappa=0。a=.5、d=.1 是学习型链的起点。固定四格只改变 a、d 并关闭其学习。",
"",
"下表的 G 为理想无限 PYP 在抽取 N 个样本后的非空簇数。末列给出大小不超过三人的簇的**个数期望**。各 G 的完整概率见 prior_pmf.csv。",
"",
"| N | 先验 | E[G] | Var[G] | P(G=3) | P(G=4) | P(G=5) | 期望单例数 | 期望≤3人簇数 |",
"|---:|---|---:|---:|---:|---:|---:|---:|---:|")
prior_labels <- c(a025_d0=labels[2],a050_d0=labels[3],a025_d010=labels[4],a050_d010=labels[5],learned_Gamma2rate4_Beta11=labels[1])
for(N in c(150,572)) for(i in which(prior$N==N)) {
 a<-prior[i,]
 lines<-c(lines,sprintf("| %d | %s | %.2f | %.2f | %.3f | %.3f | %.3f | %.2f | %.2f |",N,
       prior_labels[a$setting],a$E_G,a$Var_G,a$P_G3,a$P_G4,a$P_G5,a$E_singletons,a$E_size_le3))
}
lines<-c(lines,"",
"给定 a,d，从首个簇开始，下一次产生新簇的条件概率为 (a+dG)/(a+n)。递推得到整个概率质量函数。给定大小 r 的簇数期望用二参数抽样公式计算，固定格校验各大小期望之和等于 E[G]、按人数加权之和等于 N。学习型先验对 a,d 作独立高斯求积；20×64 与 32×128 两组节点给出的 G 概率最大差小于 7×10⁻¹⁰。",
"",
"学习型理想先验在 N=150、572 的 P(G>80) 分别为 .1652、.3550。工作采样器用独立 slice 更新、G_max=80。未截断先验的簇数、有限计算前缀和实际某条链的后验占据数含义不同。后验 cap-hit 单独从每条链保留抽样读取。",
"",
"## 相同 X 上的后验比较",
"",
"两个维度各取原归档中的数据种子 3101、3102，各使用拟合种子 700。四个固定格共 16 条新链，与 4 份已有学习型链比较。每份都核对 X 哈希、RS 源码哈希、初始 150 个标签及其他全部控制。G_init=5，G_max=80，1200 次迭代、400 次预热、每4次留一抽样。原有学习型 compact 保存了 G/Z 和行 PIP，未存逐次 a、d。固定链另保存两参数完整的常值轨迹。",
"",
"表内为代表分区的 **G / ARI / 含额外簇的 micro F1**。支持阈值为 PIP≥.5。报告沿用原实验的最大总重叠一对一匹配，额外簇选出的行全部计入 FP，缺失真簇的活跃行计入 FN。macro F1 对每个额外或缺失簇记零。",
"",
"| p | 数据种子 | 学习超参数 | (.25, 0) | (.50, 0) | (.25, .10) | (.50, .10) |",
"|---:|---:|---|---|---|---|---|")
for(p in c(60,240)) for(ds in c(3101,3102)) {
 a<-m[m$p==p & m$data_seed==ds,];a<-a[match(keys,a$setting),]
 lines<-c(lines,paste0("| ",p," | ",ds," | ",paste(sprintf("%d / %.3f / %.3f",a$G,a$ARI,a$micro_F1),collapse=" | ")," |"))
}
lines<-c(lines,"",
"在 p=60 的八条固定链中，七条的代表分区为 3 簇。数据 3102 在 (.50,0) 下增加一个单例，第四簇出现在 123/200 个抽样。全部 20 个结果都找回三个匹配簇的全部九个私有行。p=240 的十条链（含两条学习型）全部 200 个保留抽样都停在 G=5，与初始占据数相同；每条保留抽样的 slice cap 命中为零，20条链的最大前缀为 50。这批单链不能判定各 G 模式的平衡后验质量。",
"",
"### p=240，数据种子 3102",
"",
"该数据在学习型模型中出现 15 人额外簇。表中拆分事件指同一条保留抽样里，真簇3的 50 人在第二大推断组中仍有至少 5 人。该事件与额外簇标签无关。",
"",
"| 设置 | 代表簇大小（从大到小） | 单例 / ≤3人簇 | P(真簇3第二块≥5人) | 最长连续抽样数 | 私有行找回 | 含额外簇 macro F1 |",
"|---|---|---|---:|---:|---:|---:|")
for(i in seq_along(keys)) {
 a<-m[m$p==240 & m$data_seed==3102 & m$setting==keys[i],]; b<-t[t$p==240 & t$data_seed==3102 & t$setting==keys[i] & t$true_group==3,]
 lines<-c(lines,sprintf("| %s | %s | %d / %d | %.3f | %d | %d/9 | %.3f |",labels[i],a$sizes,a$n_singleton,a$n_tiny_le3,
   b$P_second_truth_piece_ge5,b$longest_consecutive_draws_second_piece_ge5,a$private_recovered,a$macro_F1))
}
lines<-c(lines,"",
"原 15 人组与真簇3的匹配组均选中 {1,2,3,10,11,12}。学习型全部抽样中，有至少一个推断组与这 15 人的成员 Jaccard 达 .75 的比例只有 .22。15 人与其对应主组中其他真簇3成员的跨组人对平均同簇概率为 .378。真簇持续出现两个较大碎片，比同样 15 人维持为固定群体更有证据。",
"",
"四格在两个 p240 数据集上都留下五个组；固定小浓度和折扣能够在部分轨迹中缩小分裂幅度。较小的额外组仍可能重复选择主组的真支持，也可能在一个或两个观测上选出少量变量。分裂程度与是否恰有三个占据组应分别报告。两份数据、每格一条链不足以认定普适最优先验或调整默认配置。",
"",
"pyp_model.csv 列出全部设置的最大与第二大簇、单例和≤3人组及其抽样频率、占据数轨迹分布、两种 F1 和 slice 命中。pyp_components.csv 包含每个代表簇的成员重合、各支持与对应主组的 Jaccard 及逐抽样成员稳定性。pyp_truths.csv 包含每个真簇的私有行找回、跨抽样同真簇拆分和连续持续时间。pyp_trace.csv 与 pyp_partitions.csv 保留逐抽样组大小和逐样本代表标签。实际逐抽样标签与 PIP 保存在 fits 下的 16 份 compact。",
"",
"用 Rscript replay_pyp.R REPO OUTPUT_DIR fit 可复算全套。将现有 fits 放入 OUTPUT_DIR 后，用 summary 参数可重新生成数据、先验表和后验统计，无需重拟合。报告由 Rscript write_pyp_section.R OUTPUT_DIR 生成。")
writeLines(enc2utf8(lines),file.path(root,"PYP_FINDINGS.md"),useBytes=TRUE)

payload <- readBin(file.path(root,"PYP_FINDINGS.md"),"raw",n=file.size(file.path(root,"PYP_FINDINGS.md")))
codes <- as.integer(payload)
text <- rawToChar(payload)
Encoding(text) <- "UTF-8"
expected <- intToUtf8(c(0x5148,0x9a8c,0x4e0e))
stopifnot(!any(codes<32L & !codes%in%c(9L,10L,13L)), !anyNA(utf8ToInt(text)),
          grepl(expected,text,fixed=TRUE))