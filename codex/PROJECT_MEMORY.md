# Project Memory

> **English working translation.** This is the 2026-12-07 snapshot. Dates, research priorities, historical filenames and verification gaps below refer to that snapshot. Git preserves the original wording, including chat titles. From the repository root, run `git show 4dac05f86fffdcac79a3648ebb991ff5a046d210:codex/PROJECT_MEMORY.md` (blob `547053d8e3e3a0d38ee3324cc8b949282a3aaf9a`).

> IMFA / RS-IMIFA — migration snapshot, 2026-12-07. This document records research history. Code versions require independent verification. Evidence labels used throughout are [U] explicit user statement or decision, [R] experimental result reported in a past conversation (no rerun or check against the original output), [L] primary literature, [D] mathematical derivation or interpretation, and [H] hypothesis or suggestion awaiting verification. Check any implementation whose version is unspecified against the repository.

## 1. Project Overview

The project started with high-dimensional Bayesian model-based clustering and extends the Infinite Mixtures of Infinite Factor Analysers (IMIFA) of Murphy, Viroli & Gormley (2020) to row-sparse feature selection. The research is a collaboration with Thierry Chekouo Tekougang at UMN. The long-term goal is to learn the partition, within-cluster latent factor dimensions and cluster-specific relevant variables jointly. Selecting variables after the clustering has been fixed cannot achieve that goal.

The main question concerns three distinct structures: the unknown number of clusters G, the within-cluster factor counts q_g, and the variable-row supports S_g. Continuous MGP shrinkage alone does not give exact variable selection. Associations between variables, differences in means and differences in covariances can all inform clustering. The main obstacle has shifted from constructing a sparse prior to reliably exploring the high-dimensional joint posterior. High training ARI, a stable single chain or apparently convincing PIPs are each insufficient evidence that the joint model works.

## 2. Research Evolution

### 2.1 Original IMIFA and factor dimension selection (early 2026 through March)

The initial question was how to replace the MGP mechanism for choosing the within-cluster factor count. On March 19 the user explicitly distinguished this from feature selection. MIFA/IMIFA were the target models with unknown q, and MFA/IMFA provided fixed-q comparisons. A cumulative spike-and-slab (CUSP) proposal would replace MGP+AGS with ordered column activity states. There is no evidence that this proposal became the main research direction. The focus subsequently shifted to row sparsity for the observed variables.

### 2.2 Post-hoc row sparsity (April–June)

After fitting the original IMIFA, the project used `Rsparse_imifa`, `fs_RS` and `Rsparse()` for spike-and-slab row selection. This method conditions on fixed `zMAP` and `q_g`, using the original loadings and uniquenesses as initial values. It can explain an existing partition, but selection cannot feed back into that partition.

[R] An early April olive oil analysis had 8 variables, six cluster sizes (196,42,98,61,48,127), q=(6,3,3,4,2,6) and selected-variable counts (8,6,5,6,7,8). Comparing these selections with IMIFA's native relevance/communality measures can assess agreement only. It cannot establish recovery of the true support. The comparisons differed across clusters, providing a further reason to use simulations with known supports.

### 2.3 From post-processing to a joint Group-ReLU model (May–July, FS4–FS7)

[U] The May proposal introduced the latent threshold representation $\beta_j=H_\lambda(V_j)G_t(U_j)$ and group activation $x_{ij}=\mu_{0j}+s_{jg}(a_{jg}+\lambda_{jg}^\top\eta_i)+\epsilon_{ijg}$. The user considered the representation and learning of the global threshold the most valuable idea at the time, and saw the greatest potential in the connection between group structure and clustering. The user considered seeking a mathematical foundation in the group structures of abstract algebra. This line of thought had not yielded a theorem and should remain identified as a research idea.

In June the user explicitly required the feature indicator to enter the allocation likelihood and, in simulations with mean separation, selection to address both means and loadings. Sparse MFA with finite fixed G/q, models with unknown q, and models with unknown G formed a sequence of diagnostic comparisons. The final model was not required to reduce to a finite mixture.

[U] A flawed simulation design in FS6 cost the project time. A purportedly incremental experiment that changed only the intercept failed to isolate the mechanism of interest and misdirected development. Future experiments must start with the complete scientific DGP and isolate mechanisms through explicit controls. A formally staged sequence cannot substitute for an experiment that discriminates between explanations.

July work developed a truncated hierarchical MGP slab, cluster/global threshold modes and ESS.GIBBS. Under some seeds a cluster had no latent factors. The model permits q=0, but in a simulation with true q>0 this may mean that it failed to recover signal. The observation alone does not establish a code bug.

### 2.4 FS8: factor counts, initialization, gating and warmup (July–August)

[R] Even when initialized with the true labels, original IMIFA achieved ARI of only .244–.380. Under quadratic initialization, the best MIFA ARI was .438. The decision was to retain IMIFA as a baseline without using its partition as `z_init` or as an ARI gate. Fixed-q comparisons showed that overestimating q was harmful but explained only part of the problem. See Section 5 for the detailed values.

[U] The code baseline was to be the optimized 494-line model. The older 1251-line `group_sparse_mifa` was superseded. According to the historical report, after exploring sigmoid annealing and warmup the project retained warmup and rejected annealing. Only allocations were frozen during warmup. The decision applied to that experimental version and should not be generalized to all annealing methods.

### 2.5 High-dimensional nuisance variables and the large-scale audit (November)

The focus turned to the underlying cause of extreme RS-IMIFA instability. Why did adding uninformative variables disrupt the partition? Around November 11, learned residual pooling/NIG, mean-collapsed allocation and a combined kernel were implemented. Astra subsequently conducted a broader audit of R0 and V2–V7. On November 14 the user explicitly observed that the work had taken a long detour without resolving the instability.

On November 15 the user set new research priorities. Retain the cluster-local Group-ReLU model and prior, and keep cross-cluster sharing outside the main direction. Adopt V6 as the baseline for further exploration. Prioritize posterior coupling (C), allow limited investigation of movement between modes (B), and defer A (the posterior itself favors the wrong partition). The choice of V6 did not establish that it had succeeded.

### 2.6 Olive oil comparisons on real data (November 16–20)

Original RS-IMIFA had higher region ARI than area ARI on the olive data, underscoring the distinction between broad geographical areas and finer production regions. On November 20 a QMD compared four models: RS-MIFA, RS-IMIFA, MIFA and IMIFA. The report was recorded after the audit. There is no evidence that it resolved the high-dimensional mixing problem.

## 3. Established Research Foundation

### 3.1 Model in the original paper [L]

Murphy, K., Viroli, C., & Gormley, I. C. (2020). Infinite Mixtures of Infinite Factor Analysers. Bayesian Analysis 15(3), 937–963. DOI: 10.1214/19-BA1179. The project includes the original PDF. Key passages are §2.1–2.4, Table 1 and §4. In the paper, IMFA denotes an infinite mixture with finitely many factors. IMIFA allows both counts to be infinite. The repository's name, IMFA, should be distinguished from the model terminology.

$$x_i\mid z_i=g,\eta_i\sim N_p(\mu_g+\Lambda_g\eta_i,\Psi_g),\quad \eta_i\sim N(0,I_{q_g}),\quad \Psi_g=\operatorname{diag}(\psi_{jg}).$$

Integrating out the factors gives $\Sigma_g=\Lambda_g\Lambda_g^\top+\Psi_g$. The PYP stick-breaking construction is

$$v_g\sim\operatorname{Beta}(1-d,\alpha+gd),\quad \pi_g=v_g\prod_{l<g}(1-v_l),\quad 0\le d<1,\ \alpha>-d.$$

$d=0$ gives the DP. The independent slice sampler uses $\xi_g=(1-\rho)\rho^{g-1}$ and $u_i\mid z_i=g\sim U(0,\xi_g)$. Allocation weights include $\pi_g/\xi_g$ and $1(u_i<\xi_g)$. Components active under the slice bound and occupied clusters are distinct. The paper uses $\rho=.75$.

MGP in the shape-rate parameterization:

$$\lambda_{jkg}\mid\phi,\tau,\sigma\sim N(0,(\phi_{jkg}\tau_{kg}\sigma_g)^{-1}),\quad \tau_{kg}=\prod_{h=1}^k\delta_{hg}.$$

$$\phi_{jkg}\sim Ga(\nu_1,\nu_2),\quad \delta_{1g}\sim Ga(\alpha_1,\beta_1),\quad \delta_{hg}\sim Ga(\alpha_2,\beta_2),\ h\ge2.$$

Table 1 of the original paper gives prior precision .01 for the mean, (shape, ridge hyperparameter)=(2.5,3) for the uniqueness prior, (3,2) for local shrinkage, (2.1,1) for the first column, (3.1,1) for later columns, and (3,2) for cluster shrinkage. The PYP concentration hyperprior is (2,4), and the discount spike-and-slab is (1,1,.5). These are the paper's values, not documented defaults of the current RS model. The paper's AGS adaptation probability is $\exp(-.1-5\times10^{-5}t)$, its neighborhood of zero is .1, and its redundancy proportion is $\lfloor .7p\rfloor/p$. It allows q=0. The paper discusses too many factors in small clusters and the consistency of the PYP cluster count. It proposes additional global shrinkage as future work.

[D] $E(\delta^{-1})=\beta/(\alpha-1)$ for shape>1, so decreasing expected prior variance in later columns requires $\alpha_2>\beta_2+1$. This guarantees neither monotonicity in each draw nor correct posterior q.

### 3.2 Mathematical core of the row-sparse extension

The historical Group-ReLU representation can be written as $D_g=\operatorname{diag}(s_{1g},\ldots,s_{pg})$ and $x_i=\mu_0+D_g(a_g+B_g\eta_i)+\epsilon_{ig}$. It follows that

$$m_g=\mu_0+D_ga_g,\qquad \Sigma_g=D_gB_gB_g^\top D_g+\Psi_g.$$

This is an algebraic rearrangement of the historical formula. It does not confirm the V6 source code. When $s_{jg}=0$, the mean shift and the common-factor contribution both vanish for that row. If $\psi_{jg}$ remains cluster-specific, the variable can still inform clustering through its residual variance. Row support therefore need not capture all discriminating information. The selection estimand needs to be explicit: activity in the mean or common factors, or all relevance to cluster discrimination.

The historical July slab was

$$b_{jkg}\mid\phi,\tau,\sigma,\omega\sim N(0,(\omega\phi_{jkg}\tau_{kg}\sigma_g)^{-1}).$$

$\omega$ is additional global shrinkage, distinct from sharing gates, nuisance parameters or cluster parameters. Check the code to determine whether the November decision against cross-cluster sharing retained this parameter. Do not silently combine versions.

### 3.3 Posterior summaries and identifiability

A PIP is the posterior probability of an activity event. With a continuous ReLU gate, define that event from the actual gate implementation. The numeric value of a continuous gate is not itself a PIP. The project discussed using PIPs in relabeling, but the specific assignment cost and its weights were not recovered. Label switching and factor rotation are separate issues. A PSM is invariant to permutations of cluster labels and is suitable for diagnosing partitions first. Row support is invariant to orthogonal rotation. Interpretations of individual loadings generally lack that invariance.

The May post-hoc output convention specified feature-level fields `cluster`, `feature`, `p_inclusion`, `selected` and `mean_row_l2`, and cluster summaries `cluster`, `n_features`, `n_selected` and `mean_pip_selected`. Redundant communality and row squared-sum summary columns were dropped. This convention may predate the current output format.

## 4. Current Research State

As of the latest records recovered for this snapshot, cluster-local RS-IMIFA remained the main direction. V6 was the audit branch the user chose to investigate further. Its stability as a final sampler had not been established. The 494-line FS8 implementation was an earlier code baseline and should not be equated with V6. The November 20 four-model olive QMD was the most recent known report work. Its Git commit had not been checked.

The principal difficulties were high-dimensional nuisance overfitting, posterior coupling between the gate, factors, means and partition, insufficient exploration across partition modes, and a conflict between q adaptation and exact row gating. A further question was whether the target posterior itself favored an undesirable solution or the sampler failed to explore its target. The available evidence did not establish a resolution.

[R] A long July task hit a transfer timeout after roughly nine hours. The user asked to preserve 66 initialization-screening fits, small-model posterior validation, joint parent–child split diagnostics, and completed independent-seed validation. The user requested that the long-chain processes, RDS/CSV files and logs be checked, with priority given to completing multichain partition R-hat/PSM and independent validation of local vs pooled spectral initialization. The snapshot could not establish whether the files still existed or whether the remaining work was later completed. Completed tasks must not be rerun.

## 5. Ongoing Research Directions

### 5.1 Analysis of the Experiment Report: RS-IMIFA instability and the V6 direction (highest priority)

#### Research Question

Why can high-dimensional RS-IMIFA produce extremely unstable partitions while the true signal dimension stays fixed? How can exploration of the joint posterior improve while preserving independent cluster-local sparsity?

#### Motivation

If adding pure noise variables destroys clustering, the joint model is unreliable in high dimensions even when feature selection appears successful. The statistical target and computational difficulties need to be distinguished. Endless prior tuning or changes of initialization cannot settle that distinction.

#### Current Understanding

The November audit distinguished three explanations. Under A the posterior itself favors an incorrect partition. B denotes insufficient exploration across partition modes. C denotes posterior coupling among parameters. The complete original definitions of A/B/C were not recovered. These are the meanings that could be confirmed. The user chose C first, a limited investigation of B, and deferred A.

[R] R0 covariance-only DGP: the largest change in oracle log-odds as dimensions were added was 2.27e-13. In this controlled setting with known true parameters, the pure noise variables added no classification information. This does not establish dimension invariance for models with unknown parameters.

[R] At p=240 with separate nuisance parameters, training ARI=1 and test ARI=.4904. In the independent test comparison, sharing both means and variances gave .7664, sharing only means gave .6532, sharing only variances gave .5305, and keeping both independent gave .4904. This supports overfitting from estimating nuisance parameters as an explanation. It does not imply that sharing should define the final model. The historical loss for the mean proposal was about -.540541 per dimension, or roughly -127.0 over 235 dimensions.

[D] If two clusters have identical conditional densities for the added variables and these variables are independent of the signal block, then the added variables contribute a likelihood ratio of 1. The log-odds are unchanged. Separate estimates of the nuisance parameters for each fitted cluster can prevent that cancellation. Accumulating many weak penalties can drive proposal acceptance down exponentially.

#### Proposed Approaches

Only the following parts of the mapping between audit versions and methods were recovered. The missing entries remain open.

| Version | Method or main change recovered | Status |
|---|---|---|
| R0 | Covariance-only DGP and oracle comparison | Diagnostic evidence reported |
| V2 | Gaussian collapse | Credible multichain partition agreement not established |
| V3 | Threshold interweaving / PGAS | Same limitation. The complete transition was not recovered |
| V4–V5 | Specific correspondence not recovered | No attribution made |
| V6 A | Augmented tempering | Multichain check failed |
| V6 C | Global bridge | Close PSMs in one case, predominantly a single cluster |
| V7 | Count-DP / guided bridge / joint covariance | Extremely low split–merge acceptance |

The November 11 work also included learned residual pooling/NIG, mean-collapsed allocation and a combined kernel. Their exact correspondence to V2–V7 is unknown. NIG pooling disabled the old split–merge move. Local correctness tests were reported as complete. They do not establish global correctness of the entire sampler.

[H] Possible routes to understanding C include comparing conditioning with marginalization, examining the joint geometry of gate/score/loading parameters, and studying invertible reparameterizations of the threshold coordinates. Any new transition must be shown or tested to leave its target invariant. Recover the actual V6 bridge/tempering target, auxiliary variables and acceptance formula from the report or code before deriving further results. The names alone are insufficient to reconstruct them.

#### Latest Progress

[R] None of V2–V7 established credible multichain partition agreement. V6 A at p60/data200 gave PSM RMS .4085 and four-chain G=3/3/3/3, FAIL. At p60/data201 it gave .5404 and G=1/1/1/2, FAIL. V6 C at p60/data201 gave PSM RMS .008335, but the chains predominantly occupied a single cluster. This cannot establish correct exploration. Across 208 V7 attempts only one reverse merge was accepted. A typical split had log MH≈-213.08, corresponding to acceptance probability about 2.9e-93. That example is not the mean acceptance rate across all proposals.

[R] According to the November 11 record, the formal p150/p240 long chains and 132 experiments had not yet run at that date. Whether the later audit covered any of them is unknown. Do not assume that they all remain unrun, or restart them without checking.

#### Unresolved Issues

- The relative contributions of A/B/C remain unresolved. Consistently obtaining an incorrect single cluster could reflect the posterior target or chains all getting trapped in the same mode.
- The exact V6 target density, bridge construction, temperature path, local correctness checks and latest implementation were not recovered.
- The individual log-MH terms behind V7 split rejection, the exact meaning of Count-DP and its scope require comparison with the original source.
- Can a low-complexity kernel improve C while preserving the cluster-local prior? Can a limited investigation of B supply genuine evidence of movement between modes?

#### Research Continuation

[U] Retain the cluster-local Group-ReLU structure, model and prior. Exclude cross-cluster sharing, complex split–merge and broad prior tuning. Use V6 as the main direction, address C first, explore B to a limited extent and defer A. Abandon split–merge if it continues to reject. These are research priorities, not an instruction to start new computation immediately. First recover the audit report and V6 implementation to understand the mathematics of the existing changes and why they failed. Then decide whether small, targeted checks are warranted. Single-cluster PSM agreement is an inadequate success criterion.

### 5.2 FS8: joint row sparsity, factor dimension and gating

#### Research Question

How can exact row sparsity coexist with MGP/AGS, cluster allocation and cluster-specific factor structure? Why do some clusters fail to recover their true factors and active features?

#### Motivation

Post-hoc `Rsparse()` leaves z and q fixed. In the joint model the gate must participate in clustering, with signals in both means and covariances preserved. The original IMIFA's continuous shrinkage does not directly implement exact row selection.

#### Current Understanding

[R] A historical simulation used n=50, p=60, q=(2,2,3), active=5, loading strengths=(2,3,4), psi=1 and seed=200. Check `simfun` to determine whether n was the per-cluster or total sample size. There is also a fragment `simfun1(n_g,p,q_g,cluster_id,active_features=1:5,mu_active,loading_strength=.5,psi=.5,feature_names=NULL,seed=NULL)`. Keep the defaults in that fragment separate from the settings of the historical experiment.

[R] With q fixed at (2,2,3), ARI was .323–.354. With high q it was .144, with AGS .231 and for the oracle .612. Overestimating q was harmful and only part of the explanation. The exact row gate conflicts with the original MIFA column-redundancy criterion. Many rows shut off by the gate may make an effective column appear redundant. This is a proposed mechanism that needs to be checked against the actual criterion. Collapsed MGP only reduced the counts to about (5,7,7), and stronger priors gave about (5,4,5). Neither replaced the 494-line main model.

[D] If AGS counts all p rows of the effective loadings, the fraction of exact zeros can dominate the column-redundancy statistic. If it counts the ungated slab, it may regard parameters outside the likelihood as active. Defining an effective factor remains an open problem. Changing the denominator has not been validated as a solution.

#### Proposed Approaches

Historical discussions included fixed-z/fixed-psi selection diagnostics, fixed q versus AGS, SVD/spectral initialization, default/threshold modes, cluster/global thresholds, ESS.GIBBS and sigmoid annealing. The user wanted hypotheses tested and rejected when unsupported, without relying on the original IMIFA partition for initialization. Retain the original model as a baseline.

#### Latest Progress

[R] With warmup=350, ARI rose from .2011 to .2839. Annealing raised it only to .2974 and worsened PIPs for active rows (C1 .8128 to .1888, C3 .0896 to .0248). The historical formal version retained warmup with allocations alone frozen and rejected sigmoid annealing. Possible deliverables were `group_sparse_mifa_sigmoid.R`, `compare_indicator_sigmoid.R` and `SIGMOID_WARMUP_DIAGNOSIS.md`. These files were not inspected for the snapshot.

#### Unresolved Issues

The exact current gate function, threshold prior and defaults, PIP relabeling cost, MGP parameters and q adaptation logic still need to be recovered. It also remains to be established whether the post-warmup kernel matches V6. An FS8 summary alone cannot identify the current version. Distinguish true q=0 from wrongly deleting a factor, and distinguish support recovery, partition recovery, covariance recovery and posterior mixing.

#### Research Continuation

FS8 preserves the model design and diagnoses of failures. It is not a reason to return to the old version and repeat tuning. Reconnect these questions to the gate and factor representation actually used in V6. The user remains interested in the mathematical potential of the global threshold representation and group structure. Whether the historical global threshold mode survives the restriction on cross-cluster sharing needs confirmation before enabling it.

### 5.3 Four-model comparison on the real olive oil data

#### Research Question

Do the RS models and original MIFA/IMIFA yield interpretable partitions and cluster-specific variable selections on real data? How do they perform against known geographical labels at two resolutions?

#### Motivation

The original paper's olive oil data contain 572 observations, 8 fatty acids, 3 areas and 9 regions. Different geographical resolutions may support different reasonable partitions. Area ARI alone is insufficient. The paper reports IMIFA G=4 and area ARI=.94. ARI for the four-class reference that further subdivides the north was .994 (Tables 2–3 of the paper). These figures come from the paper, not from a reproduction in this project.

#### Current Understanding

[U/R] On November 16 original RS-IMIFA gave area ARI=.4944, region ARI=.7922 and modal G=10. G=10 accounted for 85.2% and G=11 for 14.7%. The April post-hoc six-cluster results came from a different version. Keep the two results separate.

#### Proposed Approaches

Compare the four models side by side, distinguishing fixed and inferred cluster counts. RS-MIFA/MIFA fix 9 components. RS-IMIFA/IMIFA start from 7 clusters and infer the count. A historical record also gives K=3. Its meaning still needs to be checked. The older hyperparameters were `a_psi=20`, `bpsi_shape=38` and `bpsi_rate=2`. Check the code before interpreting them as the paper's parameters or project-wide defaults.

#### Latest Progress

[R] A November 20 record reports that `test/olive_four_models_visual_diagnostic.qmd` had been generated. It included the literature background, a comparison table, PCA, an RS PIP heatmap and plots of the final partitions for the four models. The user requested removal of the split–merge output, slice ceiling and final Interpretation section, among other diagnostic output. The report was to open by explaining 3 Areas/9 Regions. Complete final numerical results for all four models were not obtained.

#### Unresolved Issues

The snapshot did not establish whether the entire QMD had run, the seeds, preprocessing and chain lengths for each model, the relation between the fixed 9 and K=3, or the four models' final ARIs, PIPs and posterior uncertainty. Real data have no known feature support here, so a PIP heatmap cannot establish correct selection.

#### Research Continuation

First check the report and cached results. Retain a concise real-data comparison and avoid treating it as evidence that V6 mixing has been resolved. If multichain diagnostics are needed later, distinguish the scientific validation work from the task of presenting the comparison.

## 6. Important Research Decisions

- Learn jointly rather than conditioning post-processing on fixed zMAP/q. The selection structure must cover both means and loadings. [U]
- Distinguish factor selection by column from variable selection by row. Continuous MGP shrinkage does not yield exact sparsity. [L/U]
- Retain the failed IMIFA baseline for comparison. Do not use its partition as z_init or as an ARI gate. [R/U]
- Retain warmup. The historical sigmoid annealing experiment was rejected because it harmed PIPs. Do not repeat it without new evidence. [R]
- V6 is the research baseline at this point in the history. Prioritize C/B and defer A. The independent cluster-local structure is a firm constraint. Do not unilaterally replace the main model with one that shares nuisance parameters. [U]
- Abandon split–merge if its proposals are consistently rejected. The complexity of a proposal is no evidence of its effectiveness as an innovation. [U]
- Overestimating q is not the sole cause. Similar PSMs or training ARI=1 do not establish success. [R/D]
- Do not repeat completed experiments. Inspect archives, processes and checkpoints before continuing unfinished work. [U]
- Begin simulations with the full scientific question. Do not repeat the flawed staged design that shifted only the intercept. [U]

## 7. User Research Preferences

Chat is for open mathematical discussion, theoretical exploration, research ideas, methodological innovation and interpretation of results. Codex handles implementation, experiments and repository maintenance. Do not automatically turn every mathematical discussion into an engineering plan. Leave room for early ideas and state their assumptions and potential mathematical difficulties.

In explaining a model, relate the formulas to the actual function arguments, current defaults, what happens when each value increases or decreases, code paths and numerical evidence. Mark unknown defaults as unknown. Distinguish the mathematical target, the transition actually implemented and experimental behavior. Keep code concise and readable, with few helpers or safety wrappers and without excessive line breaks. Use the actual optimized 494-line implementation as the historical baseline rather than resurrecting the old 1251-line version. Keep the central logic clear when writing defensive code.

Design experiments with controls that distinguish mechanisms, known truth, independent seeds, separate training and test data, and multichain partition diagnostics. Check existing results before expanding a grid. The user previously asked to fix z/psi to isolate selection before studying joint clustering. Reports should retain scientifically necessary tables, figures and parameter descriptions. Remove irrelevant or redundant columns and diagnostics included solely for display. Manuscript prose should stay close to the user's mathematical drafts and avoid unnecessary detail.

AI may independently organize evidence, derive conditional distributions, pose open hypotheses and suggest diagnostics. Changing the model target or cross-cluster sharing constraints, adopting a new research direction, launching costly experiments or rerunning completed experiments requires the user's explicit agreement or prior authorization. An AI suggestion does not replace a user decision.

## 8. Repository Reconciliation References

The repository owner/name, branch, commit and actual directories had not been obtained when the snapshot was written. The following were historical search leads. Their presence had yet to be confirmed.

| Search lead | Purpose |
|---|---|
| `RS_IMIFA_complete_research_audit.html` | Astra's full November audit, a priority for recovery. A roughly 72 MB file was found in the Library, but copying the original bytes could not be authorized. The text was not read for this snapshot |
| `group_sparse_mifa` | Historical model name. Distinguish the older 1251-line and optimized 494-line versions |
| `group_sparse_mifa_sigmoid.R` | Historical FS8 warmup/annealing deliverable |
| `compare_indicator_sigmoid.R` | Gating comparison |
| `SIGMOID_WARMUP_DIAGNOSIS.md` | FS8 diagnostic report |
| `test/olive_four_models_visual_diagnostic.qmd` | November 20 four-model report |
| `Rsparse()`, `Rsparse_imifa`, `fs_RS` | Early post-hoc selection |
| `simfun1`, `dominant_true_for_est_cluster`, `eval_support` | Leads on simulation, matching true clusters and evaluating support |
| `factorControl()`, `Gibbs_MIFA.R`, `Gibbs_IMIFA.R`, `FullConditionals.R` | Original package interfaces involved in the March CUSP proposal. These references do not establish that CUSP was implemented |
| R0, V2–V7, V6 A, V6 C | Audit experiment names |
| 66 initialization-screening fits, small-model posterior validation, joint parent–child split diagnostics | Search terms for the July checkpoint results |
| local vs pooled spectral initialization, partition R-hat/PSM, p150/p240, 132 experiments | Leads on unfinished experiments or experiments whose status needs checking |

The snapshot recommended that Codex first inspect the actual repository state, Git log and research documents (if present, `research/PROJECT.md`, `THEORY.md`, `STATE.md`, `ONGOING.md`, `DECISIONS.md` and `REPORT.md`). Locate the files listed above, the RDS/CSV/log outputs and the V6 sampler. Verify formulas and parameter defaults, and update the version information in this document once the branch/commit is known. Do not assume that long-running R chains from the historical environment are still active. Failure to find an old path is not grounds to rerun an experiment automatically.

## 9. Knowledge Gaps and Migration Notes

This snapshot drew on FS4–FS7 excerpts in the project context, the July checkpoint request, FS8 and November audit summaries and user decisions returned by historical-memory searches, and the complete readable original paper by Murphy et al. (2020). The paper was used to verify the baseline model. It cannot fill gaps in the project's own implementation.

The designated ongoing chat "Analysis of the Experiment Report" (Fenxi Shiyan Baogao) yielded key audit values, the V2/V3/V6/V7 names and the November 15 user decision. The complete transcript was not available. The designated FS8 material yielded multiple summaries covering the move from post-hoc to joint inference, the 494-line version, q diagnostics, warmup/annealing and the four olive models. The full original chat was unavailable. Some search results assigned different dates to FS8. This account follows content and dates without claiming exact attribution to particular chats.

The exact audit HTML filename was found, but the search returned embedded encoded fragments, and access to the original bytes was denied. The report text was therefore not read directly. All audit figures carry the historical-report label [R] and were not independently verified. Important gaps remain: V4/V5, the complete V6 formulas, FS1–FS3 details, the latest code and experiment files, the PIP relabeling algorithm, and complete four-model results. Search results from other projects on RAT/flow, clinical prediction and farm were excluded to avoid conflation.

After migration, prioritize recovery of the audit HTML or a plain-text version, the key passages of the original FS8 chat and the actual Git repository. When new evidence conflicts with this document, give precedence to user confirmation and actual versioned evidence, and preserve the source of the discrepancy. No new experiments, repository modifications or final research decisions were made in preparing the snapshot. It contains no credentials or restricted raw data.
