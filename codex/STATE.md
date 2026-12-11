# Research status

## Completed simulation with one data seed

Each condition used data seed 3101. A split stratified by true class held out 20% of each class using split seed 81703. The archive contains 18 conditions and 61 fits, comprising 21 native IMIFA and 40 RS-IMIFA fits. Additional chains and initializations reused the same observations. Eleven hierarchical-clustering starting partitions were verified observation by observation against the original training matrices. [Simulation report](../test/synthetic_simulation/RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html) · [Experiment data and results](../test/synthetic_simulation/README.md)

The direct comparator used `method="IMIFA"` from IMIFA 2.2.0. RS used the model and sampler from commit `b324cc0`. The main RS configuration learned the PYP parameters, disabled split–merge moves and ran 1,200 iterations. It discarded 400 iterations, retaining every fourth subsequent draw for a total of 200. The main B12 configuration allowed eight working factor columns. Row support was reported after cluster alignment at a posterior inclusion probability (PIP) of at least 0.5. [Model entry point](../R/rs_imifa.R) · [Sampler](../R/rs_imifa_mcmc.R)

| Condition | Findings on the same observations |
|---|---|
| B12 baseline | Each of three true clusters has three shared and three private active rows. The adjusted Rand indices (ARIs) on the training data were 0.950 for native IMIFA and 0.975 for RS. Both scored 0.898 on the 30 held-out observations. The RS row-support F1 was 1. |
| B60 with globally null variables | Held-out ARIs were 0 for native IMIFA and 0.898 for RS. Globally null rows accounted for 0.198 and 0.003 of total loading energy, respectively. |
| B240 initialization | The main RS fit reported five clusters of sizes 40/38/40/1/1. With the fitting seed fixed, initializing hierarchical clustering on the unprojected data reduced training ARI from 0.902 to 0.012. |
| Composite difficult condition | Both main fits assigned all 30 held-out observations to one cluster, giving held-out ARI 0. Classification using the true generating parameters gave 0.787 on the same observations. |

These comparisons describe one data realization per condition. The fit summary reports training and held-out ARIs, additional components, effective factor counts and support measures for each condition. [Fit summary](../test/synthetic_simulation/tables/fit_summary.csv)

## Initial prior comparison

The B12 comparison held the observations and fitting seed fixed and varied the row-gate prior, MGP shrinkage of successive columns and the residual-variance prior separately. Conditional on three occupied clusters, each of the 36 variable–cluster positions received equal weight. The prior medians for the active fraction under the dense, default and sparse row gates were 0.222, 0.111 and 0.028. The corresponding posterior medians were 0.528, 0.528 and 0.500, with a true fraction of 0.50. Of 200 retained draws per setting, 149, 137 and 102 met the three-cluster condition.

The archive lacks draws of individual MGP increments and residual variances, so it supports comparisons of their priors only. Their posterior shifts, the behavior on other data and the mechanisms behind different partition modes remain open. [Prior comparison](../test/synthetic_simulation/RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html#prior) · [Open questions](ONGOING.md)

## Olive and earlier evidence

The original Olive analysis compares four fits to eight fatty acids measured in 572 oils. Finite RS-MIFA, finite MIFA, PYP RS-IMIFA and native IMIFA reported 8, 9, 10 and 5 occupied clusters, respectively. Their Region ARIs were 0.6787, 0.6836, 0.7922 and 0.7491. Native models use an additional Rfast random stream. The pre- and post-cleanup checks agreed on sample labels and factor counts when both R and Rfast seeds were fixed. Native results varied when only the R seed was set. The checks are recorded in `git show 60751a4:codex/STATE.md`. [Original HTML](../test/olive_four_models.html) · [Model settings and analysis](../test/olive_four_models.qmd) · [Olive tutorial](../test/olive_mfa_steps.qmd)

A separate Olive study reproduced all 572 of the authors' MAP labels, up to relabeling, using IMIFA 2.1.0 and the published configuration. It recovered four groups. IMIFA 2.2.0 returned six on the same inputs. RS with learned PYP parameters returned twelve groups at $K=3$ and nine at $K=6$. Predictive checks gave no support for merging the tiny clusters or for the proposed local split of a major component. These findings depend on the software version, settings and geographic resolution. The historical reports are available with `git show 60751a4:codex/OLIVE_PAPER_BENCHMARK.md` and `git show 60751a4:codex/OLIVE_MAJOR_CLUSTER_MERGE_DIAGNOSIS.md`.

The earlier stress test with five shared signal rows, investigation of native IMIFA's recovery limits and Candidate B calibration across datasets each used their own data-generating process and fitting budget. [Historical evidence index](RECONCILIATION_REPORT.md)
