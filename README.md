# Row-Sparse IMIFA

Row-Sparse IMIFA jointly estimates the sample partition and the active loading rows in each cluster of a mixture of factor analyzers. The model uses a Pitman–Yor process (PYP) mixture. Its direct comparator is native IMIFA from the IMIFA R package. The finite-mixture models, RS-MIFA and MIFA, also appear in the methods notes and Olive tutorial.

## Synthetic simulation

The study compares recovery of loading-row support, covariance and partitions across 18 conditions. It uses one data seed and contains 61 fitted models. [Simulation report](test/synthetic_simulation/RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html) · [Data, results and reproduction instructions](test/synthetic_simulation/README.md)

## Methods and examples

| Resource | Contents |
|---|---|
| [Model entry points](R/rs_imifa.R) · [Sampler updates](R/rs_imifa_mcmc.R) | PYP and finite mixtures, the Group-ReLU row gate, posterior inclusion probabilities and effective factor dimensions |
| [Finite RS-MIFA methods](file/RS_MIFA_methods.qmd) | Model equations, inference and earlier examples of support recovery |
| [Olive tutorial](test/olive_mfa_steps.qmd) | Fixed-dimension mixtures of factor analyzers, followed by finite MIFA and RS-MIFA |
| [Four-model Olive analysis](test/olive_four_models.qmd) · [Original HTML](test/olive_four_models.html) | Finite-mixture and PYP comparisons on the same oil samples |

[Research status](codex/STATE.md) · [Project overview](codex/PROJECT.md) · [Open questions](codex/ONGOING.md) · [Research decisions](codex/DECISIONS.md)
