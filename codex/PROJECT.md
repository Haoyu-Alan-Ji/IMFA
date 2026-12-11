# IMFA / RS-IMIFA project overview

This project is a collaboration with Thierry Chekouo Tekougang at the University of Minnesota. It builds on IMIFA and its implementation by Murphy, Viroli and Gormley (2020). Can we recover each cluster's loading-row support $S_g$ when both the sample partition and the within-cluster factor structure are unknown? In RS-IMIFA, a cluster-specific Group-ReLU gate acts on the entire loading row of a variable. A multiplicative gamma process (MGP) shrinks the loadings, and a spectral statistic summarizes each cluster's effective factor dimension. Means and residual variances can also carry information about cluster membership. [Implementation](../R/rs_imifa.R) · [Paper scope](DECISIONS.md)

## Research history

| Period | Development |
|---|---|
| Early 2026 | Work with native IMIFA, MGP shrinkage and adaptive factor dimensions distinguished selection of factor columns from selection of variable rows. The cumulative shrinkage process (CUSP) was an early theoretical alternative. |
| March–August | The first procedure estimated support with the native IMIFA partition and factor counts held fixed. Its source is available with `git show 56cc12d:R/RS.R`. Group-ReLU was later incorporated into a finite mixture, allowing row selection to affect allocation updates. Simulations with known supports tested this joint model. |
| September–November | The PYP mixture allowed the number of occupied clusters to vary. Experiments examined incorrect merges and sensitivity to starting partitions under high-dimensional noise. Commit `48a0325` contains separate RS model and sampler files. V6, V7 and other inference prototypes documented further computational difficulties. |
| December | The paper focused on cluster-specific loading-row support and adopted native IMIFA as the direct comparator. The finite models remain identified as MIFA and RS-MIFA. Olive provides a four-model data analysis and a teaching example. |
| December simulation study | Each of Candidate B's three true clusters has three shared and three private active rows. The study progressively adds globally null variables and varies signal, noise, cluster sizes, factor counts, priors and initialization. The simulation report presents the results for one data seed. |

## Research records

- The experiment directory contains the design, data, fitted models, scores and reproduction instructions. The status record summarizes the findings and the conditions under which they apply. [Synthetic simulation](../test/synthetic_simulation/README.md) · [Research status](STATE.md)
- The finite-mixture methods and four-model Olive baseline illustrate earlier stages of model development. Olive's geographic labels describe provenance. The true loading support is unknown. [Finite RS-MIFA methods](../file/RS_MIFA_methods.qmd) · [Four-model Olive analysis](../test/olive_four_models.html)
- The open questions record where discussion stopped. The project memory preserves derivations and ideas from the original Chat project. The reconciliation report identifies the relevant historical commits. [Open questions](ONGOING.md) · [Research memory](PROJECT_MEMORY.md) · [Reconciliation](RECONCILIATION_REPORT.md)
