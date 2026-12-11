# Open research questions

## How do the priors affect cluster-specific row selection?

B12 compared three settings each for the row gate, MGP shrinkage of successive columns and uniqueness (residual variance). Conditional on three occupied clusters, the posterior distributions of the active fraction were closer together than the three priors. The dense setting retained a longer right tail. This fraction averages activity over all variable–cluster pairs. Different variables and clusters can produce the same fraction.

It remains unclear how the three priors separately affect support and partition recovery across data realizations, with weaker cluster-specific signals or with more globally null rows. The B12 archive also lacks the draws needed to reconstruct the posterior of a single MGP increment or residual variance. [Completed prior comparison](../test/synthetic_simulation/RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html#prior)

## Why do different starting points yield different partitions?

Hierarchical clustering on projected and unprojected versions of the same B240 training data led RS to markedly different final partitions. Initialization therefore affected these finite runs. We still do not know how much posterior mass the partitions carry, whether a chain can move back and forth between them, or how high-dimensional noise and parameter estimation contribute. Counts of which partition each initialization reaches cannot directly estimate posterior probabilities. [Initialization and working factor capacity](../test/synthetic_simulation/RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html#diagnostics)

## Paper scope and subsequent methods research

The paper focuses on cluster-specific loading-row selection. All 18 simulation conditions used one data seed. The replication design and the choice of examples for the paper remain open. Olive allows interpretation of fitted chemical support and geographic resolution, with unknown true support. The $K=6$ spectral and residual checks, evaluations of tiny-cluster merges and local predictive comparisons have concluded. [Research status](STATE.md)

The original Chat project considered a shared row gate for means and loadings, a cumulative shrinkage process for factor columns, and sampler changes involving blocking, marginalization or transitions between modes. In the current implementation, means and residual variances can inform clustering independently of the loading gate. These ideas remain in the project memory. Sampler redesign is a separate research direction after the paper. [Research memory](PROJECT_MEMORY.md) · [Scope decision](DECISIONS.md)
