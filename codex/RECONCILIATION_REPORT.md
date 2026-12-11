# Project reconciliation record

The project memory from Chat was first checked against the Git implementation on December 7, 2026. The project delivery root is `E:/positron/IMFA`. The inventory and item-by-item comparison from that review are available with `git show 60751a4:codex/RECONCILIATION_REPORT.md`. [Current simulation](../test/synthetic_simulation/README.md) · [Research status](STATE.md) · [Open questions](ONGOING.md)

## Findings from the original review

| Item in the project memory | Repository evidence and its scope |
|---|---|
| Row selection after native IMIFA | `git show 56cc12d:R/RS.R` retrieves the early procedure that fixed the partition and factor counts before selection. The earlier six-cluster Olive result belongs to that stage. The current RS mixture jointly updates partitions and row support. |
| Joint Group-ReLU, MGP and nonparametric mixture | Commit `48a0325` and subsequent code contain the loading-row gate, learned threshold, PYP slice sampling, fixed working column count and spectral effective dimension. Mean gating, CUSP, warmup and annealing appeared as exploratory ideas or in historical reports. The loading gate in the current model leaves means and residual variances unconstrained. |
| Historical high-dimensional results and V6/V7 | The research packages and QMDs at `7021604` contain nuisance-parameter comparisons, discussions of mechanisms and some Phase 1 outputs. The review located two completed short A-pilot chains. The complete original V6 implementation, full Astra audit HTML and complete collection of long chains were not located. |
| Four-model Olive analysis | The QMD and original HTML contain the full clustering table, PCA and PIP figures. A separate historical package used different initializations and priors, so its configuration was recorded separately. [QMD](../test/olive_four_models.qmd) · [Original HTML](../test/olive_four_models.html) |
| Research direction | The priority given to V6 in the early memory reflected discussions at the time. The user subsequently chose cluster-specific loading-row selection in RS-IMIFA as the paper's focus, with native IMIFA as its direct comparator. Earlier finite-mixture results retain their original model names. The theoretical ideas awaiting implementation remain documented. [Research memory](PROJECT_MEMORY.md) · [Open questions](ONGOING.md) |

## Retrieving historical material

Use the paths from the relevant revision. The following read-only commands work from the repository root.

```sh
git ls-tree -r --name-only 7021604
git show 7021604:file/RS_IMIFA_methods_integrated.qmd
git show 60751a4:codex/FAILURE_RESOLUTION_MAP.md
git show 60751a4:codex/NATIVE_IMIFA_CEILING.md
git show 60751a4:codex/SIMFUN_DESIGN_AUDIT.md
git show 60751a4:codex/FAILURE_REASSESSMENT_CANDIDATE_B.md
git show 60751a4:codex/WHY_SPARSITY_PYP_OLIVE.md
git show 60751a4:codex/OLIVE_PAPER_BENCHMARK.md
git show 60751a4:codex/OLIVE_MAJOR_CLUSTER_MERGE_DIAGNOSIS.md
```

Commit `4dac05f` contains the early four-model Olive report and Phase 1 pilot. Commit `7021604` preserves material from before the earlier repository cleanup. Commit `60751a4` records later investigations of model behavior, the Olive work and the single-data-seed simulation as it then stood. The approved report is in the current experiment directory. [Simulation report](../test/synthetic_simulation/RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html)

## Project records

The original memory snapshot can be read with `git show 60751a4:codex/PROJECT_MEMORY.md`. Its SHA-256 is `0B7D2592934E5D0375971A1E9F3586D6A3C4B876113E0DD1ED4B3DE95EC57C2A`. The working edition is linked below, together with the research and collaboration records. [Research memory](PROJECT_MEMORY.md) · [Project overview](PROJECT.md) · [Research status](STATE.md) · [Open questions](ONGOING.md) · [Decisions](DECISIONS.md) · [Collaboration instructions](../AGENTS.md)
