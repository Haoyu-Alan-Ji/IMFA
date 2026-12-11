# Synthetic simulation evidence

The approved [synthetic simulation report](RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html) opens offline. Its figures are embedded, and the evidence links open the archived tables and scripts in this directory.

The single-data-seed study is complete. It covers 18 conditions and 61 saved fits (21 native IMIFA and 40 RS-IMIFA), including the initial B12 prior comparison and the initialization checks. The influence of the priors beyond B12 and the posterior mass of the different partitions reached by the chains remain open. [Current research questions](../../codex/ONGOING.md)

All conditions use data seed 3101 and split seed 81703. Additional chains reuse the same observations.

| Directory | What it contains |
|---|---|
| data | RDS files with X, row identities, training/test indices, generating labels, loading matrices, ranks, support, residual variances and covariances |
| design | [Construction and verification](design/README.md), condition and split manifests, nested-prefix checks, historical data identity, oracle decisions, local identifiability and the three DGP figures |
| native/fits and rs/fits | One compact posterior archive per fit. Runners, exact configurations and measurements are in [native](native/NATIVE_SYNTHETIC.md) and [RS](rs/RS_PROTOCOL.md). Each fit has its own log |
| tables | Fit-level and component-level results, PIP cells, all training contingencies, individual test predictions, alternative matches, timing, single/paired-chain ESS and paired-chain R-hat |
| figures and report | Scripts to redraw the seven report figures, calculate scores, and check the saved fits and initial partitions |

### Reading a fit

Join condition, model, variant and fit seed. The registry in design/conditions.csv maps a condition to its truth archive. Groups in covariance and PIP arrays follow g_labels. Posterior similarity uses all 200 retained allocations across every occupied G. Component parameters and held-out scores condition on modal G. Native IMIFA does not define a structural PIP. A blank indicates an undefined or unavailable measurement.

The main F1 counts selected rows in extra occupied components as false positives. The PIP calibration grid and matched F1 refer to three truth slots, with zero predictions for missing true groups. Relative Brier divides by true prevalence times one minus prevalence. The curve area called AUPRC uses tied-score average precision. AUROC and average precision are omitted when there is only one true class of support cells. A's all-positive grid cannot test discrimination. Class-inactive FPR includes rows active elsewhere. Global-null FPR only uses rows inactive in every true group.

Matching maximizes total training label overlap. The primary match breaks ties in fitted-label order, independent of support and covariance. All equally good matches and resulting score ranges are summarized in tables/match_ties.csv. The coverage field is the true-group weight with a nonempty match, which can be high even with very poor assignments. max_training_overlap divided by ntrain gives the fraction correctly assigned under one-to-one matching. A component whose training overlap is one can still represent a match. Read the overlap, group size and coverage together.

Covariance errors average over represented groups weighted by true training class size. The relative error of the identically zero signal–noise cross-block is undefined. Tables retain its scaled Frobenius error and RMS. Null loading energy includes all occupied groups weighted by their reported counts. Private energy is the fitted factor energy on genuinely private rows of their own class. Distinguish the method-reported factor counts, the 95% spectral rank of the posterior mean loading Gram matrix and its participation rank.

Held-out scores use per-draw Gaussian component densities. Occupied weights are normalized within each modal-G draw, joint densities are averaged within aligned group, and their sum gives the predictive density per observation. Training and test truth are withheld from estimation. Relative log predictive scores refer to the same observed observations and dimension. The pairwise PSM uses training observations only.

Seconds per ESS is sampling time divided by bulk or tail ESS. For a pair it uses the sum of their sampling times. A constant series has no estimable ESS or R-hat. Tail ESS can be undefined for tied discrete draws even when bulk ESS is finite. A short prefix can produce infinite R-hat. A single chain's ESS cannot diagnose between-chain disagreement. Initialization contrasts based on aligned truth slots and those based on matching one fitted partition to another are both retained.

### Rebuild the summaries from saved fits

Run the following commands from `test/synthetic_simulation/`. They read the 61 archived fits. Scoring used R 4.5.1, posterior 1.7.0 for chain diagnostics, clue for assignment checks and digest for matrix verification.

~~~text
Rscript --vanilla report/score_fits.R .
Rscript --vanilla report/match_ties.R .
Rscript --vanilla report/mcmc.R .
Rscript --vanilla report/verify_archive.R .
~~~

The diagnostics command writes the timing and chain-summary tables. To export the trace, ESS and co-clustering plots as well, pass a plot output directory as its second argument.

### Reproduce the report figures and initialization checks

Run from the experiment directory. The first script draws the six design and sensitivity figures from the archived data and scores. The second uses seven saved B12 fits for the prior comparison. Supply an output directory for the PNGs. The approved figures were drawn with R 4.5.1 on Windows. The prior figure uses ragg and systemfonts.

~~~text
Rscript --vanilla --encoding=UTF-8 figures/plot_main_en.R . figures/output
Rscript --vanilla --encoding=UTF-8 figures/make_prior_distributions_en.R . figures/output
~~~

For the row gate, the figure uses retained draws with three occupied clusters and weights the 36 row positions equally. Draw-level MGP increments and uniqueness parameters are unavailable in the compact fits. The report identifies those missing posterior distributions.

The [HC reconstruction script](report/hc_projection.R) uses digest and mclust (6.1.2 in the archived check) to recover the starting labels and projection dimensions from the training data. The [saved check](report/hc_projection.csv) records agreement with the archived starting labels for each fit.

~~~text
Rscript --vanilla report/hc_projection.R . report/hc_projection.csv
~~~

Input generation is described in [design/README.md](design/README.md). The method-specific documents and seed manifests describe fitting. The archived RS fits used the implementation from commit `b324cc07cdcbbbdb4a498ddc2a2eaca8cd8e1ea0`. The native fits used IMIFA 2.2.0.
