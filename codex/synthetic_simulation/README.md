# Synthetic simulation evidence

Open the [advisor report](../RS_IMIFA_SYNTHETIC_SIMULATION_REPORT.html) for the results. All conditions use data seed 3101 and split seed 81703. Additional chains reuse the same observations.

| Directory | What it contains |
|---|---|
| data | RDS files with X, row identities, training/test indices, generating labels, loading matrices, ranks, support, residual variances and covariances |
| design | [Construction and verification](design/README.md), condition and split manifests, nested-prefix checks, historical data identity, oracle decisions, local identifiability and the three DGP figures |
| native/fits and rs/fits | One compact posterior archive per fit. Runners, exact configurations and measurements are in [native](native/NATIVE_SYNTHETIC.md) and [RS](rs/RS_PROTOCOL.md). Each fit has its own log |
| tables | Fit-level and component-level results, PIP cells, all training contingencies, individual test predictions, alternative matches, timing, single/paired-chain ESS and paired-chain R-hat |
| figures and report | Scientific plots, evaluation and rendering code, text and figure index |

### Reading a fit

Join condition, model, variant and fit seed. The registry in design/conditions.csv maps a condition to its truth archive. Groups in covariance and PIP arrays follow g_labels. Posterior similarity uses all 200 retained allocations across every occupied G. Component parameters and held-out scores condition on modal G. Native IMIFA does not define a structural PIP. A blank indicates an undefined or unavailable measurement.

The main F1 counts selected rows in extra occupied components as false positives. The PIP calibration grid and matched F1 refer to three truth slots, with zero predictions for missing true groups. Relative Brier divides by true prevalence times one minus prevalence. The curve area called AUPRC uses tied-score average precision. AUROC and average precision are omitted when there is only one true class of support cells. A's all-positive grid cannot test discrimination. Class-inactive FPR includes rows active elsewhere. Global-null FPR only uses rows inactive in every true group.

Matching maximizes total training label overlap. The primary match breaks ties in fitted-label order, independent of support and covariance. All equally good matches and resulting score ranges are summarized in tables/match_ties.csv. The coverage field is the true-group weight with a nonempty match, which can be high even with very poor assignments. max_training_overlap divided by ntrain gives the fraction correctly assigned under one-to-one matching. A component whose training overlap is one can still represent a match. Read the overlap, group size and coverage together.

Covariance errors average over represented groups weighted by true training class size. The relative error of the identically zero signal–noise cross-block is undefined. Tables retain its scaled Frobenius error and RMS. Null loading energy includes all occupied groups weighted by their reported counts. Private energy is the fitted factor energy on genuinely private rows of their own class. Distinguish the method-reported factor counts, the 95% spectral rank of the posterior mean loading Gram matrix and its participation rank.

Held-out scores use per-draw Gaussian component densities. Occupied weights are normalized within each modal-G draw, joint densities are averaged within aligned group, and their sum gives the predictive density per observation. Training and test truth are withheld from estimation. Relative log predictive scores refer to the same observed observations and dimension. The pairwise PSM uses training observations only.

Seconds per ESS is sampling time divided by bulk or tail ESS. For a pair it uses the sum of their sampling times. A constant series has no estimable ESS or R-hat. Tail ESS can be undefined for tied discrete draws even when bulk ESS is finite. A short prefix can produce infinite R-hat. A single chain's ESS cannot diagnose between-chain disagreement. Initialization contrasts based on aligned truth slots and those based on matching one fitted partition to another are both retained.

### Rebuild the summaries from saved fits

Run from this directory. The summaries used R 4.5.1, posterior 1.7.0, clue for assignment checks, and digest for matrix verification. The HTML renderer uses Python's standard library.

~~~text
Rscript --vanilla report/score_fits.R .
Rscript --vanilla report/match_ties.R .
Rscript --vanilla report/mcmc.R .
Rscript --vanilla report/verify_archive.R .
Rscript --vanilla figures/make_figures.R .
python report/render_report.py . ../RS_IMIFA_SYNTHETIC_SIMULATION_REPORT.html
~~~

To rebuild inputs or fits, use the method-specific documents and seed manifests above. The local RS implementation is from commit b324cc07cdcbbbdb4a498ddc2a2eaca8cd8e1ea0. Native used IMIFA 2.2.0. The ordinary summary commands above only read stored model fits.
