# Synthetic data and generating parameters

Each condition has one realization of 150 observations. The fitter receives only `X[train, , drop=FALSE]` on the original scale. If a fitting procedure standardizes variables, it must estimate the transformation from the training rows and apply it to the test rows. The split assigns 80% of each true cluster to training and the remaining 20% to testing. Each observation occurs in exactly one set. In the balanced design, each cluster contributes 40 training and 10 test cases. The 75/50/25 and 100/40/10 designs have training counts of 60/40/20 and 80/32/8, respectively. Test labels are used for scoring after fitting.

## Three support designs

Conditional on cluster $g$, an observation has a zero-mean Gaussian distribution with covariance $\Sigma_g=L_g L_g^\top+\operatorname{diag}(\psi_g)$. Each baseline cluster has six nonzero loading rows, all with norm 4. The two nonzero eigenvalues of $L_g L_g^\top$ are both 48, giving total factor energy 96. Each residual variance is 1. Setting every cluster mean to zero makes covariance the source of separation. The generator corresponds to Git blob `e3f57cce40dea999c89f3df10d641ee5da7adebc`. [Generator](simfun_candidate.R)

| Design | $p$ | True support |
|---|---:|---|
| A | 6 | All three clusters use V1–V6, with different loading directions. |
| B | 12 | All three use V1–V3. Their private variables are V4–V6, V7–V9 and V10–V12, respectively. |
| C | 18 | The clusters use disjoint blocks V1–V6, V7–V12 and V13–V18, respectively. |

Each design retains its calibrated dimension, so differences across A, B and C reflect both dimension and support geometry. All support cells in A are positives. Measures requiring negatives, including FPR and AUROC, are undefined there. C has no shared rows. In B12, each cluster has six inactive rows that are active in another cluster. Globally null rows first appear at $p>12$.

The three design figures are `truth_support_ABC.png`, `truth_B_loadings.png` and `truth_B_covariance.png`. The loading figure uses the generating factor coordinates. The covariance panels share a color scale.

## Nested dimensions, difficulty and energy

The data seed is 3101 and the split seed is 81703. R generates a row permutation, two columns of standard normal factors, one 150 × 240 matrix of standard normal residuals, and finally the third factor for the heterogeneous-rank design. For each dimension the generator takes the required leading residual columns and applies the same row permutation. B12, B20, B40, B60, B100, B120 and B240 therefore share exactly the same observations on their common coordinates, labels and split indices. Every added coordinate has zero loading, zero mean and unit residual variance. Its density cancels in comparisons of the true class probabilities.

The current training and test sets are disjoint subsets of the same 150 rows. The historical B reassessment trained on all 150 rows and generated an independent test set. Its results belong to a different sampling protocol.

| Condition | Change from baseline B | Factor energy per cluster |
|---|---|---:|
| B12–B240 | Add 0, 8, 28, 48, 88, 108 or 228 globally null rows. | 96 |
| private075/050/025 | Multiply private loadings by $\sqrt r$ for $r=.75,.50,.25$. Shared loadings retain their original values. | 84/72/60 |
| snr2/snr4 | Multiply the residual variance by 2 or 4. | 96 |
| imb75/imb100 | Use full-data cluster sizes 75/50/25 or 100/40/10. | 96 |
| hetero | Set the three true ranks to 1/2/3, with nonzero row norms of 4. | 96 |
| composite | Use $p=240$, halve private energy, double the residual variance, set sizes to 75/50/25 and true ranks to 1/2/3. | 72 |

In balanced B, shared rows carry 48 units of factor energy and private rows carry $48r$. Across all coordinates, the factor-energy fraction $\operatorname{tr}(LL^\top)/\operatorname{tr}(\Sigma)$ is .889, .444 and .286 in B12, B120 and B240. In the composite design it is $72/(72+480)=.130$. Restricted to each cluster's six active coordinates, the corresponding four fractions are .941, .941, .941 and .857. These measures distinguish the effect of adding pure noise coordinates from weaker signal within active coordinates. All conditions reuse the underlying standard normal draws. Changing cluster sizes can change an observation's class and its stratified split assignment.

In `hetero`, cluster 1 has a single column with alternating signs. Cluster 2 retains its calibrated plane. Cluster 3 uses three loading directions specified in the script, with each row rescaled to the prescribed norm. The positive eigenvalues of the factor covariance are (96), (48, 48) and (35.18, 34.92, 25.90). For `composite` they are (72), (36, 36) and (32.38, 25.17, 14.45).

Conditional on the six active coordinates and diagonal residual covariance, analytic derivatives and an independent central-difference check give covariance-map Jacobian ranks of 12, 17 and 21. These equal the numbers of parameters after accounting for rotational degrees of freedom. The three-factor cluster has zero residual covariance degrees of freedom. Its smallest nonzero Jacobian singular values are .0328 in `hetero` and .0301 in `composite`. The check establishes local identifiability near the specified generating values. Finite-sample estimates can still be unstable.

## Reproduction

Run these commands from the repository root. Data generation and plotting use base R. Historical parameter verification also uses `digest` and the reference files in this experiment directory.

```text
Rscript --vanilla test/synthetic_simulation/design/make_study_data.R . test/synthetic_simulation
Rscript --vanilla test/synthetic_simulation/design/verify_design.R . test/synthetic_simulation
Rscript --vanilla test/synthetic_simulation/design/plot_design.R test/synthetic_simulation
```

Each `data/<condition>.rds` stores `X`, `z`, `train`, `test`, `L`, `Sigma`, `psi`, `mu`, `q`, `support`, `common`, `private`, `other_cluster_only`, `global_noise` and the generating parameters. The following files record the checks.

| File | Contents |
|---|---|
| `conditions.csv` | Sample counts and original RDS checksums. |
| `split_manifest.csv` | Cluster and split assignment by row. |
| `B_nested_prefix.csv` | Equality checks on the common observation columns and split. |
| `historical_parameter_hashes.csv` | Historical fingerprints of $X,z,L,\Sigma$ for B12, B20, B60 and B240. |
| `historical_identity.csv` | Results of comparing each field with its historical fingerprint using `digest::digest(..., algo="sha256", serializeVersion=2L)`. |
| `true_energy_and_rank.csv` | Energy, eigenvalues and Jacobian rank by cluster. |
| `oracle_by_split.csv` | Bayes classification using the true mixture weights and Gaussian parameters as a reference for difficulty. Training oracle ARI is 1 throughout the nested B path, .785 for snr4 and .803 for composite. |

The four fingerprint records come from `data/B_p{p}_d3101.rds` in Git object `60751a4:codex/candidate_b_reassessment/inputs_and_fits.zip`. [Historical parameter fingerprints](historical_parameter_hashes.csv)

The historical calibration table retains the three rows with data seed 3101 and fit seed 700 from `60751a4:codex/simfun_design/results/paired_models.csv`. Each cluster contributed 100 training observations. Native/RS training ARIs were .951/.941 for A, .931/.903 for B and .951/.941 for C. The table also retains the original independent-test results. Results for the current balanced design, with 40 training observations per cluster, are in the report tables. [Archived calibration](archived_ABC_calibration.csv) · [Current report](../RS_IMIFA_SYNTHETIC_SIMULATION_REPORT_EN.html)
