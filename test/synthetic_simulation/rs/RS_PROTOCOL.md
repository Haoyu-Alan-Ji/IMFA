# Fitting and reproducing RS-IMIFA simulations

The public entry point is `group_sparse_imifa` in `R/rs_imifa.R`. It uses the existing transitions in `R/rs_imifa_mcmc.R`. Each main chain starts with seed 700 and runs for 1,200 iterations. After 400 burn-in iterations, retaining every fourth draw gives 200 posterior draws. B12, B60 and B240 also have a second chain with seed 1700, using the same training set, settings and deterministic initialization. Fitting and prediction use the original generating scale. The sampler estimates parameters using `X[train,]`. Training and test labels are withheld from sampling, initialization, relabeling and prediction.

The primary working factor capacity is $K=8$. The public entry point caps it at $\min(p-1,n-1)$, so design A with $p=6$ uses $K=5$. The mixture starts with five groups, a slice cap of 80 and $\rho=.75$. The Pitman–Yor concentration $\alpha$ starts at .5 and the discount $d$ at .1. Both are learned under $\alpha\sim\mathrm{Gamma}(2,4)$ and $d\sim\mathrm{Beta}(1,1)$, with $\kappa=0$. All reported fits enable label moves and disable split–merge moves. The primary initialization applies model-based hierarchical clustering (HC) to a projection of the training data and initializes loadings using the pooled spectrum. The full-space HC comparison uses the same loading initialization. These finite-budget runs describe method behavior in this dataset. The diagnostic tables retain the differences between chains.

## Priors and working factor capacity

**Row gate.** The default threshold has prior $T\sim N(1.28,.5^2)$. Other settings use means .8 and 1.8 with the same standard deviation. The marginal prior probability of an active row is $\Phi(-E[T]/\sqrt{1+\operatorname{Var}(T)})$. In the order 1.28, .8, 1.8, these probabilities are .1261, .2371 and .0537. For $p=12$, `prior_implications.R` integrates over the shared threshold to obtain the prior distribution of the number of active rows in one cluster, from 0 to 12.

**Loading shrinkage.** Later multiplicative gamma process (MGP) multipliers have $\delta_k\sim\mathrm{Gamma}(a_2,1)$ conditional on $\delta_k>1$. The weak, default and strong settings use $a_2=2.1,3.1,4.1$. Their corresponding conditional expected variance ratios for adjacent columns, $E[1/\delta_k\mid\delta_k>1]$, are approximately .490, .390 and .305.

**Residual variances.** The hierarchy is $b_j\sim\mathrm{Gamma}(B,2)$ and $\psi_{jg}\mid b_j\sim\mathrm{InvGamma}(a,b_j)$. The diffuse, default and concentrated settings use $(a,B)=(8,14),(20,38),(40,78)$. All three have marginal mean 1. Their marginal standard deviations are .500, .289 and .199.

The working-$K$ comparison uses $K=2,4,6,8$ at B12 and B60 only. The existing primary chain supplies the $K=8$ result in each condition.

## Saved quantities and prediction

Each `rs_<condition>_<variant>.rds` contains the reference allocation, the actual initial training partition, all retained allocations and the posterior similarity matrix (PSM). Dahl's criterion chooses a reference partition among draws at the modal number of occupied clusters ($G$). The reported $\mu$, $\Sigma$, PIP and $q$ align occupied groups to the reference using training allocations in these modal-$G$ draws. The matrices follow the order in `g_labels`. For cluster $g$, `common_diag[[g]]` stores the posterior mean row loading energies $E[\operatorname{diag}(\Lambda\Lambda^\top)]$, calculated as $\operatorname{diag}(E[\Sigma])-E[\psi]$.

For each test observation and modal-$G$ draw, the scorer uses the draw's actual $\Lambda$, $\psi$ and $\mu$ and renormalizes the original stick weights over occupied groups. It averages the **joint** predictive densities of observation and component across draws within each aligned group. Summing over groups gives the mixture predictive density. Normalizing the component contributions gives predictive class probabilities. The Woodbury calculation uses the active loading rows and a $K$-dimensional system. Prediction uses the same fitted parameters as estimation.

`traces$loglik` records the joint training log density $\log p(X,z\mid\theta)$ of the observations and current allocation. It integrates out the continuous factors and uses the original stick weights for allocation probabilities. This quantity excludes the prior. A trace using a different likelihood definition in another model represents a different diagnostic. At each draw, total active rows and total loading energy sum over all occupied components. The denominator of `traces$mean_active_fraction` is $p$ times the occupied $G$ at that draw. The full PSM uses all 200 retained draws across all occupied counts. The stored `train` and `test` indices identify each fit's original observations and truth. Test labels enter only the downstream evaluation.

## Timing and memory

Initialization runs from the public entry call until the backend receives the initial state. Burn-in includes backend buffer allocation and the first 400 iterations. Sampling includes the remaining 800 iterations and recording retained states. Postprocessing covers frontend relabeling, posterior diagnostics, test scoring over the saved draws and the PSM. The four stages sum to the measured total. File compression and disk writes occur after the timing interval.

Before saving, each independent R process records its Windows `PeakWorkingSet64` in MiB, including earlier peaks. A process-local copy of the backend reads the clock at the end of iteration 400 without altering the transition or random-number stream. Batches ran at most six concurrent, single-threaded R processes. Other jobs on the host can affect elapsed times.

## Reproduction

From the repository root, change into `test/synthetic_simulation`. In PowerShell 7, substitute the path to your Rscript executable for `<Rscript.exe>`.

```powershell
./rs/run_rs_batch.ps1 -Repo (Resolve-Path ../..) -DataDir (Resolve-Path data) -Rscript <Rscript.exe> -Workers 6
```

The default `run_manifest.csv` is in `rs/`. Each child process uses `run_rs.R` and `posterior_diagnostics.R` in that directory. Fits and logs go to `rs/fits/` and `rs/logs/`. The runner reuses completed RDS files. To run one fit or regenerate the initialization comparison from saved fits, use the respective command below.

```text
Rscript --vanilla rs/run_rs.R ../.. data rs/fits B12 main
Rscript --vanilla rs/initialization_comparison.R rs/fits rs/initialization_comparison.csv
```

## Targeted initialization check at B240

On the same B240 training matrix, the projected-HC and full-space-HC reference partitions had ARI .031. Their full PSMs had off-diagonal RMS distance .762, and their aligned support sets had Jaccard similarity .471. At B12 the corresponding partition ARI was 1 and PSM distance was .013.

The initial comparison triggered two additional starts at B240 on the same data and split. Projected k-means used seed 2700 and projected mclust used seed 3700. Differences across these starts reflect changes in both initialization and chain seed. The projected-HC chain with seed 1700 provides a separate comparison using the primary chain's deterministic starting partition. All other settings are the same.

To reproduce the two extra chains, use the same batch command with `-Manifest rs/extra_manifest.csv -Workers 2` in place of its default manifest and worker count. Then run `Rscript --vanilla rs/b240_multistart.R rs/fits rs` to produce all ten unordered comparisons of the five fits and their PSMs. Each pair's support comparison matches components one-to-one by maximum training overlap and compares any unmatched component to an empty support set in the Jaccard calculation. Held-out ARI played no role in selecting the primary configuration.
