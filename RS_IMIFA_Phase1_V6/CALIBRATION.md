# Phase 1 calibration matrix (not executed)

Freeze **all statistical priors** and covariance-only DGP settings. Do not tune from ARI or the known labels. Compare sampling efficiency, temperature exchange, walker round-trips, PSM consistency, ESS per wall-clock second and macro-partition moves. Every alternate configuration must use a unique `--config` identifier to preserve earlier outputs.

## A: augmented replica exchange

| Config | `--temps` | `--beta-min` | `--curvature` | `--exchange-every` | Question |
|---|---:|---:|---:|---:|---|
| `A8b20` | 8 | .20 | 1.0 | 10 | Base new implementation, engineering pilot |
| `A12b20` | 12 | .20 | 1.0 | 10 | More intermediate temperatures: exchange vs cost |
| `A12b35` | 12 | .35 | 1.0 | 10 | Less heating: easier swaps but less barrier crossing |
| `A12b12` | 12 | .12 | 1.0 | 10 | Stronger heating: barrier crossing vs mismatch |
| `A12c07` | 12 | .20 | 0.7 | 10 | More concentrated ladder near cold end |
| `A12x20` | 12 | .20 | 1.0 | 20 | More local equilibration per exchange |

For quick calibration use **p20/data200** and two independent streams, starting at 600 sweeps as *engineering pilots*; do not judge convergence using 70 saved draws. Once a candidate has plausible exchange and nondegenerate G behavior, freeze it and check p20/p60 × data200/201 × streams700:703. A formal run requires much longer chains and the whole-pair diagnostic.

For a candidate `A12b20`:

```bash
Rscript run_phase1.R --method=A --config=A12b20 --p=20 --data-seed=200 --fit-seed=700 --iters=600 --burn=250 --thin=5 --temps=12 --beta-min=0.20 --curvature=1 --exchange-every=10
Rscript run_phase1.R --method=A --config=A12b20 --p=20 --data-seed=200 --fit-seed=701 --iters=600 --burn=250 --thin=5 --temps=12 --beta-min=0.20 --curvature=1 --exchange-every=10
Rscript report_phase1.R --method=A --config=A12b20 --p=20 --data-seed=200 --max-pairs=256
```

### Direction of effects

- `temps` upward: usually improves adjacent overlap for the same β range but approximately increases replica-sweep cost linearly. Does not fix mode crossing by itself.
- `beta-min` downward: hotter end flatter, more potential to cross a partition barrier; harder adjacent exchange without a sufficiently dense ladder. Prior PYP partition geometry is **not** heated.
- `curvature` downward (with this exponential ladder): larger first step away from beta=1, thus more ladder points are concentrated toward the **hot** end. Upward: smaller first step and more points near **cold**. Inspect the actual `phase1_ladder()` values.
- `exchange-every` upward: more parameter adaptation between exchange attempts, fewer exchanges per wall-clock unit. If downward too far, replicas may swap often without useful independent exploration.
- The formerly zero-acceptance split-merge is off for both methods.

## Cstar: independently designed reversible bridge

| Config | `--beta-min` | `--bridge-levels` | `--bridge-steps` | `--bridge-every` | `--bridge-prefix` | Question |
|---|---:|---:|---:|---:|---:|---|
| `C6b25` | .25 | 6 | 50 | 10 | 12 | Base reversible-path proposal |
| `C10b25` | .25 | 10 | 50 | 10 | 12 | More levels: path acceptance vs cost |
| `C6s100` | .25 | 6 | 100 | 10 | 12 | More mixing on intermediate targets |
| `C6b40` | .40 | 6 | 50 | 10 | 12 | Less aggressive path / acceptance tradeoff |
| `C6p8` | .25 | 6 | 50 | 10 | 8 | Smaller fixed indexed-label target set |

The bridge already uses random-scan Gaussian/Gamma/slab conditional steps and an indexed-label MH transition. `bridge-prefix` is **fixed**, not selected from truth or current z, preserving symmetry of label proposals. Increasing it introduces additional possible empty component labels, which may reduce assignment acceptance. This is a **new prototype**, not a direct reproduction or restart of the historical V6 C.

For a candidate `C6b25`:

```bash
Rscript run_phase1.R --method=Cstar --config=C6b25 --p=20 --data-seed=200 --fit-seed=700 --iters=600 --burn=250 --thin=5 --beta-min=0.25 --bridge-levels=6 --bridge-steps=50 --bridge-every=10 --bridge-prefix=12
Rscript run_phase1.R --method=Cstar --config=C6b25 --p=20 --data-seed=200 --fit-seed=701 --iters=600 --burn=250 --thin=5 --beta-min=0.25 --bridge-levels=6 --bridge-steps=50 --bridge-every=10 --bridge-prefix=12
Rscript report_phase1.R --method=Cstar --config=C6b25 --p=20 --data-seed=200 --max-pairs=256
```

Bridge diagnostics distinguish **proposed** changes in the second-largest cluster from **accepted** changes; large attempted changes are not posterior mixing. A low PSM RMS under `G=1` is not a successful result.

## Minimum promotion standard

First run `Rscript tests/test_phase1.R` with all required packages. The numerical gates are MCMC R-hat <= 1.01, bulk/tail ESS >= 400, pair MCSE <= .025, no constant conflicts, max between-chain and half-chain PSM RMS <= .05, and no modal collapse to one cluster in the known-truth benchmark. Confirm that high-dimensional improvement is not merely obtained by sacrificing row support or cluster-specific factor dimensions. Tune on calibration seeds only; once frozen, use untouched data seeds for verification.
