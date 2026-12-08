# OLIVE four-model report (RS-MIFA / MIFA / RS-IMIFA / IMIFA)

Place all three files in one directory, e.g.:

```text
E:/positron/IMFA/RS_IMIFA_OLIVE_4way/
    rs_imifa.R
    rs_imifa_mcmc.R
    olive_four_models.qmd
```

In Positron, open `olive_four_models.qmd` and render to HTML, or execute:

```bash
quarto render olive_four_models.qmd --to html
```

The QMD runs four fits when rendered; it does not write checkpoint/RDS files or make source modifications to your repo. It produces one self-contained HTML report.

## The minimal new model switch

```r
source("rs_imifa_mcmc.R")
source("rs_imifa.R")

# RS-MIFA: fixed number of components (not PYP)
rs_mifa <- group_sparse_imifa(X, mixture = "finite", G = 9L,
  equal_weights = FALSE, mix_alpha = 1, K = 3L,
  a_psi = 3, bpsi_shape = 4, bpsi_rate = 2)

# RS-IMIFA: infinite PYP mixture, number of components is inferred
rs_imifa <- group_sparse_imifa(X, mixture = "PYP", G_init = 9L,
  G_max = 80L, K = 3L,
  a_psi = 3, bpsi_shape = 4, bpsi_rate = 2)
```

The convenience alias `group_sparse_mifa(X, G, ...)` calls the same finite mode. It does not implement the legacy `update_z` flag.

`G` is mandatory for `mixture="finite"`; the code forces `G_init = G_max = G` in this mode and switches off the PYP-specific split/merge and indexed label moves. Empty components remain eligible for re-occupation. `G` is the **total candidate count**, while the posterior occupied count can be lower.

`equal_weights=FALSE` gives `pi ~ Dirichlet(mix_alpha,...,mix_alpha)` with Gibbs update `pi_g | z ~ Gamma(mix_alpha+n_g,1)` normalized. When `TRUE`, pi_g = 1/G fixed. The 9-component QMD uses `FALSE`, `mix_alpha=1` to match the package's finite mixture weight prior more closely.

The Group-ReLU, MGP, mu, and psi steps remain from the original uploaded RS-IMIFA backend. PYP code remains on the other branch. The requested prior defaults are restored to `a_psi=3`, `bpsi_shape=4`, `bpsi_rate=2`; this implies the same uniqueness prior mean 1 as the stronger (20,38,2) setting but a much wider prior variance.

## Validation status

No R installation is available in the artifact-generation environment. The new R code and QMD have not been run through the R interpreter, nor have the four full fits been executed here. Run `source("smoke_test.R")` from the same directory to check the two interfaces first; interpret all new numerical results only after local execution.

The original wrapper is the exact uploaded text (`20261120-125351`); the backend basis is the previously supplied `rs_imifa_mcmc(2).R`. Do **not** mix the new wrapper with an unpatched PYP-only backend. Use both new R files together.

## Important comparison limits

The native IMIFA package uses its own MGP and uniqueness priors, so the comparison is based on the same standardized data and iteration budget rather than an exactly matched hierarchical prior. Published IMIFA nine-region ARI is unavailable; the QMD computes it for the new local fit. Single-seed results should not be described as convergence-tested.
