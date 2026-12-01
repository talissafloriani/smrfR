# smrfR: SMRF R package and pilot app

<img src="man/figures/zea.svg" align="right" width="110" alt="Zea, the SMRF guide"/>

smrfR is an installable R package for **SMRF** (Statistical-genomics Mixed Random Forest) and a Shiny app that walks through a small pilot run on the maize (Ames) panel. The analysis code of the SMRF manuscript is in [talissafloriani/SMRF](https://github.com/talissafloriani/SMRF).

## Install

```r
# from a clone of the repository
install.packages(c("shiny", "bslib", "ranger"))   # app + manuscript permutation test
install.packages("smrfR", repos = NULL, type = "source")

# or straight from GitHub
remotes::install_github("talissafloriani/smrfR")
```

## Vignette

**[Read the vignette online](https://talissafloriani.github.io/smrfR/)**: "Design the model: SMRF on maize" follows SMRF from the first sketch to the final model and runs the full pipeline on the maize example.

<a href="https://talissafloriani.github.io/smrfR/"><img src="man/figures/vignette_preview.jpg" width="600" alt="smrfR vignette"/></a>

To open it from R, install with the vignette and call `vignette()`:

```r
remotes::install_github("talissafloriani/smrfR", build_vignettes = TRUE)
vignette("smrfR")
```

## Open the pilot app

```r
smrfR::run_smrf_app()
```

Zea, a small blue maize kernel, guides you through six steps (in Portuguese or English):

| Step | What happens |
|---|---|
| 1. Data | Loads the bundled maize example (300 Ames lines x 2,000 SNPs + VanRaden kinship) or your own `.rds` |
| 2. Phenotype | Uses the manuscript strong-additive trait or simulates a new additive trait |
| 3. Mixed model | Stage 1: intercept-only LMM, shows sigma_g, sigma_e, h2 and the residuals |
| 4. Trees | Stage 2: grows the forest with a live per-tree timer; compares the fast and original split search |
| 5. Importance | Genome-wide feature importance with the true QTNs marked, top markers and QTN ranks |
| 6. Permutation | Residual permutation test, p-value and timing |

![Step 5 of the app: feature importance with the true QTNs](man/figures/app_importance.png)

On the example, Stage 1 takes about 1 s, 50 trees with `max_depth = 10` take a few seconds, and a 100-permutation test with ranger about 10 s.

## Use the functions

```r
library(smrfR)
data(maize_example)
m <- maize_example

set.seed(1)
fit <- smrf(m$X, m$y, m$K, n_trees = 50, max_depth = 10, map = m$map)
fit                       # Stage 1 h2, time per tree, depth
top_markers(fit)          # ranked by split-frequency FI
plot(fit, qtn = m$qtn$snp)
plot_tree_timing(fit)

pt <- smrf_permutation_test(m$X, fit$stage1, B = 100, n_trees = 100, backend = "ranger")
plot_permutation(pt)

benchmark_engines(m$X, fit$stage1$residuals)   # original vs fast split search
```

Main functions:

| Function | Purpose |
|---|---|
| `smrf_stage1()` | Intercept-only mixed model, conditional residuals |
| `grow_forest()` | Bootstrap forest with per-tree timing; `engine = "fast"` or `"original"` |
| `smrf()` | Both stages plus feature importance |
| `calculate_feature_importance()`, `mdi_importance()` | Split-frequency FI (as published) and MDI |
| `smrf_permutation_test()` | Empirical residual permutation test |
| `simulate_additive_trait()` | Additive trait on real markers, optional polygenic background |
| `read_plink_bed()`, `vanraden_kinship()` | Read PLINK files and build K without extra packages |

## Same trees, faster

`engine = "fast"` is a vectorised split search: all SNPs of a node are scored at once with matrix products on integer genotype codes. With the same seed it grows exactly the same trees as the published code; `tests/testthat/test-engines.R` checks this against a verbatim copy of the manuscript tree code (`R/04_tree_core.R`). On the maize example it is about 10 to 20 times faster per tree.

## Example data

`data/maize_example.rda` (~0.5 MB) is built by `data-raw/make_maize_example.R` from `Ames_panel.bed/.bim/.fam` and `Simulated_Data_Rep1_Herit_0.99.txt` of the strong-additive scenario. It keeps the two QTNs (S9_146152719, S5_191076624), the 150 nearest polymorphic SNPs on each side of them, and 1,398 common SNPs from the other chromosomes, for 300 random lines. Kinship uses ~16,000 genome-wide SNPs of the same lines.

## Notes

- Stage 1 here uses the package's own LMM (the same code as the manuscript's `R/03_mixed_model.R`). The manuscript permutation test used `rrBLUP::mixed.solve`; the `ranger` backend reproduces its forest, not its Stage 1.
- Because only 300 lines are kept, Stage 1 estimates h2 = 0.62 for the replicate-1 trait (h2 = 0.99 in the full panel simulation).
