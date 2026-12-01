# Empirical residual permutation test for global SMRF significance
# (follows R/07_permutation_tests.R: Stage 1 once, fixed train/test split,
#  T = MSE_null - MSE_full on the test set, permute the full residual vector).

#' Residual permutation test
#'
#' Stage 1 is fitted once. A forest is trained on the residuals of a training
#' split and evaluated on a fixed test split: `T = MSE_null - MSE_full`, where
#' the null predictor is 0. The residual vector is then permuted `B` times and
#' the forest refitted on the same split. The empirical p-value is
#' `(1 + #{T_perm >= T_obs}) / (B + 1)`.
#'
#' `backend = "smrf"` uses the SMRF trees of this package (fast engine by
#' default); `backend = "ranger"` uses `ranger` as in the manuscript
#' (`R/07_permutation_tests.R`), if it is installed.
#'
#' @param X Marker matrix.
#' @param stage1 A [smrf_stage1()] result, or a residual vector.
#' @param B Number of permutations.
#' @param test_frac Fraction of individuals in the test split.
#' @param n_trees Trees per forest.
#' @param max_depth Maximum depth (SMRF backend).
#' @param mtry SNPs tried per node (NULL = all for SMRF, sqrt(p) for ranger).
#' @param engine Tree engine for the SMRF backend.
#' @param backend "smrf" or "ranger".
#' @param seed Seed for the split and the permutations.
#' @param on_perm Optional callback `function(b, T_b)` after each permutation.
#' @return Object of class `smrf_perm` with `T_obs`, `T_perm`, `p_value`,
#'   `mse_null`, `mse_full`, `test_id` and `seconds`.
#' @export
#' @examples
#' data(maize_example)
#' s1 <- smrf_stage1(maize_example$y, maize_example$K)
#' pt <- smrf_permutation_test(maize_example$X, s1, B = 5, n_trees = 3, max_depth = 4)
#' pt
smrf_permutation_test <- function(X, stage1, B = 100, test_frac = 0.3, n_trees = 20, max_depth = 8,
                                  mtry = NULL, engine = "fast", backend = c("smrf", "ranger"),
                                  seed = 123, on_perm = NULL) {
  backend <- match.arg(backend)
  e <- if (inherits(stage1, "smrf_stage1")) stage1$residuals else as.numeric(stage1)
  X <- sanitize_X(X)
  stopifnot(nrow(X) == length(e))
  if (backend == "ranger" && !requireNamespace("ranger", quietly = TRUE))
    stop("backend = 'ranger' needs the ranger package")
  t0 <- proc.time()[["elapsed"]]
  set.seed(seed)
  n <- length(e)
  test_id <- sample.int(n)[seq_len(max(1, round(test_frac * n)))]
  train_id <- setdiff(seq_len(n), test_id)

  gain <- function(ev, s) {
    set.seed(s)
    pred <- if (backend == "smrf") {
      f <- grow_forest(X[train_id, , drop = FALSE], ev[train_id], n_trees, max_depth,
                       engine = engine, mtry = mtry)
      predict_forest(f, X[test_id, , drop = FALSE])
    } else {
      m <- if (is.null(mtry)) max(1L, floor(sqrt(ncol(X)))) else mtry
      rf <- ranger::ranger(x = X[train_id, , drop = FALSE], y = ev[train_id], num.trees = n_trees,
                           mtry = m, min.node.size = 1, num.threads = 1)
      stats::predict(rf, data = X[test_id, , drop = FALSE])$predictions
    }
    mse_null <- mean(ev[test_id]^2)
    mse_full <- mean((ev[test_id] - pred)^2)
    c(T = mse_null - mse_full, mse_null = mse_null, mse_full = mse_full)
  }

  obs <- gain(e, seed)
  set.seed(seed + 1)
  perms <- lapply(seq_len(B), function(b) sample(e))
  T_perm <- numeric(B)
  for (b in seq_len(B)) {
    T_perm[b] <- gain(perms[[b]], seed + b)[["T"]]
    if (is.function(on_perm)) on_perm(b, T_perm[b])
  }
  structure(list(T_obs = obs[["T"]], T_perm = T_perm,
                 p_value = (1 + sum(T_perm >= obs[["T"]])) / (B + 1),
                 mse_null = obs[["mse_null"]], mse_full = obs[["mse_full"]],
                 test_id = test_id, train_id = train_id, backend = backend,
                 seconds = proc.time()[["elapsed"]] - t0),
            class = "smrf_perm")
}

#' @export
print.smrf_perm <- function(x, ...) {
  cat(sprintf("SMRF residual permutation test (%s backend, B = %d)\n", x$backend, length(x$T_perm)))
  cat(sprintf("  T_obs = %.4g, empirical p = %.4g (%.1f s)\n", x$T_obs, x$p_value, x$seconds))
  invisible(x)
}
