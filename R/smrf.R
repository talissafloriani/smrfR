# The two-stage SMRF fit.

#' Fit SMRF
#'
#' Stage 1 adjusts the phenotype for relatedness with an intercept-only mixed
#' model ([smrf_stage1()]); Stage 2 grows a bootstrap forest on the
#' conditional residuals ([grow_forest()]) and ranks markers by split-frequency
#' feature importance ([calculate_feature_importance()]).
#'
#' @param X Individuals x markers matrix (+1/0/-1).
#' @param y Phenotype vector.
#' @param K Kinship matrix. Ignored if `stage1` is given.
#' @param n_trees Number of trees.
#' @param max_depth Maximum tree depth (NULL = full depth, as published).
#' @param engine "fast" (vectorised split search, same trees) or "original".
#' @param mtry SNPs tried per node (NULL = all, as published).
#' @param criterion "unweighted" (as published) or "weighted".
#' @param map Optional data.frame with columns `snp`, `chr`, `pos` used to
#'   label the importance table.
#' @param stage1 Optional precomputed [smrf_stage1()] result.
#' @param on_tree Optional per-tree callback, see [grow_forest()].
#' @return Object of class `smrf` with `stage1`, `trees`, `importance`
#'   (data.frame sorted by genome position), `timing` and `markers`.
#' @export
#' @examples
#' data(maize_example)
#' set.seed(1)
#' fit <- smrf(maize_example$X, maize_example$y, maize_example$K,
#'             n_trees = 5, max_depth = 6, map = maize_example$map)
#' fit
#' head(top_markers(fit))
smrf <- function(X, y, K = NULL, n_trees = 100, max_depth = NULL, engine = c("fast", "original"),
                 mtry = NULL, criterion = "unweighted", map = NULL, stage1 = NULL, on_tree = NULL) {
  engine <- match.arg(engine)
  X <- as.matrix(X)
  stopifnot(nrow(X) == length(y))
  if (is.null(stage1)) {
    if (is.null(K)) stop("Provide K or a precomputed stage1")
    stage1 <- smrf_stage1(y, K)
  }
  Xrf <- sanitize_X(X)
  markers <- colnames(Xrf)
  if (is.null(markers)) markers <- as.character(which(apply(X, 2, function(v) {
    v[!is.finite(v)] <- 0; stats::sd(v) != 0 })))
  t0 <- proc.time()[["elapsed"]]
  trees <- grow_forest(Xrf, stage1$residuals, n_trees = n_trees, max_depth = max_depth,
                       engine = engine, mtry = mtry, criterion = criterion, on_tree = on_tree)
  forest_seconds <- proc.time()[["elapsed"]] - t0
  fi <- calculate_feature_importance(trees, ncol(Xrf))
  imp <- data.frame(marker = markers, feature_importance = fi,
                    mdi = mdi_importance(trees, ncol(Xrf)), stringsAsFactors = FALSE)
  if (!is.null(map)) {
    m <- match(imp$marker, map$snp)
    imp$chr <- map$chr[m]; imp$pos <- map$pos[m]
    imp <- imp[order(imp$chr, imp$pos), ]
  }
  rownames(imp) <- NULL
  structure(list(stage1 = stage1, trees = trees, importance = imp, markers = markers,
                 timing = tree_timing(trees), forest_seconds = forest_seconds,
                 engine = engine, n = nrow(X), p = ncol(Xrf),
                 settings = list(n_trees = n_trees, max_depth = max_depth, mtry = mtry,
                                 criterion = criterion)),
            class = "smrf")
}

#' @export
print.smrf <- function(x, ...) {
  cat(sprintf("SMRF fit: %d individuals x %d markers\n", x$n, x$p))
  cat(sprintf("  Stage 1: h2 = %.3f (%.2f s)\n", x$stage1$h2, x$stage1$seconds))
  cat(sprintf("  Stage 2: %d trees, %s engine, %.2f s (%.3f s per tree, mean depth %.1f)\n",
              length(x$trees), x$engine, x$forest_seconds, mean(x$timing$seconds),
              mean(x$timing$depth)))
  cat(sprintf("  Markers with FI > 0: %d\n", sum(x$importance$feature_importance > 0)))
  invisible(x)
}

#' Top markers by feature importance
#' @param fit An [smrf()] fit.
#' @param n Number of markers.
#' @return data.frame.
#' @export
top_markers <- function(fit, n = 10) {
  imp <- fit$importance
  utils::head(imp[order(-imp$feature_importance, -imp$mdi), ], n)
}

#' Benchmark the two tree engines
#'
#' Grows the same few trees with both engines on increasing numbers of SNPs
#' and reports the time per tree. Both engines use the same seed, so they
#' grow identical trees; only the time differs.
#' @param X Marker matrix.
#' @param y Response (e.g. Stage 1 residuals).
#' @param n_snps Numbers of SNP columns to try.
#' @param n_trees Trees per run.
#' @param max_depth Maximum depth.
#' @param engines Engines to compare.
#' @param seed Seed for both engines.
#' @param on_step Optional callback `function(row)` after each run.
#' @return data.frame with `engine`, `n_snps`, `seconds_per_tree` and
#'   `same_trees` (whether the FI matched the original engine).
#' @export
benchmark_engines <- function(X, y, n_snps = c(250, 500, 1000, 2000), n_trees = 3, max_depth = 8,
                              engines = c("original", "fast"), seed = 1, on_step = NULL) {
  X <- sanitize_X(X)
  n_snps <- n_snps[n_snps <= ncol(X)]
  out <- list()
  for (p in n_snps) {
    cols <- round(seq(1, ncol(X), length.out = p))
    ref <- NULL
    for (eng in engines) {
      set.seed(seed)
      t0 <- proc.time()[["elapsed"]]
      f <- grow_forest(X[, cols, drop = FALSE], y, n_trees, max_depth, engine = eng)
      s <- (proc.time()[["elapsed"]] - t0) / n_trees
      fi <- calculate_feature_importance(f, length(cols))
      if (is.null(ref)) ref <- fi
      row <- data.frame(engine = eng, n_snps = p, seconds_per_tree = s,
                        same_trees = isTRUE(all.equal(fi, ref)))
      out[[length(out) + 1]] <- row
      if (is.function(on_step)) on_step(row)
    }
  }
  do.call(rbind, out)
}
