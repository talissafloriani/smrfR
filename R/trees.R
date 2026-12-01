# Stage 2: regression trees and the forest.
#
# Two engines grow the same trees for the same seed:
#   "original"  the published split search (R/04_tree_core.R of the manuscript code,
#               generalised with criterion and mtry options)
#   "fast"      the vectorised split search (fast tree engine): every SNP of a
#               node is scored at once with matrix products on integer level codes.
# The package tests check that both engines return identical trees.

node_sse <- function(v) sum((v - mean(v))^2)

# ---------------------------------------------------------------- original engine

#' Best split of a node (original engine)
#'
#' Tries every SNP and every observed threshold except the maximum.
#' `criterion = "unweighted"` scores MSE_L + MSE_R (as published);
#' `"weighted"` scores (N_L MSE_L + N_R MSE_R) / N (standard CART).
#' @param X Node marker matrix.
#' @param y Node response.
#' @param tol Tolerance for ties at the minimum.
#' @param random_tie_break Pick one tied split at random (otherwise the first).
#' @param criterion "unweighted" or "weighted".
#' @param features Optional subset of columns to try (for mtry).
#' @return List with `feature_index`, `threshold`, `mse` and
#'   `feature_indices_min` (all SNPs tied at the minimum), or NULL.
#' @export
split_criterion <- function(X, y, tol = 1e-12, random_tie_break = TRUE,
                            criterion = c("unweighted", "weighted"), features = NULL) {
  criterion <- match.arg(criterion)
  if (is.null(features)) features <- seq_len(ncol(X))
  cand_j <- integer(0); cand_t <- numeric(0); cand_v <- numeric(0)
  best <- Inf
  for (j in features) {
    xj <- X[, j]
    ok <- !is.na(xj) & !is.na(y)
    xj_ok <- xj[ok]; y_ok <- y[ok]
    if (length(xj_ok) <= 1) next
    thresholds <- sort(unique(xj_ok))
    if (length(thresholds) < 2) next
    thresholds <- thresholds[-length(thresholds)]
    n_ok <- length(y_ok)
    for (t in thresholds) {
      left <- xj_ok <= t
      nl <- sum(left); nr <- n_ok - nl
      if (nl == 0 || nr == 0) next
      sse_l <- node_sse(y_ok[left]); sse_r <- node_sse(y_ok[!left])
      val <- if (criterion == "unweighted") sse_l / nl + sse_r / nr else (sse_l + sse_r) / n_ok
      cand_j <- c(cand_j, j); cand_t <- c(cand_t, t); cand_v <- c(cand_v, val)
      if (val < best) best <- val
    }
  }
  if (!length(cand_v)) return(NULL)
  ids <- which(cand_v <= best + tol)
  pick <- if (random_tie_break) ids[sample.int(length(ids), 1)] else ids[1]
  list(feature_index = cand_j[pick], threshold = cand_t[pick], mse = cand_v[pick],
       feature_indices_min = unique(cand_j[ids]))
}

#' Grow one regression tree (original engine)
#' @inheritParams split_criterion
#' @param max_depth Maximum depth (NULL = grow until one observation).
#' @param depth Current depth (internal).
#' @param mtry Number of SNPs tried per node (NULL = all).
#' @return Nested list; leaves have `prediction` and `n`.
#' @export
build_tree <- function(X, y, max_depth = NULL, depth = 0, tol = 1e-12, random_tie_break = TRUE,
                       criterion = "unweighted", mtry = NULL) {
  y_obs <- y[!is.na(y)]
  leaf <- function() list(prediction = mean(y, na.rm = TRUE), n = length(y_obs))
  if (nrow(X) <= 1 || length(y_obs) <= 1 || (!is.null(max_depth) && depth >= max_depth)) return(leaf())
  features <- if (is.null(mtry) || mtry >= ncol(X)) NULL else sort(sample.int(ncol(X), mtry))
  split <- split_criterion(X, y, tol = tol, random_tie_break = random_tie_break,
                           criterion = criterion, features = features)
  if (is.null(split)) return(leaf())
  xj <- X[, split$feature_index]
  left_mask <- !is.na(xj) & (xj <= split$threshold)
  right_mask <- !is.na(xj) & (xj > split$threshold)
  if (sum(left_mask) == 0 || sum(right_mask) == 0) return(leaf())
  ok <- !is.na(y)
  list(
    feature_index = split$feature_index, threshold = split$threshold,
    feature_indices_min = split$feature_indices_min, n = length(y_obs),
    impurity_decrease = node_sse(y[ok]) - node_sse(y[left_mask & ok]) - node_sse(y[right_mask & ok]),
    left = build_tree(X[left_mask, , drop = FALSE], y[left_mask], max_depth, depth + 1, tol,
                      random_tie_break, criterion, mtry),
    right = build_tree(X[right_mask, , drop = FALSE], y[right_mask], max_depth, depth + 1, tol,
                       random_tie_break, criterion, mtry)
  )
}

# ---------------------------------------------------------------- fast engine

#' Integer level codes for the fast engine
#'
#' Computed once per forest: each column is coded 1..k by its sorted distinct
#' values (k <= 3 for SNP genotypes).
#' @param X Complete numeric matrix (see [sanitize_X()]).
#' @return List with `G` (codes), `Lv` (level values per column) and `K`.
#' @export
encode_levels <- function(X) {
  lev <- lapply(seq_len(ncol(X)), function(j) sort(unique(X[, j])))
  G <- matrix(0L, nrow(X), ncol(X))
  for (j in seq_len(ncol(X))) G[, j] <- match(X[, j], lev[[j]])
  K <- max(lengths(lev))
  Lv <- matrix(NA_real_, K, ncol(X))
  for (j in seq_len(ncol(X))) Lv[seq_along(lev[[j]]), j] <- lev[[j]]
  list(G = G, Lv = Lv, K = K)
}

#' Best split of a node (fast engine)
#'
#' Same candidates, scores and tie handling as [split_criterion()], but the
#' left-child counts, sums and sums of squares of every SNP come from
#' `crossprod(G == k, cbind(1, y, y^2))`.
#' @param G Node level codes.
#' @param Lv Level values from [encode_levels()].
#' @inheritParams split_criterion
#' @return As [split_criterion()].
#' @export
split_criterion_codes <- function(G, Lv, y, tol = 1e-12, random_tie_break = TRUE,
                                  criterion = "unweighted", features = NULL) {
  if (!is.null(features)) {
    G <- G[, features, drop = FALSE]; Lv <- Lv[, features, drop = FALSE]
  } else features <- seq_len(ncol(G))
  n <- length(y); K <- nrow(Lv); p <- ncol(G)
  if (n <= 1 || K < 2) return(NULL)
  Sy <- sum(y); Sy2 <- sum(y^2)
  Y3 <- cbind(1, y, y^2)
  cN <- matrix(0, K, p); cS <- matrix(0, K, p); cQ <- matrix(0, K, p)
  acc <- matrix(0, p, 3)
  for (k in seq_len(K - 1)) {
    acc <- acc + crossprod(G == k, Y3)
    cN[k, ] <- acc[, 1]; cS[k, ] <- acc[, 2]; cQ[k, ] <- acc[, 3]
  }
  present <- rbind(cN[1, , drop = FALSE] > 0,
                   if (K > 2) (cN[2:(K - 1), , drop = FALSE] - cN[1:(K - 2), , drop = FALSE]) > 0)
  top_ok <- n - cN[seq_len(K - 1), , drop = FALSE] > 0
  V <- matrix(NA_real_, K - 1, p)
  for (k in seq_len(K - 1)) {
    nl <- cN[k, ]; nr <- n - nl
    sl <- cQ[k, ] - cS[k, ]^2 / nl
    sr <- (Sy2 - cQ[k, ]) - (Sy - cS[k, ])^2 / nr
    v <- if (criterion == "unweighted") sl / nl + sr / nr else (sl + sr) / n
    v[!present[k, ] | !top_ok[k, ] | nl == 0 | nr == 0] <- NA
    V[k, ] <- v
  }
  if (all(is.na(V))) return(NULL)
  best <- min(V, na.rm = TRUE)
  idx <- which(!is.na(V) & V <= best + tol)
  pick <- if (random_tie_break) idx[sample.int(length(idx), 1)] else idx[1]
  col <- function(i) (i - 1) %/% (K - 1) + 1
  row <- function(i) (i - 1) %% (K - 1) + 1
  list(feature_index = features[col(pick)], threshold = Lv[row(pick), col(pick)], mse = V[pick],
       feature_indices_min = unique(features[col(idx)]))
}

#' Grow one regression tree (fast engine)
#' @param G Level codes of the rows in this node.
#' @param Lv Level values from [encode_levels()].
#' @param y Node response (complete).
#' @inheritParams build_tree
#' @return As [build_tree()].
#' @export
build_tree_codes <- function(G, Lv, y, max_depth = NULL, depth = 0, tol = 1e-12,
                             random_tie_break = TRUE, criterion = "unweighted", mtry = NULL) {
  leaf <- function() list(prediction = mean(y), n = length(y))
  if (length(y) <= 1 || (!is.null(max_depth) && depth >= max_depth)) return(leaf())
  features <- if (is.null(mtry) || mtry >= ncol(G)) NULL else sort(sample.int(ncol(G), mtry))
  s <- split_criterion_codes(G, Lv, y, tol, random_tie_break, criterion, features)
  if (is.null(s)) return(leaf())
  left <- G[, s$feature_index] <= match(s$threshold, Lv[, s$feature_index])
  if (!any(left) || all(left)) return(leaf())
  list(
    feature_index = s$feature_index, threshold = s$threshold,
    feature_indices_min = s$feature_indices_min, n = length(y),
    impurity_decrease = node_sse(y) - node_sse(y[left]) - node_sse(y[!left]),
    left = build_tree_codes(G[left, , drop = FALSE], Lv, y[left], max_depth, depth + 1, tol,
                            random_tie_break, criterion, mtry),
    right = build_tree_codes(G[!left, , drop = FALSE], Lv, y[!left], max_depth, depth + 1, tol,
                             random_tie_break, criterion, mtry)
  )
}

# ---------------------------------------------------------------- forest

#' Grow a bootstrap forest, timing every tree
#'
#' @param X Marker matrix (complete; use [sanitize_X()] first).
#' @param y Response (the Stage 1 residuals in SMRF).
#' @param n_trees Number of trees.
#' @param max_depth Maximum tree depth (NULL = full depth).
#' @param engine "fast" (vectorised split search) or "original".
#' @param mtry SNPs tried per node (NULL = all, as published).
#' @param criterion "unweighted" (as published) or "weighted".
#' @param tol,random_tie_break See [split_criterion()].
#' @param on_tree Optional callback `function(i, tree, seconds)` called after
#'   each tree (the Shiny app uses it for the live progress bar).
#' @return List of trees with class `smrf_forest`. Each tree carries its
#'   bootstrap rows in `attr(tree, "inbag")`; `attr(forest, "seconds")` holds
#'   the time per tree.
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(sample(-1:1, 200 * 50, TRUE), 200)
#' y <- X[, 3] + rnorm(200, sd = 0.5)
#' f <- grow_forest(X, y, n_trees = 5, max_depth = 4)
#' tree_timing(f)
grow_forest <- function(X, y, n_trees = 100, max_depth = NULL, engine = c("fast", "original"),
                        mtry = NULL, criterion = "unweighted", tol = 1e-12,
                        random_tie_break = TRUE, on_tree = NULL) {
  engine <- match.arg(engine)
  X <- as.matrix(X); y <- as.numeric(y)
  stopifnot(nrow(X) == length(y))
  if (engine == "fast") {
    if (anyNA(X) || anyNA(y)) stop("The fast engine needs complete data (use sanitize_X())")
    E <- encode_levels(X)
  }
  secs <- numeric(n_trees)
  trees <- vector("list", n_trees)
  for (i in seq_len(n_trees)) {
    t0 <- proc.time()[["elapsed"]]
    idx <- sample(seq_len(nrow(X)), replace = TRUE)
    tr <- if (engine == "fast") {
      build_tree_codes(E$G[idx, , drop = FALSE], E$Lv, y[idx], max_depth, 0, tol,
                       random_tie_break, criterion, mtry)
    } else {
      build_tree(X[idx, , drop = FALSE], y[idx], max_depth, 0, tol, random_tie_break, criterion, mtry)
    }
    attr(tr, "inbag") <- idx
    trees[[i]] <- tr
    secs[i] <- proc.time()[["elapsed"]] - t0
    if (is.function(on_tree)) on_tree(i, tr, secs[i])
  }
  structure(trees, class = "smrf_forest", seconds = secs, engine = engine)
}

#' Published-style forest wrapper
#'
#' Same arguments and output as `fit_random_forest()` in R/04_tree_core.R.
#' @param X,y Markers and response.
#' @param n_estimators Number of trees.
#' @param max_depth Maximum depth.
#' @param tol,random_tie_break See [split_criterion()].
#' @param engine "original" (default, as published) or "fast".
#' @return List of trees.
#' @export
fit_random_forest <- function(X, y, n_estimators = 100, max_depth = NULL, tol = 1e-12,
                              random_tie_break = TRUE, engine = "original") {
  grow_forest(X, y, n_trees = n_estimators, max_depth = max_depth, engine = engine,
              tol = tol, random_tie_break = random_tie_break)
}

#' Predict with one tree or a forest
#' @param tree A tree from [build_tree()] / [build_tree_codes()].
#' @param x One marker vector.
#' @return Prediction.
#' @export
predict_tree <- function(tree, x) {
  while (is.null(tree$prediction)) {
    v <- x[tree$feature_index]
    if (is.na(v)) {
      return(mean(c(if (!is.null(tree$left$prediction)) tree$left$prediction else NA_real_,
                    if (!is.null(tree$right$prediction)) tree$right$prediction else NA_real_),
                  na.rm = TRUE))
    }
    tree <- if (v <= tree$threshold) tree$left else tree$right
  }
  tree$prediction
}

#' @rdname predict_tree
#' @param trees A forest.
#' @param X Marker matrix.
#' @export
predict_forest <- function(trees, X) {
  X <- as.matrix(X)
  apply(X, 1, function(x) mean(vapply(trees, predict_tree, numeric(1), x), na.rm = TRUE))
}

#' Per-tree summary: time, depth, leaves and splits
#' @param forest Output of [grow_forest()] (or the `trees` of an [smrf()] fit).
#' @return data.frame with one row per tree.
#' @export
tree_timing <- function(forest) {
  depth <- function(nd) if (is.null(nd$feature_index)) 0L else 1L + max(depth(nd$left), depth(nd$right))
  leaves <- function(nd) if (is.null(nd$feature_index)) 1L else leaves(nd$left) + leaves(nd$right)
  secs <- attr(forest, "seconds")
  if (is.null(secs)) secs <- rep(NA_real_, length(forest))
  data.frame(tree = seq_along(forest), seconds = secs,
             depth = vapply(forest, depth, integer(1)),
             leaves = vapply(forest, leaves, integer(1)),
             splits = vapply(forest, leaves, integer(1)) - 1L)
}
