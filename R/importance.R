# Marker-level feature importance (same as R/06_feature_importance.R, plus MDI).

accumulate_feature_importance <- function(node, imp) {
  if (is.null(node$feature_index)) return(imp)
  idx <- if (!is.null(node$feature_indices_min)) node$feature_indices_min else node$feature_index
  idx <- unique(idx[!is.na(idx) & idx >= 1 & idx <= length(imp)])
  if (length(idx) > 0) imp[idx] <- imp[idx] + 1 / length(idx)
  imp <- accumulate_feature_importance(node$left, imp)
  accumulate_feature_importance(node$right, imp)
}

#' Split-frequency feature importance (SMRF FI)
#'
#' Every internal node gives one unit of credit, shared equally among all SNPs
#' tied at the minimum split criterion. Values are averaged over trees. SMRF
#' localisation uses `feature_importance > 0`.
#' @param trees A forest.
#' @param n_features Number of marker columns used to grow it.
#' @return Numeric vector of length `n_features`.
#' @export
calculate_feature_importance <- function(trees, n_features) {
  imp <- numeric(n_features)
  for (tree in trees) imp <- accumulate_feature_importance(tree, imp)
  imp / length(trees)
}

#' Mean decrease in impurity
#'
#' Each internal node credits its chosen SNP with the drop in residual sum of
#' squares it produced, averaged over trees.
#' @inheritParams calculate_feature_importance
#' @return Numeric vector of length `n_features`.
#' @export
mdi_importance <- function(trees, n_features) {
  acc <- function(node, imp) {
    if (is.null(node$feature_index)) return(imp)
    if (!is.null(node$impurity_decrease))
      imp[node$feature_index] <- imp[node$feature_index] + node$impurity_decrease
    acc(node$right, acc(node$left, imp))
  }
  imp <- numeric(n_features)
  for (tr in trees) imp <- acc(tr, imp)
  imp / length(trees)
}
