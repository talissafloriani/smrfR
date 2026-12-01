# Verbatim copy of the published tree code (R/04_tree_core.R and R/06_feature_importance.R),
# renamed with a _pub suffix, used only to check that the package grows the same trees.
#split_criterion_pub searches for the best binary split across all features and unique observed thresholds
#For each candidate split it partitions the data and computes the sum of within-node mean squared errors
#The split minimizing the total MSE is selected
#It returns a list with the selected feature index and threshold, plus all features tied at the minimum
#This allows the tree to grow with one chosen split while preserving the full set of minimizing SNPs for FI

split_criterion_pub <- function(X, y, tol = 1e-12, random_tie_break = TRUE) {
  candidates <- list()
  best_mse <- Inf
  k <- 1
  
  for (j in seq_len(ncol(X))) {
    xj <- X[, j]
    
    #ignore missing values for split evaluation
    ok <- !is.na(xj) & !is.na(y)
    xj_ok <- xj[ok]
    y_ok <- y[ok]
    
    if (length(xj_ok) <= 1) next
    
    thresholds <- sort(unique(xj_ok))
    if (length(thresholds) < 2) next
    
    #use all observed thresholds except the maximum
    thresholds <- thresholds[thresholds < max(thresholds)]
    
    for (t in thresholds) {
      left <- !is.na(xj) & !is.na(y) & (xj <= t)
      right <- !is.na(xj) & !is.na(y) & (xj > t)
      
      if (sum(left) == 0 || sum(right) == 0) next
      
      mse_left <- mean((y[left] - mean(y[left]))^2)
      mse_right <- mean((y[right] - mean(y[right]))^2)
      mse <- mse_left + mse_right
      
      candidates[[k]] <- list(
        feature_index = j,
        threshold = t,
        mse = mse
      )
      k <- k + 1
      
      if (mse < best_mse) best_mse <- mse
    }
  }
  
  if (length(candidates) == 0) return(NULL)
  
  all_mse <- vapply(candidates, function(z) z$mse, numeric(1))
  best_ids <- which(all_mse <= best_mse + tol)
  best_candidates <- candidates[best_ids]
  
  best_features_min <- unique(vapply(best_candidates, function(z) z$feature_index, numeric(1)))
  
  pick <- if (random_tie_break) sample(seq_along(best_candidates), 1) else 1
  chosen <- best_candidates[[pick]]
  
  list(
    feature_index = chosen$feature_index,
    threshold = chosen$threshold,
    mse = chosen$mse,
    feature_indices_min = best_features_min
  )
}

#build_tree_pub recursively constructs a regression tree using greedy variance reduction
#Stopping criteria are a single observation or reaching max_depth if specified
#At terminal nodes the prediction is the mean response within the node
#Internal nodes store the splitting feature threshold and child subtrees
#Each internal node also stores all SNPs tied at the minimum MSE split for FI calculation

build_tree_pub <- function(X, y, max_depth = NULL, depth = 0, tol = 1e-12, random_tie_break = TRUE) {
  y_obs <- y[!is.na(y)]
  
  if (nrow(X) <= 1 || length(y_obs) <= 1 || (!is.null(max_depth) && depth >= max_depth)) {
    return(list(
      prediction = mean(y, na.rm = TRUE)
    ))
  }
  
  split <- split_criterion_pub(X, y, tol = tol, random_tie_break = random_tie_break)
  
  if (is.null(split)) {
    return(list(
      prediction = mean(y, na.rm = TRUE)
    ))
  }
  
  xj <- X[, split$feature_index]
  left_mask <- !is.na(xj) & (xj <= split$threshold)
  right_mask <- !is.na(xj) & (xj > split$threshold)
  
  if (sum(left_mask) == 0 || sum(right_mask) == 0) {
    return(list(
      prediction = mean(y, na.rm = TRUE)
    ))
  }
  
  list(
    feature_index = split$feature_index,
    threshold = split$threshold,
    feature_indices_min = split$feature_indices_min,
    left = build_tree_pub(X[left_mask, , drop = FALSE], y[left_mask],
                      max_depth = max_depth, depth = depth + 1,
                      tol = tol, random_tie_break = random_tie_break),
    right = build_tree_pub(X[right_mask, , drop = FALSE], y[right_mask],
                       max_depth = max_depth, depth = depth + 1,
                       tol = tol, random_tie_break = random_tie_break)
  )
}

#fit_random_forest_pub builds an ensemble of bootstrap-aggregated regression trees
#Each tree is trained on a bootstrap sample of the original data
#The function returns a list of fitted tree objects

fit_random_forest_pub <- function(X, y, n_estimators = 100, max_depth = NULL,
                              tol = 1e-12, random_tie_break = TRUE) {
  lapply(seq_len(n_estimators), function(i) {
    idx <- sample(seq_len(nrow(X)), replace = TRUE)
    build_tree_pub(X[idx, , drop = FALSE], y[idx],
               max_depth = max_depth,
               tol = tol,
               random_tie_break = random_tie_break)
  })
}

#predict_tree_pub generates a prediction for a single observation by traversing the tree recursively
#If the node is terminal it returns the stored mean prediction
#Otherwise it routes the observation left or right based on the split rule
#If the split feature is missing for that observation the node mean is returned

predict_tree_pub <- function(tree, x) {
  if (!is.null(tree$prediction)) return(tree$prediction)
  
  if (is.na(x[tree$feature_index])) return(mean(c(
    if (!is.null(tree$left$prediction)) tree$left$prediction else NA_real_,
    if (!is.null(tree$right$prediction)) tree$right$prediction else NA_real_
  ), na.rm = TRUE))
  
  if (x[tree$feature_index] <= tree$threshold) {
    predict_tree_pub(tree$left, x)
  } else {
    predict_tree_pub(tree$right, x)
  }
}

#predict_forest_pub generates predictions for all observations by averaging predictions across trees
#This implements bagging which reduces variance relative to a single tree

predict_forest_pub <- function(trees, X) {
  apply(X, 1, function(x) mean(sapply(trees, predict_tree_pub, x), na.rm = TRUE))
}
#get_feature_indices_pub traverses a fitted decision tree and collects the feature indices tied at the minimum split criterion
#For each internal node it returns the set of SNPs that minimize the node-level MSE split
#It returns an empty vector for terminal nodes

get_feature_indices_pub <- function(node) {
  if (is.null(node$feature_index)) return(integer(0))
  
  current <- if (!is.null(node$feature_indices_min)) node$feature_indices_min else node$feature_index
  
  c(
    current,
    get_feature_indices_pub(node$left),
    get_feature_indices_pub(node$right)
  )
}

#accumulate_fi_pub traverses the tree and assigns fractional credit
#If k SNPs are tied at the minimum MSE split in a node, each receives 1/k credit
#This keeps the contribution of each node equal to one while recognizing tied minimizing SNPs

accumulate_fi_pub <- function(node, imp) {
  if (is.null(node$feature_index)) return(imp)
  
  idx <- if (!is.null(node$feature_indices_min)) node$feature_indices_min else node$feature_index
  idx <- unique(idx[!is.na(idx) & idx >= 1 & idx <= length(imp)])
  
  if (length(idx) > 0) {
    w <- 1 / length(idx)
    imp[idx] <- imp[idx] + w
  }
  
  imp <- accumulate_fi_pub(node$left, imp)
  imp <- accumulate_fi_pub(node$right, imp)
  imp
}

#calculate_fi_pub computes split-frequency importance across an ensemble of trees
#For each internal node, all SNPs tied at the minimum split criterion are counted
#Fractional credit is used so that each node contributes a total weight of one
#Importance is reported as the average contribution per tree

calculate_fi_pub <- function(trees, n_features) {
  imp <- numeric(n_features)
  
  for (tree in trees) {
    imp <- accumulate_fi_pub(tree, imp)
  }
  
  imp / length(trees)
}