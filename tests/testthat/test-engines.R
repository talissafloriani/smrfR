toy <- function(n = 120, p = 40, seed = 3) {
  set.seed(seed)
  X <- matrix(sample(c(-1, 0, 1), n * p, TRUE, prob = c(0.45, 0.1, 0.45)), n)
  colnames(X) <- paste0("snp", seq_len(p))
  list(X = X, y = 1.5 * X[, 7] - X[, 20] + rnorm(n))
}

test_that("both engines grow the published trees", {
  d <- toy(); Xs <- sanitize_X(d$X)
  set.seed(1); t_pub <- fit_random_forest_pub(Xs, d$y, 8, 6)
  set.seed(1); t_org <- grow_forest(Xs, d$y, 8, 6, engine = "original")
  set.seed(1); t_fast <- grow_forest(Xs, d$y, 8, 6, engine = "fast")
  fi_pub <- calculate_fi_pub(t_pub, ncol(Xs))
  expect_equal(calculate_feature_importance(t_org, ncol(Xs)), fi_pub)
  expect_equal(calculate_feature_importance(t_fast, ncol(Xs)), fi_pub)
  expect_equal(predict_forest(t_fast, Xs[1:15, ]), predict_forest_pub(t_pub, Xs[1:15, ]))
})

test_that("engines agree with the weighted criterion and mtry", {
  d <- toy(seed = 5); Xs <- sanitize_X(d$X)
  set.seed(2); a <- grow_forest(Xs, d$y, 5, 5, "original", mtry = 10, criterion = "weighted")
  set.seed(2); b <- grow_forest(Xs, d$y, 5, 5, "fast", mtry = 10, criterion = "weighted")
  expect_equal(calculate_feature_importance(a, ncol(Xs)), calculate_feature_importance(b, ncol(Xs)))
  expect_equal(mdi_importance(a, ncol(Xs)), mdi_importance(b, ncol(Xs)))
})

test_that("smrf() finds the maize QTNs and the test runs", {
  data(maize_example, package = "smrfR")
  m <- maize_example
  set.seed(1)
  fit <- smrf(m$X, m$y, m$K, n_trees = 20, max_depth = 10, map = m$map)
  expect_s3_class(fit, "smrf")
  expect_equal(nrow(fit$timing), 20)
  # the strongest QTN is among the top 5 markers
  expect_true("S9_146152719" %in% top_markers(fit, 5)$marker)
  pt <- smrf_permutation_test(m$X, fit$stage1, B = 3, n_trees = 2, max_depth = 3)
  expect_length(pt$T_perm, 3)
  expect_true(pt$p_value > 0 && pt$p_value <= 1)
})

test_that("simulator and plink reader work", {
  data(maize_example, package = "smrfR")
  s <- simulate_additive_trait(maize_example$X, n_qtn = 3, h2 = 0.6, seed = 4)
  expect_length(s$y, nrow(maize_example$X)); expect_equal(nrow(s$qtn), 3)
  # round-trip a tiny .bed file
  X <- maize_example$X[1:7, 1:5]
  tmp <- tempfile()
  codes <- c(`1` = 0L, `0` = 2L, `-1` = 3L)
  con <- file(paste0(tmp, ".bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
  for (j in 1:5) {
    v <- c(codes[as.character(X[, j])], 0L)
    writeBin(as.raw(c(sum(v[1:4] * 4^(0:3)), sum(v[5:8] * 4^(0:3)))), con)
  }
  close(con)
  write.table(data.frame(1, colnames(X), 0, 1:5, "A", "G"), paste0(tmp, ".bim"), col.names = FALSE, row.names = FALSE, quote = FALSE)
  write.table(data.frame(0, rownames(X), 0, 0, 0, -9), paste0(tmp, ".fam"), col.names = FALSE, row.names = FALSE, quote = FALSE)
  r <- read_plink_bed(tmp, snps = colnames(X)[c(4, 2)])
  expect_equal(unname(r$X), unname(X[, c(4, 2)]))
})
