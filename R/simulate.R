# Small phenotype simulator for pilot runs.

#' Simulate an additive trait on real markers
#'
#' Picks `n_qtn` markers (or uses the ones given), gives them geometric
#' additive effects `effect^(1:n_qtn)` (the simplePHENOTYPES convention used
#' in the manuscript), and adds Gaussian noise so the QTNs explain `h2` of the
#' phenotypic variance. Optionally a kinship-based polygenic term explains
#' `h2_poly` of the variance on top.
#' @param X Marker matrix (+1/0/-1).
#' @param n_qtn Number of QTNs (ignored if `qtn` is given).
#' @param qtn Optional marker names or indices to use as QTNs.
#' @param effect Largest additive effect (0 < effect <= 1).
#' @param h2 Variance explained by the QTNs.
#' @param K Optional kinship for a polygenic term.
#' @param h2_poly Variance explained by the polygenic term (needs `K`).
#' @param min_maf Minimum MAF for randomly chosen QTNs.
#' @param seed Optional seed.
#' @return List with `y` and a data.frame `qtn` (snp, index, effect, maf).
#' @export
#' @examples
#' data(maize_example)
#' sim <- simulate_additive_trait(maize_example$X, n_qtn = 3, h2 = 0.5, seed = 1)
#' sim$qtn
simulate_additive_trait <- function(X, n_qtn = 2, qtn = NULL, effect = 0.8, h2 = 0.5,
                                    K = NULL, h2_poly = 0, min_maf = 0.05, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  X <- as.matrix(X)
  maf <- compute_maf(X)
  if (is.null(qtn)) {
    pool <- which(maf >= min_maf)
    if (length(pool) < n_qtn) stop("Not enough markers above min_maf")
    qtn <- sort(sample(pool, n_qtn))
  } else if (is.character(qtn)) qtn <- match(qtn, colnames(X))
  beta <- effect^seq_along(qtn)
  Xq <- X[, qtn, drop = FALSE]; Xq[is.na(Xq)] <- 0
  g <- as.numeric(Xq %*% beta)
  vg <- stats::var(g)
  e <- stats::rnorm(nrow(X), sd = sqrt(vg * (1 - h2) / h2))
  y <- g + e
  if (!is.null(K) && h2_poly > 0) {
    ev <- eigen((as.matrix(K) + t(as.matrix(K))) / 2, symmetric = TRUE)
    ev$values[ev$values < 0] <- 0
    u <- as.numeric(ev$vectors %*% (sqrt(ev$values) * stats::rnorm(nrow(X))))
    u <- (u - mean(u)) / stats::sd(u)
    y <- (y - mean(y)) / stats::sd(y)
    y <- sqrt(1 - h2_poly) * y + sqrt(h2_poly) * u
  }
  names(y) <- rownames(X)
  list(y = y, qtn = data.frame(snp = colnames(X)[qtn], index = qtn, effect = beta,
                               maf = round(maf[qtn], 4), stringsAsFactors = FALSE))
}
