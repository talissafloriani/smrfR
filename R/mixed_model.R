# Stage 1: intercept-only linear mixed model (same code as R/03_mixed_model.R).

#' GLS fixed effects, BLUP genetic effects and conditional residuals
#'
#' @param y Phenotype vector.
#' @param Xf Fixed-effect design matrix.
#' @param K Kinship matrix.
#' @param sigma_g,sigma_e Genetic and residual standard deviations.
#' @return List with `beta`, `g_hat`, `resid`, `V` and its Cholesky factor `L`.
#' @export
gls_beta_and_resid <- function(y, Xf, K, sigma_g, sigma_e) {
  stopifnot(length(y) == nrow(K), nrow(K) == ncol(K), nrow(Xf) == length(y))
  y <- as.numeric(y); K <- as.matrix(K)
  V <- (sigma_g^2) * K + (sigma_e^2) * diag(length(y))
  L <- ensure_pd_chol(V)
  Vinv_mult <- function(b) backsolve(L, forwardsolve(t(L), b))
  Vinv_y <- Vinv_mult(y); Vinv_Xf <- Vinv_mult(Xf)
  beta_hat <- solve(crossprod(Xf, Vinv_Xf), crossprod(Xf, Vinv_y))
  yc <- as.numeric(y - Xf %*% beta_hat)
  g_hat <- as.numeric((sigma_g^2) * (K %*% Vinv_mult(yc)))
  resid <- as.numeric(y - Xf %*% beta_hat - g_hat)
  list(beta = beta_hat, g_hat = g_hat, resid = resid, V = V, L = L)
}

#' Cholesky factor with diagonal jitter if needed
#' @param S Symmetric matrix.
#' @param jitter0 Starting jitter.
#' @param max_tries Number of tenfold jitter increases.
#' @return Upper-triangular Cholesky factor.
#' @export
ensure_pd_chol <- function(S, jitter0 = 1e-8, max_tries = 7) {
  S <- (S + t(S)) / 2
  for (t in 0:max_tries) {
    L <- tryCatch(chol(S + diag(jitter0 * 10^t, nrow(S))), error = function(e) NULL)
    if (!is.null(L)) return(L)
  }
  stop("Matrix not PD even with jitter.")
}

#' Guarded negative log-likelihood for (sigma_g, sigma_e)
#' @param par c(sigma_g, sigma_e).
#' @param y Phenotype.
#' @param X Fixed-effect design (NULL = intercept only).
#' @param K Kinship matrix.
#' @return Objective value (constant dropped).
#' @export
nll_guarded <- function(par, y, X, K) {
  sg <- par[1]; se <- par[2]
  if (any(!is.finite(par)) || sg <= 0 || se <= 0) return(1e12)
  if (is.null(X)) X <- matrix(1, nrow = length(y), ncol = 1)
  V <- (sg^2) * K + (se^2) * diag(length(y))
  L <- tryCatch(ensure_pd_chol(V), error = function(e) NULL)
  if (is.null(L)) return(1e12)
  Vinv_y <- backsolve(L, forwardsolve(t(L), y))
  Vinv_X <- backsolve(L, forwardsolve(t(L), X))
  XtVinvX_inv <- tryCatch(solve(crossprod(X, Vinv_X)), error = function(e) NULL)
  if (is.null(XtVinvX_inv)) return(1e12)
  res <- as.numeric(y - X %*% (XtVinvX_inv %*% crossprod(X, Vinv_y)))
  z <- backsolve(L, forwardsolve(t(L), res))
  0.5 * (2 * sum(log(diag(L))) + sum(z * z))
}

#' Estimate variance components with multiple starts
#' @param y Phenotype.
#' @param X Ignored (intercept-only, as in the published code).
#' @param K Kinship matrix.
#' @return c(sigma_g, sigma_e).
#' @export
optimize_parameters_robust <- function(y, X, K) {
  Xf <- matrix(1, nrow = length(y), ncol = 1)
  v <- stats::var(y); if (!is.finite(v)) v <- 1
  starts <- rbind(c(sqrt(v / 2), sqrt(v / 2)), c(sqrt(0.8 * v), sqrt(0.2 * v)))
  best <- Inf; pars <- starts[1, ]
  for (i in seq_len(nrow(starts))) {
    fit <- tryCatch(stats::optim(par = starts[i, ], fn = nll_guarded, method = "L-BFGS-B",
                                 lower = c(1e-6, 1e-6), upper = c(1e3, 1e3),
                                 y = y, X = Xf, K = K),
                    error = function(e) NULL)
    if (!is.null(fit) && fit$value < best) { best <- fit$value; pars <- fit$par }
  }
  pars
}

#' SMRF Stage 1: relatedness adjustment
#'
#' Fits the intercept-only mixed model and returns the conditional residuals
#' that the forest is trained on.
#' @param y Phenotype vector.
#' @param K Kinship matrix.
#' @return Object of class `smrf_stage1` with `residuals`, `g_hat`, `beta_hat`,
#'   `sigma_g`, `sigma_e`, `h2` (sigma_g^2 / (sigma_g^2 + sigma_e^2)) and
#'   `seconds`.
#' @export
#' @examples
#' data(maize_example)
#' s1 <- smrf_stage1(maize_example$y, maize_example$K)
#' s1$h2
smrf_stage1 <- function(y, K) {
  y <- as.numeric(y); K <- as.matrix(K)
  stopifnot(length(y) == nrow(K))
  t0 <- proc.time()[["elapsed"]]
  pars <- optimize_parameters_robust(y, NULL, K)
  gls <- gls_beta_and_resid(y, matrix(1, length(y), 1), K, pars[1], pars[2])
  structure(list(
    residuals = gls$resid, g_hat = gls$g_hat, beta_hat = as.numeric(gls$beta),
    sigma_g = pars[1], sigma_e = pars[2],
    h2 = pars[1]^2 / (pars[1]^2 + pars[2]^2),
    y = y,
    seconds = proc.time()[["elapsed"]] - t0
  ), class = "smrf_stage1")
}

#' @export
print.smrf_stage1 <- function(x, ...) {
  cat(sprintf("SMRF Stage 1 (intercept-only LMM)\n  sigma_g = %.4f, sigma_e = %.4f, h2 = %.3f\n  %d residuals, %.2f s\n",
              x$sigma_g, x$sigma_e, x$h2, length(x$residuals), x$seconds))
  invisible(x)
}
