#' Fit a Gaussian Mixture Model via TAMD
#'
#' @description
#' Fits a K-component Gaussian mixture via penalized likelihood.
#' Transcendental barrier terms prevent component coalescence.
#' Dedicated to the memory of Professor D.M. Titterington (1945-2023).
#'
#' @param X         Numeric n x d data matrix.
#' @param K         Integer. Number of components.
#' @param lambda_n  Numeric. Penalty strength. Default sqrt(log(n)/n).
#' @param lambda_wt Numeric. Weight barrier coefficient. Default 0.01.
#' @param lambda_sc Numeric. Scale barrier coefficient. Default 0.
#' @param max_iter  Integer. Maximum iterations. Default 200.
#' @param tol       Numeric. Convergence tolerance. Default 1e-6.
#' @param init      Character. "kmeans" (default), "random", or "user".
#' @param theta_init List. User initial parameters (when init="user").
#'   Must contain pi (length K), mu (d x K), Sigma (d x d x K).
#' @param n_restarts Integer. Number of random restarts. Default 1.
#' @param seed      Integer. Random seed. Default 42.
#' @param verbose   Logical. Print progress. Default FALSE.
#'
#' @return Object of class "tamd" containing:
#' \describe{
#'   \item{theta}{List: pi (weights), mu (means), Sigma (covariances).}
#'   \item{loglik}{Final log-likelihood.}
#'   \item{objective}{Final TAMD objective.}
#'   \item{affinities}{K x K Hellinger affinity matrix.}
#'   \item{rho}{Regularity index in (0,1). See regularity_index().}
#'   \item{tac}{TAC criterion (lower is better).}
#'   \item{bic}{BIC (for comparison).}
#'   \item{aic}{AIC (for comparison).}
#'   \item{history}{Objective per iteration.}
#'   \item{converged}{Logical.}
#'   \item{n_iter}{Iterations run.}
#' }
#'
#' @references
#' Fokoue (2024). The Transcendental Algorithm for Mixtures of
#' Distributions. Annals of Statistics, submitted.
#'
#' Titterington, Smith & Makov (1985). Statistical Analysis of
#' Finite Mixture Distributions. Wiley.
#'
#' @seealso \code{\link{tamd_select}}, \code{\link{regularity_index}},
#'   \code{\link{compute_tac}}, \code{\link{simulate_gmm}},
#'   \code{\link{plot.tamd}}
#'
#' @examples
#' ## Example 1: Fit a 2-component mixture
#' set.seed(42)
#' X <- simulate_gmm(
#'   n = 300, K = 2,
#'   pi    = c(0.4, 0.6),
#'   mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
#'   Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2))
#' )
#' fit <- tamd(X, K = 2, seed = 42)
#' print(fit)
#'
#' ## Example 2: Regularity index and criteria
#' cat("rho =", round(fit$rho, 4), "\n")
#' cat("TAC =", round(fit$tac, 2), "\n")
#' cat("BIC =", round(fit$bic, 2), "\n")
#'
#' ## Example 3: Automated model selection via TAC
#' sel <- tamd_select(X, K_min = 1, K_max = 5, seed = 42)
#' cat("TAC selects K =", sel$K_hat, "\n")
#' print(sel$table)
#'
#' ## Example 4: Plot the fit
#' plot(fit, X = X)
#'
#' @export
tamd <- function(X,
                 K,
                 lambda_n   = NULL,
                 lambda_wt  = 0.01,
                 lambda_sc  = 0.0,
                 max_iter   = 200,
                 tol        = 1e-6,
                 init       = c("kmeans", "random", "user"),
                 theta_init = NULL,
                 n_restarts = 1L,
                 seed       = 42L,
                 verbose    = FALSE) {

  X    <- as.matrix(X)
  n    <- nrow(X)
  d    <- ncol(X)
  init <- match.arg(init)
  K    <- as.integer(K)

  if (K < 1L) stop("K must be a positive integer.")
  if (!is.null(theta_init)) init <- "user"
  if (is.null(lambda_n)) lambda_n <- sqrt(log(n) / n)

  n_restarts <- max(1L, as.integer(n_restarts))
  best_fit   <- NULL
  best_obj   <- -Inf

  for (restart in seq_len(n_restarts)) {
    seed_r <- seed + (restart - 1L) * 1000L
    fit_r  <- tryCatch(
      .tamd_single(X, K, n, d, lambda_n, lambda_wt,
                   lambda_sc, max_iter, tol, init,
                   theta_init, verbose, seed_r),
      error = function(e) NULL
    )
    if (!is.null(fit_r) && fit_r$objective > best_obj) {
      best_obj <- fit_r$objective
      best_fit <- fit_r
    }
  }

  if (is.null(best_fit))
    stop("TAMD failed. Try different init or larger lambda_n.")

  best_fit$call <- match.call()
  best_fit
}

## ---------------------------------------------------------------
## Internal: single run
## ---------------------------------------------------------------
.tamd_single <- function(X, K, n, d,
                          lambda_n, lambda_wt, lambda_sc,
                          max_iter, tol, init,
                          theta_init, verbose, seed) {

  if (K == 1L)
    return(.tamd_k1(X, lambda_n, lambda_wt, lambda_sc, seed))

  theta <- .initialize_tamd(X, K, d, init, theta_init, seed)
  eps0  <- max(lambda_n * lambda_wt /
               (1 + lambda_n * lambda_wt * K), 1e-8)

  history   <- numeric(max_iter)
  converged <- FALSE
  obj_old   <- .tamd_objective(X, theta, lambda_n,
                                lambda_wt, lambda_sc)

  for (t in seq_len(max_iter)) {

    R    <- .responsibilities(X, theta)
    Nk   <- colSums(R)
    xbar <- .weighted_means(X, R, Nk)
    S    <- .weighted_covs(X, R, Nk, xbar)

    A    <- hellinger_affinity_matrix(theta$mu, theta$Sigma)
    Gmu  <- separation_gradient_mean(theta$mu, theta$Sigma, A)
    GSig <- separation_gradient_cov(theta$mu, theta$Sigma, A,
                                     lambda_sc)

    ## Weight update - projected gradient (Surgery S4)
    pi_raw <- Nk / n -
              lambda_n * lambda_wt / pmax(theta$pi, 1e-12)
    pi_new <- .project_simplex(pi_raw, eps0)

    ## Mean update
    mu_new <- matrix(0, d, K)
    for (k in seq_len(K)) {
      ## Ensure Sigma slice is always a d x d matrix (fixes d=1)
      Sk_mat <- matrix(theta$Sigma[,, k], d, d)
      mu_new[, k] <- xbar[, k] -
        lambda_n * as.vector(Sk_mat %*% Gmu[, k])
    }

    ## Covariance update
    Sigma_new <- array(0, c(d, d, K))
    for (k in seq_len(K)) {
      Sk_mat  <- matrix(theta$Sigma[,,  k], d, d)
      GSk_mat <- matrix(GSig[,,        k], d, d)
      Hk <- Sk_mat %*% GSk_mat %*% Sk_mat
      Snew <- matrix(S[,, k], d, d) +
              lambda_n * 0.5 * (Hk + t(Hk))
      Sigma_new[,, k] <- .make_pd(Snew)
    }

    theta_new <- list(pi = pi_new, mu = mu_new,
                      Sigma = Sigma_new)
    obj_new   <- .tamd_objective(X, theta_new, lambda_n,
                                  lambda_wt, lambda_sc)

    if (obj_new < obj_old - 1e-10) {
      theta_new <- .backtrack(X, theta, theta_new,
                               lambda_n, lambda_wt,
                               lambda_sc, obj_old)
      obj_new   <- .tamd_objective(X, theta_new,
                                    lambda_n, lambda_wt,
                                    lambda_sc)
    }

    history[t] <- obj_new
    theta       <- theta_new
    obj_old     <- obj_new

    if (verbose && t %% 20 == 0)
      message("iter ", t, ": obj = ", round(obj_new, 6))

    if (t > 1 && abs(history[t] - history[t-1]) < tol) {
      converged <- TRUE
      history   <- history[seq_len(t)]
      break
    }
  }
  if (!converged) history <- history[seq_len(max_iter)]

  A_fin   <- hellinger_affinity_matrix(theta$mu, theta$Sigma)
  rho_val <- regularity_index(A_fin, d, K)
  ll      <- .loglik(X, theta)

  structure(
    list(
      theta      = theta,
      loglik     = ll,
      objective  = tail(history, 1),
      affinities = A_fin,
      rho        = rho_val,
      tac        = compute_tac(X, theta, K, d, A_fin,
                               lambda_n, lambda_wt, lambda_sc),
      tic        = compute_tic(X, theta, K, d,
                               lambda_n, lambda_wt, lambda_sc),
      bic        = compute_bic(ll, K, d, n),
      aic        = compute_aic(ll, K, d),
      history    = history,
      converged  = converged,
      n_iter     = length(history),
      K = K, n = n, d = d,
      lambda_n  = lambda_n,
      lambda_wt = lambda_wt,
      lambda_sc = lambda_sc,
      call      = NULL
    ),
    class = "tamd"
  )
}

## K = 1 special case
.tamd_k1 <- function(X, lambda_n, lambda_wt, lambda_sc, seed) {
  set.seed(seed)
  n     <- nrow(X); d <- ncol(X)
  mu    <- colMeans(X)
  Sigma <- if (d == 1L) matrix(var(as.vector(X)))
           else         stats::cov(X)
  ll    <- mean(mvtnorm::dmvnorm(X, mean = mu,
                                  sigma = Sigma, log = TRUE))
  p     <- 1L + d + d * (d + 1L) / 2L
  structure(
    list(
      theta      = list(pi    = 1,
                        mu    = matrix(mu, nrow = d),
                        Sigma = array(Sigma, c(d, d, 1))),
      loglik     = ll,
      objective  = ll,
      affinities = matrix(1, 1, 1),
      rho        = 1.0,
      tac        = -2*n*ll + p*log(n),
      tic        = -2*n*ll + p*log(n),
      bic        = -2*n*ll + p*log(n),
      aic        = -2*n*ll + 2*p,
      history    = ll,
      converged  = TRUE,
      n_iter     = 1L,
      K = 1L, n = n, d = d,
      lambda_n  = lambda_n,
      lambda_wt = lambda_wt,
      lambda_sc = lambda_sc,
      call      = NULL
    ),
    class = "tamd"
  )
}
