#' Transcendental Affinity Criterion (TAC)
#'
#' @description
#' Computes the Transcendental Affinity Criterion (TAC) for a
#' fitted Gaussian mixture model. TAC is a geometry-aware model
#' selection criterion that uses a data-adaptive, affinity-corrected
#' effective parameter count:
#' \deqn{
#'   \mathrm{TAC}(K) =
#'   -2\sum_{i=1}^n \log p_{\hat\theta_n}(X_i)
#'   + 2\lambda_n \mathcal{R}_T(\hat\theta_n)
#'   + p_{\mathrm{eff}}(\hat\theta_n) \log n
#' }
#' where
#' \deqn{
#'   p_{\mathrm{eff}}(\hat\theta_n)
#'   = d_\theta(K)
#'     - 2\sum_{k<j}
#'       \frac{\hat{\mathsf{A}}_{kj}}{1 - \hat{\mathsf{A}}_{kj}}
#'       \cdot \frac{d + d(d+1)/2}{2}
#' }
#' From Theorem E (Fokoue 2024), TAC is consistent for model
#' order selection and strictly dominates BIC.
#'
#' @param X        Numeric \eqn{n \times d} data matrix.
#' @param theta    List with \code{pi}, \code{mu}, \code{Sigma}.
#' @param K        Integer. Number of components.
#' @param d        Integer. Dimension.
#' @param A        Numeric \eqn{K \times K} affinity matrix.
#' @param lambda_n Numeric. Penalty strength.
#' @param lambda_wt Numeric. Weight barrier coefficient.
#' @param lambda_sc Numeric. Scale barrier coefficient.
#'
#' @return Numeric scalar. TAC value (lower is better).
#'
#' @references
#' Fokoue, E. (2024). The Transcendental Algorithm for Mixtures
#' of Distributions. Theorem E and Definition TAC.
#'
#' @seealso \code{\link{compute_tic}}, \code{\link{tamd_select}}
#'
#' @examples
#' fit <- tamd(matrix(rnorm(200), 100, 2), K = 2, seed = 1)
#' cat("TAC =", fit$tac, "\n")
#'
#' @export
compute_tac <- function(X, theta, K, d, A,
                         lambda_n, lambda_wt, lambda_sc) {
  n      <- nrow(X)
  ll     <- .loglik(X, theta)
  pen    <- .barrier(theta, lambda_wt, lambda_sc)
  d_pair <- d + d * (d + 1) / 2

  ## Affinity correction (Titterington Theorem, Part iii)
  correction <- 0
  for (k in seq_len(K)) {
    for (j in seq_len(k - 1L)) {
      A_kj <- A[k, j]
      if (A_kj >= 1 - 1e-12) next
      correction <- correction +
                    (A_kj / (1 - A_kj)) * (d_pair / 2)
    }
  }

  d_theta <- .d_theta(K, d)
  p_eff   <- max(d_theta - 2 * correction, 1)

  -2 * n * ll + 2 * lambda_n * pen + p_eff * log(n)
}

#' Transcendental Information Criterion (TIC)
#'
#' @description
#' Computes the general Transcendental Information Criterion (TIC).
#' TIC is the general-family counterpart to TAC, using the
#' barrier-corrected effective RLCT as the complexity penalty:
#' \deqn{
#'   \mathrm{TIC}(K)
#'   = -2\sum_{i=1}^n \log p_{\hat\theta_n}(X_i)
#'     + 2\hat\lambda_{\mathrm{pen}}(K) \log n
#' }
#' For Gaussian mixtures with a known RLCT baseline, TIC reduces
#' to TAC with a theoretically-grounded correction.
#'
#' @param X        Numeric \eqn{n \times d} data matrix.
#' @param theta    List with \code{pi}, \code{mu}, \code{Sigma}.
#' @param K        Integer. Number of components.
#' @param d        Integer. Dimension.
#' @param lambda_n Numeric. Penalty strength.
#' @param lambda_wt Numeric. Weight barrier coefficient.
#' @param lambda_sc Numeric. Scale barrier coefficient.
#'
#' @return Numeric scalar. TIC value (lower is better).
#'
#' @export
compute_tic <- function(X, theta, K, d,
                         lambda_n, lambda_wt, lambda_sc) {
  n        <- nrow(X)
  ll       <- .loglik(X, theta)
  d_theta  <- .d_theta(K, d)
  lun      <- rlct_gaussian(K, d)

  ## Barrier correction from Theorem D(iii)
  ## Delta_lambda = lambda_n * c0 (first-order approximation)
  c0      <- 0.847   # empirical estimate of zeta-function constant
  l_pen   <- lun + lambda_n * c0
  l_pen   <- min(l_pen, d_theta / 2)  # cap at regular model value

  -2 * n * ll + 2 * l_pen * log(n)
}

#' BIC for Gaussian Mixture Model
#'
#' @description
#' Computes the Bayesian Information Criterion for a fitted
#' Gaussian mixture model. BIC uses the nominal parameter count
#' \eqn{d_\theta(K)} and is known to be incorrect for singular
#' models (Keribin 2000, Watanabe 2009).
#' Provided for comparison with TAC.
#'
#' @param ll   Numeric. Normalized log-likelihood
#'             (sum, not mean).
#' @param K    Integer. Number of components.
#' @param d    Integer. Dimension.
#' @param n    Integer. Sample size.
#'
#' @return Numeric scalar. BIC value (lower is better).
#'
#' @export
compute_bic <- function(ll, K, d, n) {
  d_theta <- .d_theta(K, d)
  -2 * n * ll + d_theta * log(n)
}

#' AIC for Gaussian Mixture Model
#'
#' @description
#' Computes the Akaike Information Criterion.
#' Provided for comparison with TAC.
#'
#' @param ll Numeric. Normalized log-likelihood.
#' @param K  Integer. Number of components.
#' @param d  Integer. Dimension.
#'
#' @return Numeric scalar. AIC value (lower is better).
#'
#' @export
compute_aic <- function(ll, K, d) {
  d_theta <- .d_theta(K, d)
  -2 * nrow(as.matrix(ll)) * ll + 2 * d_theta
}

#' Regularity Index
#'
#' @description
#' Computes the regularity index \eqn{\rho(\hat\theta_n) \in (0,1)}
#' from the Titterington Theorem (Fokoue 2024, Part vi):
#' \deqn{
#'   \rho(\hat\theta_n)
#'   = \frac{\mathfrak{C}(\hat\theta_n) - 2\lambda_{\mathrm{unpen}}(K)}
#'          {d_\theta(K) - 2\lambda_{\mathrm{unpen}}(K)}
#' }
#' where \eqn{\mathfrak{C}(\hat\theta_n) = p_{\mathrm{eff}}(\hat\theta_n)}
#' is the geometry-corrected effective complexity.
#'
#' Interpretation (Titterington Theorem practical guidelines):
#' \itemize{
#'   \item \eqn{\rho > 0.90}: reliable fit; trust parameter
#'     estimates and clustering.
#'   \item \eqn{0.70 < \rho \leq 0.90}: moderate separation;
#'     consider whether \eqn{K} is appropriate.
#'   \item \eqn{\rho \leq 0.70}: near-singular; use for density
#'     estimation only; reduce \eqn{K} or increase \eqn{n}.
#' }
#'
#' @param A  Numeric \eqn{K \times K} Hellinger affinity matrix.
#' @param d  Integer. Dimension.
#' @param K  Integer. Number of components.
#'
#' @return Numeric scalar in \eqn{(0, 1)}.
#'
#' @references
#' Fokoue, E. (2024). The Transcendental Algorithm for Mixtures
#' of Distributions. The Titterington Theorem, Part (vi).
#'
#' @examples
#' # Well-separated mixture: high rho
#' A_good <- matrix(c(1, 0.05, 0.05, 1), 2, 2)
#' cat("rho (well-separated):", regularity_index(A_good, 2, 2), "\n")
#'
#' # Near-coalesced mixture: low rho
#' A_bad <- matrix(c(1, 0.85, 0.85, 1), 2, 2)
#' cat("rho (near-coalesced):", regularity_index(A_bad, 2, 2), "\n")
#'
#' @export
regularity_index <- function(A, d, K) {
  d_theta  <- .d_theta(K, d)
  l_unpen  <- rlct_gaussian(K, d)
  d_pair   <- d + d * (d + 1) / 2

  ## Effective complexity (Titterington Theorem Part iii)
  correction <- 0
  for (k in seq_len(K)) {
    for (j in seq_len(k - 1L)) {
      A_kj <- A[k, j]
      if (A_kj >= 1 - 1e-12) next
      correction <- correction +
                    (A_kj / (1 - A_kj)) * (d_pair / 2)
    }
  }

  p_eff  <- d_theta - 2 * correction
  denom  <- d_theta - 2 * l_unpen
  if (denom <= 0) return(1.0)
  rho    <- (p_eff - 2 * l_unpen) / denom
  max(0.0, min(1.0, rho))
}

#' Known RLCT for Gaussian Mixture Models
#'
#' @description
#' Returns the real log-canonical threshold (RLCT)
#' \eqn{\lambda_{\mathrm{unpen}}} for an unpenalized
#' \eqn{K}-component Gaussian mixture model in \eqn{\R^d},
#' fitted to data from a \eqn{K_0 < K} component truth.
#'
#' For \eqn{K = 2}, \eqn{d = 1}: exact value \eqn{3/4}
#' (Yamazaki and Watanabe 2003).
#' For general \eqn{K}: conservative lower bound
#' \eqn{d_\theta(K)/4}.
#'
#' @param K Integer. Number of fitted components.
#' @param d Integer. Dimension.
#'
#' @return Numeric scalar. RLCT value.
#'
#' @references
#' Watanabe, S. (2009). \emph{Algebraic Geometry and Statistical
#' Learning Theory}. Cambridge University Press.
#'
#' Yamazaki, K. and Watanabe, S. (2003). Singularities in mixture
#' models and upper bounds of stochastic complexity.
#' \emph{Neural Networks}, 16(7), 1029--1038.
#'
#' @export
rlct_gaussian <- function(K, d) {
  if (K == 1L) return(.d_theta(1L, d) / 2)
  if (K == 2L && d == 1L) return(3/4)
  ## Conservative lower bound for general K
  .d_theta(K, d) / 4
}

#' Automated Model Selection via TAC
#'
#' @description
#' Fits TAMD for \eqn{K = K_{\min}, \ldots, K_{\max}} and
#' selects the number of components minimizing TAC.
#'
#' @param X        Numeric \eqn{n \times d} data matrix.
#' @param K_min    Integer. Minimum components. Default 1.
#' @param K_max    Integer. Maximum components. Default 6.
#' @param ...      Additional arguments passed to \code{tamd()}.
#'
#' @return A list with:
#'   \describe{
#'     \item{\code{K_hat}}{Selected number of components.}
#'     \item{\code{fit}}{The \code{tamd} fit at \code{K_hat}.}
#'     \item{\code{table}}{Data frame with columns
#'       \code{K}, \code{TAC}, \code{BIC}, \code{AIC},
#'       \code{rho}, \code{loglik}.}
#'     \item{\code{fits}}{List of all \code{tamd} fits.}
#'   }
#'
#' @examples
#' X   <- simulate_gmm(200, K = 3,
#'          pi    = rep(1/3, 3),
#'          mu    = matrix(c(-3,0,0,0,3,0), nrow=2),
#'          Sigma = array(rep(diag(2), 3), dim=c(2,2,3)))
#' sel <- tamd_select(X, K_min = 1, K_max = 6)
#' cat("TAC selects K =", sel$K_hat, "\n")
#'
#' @export
tamd_select <- function(X, K_min = 1L, K_max = 6L, ...) {
  K_min <- as.integer(K_min)
  K_max <- as.integer(K_max)
  fits  <- vector("list", K_max - K_min + 1L)

  for (k in seq(K_min, K_max)) {
    fits[[k - K_min + 1L]] <- tryCatch(
      tamd(X, K = k, ...),
      error = function(e) NULL
    )
  }

  valid <- !sapply(fits, is.null)
  if (!any(valid))
    stop("All TAMD fits failed.")

  Ks <- seq(K_min, K_max)[valid]
  valid_fits <- fits[valid]

  tab <- data.frame(
    K      = Ks,
    TAC    = sapply(valid_fits, function(f) f$tac),
    BIC    = sapply(valid_fits, function(f) f$bic),
    AIC    = sapply(valid_fits, function(f) f$aic),
    rho    = sapply(valid_fits, function(f) f$rho),
    loglik = sapply(valid_fits, function(f) f$loglik)
  )

  best_idx <- which.min(tab$TAC)
  list(
    K_hat = tab$K[best_idx],
    fit   = valid_fits[[best_idx]],
    table = tab,
    fits  = fits
  )
}

## Internal: total parameter count
.d_theta <- function(K, d) {
  (K - 1L) + K * d + K * d * (d + 1L) / 2L
}
