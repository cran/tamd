#' Hellinger Affinity Between Two Gaussian Distributions
#'
#' @description
#' Computes the Hellinger affinity between two multivariate
#' Gaussian distributions in closed form.
#' For \eqn{\eta_i = (\mu_i, \Sigma_i)} and
#' \eqn{\eta_j = (\mu_j, \Sigma_j)},
#' \deqn{
#'   \mathsf{A}(\eta_i, \eta_j)
#'   = \frac{|\Sigma_i|^{1/4}|\Sigma_j|^{1/4}}{|M_{ij}|^{1/2}}
#'     \exp\!\Bigl\{-\tfrac{1}{8}
#'       \delta_{ij}^\top M_{ij}^{-1} \delta_{ij}\Bigr\}
#' }
#' where \eqn{M_{ij} = (\Sigma_i + \Sigma_j)/2} and
#' \eqn{\delta_{ij} = \mu_i - \mu_j}.
#'
#' @param mu_i    Numeric vector of length \eqn{d}.
#'                Mean of component \eqn{i}.
#' @param Sigma_i Numeric \eqn{d \times d} positive-definite
#'                matrix. Covariance of component \eqn{i}.
#' @param mu_j    Numeric vector of length \eqn{d}.
#'                Mean of component \eqn{j}.
#' @param Sigma_j Numeric \eqn{d \times d} positive-definite
#'                matrix. Covariance of component \eqn{j}.
#'
#' @return Numeric scalar in \eqn{[0, 1]}.
#'   \eqn{\mathsf{A} = 1} iff the distributions are identical;
#'   \eqn{\mathsf{A} \approx 0} for well-separated components.
#'
#' @details
#' Computation is performed in log-space for numerical stability.
#' All determinants are computed via Cholesky decomposition.
#'
#' @references
#' Fokoue, E. (2024). The Transcendental Algorithm for Mixtures
#' of Distributions. \emph{Annals of Statistics}, submitted.
#' Lemma~B.1 (Gaussian affinity gradients).
#'
#' @examples
#' # Two well-separated 2d Gaussians
#' A <- hellinger_affinity(
#'   mu_i = c(0, 0), Sigma_i = diag(2),
#'   mu_j = c(3, 3), Sigma_j = diag(2))
#' cat("Affinity:", A, "\n")  # small, near 0
#'
#' # Two nearly identical Gaussians
#' A2 <- hellinger_affinity(
#'   mu_i = c(0, 0), Sigma_i = diag(2),
#'   mu_j = c(0.01, 0), Sigma_j = diag(2))
#' cat("Affinity:", A2, "\n")  # large, near 1
#'
#' @export
hellinger_affinity <- function(mu_i, Sigma_i, mu_j, Sigma_j) {
  d     <- length(mu_i)
  M_ij  <- 0.5 * (Sigma_i + Sigma_j)
  delta <- mu_i - mu_j

  ## Cholesky-based log determinants for stability
  chol_i   <- tryCatch(chol(Sigma_i), error = function(e) NULL)
  chol_j   <- tryCatch(chol(Sigma_j), error = function(e) NULL)
  chol_Mij <- tryCatch(chol(M_ij),    error = function(e) NULL)

  if (is.null(chol_i) || is.null(chol_j) || is.null(chol_Mij))
    return(0)   # degenerate covariance

  ldet_i   <- 2 * sum(log(diag(chol_i)))
  ldet_j   <- 2 * sum(log(diag(chol_j)))
  ldet_Mij <- 2 * sum(log(diag(chol_Mij)))

  ## Mahalanobis term via Cholesky solve
  Mij_inv_delta <- backsolve(chol_Mij,
                              forwardsolve(t(chol_Mij), delta))
  quad <- as.numeric(t(delta) %*% Mij_inv_delta)

  log_A <- 0.25 * ldet_i +
           0.25 * ldet_j -
           0.50 * ldet_Mij -
           0.125 * quad

  A <- exp(log_A)
  ## Clip to [0, 1] for floating-point safety
  min(max(A, 0), 1)
}

#' Hellinger Affinity Matrix for a Gaussian Mixture
#'
#' @description
#' Computes the symmetric \eqn{K \times K} matrix of pairwise
#' Hellinger affinities for all component pairs.
#'
#' @param mu    Numeric matrix of shape \eqn{d \times K}.
#'              Column \eqn{k} is the mean of component \eqn{k}.
#' @param Sigma Numeric array of shape \eqn{d \times d \times K}.
#'              \code{Sigma[,,k]} is the covariance of component
#'              \eqn{k}.
#'
#' @return Symmetric numeric matrix of shape \eqn{K \times K}
#'   with ones on the diagonal and
#'   \eqn{\mathsf{A}_{kj} \in [0,1)} off diagonal.
#'
#' @seealso \code{\link{hellinger_affinity}}
#'
#' @examples
#' K <- 3; d <- 2
#' mu    <- matrix(c(-2,0, 0,0, 2,0), nrow=d)
#' Sigma <- array(rep(diag(d), K), dim=c(d,d,K))
#' A <- hellinger_affinity_matrix(mu, Sigma)
#' print(round(A, 3))
#'
#' @export
hellinger_affinity_matrix <- function(mu, Sigma) {
  K <- ncol(mu)
  d <- nrow(mu)
  A <- diag(K)
  for (i in seq_len(K)) {
    for (j in seq_len(i - 1L)) {
      ## matrix() coercion ensures d=1 slices stay as 1x1 matrix
      Si <- matrix(Sigma[,, i], d, d)
      Sj <- matrix(Sigma[,, j], d, d)
      a_ij   <- hellinger_affinity(mu[, i], Si,
                                    mu[, j], Sj)
      A[i, j] <- a_ij
      A[j, i] <- a_ij
    }
  }
  A
}

#' Separation Gradient with Respect to Component Means
#'
#' @description
#' Computes the gradient of the separation barrier
#' \eqn{\mathcal{B}_{\mathrm{sep}}(\theta)
#'   = \sum_{k<j} -\log(1 - \mathsf{A}_{kj})}
#' with respect to each component mean \eqn{\mu_k}.
#'
#' From Theorem B(iv) (Fokoue 2024), the gradient is a
#' Mahalanobis-weighted repulsive force:
#' \deqn{
#'   \nabla_{\mu_k}\mathcal{B}_{\mathrm{sep}}
#'   = \sum_{j \neq k}
#'     \frac{\mathsf{A}_{kj}}{1 - \mathsf{A}_{kj}}
#'     \cdot \tfrac{1}{4} M_{kj}^{-1}(\mu_k - \mu_j)
#' }
#'
#' @param mu    Numeric \eqn{d \times K} matrix of means.
#' @param Sigma Numeric \eqn{d \times d \times K} array of
#'              covariances.
#' @param A     Numeric \eqn{K \times K} Hellinger affinity
#'              matrix (from \code{hellinger_affinity_matrix}).
#'
#' @return Numeric \eqn{d \times K} matrix of gradients.
#'   Column \eqn{k} is \eqn{\nabla_{\mu_k}\mathcal{B}_{\mathrm{sep}}}.
#'
#' @export
separation_gradient_mean <- function(mu, Sigma, A) {
  d <- nrow(mu)
  K <- ncol(mu)
  G <- matrix(0, d, K)

  for (k in seq_len(K)) {
    for (j in seq_len(K)) {
      if (j == k) next
      A_kj <- A[k, j]
      if (A_kj >= 1 - 1e-12) next   # numerical guard
      weight <- A_kj / (1 - A_kj)
      M_kj   <- 0.5 * (matrix(Sigma[,, k], d, d) +
                        matrix(Sigma[,, j], d, d))
      delta  <- mu[, k] - mu[, j]
      chol_M <- tryCatch(chol(M_kj), error = function(e) NULL)
      if (is.null(chol_M)) next
      Minv_d <- backsolve(chol_M,
                           forwardsolve(t(chol_M), delta))
      G[, k] <- G[, k] + weight * 0.25 * Minv_d
    }
  }
  G
}

#' Separation Gradient with Respect to Component Covariances
#'
#' @description
#' Computes the gradient of the separation barrier with respect
#' to each component covariance matrix \eqn{\Sigma_k}.
#' From Lemma B.1 (Fokoue 2024):
#' \deqn{
#'   \nabla_{\Sigma_k}\mathcal{B}_{\mathrm{sep}}
#'   = \sum_{j \neq k}
#'     \frac{\mathsf{A}_{kj}}{1 - \mathsf{A}_{kj}}
#'     \Bigl[\tfrac{1}{4}\Sigma_k^{-1}
#'           - \tfrac{1}{4}M_{kj}^{-1}
#'           + \tfrac{1}{16}M_{kj}^{-1}\delta_{kj}
#'             \delta_{kj}^\top M_{kj}^{-1}\Bigr]
#' }
#'
#' @param mu    Numeric \eqn{d \times K} matrix of means.
#' @param Sigma Numeric \eqn{d \times d \times K} array of
#'              covariances.
#' @param A     Numeric \eqn{K \times K} Hellinger affinity
#'              matrix.
#' @param lambda_sc Numeric. Scale barrier coefficient.
#'              Default 0.
#'
#' @return Numeric \eqn{d \times d \times K} array.
#'   \code{G[,,k]} is the gradient w.r.t. \eqn{\Sigma_k}.
#'
#' @export
separation_gradient_cov <- function(mu, Sigma, A,
                                     lambda_sc = 0) {
  d <- nrow(mu)
  K <- ncol(mu)
  G <- array(0, c(d, d, K))

  for (k in seq_len(K)) {
    Gk <- matrix(0, d, d)
    chol_k <- tryCatch(chol(matrix(Sigma[,, k], d, d)),
                        error = function(e) NULL)
    if (!is.null(chol_k)) {
      Sk_inv <- chol2inv(chol_k)
    } else {
      Sk_inv <- MASS::ginv(Sigma[,, k])
    }

    for (j in seq_len(K)) {
      if (j == k) next
      A_kj <- A[k, j]
      if (A_kj >= 1 - 1e-12) next
      weight <- A_kj / (1 - A_kj)
      M_kj   <- 0.5 * (matrix(Sigma[,, k], d, d) +
                        matrix(Sigma[,, j], d, d))
      delta  <- mu[, k] - mu[, j]

      chol_M <- tryCatch(chol(M_kj), error = function(e) NULL)
      if (is.null(chol_M)) next
      M_inv    <- chol2inv(chol_M)
      Minv_d   <- M_inv %*% delta

      term1 <- 0.25 * Sk_inv
      term2 <- -0.25 * M_inv
      term3 <- (1/16) * (Minv_d %*% t(Minv_d))

      Gk <- Gk + weight * (term1 + term2 + term3)
    }

    ## Scale barrier gradient: d/dSigma phi(eta_k)
    ## Using phi = log|Sigma| (log-determinant, coercive)
    if (lambda_sc > 0 && !is.null(chol_k)) {
      Gk <- Gk + lambda_sc * Sk_inv
    }

    G[,, k] <- 0.5 * (Gk + t(Gk))   # symmetrize
  }
  G
}
