\name{hellinger_affinity}
\alias{hellinger_affinity}
\title{Hellinger Affinity Between Two Gaussian Distributions}
\description{
  Computes the Hellinger affinity between two multivariate Gaussian
  distributions in closed form, using Cholesky decomposition for
  numerical stability.
  A(eta_i, eta_j) = 1 when distributions are identical (coalescence);
  A(eta_i, eta_j) near 0 when distributions are well-separated.
}
\usage{
hellinger_affinity(mu_i, Sigma_i, mu_j, Sigma_j)
}
\arguments{
  \item{mu_i}{Numeric vector of length d. Mean of component i.}
  \item{Sigma_i}{Numeric d x d positive-definite matrix.
    Covariance of component i.}
  \item{mu_j}{Numeric vector of length d. Mean of component j.}
  \item{Sigma_j}{Numeric d x d positive-definite matrix.
    Covariance of component j.}
}
\value{Numeric scalar in [0, 1].}
\details{
  The closed-form expression for Gaussian distributions is:
  \deqn{
    \mathsf{A}(\eta_i,\eta_j)
    = \frac{|\Sigma_i|^{1/4}|\Sigma_j|^{1/4}}{|M_{ij}|^{1/2}}
      \exp\!\left\{-\frac{1}{8}
        \delta_{ij}^\top M_{ij}^{-1} \delta_{ij}\right\}
  }
  where M_ij = (Sigma_i + Sigma_j)/2 and delta_ij = mu_i - mu_j.
  Computation is in log-space for stability.
}
\seealso{\code{\link{hellinger_affinity_matrix}},
  \code{\link{separation_gradient_mean}}}
\examples{
## Two well-separated 2D Gaussians: affinity near 0
A1 <- hellinger_affinity(
  mu_i = c(0, 0), Sigma_i = diag(2),
  mu_j = c(4, 4), Sigma_j = diag(2))
cat("Well-separated affinity:", round(A1, 6), "\n")

## Two nearly identical Gaussians: affinity near 1
A2 <- hellinger_affinity(
  mu_i = c(0, 0), Sigma_i = diag(2),
  mu_j = c(0.01, 0), Sigma_j = diag(2))
cat("Near-coalesced affinity:", round(A2, 6), "\n")

## Identical: affinity = 1
A3 <- hellinger_affinity(
  mu_i = c(1, 2), Sigma_i = diag(2),
  mu_j = c(1, 2), Sigma_j = diag(2))
cat("Identical affinity:", round(A3, 6), "\n")
}
