\name{separation_gradient_mean}
\alias{separation_gradient_mean}
\alias{separation_gradient_cov}
\title{Separation Barrier Gradients}
\description{
  Computes the gradient of the separation barrier with respect to
  component means and covariances. These are the transcendental
  correction terms added to EM in the TAMD M-step.

  From Theorem B(iv) (Fokoue 2024), the mean gradient is a
  Mahalanobis-weighted repulsive force:
  \deqn{
    \nabla_{\mu_k}\mathcal{B}_{sep}
    = \sum_{j \ne k}
      \frac{\mathsf{A}_{kj}}{1 - \mathsf{A}_{kj}}
      \cdot \frac{1}{4} M_{kj}^{-1}(\mu_k - \mu_j)
  }
  This diverges as A_kj -> 1 (components coalesce), providing
  infinite repulsive force exactly when needed.
}
\usage{
separation_gradient_mean(mu, Sigma, A)
separation_gradient_cov(mu, Sigma, A, lambda_sc = 0)
}
\arguments{
  \item{mu}{Numeric d x K matrix of component means.}
  \item{Sigma}{Numeric d x d x K array of covariances.}
  \item{A}{Numeric K x K Hellinger affinity matrix
    (from \code{\link{hellinger_affinity_matrix}}).}
  \item{lambda_sc}{Numeric. Scale barrier coefficient. Default 0.}
}
\value{
  \code{separation_gradient_mean}: Numeric d x K matrix. Column k
  is the gradient of the separation barrier w.r.t. mu_k.

  \code{separation_gradient_cov}: Numeric d x d x K array. Slice
  [,,k] is the gradient w.r.t. Sigma_k.
}
\references{
Fokoue, E. (2024). The Transcendental Algorithm for Mixtures of
Distributions. Theorem B(iv) and Lemma B.1.
}
\seealso{\code{\link{hellinger_affinity_matrix}}, \code{\link{tamd}}}
\examples{
## Near-coalesced components: large gradient (Theorem B)
d <- 2; K <- 2
mu    <- matrix(c(-0.1, 0, 0.1, 0), nrow = d)
Sigma <- array(rep(diag(d), K), dim = c(d, d, K))
A     <- hellinger_affinity_matrix(mu, Sigma)
G     <- separation_gradient_mean(mu, Sigma, A)
cat("Separation gradient norm:", round(norm(G, "F"), 4), "\n")
cat("(Large = strong repulsion, as predicted by Theorem B)\n")

## Well-separated: small gradient
mu2   <- matrix(c(-4, 0, 4, 0), nrow = d)
A2    <- hellinger_affinity_matrix(mu2, Sigma)
G2    <- separation_gradient_mean(mu2, Sigma, A2)
cat("Well-separated gradient norm:", round(norm(G2, "F"), 6), "\n")
}
