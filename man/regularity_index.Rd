\name{regularity_index}
\alias{regularity_index}
\title{Regularity Index (Titterington Theorem)}
\description{
  Computes the regularity index rho in (0,1) from the Titterington
  Theorem (Fokoue 2024, Part vi). This scalar summarizes how close
  the fitted mixture is to a fully regular statistical model.

  rho -> 1 as n -> infinity (with K = K_0, lambda_n -> 0).
  Computed free of charge from TAMD fit output.
}
\usage{
regularity_index(A, d, K)
}
\arguments{
  \item{A}{Numeric K x K Hellinger affinity matrix.}
  \item{d}{Integer. Dimension of the data.}
  \item{K}{Integer. Number of components.}
}
\value{Numeric scalar in (0, 1).}
\details{
  The effective complexity (Titterington Theorem Part iii) is:
  \deqn{
    \mathfrak{C}(\hat\theta_n)
    = d_\theta(K)
      - 2\sum_{k<j}
        \frac{\hat{\mathsf{A}}_{kj}}{1-\hat{\mathsf{A}}_{kj}}
        \cdot \frac{d + d(d+1)/2}{2}
  }
  The regularity index is:
  \deqn{
    \rho(\hat\theta_n)
    = \frac{\mathfrak{C}(\hat\theta_n) - 2\lambda_{unpen}(K)}
           {d_\theta(K) - 2\lambda_{unpen}(K)}
  }

  Practical guidelines:
  \itemize{
    \item rho > 0.90: Reliable. Trust parameter estimates and clustering.
    \item 0.70 < rho <= 0.90: Moderate. Verify K is appropriate.
    \item rho <= 0.70: Caution. Near-singular. Density estimation only.
      Reduce K or increase n.
  }
}
\references{
Fokoue, E. (2024). The Transcendental Algorithm for Mixtures of
Distributions. The Titterington Theorem, Part (vi).
}
\seealso{\code{\link{tamd}}, \code{\link{rlct_gaussian}}}
\examples{
## Well-separated: rho near 1
A_good <- matrix(c(1, 0.02, 0.02, 1), 2, 2)
rho_good <- regularity_index(A_good, d = 2, K = 2)
cat("Well-separated rho =", round(rho_good, 4), "\n")

## Near-coalesced: rho near 0
A_bad <- matrix(c(1, 0.85, 0.85, 1), 2, 2)
rho_bad <- regularity_index(A_bad, d = 2, K = 2)
cat("Near-coalesced rho =", round(rho_bad, 4), "\n")

## From a tamd fit
set.seed(1)
X <- simulate_gmm(200, K = 2,
  pi    = c(.5, .5),
  mu    = matrix(c(-3, 0, 3, 0), 2),
  Sigma = array(rep(diag(2), 2), c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 1)
cat("fit$rho =", round(fit$rho, 4), "\n")
}
