\name{simulate_gmm}
\alias{simulate_gmm}
\title{Simulate Data from a Gaussian Mixture Model}
\description{
  Generates n i.i.d. observations from a K-component Gaussian
  mixture with specified parameters. Used in all paper simulation
  studies (Fokoue 2024).
}
\usage{
simulate_gmm(n, K, pi, mu, Sigma, seed = 42L)
}
\arguments{
  \item{n}{Integer. Number of observations.}
  \item{K}{Integer. Number of components.}
  \item{pi}{Numeric vector of length K. Mixing weights
    (automatically normalized to sum to 1).}
  \item{mu}{Numeric d x K matrix. Column k is mean of
    component k.}
  \item{Sigma}{Numeric d x d x K array. Sigma[,,k] is the
    covariance of component k.}
  \item{seed}{Integer. Random seed. Default 42.}
}
\value{Numeric n x d matrix of observations.}
\examples{
## Univariate 2-component mixture
X1 <- simulate_gmm(
  n     = 300,
  K     = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-2, 2), nrow = 1),
  Sigma = array(rep(matrix(1), 2), dim = c(1, 1, 2)),
  seed  = 1
)
hist(X1, breaks = 30, main = "Simulated 2-component mixture")

## Bivariate 3-component mixture
X2 <- simulate_gmm(
  n     = 500,
  K     = 3,
  pi    = c(0.3, 0.4, 0.3),
  mu    = matrix(c(-4, 0,  0, 0,  4, 0), nrow = 2),
  Sigma = array(rep(diag(2), 3), dim = c(2, 2, 3)),
  seed  = 42
)
plot(X2, pch = 16, cex = 0.5, col = "gray50",
     main = "Simulated 3-component mixture")
}
