\name{hellinger_affinity_matrix}
\alias{hellinger_affinity_matrix}
\title{Pairwise Hellinger Affinity Matrix}
\description{
  Computes the symmetric K x K matrix of pairwise Hellinger
  affinities for all component pairs in a Gaussian mixture.
}
\usage{
hellinger_affinity_matrix(mu, Sigma)
}
\arguments{
  \item{mu}{Numeric d x K matrix. Column k is mean of component k.}
  \item{Sigma}{Numeric d x d x K array. Sigma[,,k] is covariance
    of component k.}
}
\value{
  Symmetric K x K matrix with ones on diagonal and
  A_kj in [0,1) off diagonal.
}
\seealso{\code{\link{hellinger_affinity}}}
\examples{
K <- 3; d <- 2
mu    <- matrix(c(-3, 0,  0, 0,  3, 0), nrow = d)
Sigma <- array(rep(diag(d), K), dim = c(d, d, K))
A     <- hellinger_affinity_matrix(mu, Sigma)
print(round(A, 4))
cat("Min separation Delta =",
    round(min(1 - A[upper.tri(A)]), 4), "\n")
}
