\name{rlct_gaussian}
\alias{rlct_gaussian}
\title{Real Log-Canonical Threshold for Gaussian Mixtures}
\description{
  Returns the real log-canonical threshold (RLCT) for an
  unpenalized K-component Gaussian mixture. The RLCT governs
  the asymptotic generalization error of singular models.
  TAMD raises this value strictly (Theorem D, Fokoue 2024).
}
\usage{
rlct_gaussian(K, d)
}
\arguments{
  \item{K}{Integer. Number of fitted components.}
  \item{d}{Integer. Dimension.}
}
\value{
  Numeric. RLCT value (always less than d_theta(K)/2).
  For K=2, d=1: exact value 3/4.
}
\references{
Watanabe, S. (2009). Algebraic Geometry and Statistical Learning
Theory. Cambridge University Press.

Yamazaki, K. and Watanabe, S. (2003). Singularities in mixture
models. Neural Networks, 16(7), 1029--1038.
}
\examples{
cat("K=2, d=1 RLCT =", rlct_gaussian(2, 1), "\n")  # 3/4
cat("d_theta/2 =", ((2-1) + 2*1 + 1*2/2)/2, "\n")  # 3/2
cat("RLCT < d_theta/2:", rlct_gaussian(2,1) < 1.5, "\n")
}
