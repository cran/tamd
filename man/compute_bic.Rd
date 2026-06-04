\name{compute_bic}
\alias{compute_bic}
\title{BIC for Gaussian Mixture Models}
\description{
  Standard Bayesian Information Criterion using the nominal
  parameter count d_theta. Known to overcount parameters for
  singular mixture models (Keribin 2000, Watanabe 2009).
  Provided for comparison with \code{\link{compute_tac}}.
}
\usage{
compute_bic(ll, K, d, n)
}
\arguments{
  \item{ll}{Numeric. Normalized log-likelihood (mean over n).}
  \item{K}{Integer. Number of components.}
  \item{d}{Integer. Dimension.}
  \item{n}{Integer. Sample size.}
}
\value{Numeric scalar. BIC value (lower is better).}
\seealso{\code{\link{compute_tac}}, \code{\link{tamd_select}}}
\examples{
set.seed(1)
X <- simulate_gmm(200, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 1)
cat("BIC =", round(fit$bic, 2), "\n")
cat("TAC =", round(fit$tac, 2), "\n")
cat("TAC < BIC:", fit$tac < fit$bic, "\n")
}
