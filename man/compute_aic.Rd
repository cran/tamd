\name{compute_aic}
\alias{compute_aic}
\title{AIC for Gaussian Mixture Models}
\description{
  Standard Akaike Information Criterion.
  Provided for comparison with \code{\link{compute_tac}}.
}
\usage{
compute_aic(ll, K, d)
}
\arguments{
  \item{ll}{Numeric. Normalized log-likelihood (mean over n).}
  \item{K}{Integer. Number of components.}
  \item{d}{Integer. Dimension.}
}
\value{Numeric scalar. AIC value (lower is better).}
\seealso{\code{\link{compute_tac}}, \code{\link{compute_bic}},
  \code{\link{tamd_select}}}
\examples{
set.seed(1)
X <- simulate_gmm(200, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 1)
cat("AIC =", round(fit$aic, 2), "\n")
cat("TAC =", round(fit$tac, 2), "\n")
}
