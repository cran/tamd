\name{compute_tic}
\alias{compute_tic}
\title{Transcendental Information Criterion (TIC)}
\description{
  Computes TIC, the general-family counterpart to TAC. Uses the
  barrier-corrected RLCT as the complexity penalty.
  Automatically available as \code{fit$tic} from \code{\link{tamd}}.
}
\usage{
compute_tic(X, theta, K, d, lambda_n, lambda_wt, lambda_sc)
}
\arguments{
  \item{X}{Numeric n x d data matrix.}
  \item{theta}{List with pi, mu, Sigma.}
  \item{K}{Integer. Number of components.}
  \item{d}{Integer. Dimension.}
  \item{lambda_n}{Numeric. Penalty strength.}
  \item{lambda_wt}{Numeric. Weight barrier coefficient.}
  \item{lambda_sc}{Numeric. Scale barrier coefficient.}
}
\value{Numeric scalar. TIC value (lower is better).}
\seealso{\code{\link{compute_tac}}, \code{\link{tamd}}}
\examples{
set.seed(1)
X <- simulate_gmm(200, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-2, 0, 2, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 1)
cat("TIC =", round(fit$tic, 2), "\n")
cat("TAC =", round(fit$tac, 2), "\n")
}
