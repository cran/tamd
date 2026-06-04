\name{compute_tac}
\alias{compute_tac}
\title{Transcendental Affinity Criterion (TAC)}
\description{
  Computes the TAC for a fitted Gaussian mixture. TAC uses a
  geometry-corrected effective parameter count that depends on the
  pairwise Hellinger affinities, giving more accurate model
  selection than BIC for singular mixture models (Theorem E).
}
\usage{
compute_tac(X, theta, K, d, A, lambda_n, lambda_wt, lambda_sc)
}
\arguments{
  \item{X}{Numeric n x d data matrix.}
  \item{theta}{List with pi, mu, Sigma (from a tamd fit).}
  \item{K}{Integer. Number of components.}
  \item{d}{Integer. Data dimension.}
  \item{A}{Numeric K x K Hellinger affinity matrix.}
  \item{lambda_n}{Numeric. Penalty strength.}
  \item{lambda_wt}{Numeric. Weight barrier coefficient.}
  \item{lambda_sc}{Numeric. Scale barrier coefficient.}
}
\value{
  Numeric scalar. TAC value (lower is better).
  Automatically available as \code{fit$tac} from
  \code{\link{tamd}}.
}
\details{
  The TAC formula is:
  \deqn{
    TAC(K) = -2 \sum \log p(X_i)
             + 2 \lambda_n R_T(\hat\theta)
             + p_{eff}(\hat\theta) \log n
  }
  where the effective parameter count is:
  \deqn{
    p_{eff} = d_\theta - 2 \sum_{k<j}
              \frac{A_{kj}}{1 - A_{kj}}
              \cdot \frac{d_{pair}}{2}
  }
  For well-separated components (A_kj near 0), p_eff = d_theta
  and TAC reduces to BIC. For near-coalesced components,
  p_eff < d_theta, giving a smaller, more accurate penalty.
}
\references{
Fokoue, E. (2024). Theorem E and Definition TAC.
}
\seealso{\code{\link{tamd}}, \code{\link{tamd_select}},
  \code{\link{compute_bic}}, \code{\link{regularity_index}}}
\examples{
set.seed(42)
X <- simulate_gmm(300, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 42)
cat("TAC (from fit):", round(fit$tac, 2), "\n")
cat("BIC (from fit):", round(fit$bic, 2), "\n")
cat("TAC < BIC:", fit$tac < fit$bic, "\n")
}
