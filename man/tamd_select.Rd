\name{tamd_select}
\alias{tamd_select}
\title{Automated Model Order Selection via TAC}
\description{
  Fits TAMD for K = K_min, ..., K_max and selects the number of
  components minimizing the Transcendental Affinity Criterion (TAC).
  TAC is consistent for model order selection and dominates BIC
  (Theorem E, Fokoue 2024).
}
\usage{
tamd_select(X, K_min = 1L, K_max = 6L, ...)
}
\arguments{
  \item{X}{Numeric n x d data matrix.}
  \item{K_min}{Integer. Minimum components to try. Default 1.}
  \item{K_max}{Integer. Maximum components to try. Default 6.}
  \item{...}{Additional arguments passed to \code{\link{tamd}}.
    Commonly: \code{seed}, \code{lambda_n}, \code{n_restarts}.}
}
\value{
  A list with:
  \describe{
    \item{\code{K_hat}}{Selected number of components (TAC minimum).}
    \item{\code{fit}}{The tamd object at K_hat.}
    \item{\code{table}}{Data frame with columns K, TAC, BIC, AIC,
      rho, loglik for each fitted model.}
    \item{\code{fits}}{List of all tamd fits (K_min to K_max).}
  }
}
\references{
Fokoue, E. (2024). The Transcendental Algorithm for Mixtures of
Distributions. \emph{Annals of Statistics}, submitted.
Theorem E: TIC and TAC consistency.
}
\seealso{
\code{\link{tamd}}, \code{\link{compute_tac}},
\code{\link{regularity_index}}
}
\examples{
## Simulate 3-component mixture
set.seed(42)
X <- simulate_gmm(
  n     = 400,
  K     = 3,
  pi    = c(0.3, 0.4, 0.3),
  mu    = matrix(c(-4, 0,  0, 0,  4, 0), nrow = 2),
  Sigma = array(rep(diag(2), 3), dim = c(2, 2, 3))
)

## Automated selection
sel <- tamd_select(X, K_min = 1, K_max = 6, seed = 42)
cat("TAC selects K =", sel$K_hat, "\n")

## Full table: TAC vs BIC vs rho
print(sel$table)

## Plot the selected fit
plot(sel$fit, X = X, which = "fit")

## The selected fit has rho diagnostic
cat("Regularity index rho =", round(sel$fit$rho, 4), "\n")
}
