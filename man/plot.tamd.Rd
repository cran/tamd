\name{plot.tamd}
\alias{plot.tamd}
\title{Plot a tamd Object}
\description{
  Produces diagnostic plots for a fitted TAMD model.
  Shows convergence history and, for d <= 2, a scatter plot
  with fitted component ellipses labeled by regularity index rho.
}
\usage{
\method{plot}{tamd}(x, X = NULL,
     which = c("both", "history", "fit"), ...)
}
\arguments{
  \item{x}{A tamd object returned by \code{\link{tamd}}.}
  \item{X}{Optional numeric n x d data matrix. Required for
    the "fit" panel. For d=1 shows a density histogram with
    fitted mixture curve. For d=2 shows a scatter plot with
    95\% probability ellipses per component.}
  \item{which}{Character. \code{"both"} (default): convergence
    history and fitted mixture side by side.
    \code{"history"}: convergence plot only.
    \code{"fit"}: fitted mixture only (requires X).}
  \item{...}{Ignored.}
}
\value{Invisibly returns \code{x}.}
\seealso{\code{\link{tamd}}, \code{\link{print.tamd}}}
\examples{
## Bivariate mixture: scatter + ellipses
set.seed(42)
X <- simulate_gmm(300, K = 3,
  pi    = rep(1/3, 3),
  mu    = matrix(c(-4, 0,  0, 0,  4, 0), nrow = 2),
  Sigma = array(rep(diag(2), 3), dim = c(2, 2, 3)))
fit <- tamd(X, K = 3, seed = 42)
plot(fit, X = X, which = "both")

## Univariate mixture: density histogram
\donttest{
set.seed(7)
X1 <- simulate_gmm(500, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 3), nrow = 1),
  Sigma = array(rep(matrix(1), 2), dim = c(1, 1, 2)))
fit1 <- tamd(X1, K = 2, lambda_n = 0.05, seed = 7)
plot(fit1, X = X1, which = "fit")
}
}
