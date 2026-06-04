\name{print.tamd}
\alias{print.tamd}
\title{Print a tamd Object}
\description{
  Concise summary of a fitted TAMD model: dimensions, criteria,
  regularity index, and component weights.
}
\usage{
\method{print}{tamd}(x, ...)
}
\arguments{
  \item{x}{A tamd object returned by \code{\link{tamd}}.}
  \item{...}{Ignored.}
}
\value{Invisibly returns \code{x}.}
\seealso{\code{\link{tamd}}, \code{\link{summary.tamd}},
  \code{\link{plot.tamd}}}
\examples{
set.seed(1)
X <- simulate_gmm(200, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 1)
print(fit)
}
