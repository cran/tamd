\name{summary.tamd}
\alias{summary.tamd}
\title{Summarize a tamd Object}
\description{
  Detailed report of a fitted TAMD model including all component
  parameters and pairwise Hellinger affinities.
}
\usage{
\method{summary}{tamd}(object, ...)
}
\arguments{
  \item{object}{A tamd object returned by \code{\link{tamd}}.}
  \item{...}{Ignored.}
}
\value{Invisibly returns \code{object}.}
\seealso{\code{\link{tamd}}, \code{\link{print.tamd}},
  \code{\link{plot.tamd}}}
\examples{
set.seed(1)
X <- simulate_gmm(200, K = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2)))
fit <- tamd(X, K = 2, seed = 1)
summary(fit)
}
