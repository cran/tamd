\name{label_match}
\alias{label_match}
\title{Label-Matched Parameter Comparison}
\description{
  Finds the permutation of fitted component labels that minimizes
  MSE between fitted and true means. Handles the label-switching
  invariance of mixture models. Used in all paper simulation
  studies (Surgery S3, Fokoue 2024).
}
\usage{
label_match(mu_hat, mu_true)
}
\arguments{
  \item{mu_hat}{Numeric d x K matrix of fitted component means.}
  \item{mu_true}{Numeric d x K matrix of true component means.}
}
\value{
  A list with elements:
  \describe{
    \item{mse}{Label-matched MSE between fitted and true means.}
    \item{perm}{Best permutation as integer vector of length K.}
    \item{mu_matched}{Permuted fitted means aligned to truth.}
  }
}
\seealso{\code{\link{tamd}}, \code{\link{simulate_gmm}}}
\examples{
## True means
mu_true <- matrix(c(-3, 0,  0, 0,  3, 0), nrow = 2)

## Fitted means in wrong order (components 3, 1, 2)
mu_hat  <- mu_true[, c(3, 1, 2)]

res <- label_match(mu_hat, mu_true)
cat("MSE after label matching:", round(res$mse, 10), "\n")
cat("Best permutation:", res$perm, "\n")
}
