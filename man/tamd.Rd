\name{tamd}
\alias{tamd}
\title{Fit a Gaussian Mixture Model via TAMD}
\description{
  The Transcendental Algorithm for Mixtures of Distributions
  (TAMD) fits a K-component Gaussian mixture model via penalized
  likelihood maximization. Analytic barrier terms built from the
  Hellinger affinity between components prevent coalescence and
  weight degeneracy.

  This work is dedicated to the memory of Professor D.M.
  Titterington (1945--2023), University of Glasgow.
}
\usage{
tamd(X, K,
     lambda_n   = NULL,
     lambda_wt  = 0.01,
     lambda_sc  = 0.0,
     max_iter   = 200,
     tol        = 1e-6,
     init       = c("kmeans", "random", "user"),
     theta_init = NULL,
     n_restarts = 1L,
     seed       = 42L,
     verbose    = FALSE)
}
\arguments{
  \item{X}{Numeric matrix of shape n x d. Rows are observations.}
  \item{K}{Integer. Number of mixture components.}
  \item{lambda_n}{Numeric. Penalty strength. Default:
    \code{sqrt(log(n)/n)} as prescribed by Theorem C.}
  \item{lambda_wt}{Numeric >= 0. Weight barrier coefficient.
    Default 0.01.}
  \item{lambda_sc}{Numeric >= 0. Scale barrier coefficient.
    Default 0.}
  \item{max_iter}{Integer. Maximum EM iterations. Default 200.}
  \item{tol}{Numeric. Convergence tolerance on objective
    improvement. Default 1e-6.}
  \item{init}{Character. Initialization method: \code{"kmeans"}
    (default), \code{"random"}, or \code{"user"}.}
  \item{theta_init}{List. User-supplied initial parameters when
    \code{init = "user"}. Must contain \code{pi} (length-K),
    \code{mu} (d x K matrix), \code{Sigma} (d x d x K array).}
  \item{n_restarts}{Integer. Number of random restarts. The run
    with the highest objective is returned. Default 1.}
  \item{seed}{Integer. Random seed for reproducibility. Default 42.}
  \item{verbose}{Logical. Print iteration progress. Default FALSE.}
}
\value{
  An object of class \code{"tamd"}, a list containing:
  \describe{
    \item{\code{theta}}{Fitted parameters: list with \code{pi}
      (mixing weights), \code{mu} (d x K mean matrix),
      \code{Sigma} (d x d x K covariance array).}
    \item{\code{loglik}}{Final normalized log-likelihood.}
    \item{\code{objective}}{Final TAMD penalized objective value.}
    \item{\code{affinities}}{K x K matrix of pairwise Hellinger
      affinities at convergence.}
    \item{\code{rho}}{Regularity index rho in (0,1). Values above
      0.90 indicate reliable, well-separated components. See
      \code{\link{regularity_index}} and the Titterington Theorem.}
    \item{\code{tac}}{TAC criterion value (lower is better).
      Use \code{\link{tamd_select}} for automated K selection.}
    \item{\code{tic}}{TIC criterion value (lower is better).}
    \item{\code{bic}}{BIC value for comparison with TAC.}
    \item{\code{aic}}{AIC value for comparison.}
    \item{\code{history}}{Numeric vector of objective values
      per iteration. Useful for convergence diagnostics.}
    \item{\code{converged}}{Logical. TRUE if convergence
      criterion was met within max_iter iterations.}
    \item{\code{n_iter}}{Number of iterations run.}
    \item{\code{K}, \code{n}, \code{d}}{Problem dimensions.}
    \item{\code{lambda_n}}{Penalty strength actually used.}
  }
}
\details{
  TAMD maximizes the penalized objective:
  \deqn{
    \hat\theta_n = \arg\max_\theta
    \frac{1}{n}\sum_{i=1}^n \log p_\theta(X_i)
    - \lambda_n \mathcal{R}_T(\theta)
  }
  where the transcendental regularizer is
  \deqn{
    \mathcal{R}_T(\theta) =
    \sum_{k < j} -\log(1 - \mathsf{A}_{kj})
    - \lambda_{wt} \sum_k \log\pi_k
  }
  and \eqn{\mathsf{A}_{kj}} is the Hellinger affinity between
  components k and j. The barrier diverges precisely when
  components coalesce (Theorem A) and its gradient is transverse
  to the singular locus with repulsion law
  \eqn{\|\nabla\mathcal{R}_T\| \ge C_0/d(\theta, \mathcal{S}_K)}
  (Theorem B). The estimator is confined to a compact regular
  stratum with a positive-definite penalized Hessian (Theorem C).

  The penalty schedule lambda_n -> 0 ensures asymptotic
  efficiency: as n grows, TAMD recovers the Cramer-Rao bound.

  Use \code{\link{tamd_select}} to automatically choose K via
  the TAC criterion (Theorem E).
}
\references{
Fokoue, E. (2024). The Transcendental Algorithm for Mixtures of
Distributions. \emph{Annals of Statistics}, submitted.

Titterington, D.M., Smith, A.F.M., and Makov, U.E. (1985).
\emph{Statistical Analysis of Finite Mixture Distributions}.
Wiley.

Watanabe, S. (2009). \emph{Algebraic Geometry and Statistical
Learning Theory}. Cambridge University Press.
}
\seealso{
\code{\link{tamd_select}}, \code{\link{regularity_index}},
\code{\link{compute_tac}}, \code{\link{simulate_gmm}},
\code{\link{plot.tamd}}, \code{\link{print.tamd}},
\code{\link{hellinger_affinity}},
\code{\link{separation_gradient_mean}}
}
\examples{
## ----------------------------------------------------------
## Example 1: Basic fit --- two well-separated Gaussians
## ----------------------------------------------------------
set.seed(42)
X <- simulate_gmm(
  n     = 300,
  K     = 2,
  pi    = c(0.4, 0.6),
  mu    = matrix(c(-3, 0, 3, 0), nrow = 2),
  Sigma = array(rep(diag(2), 2), dim = c(2, 2, 2))
)
fit <- tamd(X, K = 2, seed = 42)
print(fit)

## ----------------------------------------------------------
## Example 2: Inspect the regularity index and criteria
## ----------------------------------------------------------
cat("Regularity index rho =", round(fit$rho, 4), "\n")
cat("TAC =", round(fit$tac, 2), "\n")
cat("BIC =", round(fit$bic, 2), "\n")
cat("TAC < BIC:", fit$tac < fit$bic, "\n")

## ----------------------------------------------------------
## Example 3: Automated model selection via TAC
## ----------------------------------------------------------
sel <- tamd_select(X, K_min = 1, K_max = 5, seed = 42)
cat("TAC selects K =", sel$K_hat, "\n")
print(sel$table)

## ----------------------------------------------------------
## Example 4: Three-component mixture in 2D
## ----------------------------------------------------------
set.seed(7)
X3 <- simulate_gmm(
  n     = 500,
  K     = 3,
  pi    = c(0.3, 0.4, 0.3),
  mu    = matrix(c(-4, 0,  0, 0,  4, 0), nrow = 2),
  Sigma = array(rep(diag(2), 3), dim = c(2, 2, 3))
)
fit3 <- tamd(X3, K = 3, seed = 7)
plot(fit3, X = X3)

## ----------------------------------------------------------
## Example 5: Univariate mixture (well-separated for reliability)
## ----------------------------------------------------------
\donttest{
set.seed(99)
X1 <- simulate_gmm(
  n     = 500,
  K     = 2,
  pi    = c(0.5, 0.5),
  mu    = matrix(c(-3, 3), nrow = 1),
  Sigma = array(rep(matrix(1), 2), dim = c(1, 1, 2))
)
fit1 <- tamd(X1, K = 2, lambda_n = 0.05, seed = 99)
plot(fit1, X = X1, which = "fit")
}

## ----------------------------------------------------------
## Example 6: Real data --- Old Faithful
## ----------------------------------------------------------
data("faithful")
X_f <- scale(faithful)
sel_f <- tamd_select(X_f, K_min = 1, K_max = 5, seed = 42)
cat("Old Faithful: TAC selects K =", sel_f$K_hat, "\n")
plot(sel_f$fit, X = X_f, which = "fit")
}
