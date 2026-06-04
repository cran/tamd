#' Print Method for tamd Objects
#'
#' @param x   A \code{tamd} object.
#' @param ... Ignored.
#' @export
print.tamd <- function(x, ...) {
  cat("\n=== TAMD: Transcendental Algorithm for Mixtures ===\n")
  cat(sprintf("  K = %d components  |  n = %d  |  d = %d\n",
              x$K, x$n, x$d))
  cat(sprintf("  lambda_n = %.5f\n", x$lambda_n))
  cat(sprintf("  Converged: %s (%d iterations)\n",
              x$converged, x$n_iter))
  cat("\n--- Fitted weights ---\n")
  cat(sprintf("  pi_k: %s\n",
              paste(round(x$theta$pi, 4), collapse = ", ")))
  cat("\n--- Information criteria ---\n")
  cat(sprintf("  TAC  = %.3f\n", x$tac))
  cat(sprintf("  BIC  = %.3f\n", x$bic))
  cat(sprintf("  AIC  = %.3f\n", x$aic))
  cat(sprintf("  Log-likelihood = %.4f\n", x$loglik))
  cat("\n--- Titterington Theorem diagnostics ---\n")
  cat(sprintf("  Regularity index rho = %.4f", x$rho))
  rho_msg <- if (x$rho > 0.90) {
    "  [RELIABLE: trust estimates and clustering]"
  } else if (x$rho > 0.70) {
    "  [MODERATE: verify K is appropriate]"
  } else {
    "  [CAUTION: near-singular, density estimation only]"
  }
  cat(rho_msg, "\n")
  cat("\n--- Hellinger affinities (off-diagonal) ---\n")
  A_up <- x$affinities[upper.tri(x$affinities)]
  cat(sprintf("  min = %.4f  |  max = %.4f\n",
              min(A_up), max(A_up)))
  cat(sprintf("  min separation Delta = %.4f\n",
              min(1 - A_up)))
  cat("===================================================\n\n")
  invisible(x)
}

#' Summary Method for tamd Objects
#'
#' @param object A \code{tamd} object.
#' @param ...    Ignored.
#' @export
summary.tamd <- function(object, ...) {
  cat("\n=== TAMD Summary ===\n\n")
  print(object)
  cat("--- Component parameters ---\n")
  for (k in seq_len(object$K)) {
    cat(sprintf("\nComponent %d  (pi = %.4f):\n",
                k, object$theta$pi[k]))
    cat("  Mean:  ",
        paste(round(object$theta$mu[, k], 4), collapse=" "),
        "\n")
    if (object$d == 1) {
      cat("  Sigma: ",
          round(object$theta$Sigma[1, 1, k], 4), "\n")
    } else {
      cat("  Sigma diagonal: ",
          paste(round(diag(object$theta$Sigma[,, k]), 4),
                collapse = " "), "\n")
    }
  }
  cat("\n--- Pairwise Hellinger affinities ---\n")
  K  <- object$K
  A  <- object$affinities
  for (i in seq_len(K)) {
    for (j in seq_len(i - 1L)) {
      cat(sprintf("  A(%d,%d) = %.4f  [sep = %.4f]\n",
                  i, j, A[i,j], 1 - A[i,j]))
    }
  }
  invisible(object)
}

#' Plot Method for tamd Objects
#'
#' @description
#' Plots the TAMD objective history and, for \eqn{d \leq 2},
#' the fitted mixture contours with the regularity index.
#'
#' @param x     A \code{tamd} object.
#' @param X     Optional numeric \eqn{n \times d} data matrix.
#'              If supplied and \eqn{d \leq 2}, scatter plot
#'              with mixture ellipses is added.
#' @param which Character. \code{"history"}, \code{"fit"}, or
#'              \code{"both"}. Default \code{"both"}.
#' @param ...   Ignored.
#'
#' @export
plot.tamd <- function(x, X = NULL,
                       which = c("both", "history", "fit"),
                       ...) {
  which <- match.arg(which)
  op    <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))

  show_hist <- which %in% c("both", "history")
  show_fit  <- which %in% c("both", "fit") &&
               !is.null(X) && ncol(X) <= 2

  n_panels <- show_hist + show_fit
  if (n_panels == 2) graphics::par(mfrow = c(1, 2))

  ## --- Objective history ---
  if (show_hist) {
    graphics::plot(
      x$history,
      type = "l", col = "#0F3460", lwd = 2,
      xlab = "Iteration", ylab = "TAMD Objective",
      main = sprintf("Convergence  (K=%d, rho=%.3f)",
                     x$K, x$rho)
    )
    graphics::abline(h = tail(x$history, 1),
                     col = "gray60", lty = 2)
  }

  ## --- Scatter + ellipses (d <= 2) ---
  if (show_fit && !is.null(X)) {
    X <- as.matrix(X)
    if (ncol(X) == 1) {
      ## Univariate: density plot
      dens_x <- seq(min(X) - 2, max(X) + 2, length = 300)
      dens_y <- numeric(300)
      for (k in seq_len(x$K)) {
        dens_y <- dens_y +
          x$theta$pi[k] *
          stats::dnorm(dens_x,
                        mean = x$theta$mu[1, k],
                        sd   = sqrt(x$theta$Sigma[1,1,k]))
      }
      graphics::hist(X, probability = TRUE,
                     col = "gray90", border = "white",
                     main = sprintf("Fitted K=%d mixture", x$K),
                     xlab = "x")
      graphics::lines(dens_x, dens_y,
                      col = "#0F3460", lwd = 2)
    } else {
      ## Bivariate: scatter + ellipses
      cols <- grDevices::hcl.colors(x$K, palette = "Dark 3")
      graphics::plot(X[, 1], X[, 2],
                     pch = 16, cex = 0.4, col = "gray70",
                     xlab = "X1", ylab = "X2",
                     main = sprintf("TAMD K=%d  rho=%.3f",
                                    x$K, x$rho))
      for (k in seq_len(x$K)) {
        .draw_ellipse(x$theta$mu[, k],
                       x$theta$Sigma[,, k],
                       col = cols[k], lwd = 2)
        graphics::points(x$theta$mu[1, k],
                         x$theta$mu[2, k],
                         pch = 4, cex = 1.5,
                         col = cols[k], lwd = 2)
      }
      ## Regularity legend
      graphics::legend("topright",
                       legend = sprintf("rho = %.3f", x$rho),
                       bty = "n", cex = 0.9)
    }
  }

  invisible(x)
}

## Internal: draw 95% ellipse for bivariate Gaussian
.draw_ellipse <- function(mu, Sigma, level = 0.95,
                           n_pts = 100, ...) {
  th    <- seq(0, 2 * pi, length = n_pts)
  circ  <- rbind(cos(th), sin(th))
  chol_S <- tryCatch(chol(Sigma), error = function(e) NULL)
  if (is.null(chol_S)) return(invisible(NULL))
  r     <- sqrt(stats::qchisq(level, df = 2))
  ell   <- t(r * t(chol_S) %*% circ + mu)
  graphics::lines(ell[, 1], ell[, 2], ...)
}

#' Simulate Data from a Gaussian Mixture Model
#'
#' @description
#' Generates \eqn{n} i.i.d.\ observations from a
#' \eqn{K}-component Gaussian mixture.
#'
#' @param n     Integer. Number of observations.
#' @param K     Integer. Number of components.
#' @param pi    Numeric vector of length \eqn{K}. Mixing weights.
#' @param mu    Numeric \eqn{d \times K} matrix of means.
#' @param Sigma Numeric \eqn{d \times d \times K} array of
#'              covariances.
#' @param seed  Integer. Random seed.
#'
#' @return Numeric \eqn{n \times d} matrix.
#'
#' @examples
#' X <- simulate_gmm(
#'   n = 500, K = 3,
#'   pi    = c(0.3, 0.4, 0.3),
#'   mu    = matrix(c(-3,0, 0,0, 3,0), nrow=2),
#'   Sigma = array(rep(diag(2), 3), dim=c(2,2,3)),
#'   seed  = 42)
#' dim(X)  # 500 x 2
#'
#' @export
simulate_gmm <- function(n, K, pi, mu, Sigma, seed = 42L) {
  set.seed(seed)
  d     <- nrow(mu)
  pi    <- pi / sum(pi)
  comps <- sample(K, n, replace = TRUE, prob = pi)
  X     <- matrix(0, n, d)
  for (k in seq_len(K)) {
    idx <- which(comps == k)
    if (length(idx) > 0)
      X[idx, ] <- MASS::mvrnorm(
        n     = length(idx),
        mu    = mu[, k],
        Sigma = Sigma[,, k]
      )
  }
  X
}

#' Label-Matched Parameter Comparison
#'
#' @description
#' Finds the permutation of fitted component labels that
#' minimizes the mean squared error between fitted and true
#' component means, then returns matched MSE.
#'
#' @param mu_hat  Numeric \eqn{d \times K} matrix. Fitted means.
#' @param mu_true Numeric \eqn{d \times K} matrix. True means.
#'
#' @return List with:
#'   \describe{
#'     \item{\code{mse}}{Label-matched MSE.}
#'     \item{\code{perm}}{Best permutation (integer vector).}
#'     \item{\code{mu_matched}}{Permuted fitted means.}
#'   }
#'
#' @export
label_match <- function(mu_hat, mu_true) {
  K    <- ncol(mu_hat)
  perms <- .permutations(K)
  best_mse  <- Inf
  best_perm <- seq_len(K)

  for (i in seq_len(nrow(perms))) {
    perm <- perms[i, ]
    mse  <- mean((mu_hat[, perm] - mu_true)^2)
    if (mse < best_mse) {
      best_mse  <- mse
      best_perm <- perm
    }
  }

  list(
    mse        = best_mse,
    perm       = best_perm,
    mu_matched = mu_hat[, best_perm]
  )
}

## Internal: enumerate permutations of 1:K
.permutations <- function(K) {
  if (K == 1L) return(matrix(1L, 1, 1))
  p <- .permutations(K - 1L)
  do.call(rbind, lapply(seq_len(K), function(i) {
    cbind(i, p + (p >= i))
  }))
}
