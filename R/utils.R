## ============================================================
## Internal utilities for TAMD
## Not exported. Called by tamd() and helpers.
## ============================================================

## --- Initialization ---

.initialize_tamd <- function(X, K, d, method,
                               theta_init, seed) {
  n <- nrow(X)
  set.seed(seed)

  if (method == "user") {
    if (is.null(theta_init))
      stop("theta_init must be supplied when init = 'user'.")
    .validate_theta(theta_init, K, d)
    return(theta_init)
  }

  if (method == "kmeans") {
    ## For d=1, ensure X is a proper matrix for kmeans
    X_km <- if (ncol(X) == 1L) X else X
    km   <- stats::kmeans(X_km, centers = K,
                           nstart = 10, iter.max = 100)
    labs <- km$cluster
    pi_  <- tabulate(labs, nbins = K) / n
    pi_  <- pmax(pi_, 1e-4)
    pi_  <- pi_ / sum(pi_)
    ## Ensure mu_ is always d x K matrix, even for d=1
    mu_  <- matrix(t(km$centers), nrow = d, ncol = K)

    ## Global covariance as fallback for thin clusters
    S_global <- tryCatch(
      if (n > d + 1L) stats::cov(X) else diag(d),
      error = function(e) diag(d))
    if (anyNA(S_global)) S_global <- diag(d)
    S_global <- .make_pd(S_global)

    Sig_ <- array(0, c(d, d, K))
    for (k in seq_len(K)) {
      Xk <- X[labs == k, , drop = FALSE]
      Sk <- tryCatch({
        if (nrow(Xk) > d + 1L) {
          sc <- stats::cov(Xk)
          if (anyNA(sc)) S_global else sc
        } else S_global
      }, error = function(e) S_global)
      Sig_[,, k] <- .make_pd(Sk)
    }

    ## Safe scalar jitter: one sd for all components
    ## Avoids diag() issues for d=1 and NA covariances
    avg_var <- mean(sapply(seq_len(K), function(k)
      mean(abs(diag(as.matrix(Sig_[,, k]))))))
    avg_var <- max(avg_var, 1e-6)
    jitter_sd <- 0.05 * sqrt(avg_var)
    for (k in seq_len(K))
      mu_[, k] <- mu_[, k] + stats::rnorm(d, sd = jitter_sd)
  } else {
    ## Random initialization
    pi_ <- rep(1/K, K)
    idx <- sample(n, K, replace = FALSE)
    mu_ <- t(X[idx, , drop = FALSE])   # d x K
    S_  <- stats::cov(X)
    Sig_ <- array(0, c(d, d, K))
    for (k in seq_len(K))
      Sig_[,, k] <- S_ + diag(runif(d, 0.5, 1.5))
  }

  list(pi = pi_, mu = mu_, Sigma = Sig_)
}

.validate_theta <- function(theta, K, d) {
  if (!all(c("pi", "mu", "Sigma") %in% names(theta)))
    stop("theta_init must have components: pi, mu, Sigma.")
  if (length(theta$pi) != K)
    stop("length(theta_init$pi) must equal K.")
  if (!all(dim(theta$mu) == c(d, K)))
    stop("dim(theta_init$mu) must be c(d, K).")
  if (!all(dim(theta$Sigma) == c(d, d, K)))
    stop("dim(theta_init$Sigma) must be c(d, d, K).")
}

## --- E-step ---

.responsibilities <- function(X, theta) {
  n <- nrow(X)
  K <- length(theta$pi)
  d <- ncol(X)
  log_r <- matrix(0, n, K)

  for (k in seq_len(K)) {
    sig_k <- if (d == 1L)
      matrix(theta$Sigma[,, k], 1L, 1L)
    else
      theta$Sigma[,, k]
    log_r[, k] <- log(theta$pi[k]) +
      mvtnorm::dmvnorm(X,
                        mean  = theta$mu[, k],
                        sigma = sig_k,
                        log   = TRUE)
  }

  ## Log-sum-exp for numerical stability
  log_row_max <- apply(log_r, 1, max)
  log_r_shift <- log_r - log_row_max
  r_unnorm    <- exp(log_r_shift)
  row_sums    <- rowSums(r_unnorm)
  r_unnorm / row_sums
}

## --- Sufficient statistics ---

.weighted_means <- function(X, R, Nk) {
  d <- ncol(X)
  K <- ncol(R)
  mu <- matrix(0, d, K)
  for (k in seq_len(K)) {
    if (Nk[k] > 0)
      mu[, k] <- colSums(R[, k] * X) / Nk[k]
    else
      mu[, k] <- colMeans(X)
  }
  mu
}

.weighted_covs <- function(X, R, Nk, xbar) {
  n <- nrow(X)
  d <- ncol(X)
  K <- ncol(R)
  S <- array(0, c(d, d, K))
  for (k in seq_len(K)) {
    Xc <- X - rep(xbar[, k], each = n)
    Sk <- t(Xc) %*% (R[, k] * Xc)
    if (Nk[k] > d)
      S[,, k] <- Sk / Nk[k]
    else
      S[,, k] <- diag(d)
    S[,, k] <- .make_pd(S[,, k])
  }
  S
}

## --- Simplex projection (Surgery S4) ---

.project_simplex <- function(v, eps0 = 1e-8) {
  ## Project onto {pi >= eps0*1, sum(pi) = 1}
  ## via sort-and-threshold (Michelot 1986)
  K    <- length(v)
  v    <- pmax(v, eps0)
  v_s  <- sort(v, decreasing = TRUE)
  cssv <- cumsum(v_s)
  rho  <- max(which(v_s - (cssv - 1) / seq_len(K) > 0))
  theta <- (cssv[rho] - 1) / rho
  pi_  <- pmax(v - theta, eps0)
  pi_ / sum(pi_)
}

## --- Objective and barrier ---

.tamd_objective <- function(X, theta, lambda_n,
                              lambda_wt, lambda_sc) {
  .loglik(X, theta) - lambda_n * .barrier(theta,
                                            lambda_wt,
                                            lambda_sc)
}

.loglik <- function(X, theta) {
  n <- nrow(X)
  K <- length(theta$pi)
  lp <- matrix(0, n, K)
  d_loc <- nrow(theta$mu)
  for (k in seq_len(K)) {
    sig_k <- if (d_loc == 1L)
      matrix(theta$Sigma[,, k], 1L, 1L)
    else
      theta$Sigma[,, k]
    lp[, k] <- log(theta$pi[k]) +
      mvtnorm::dmvnorm(X,
                        mean  = theta$mu[, k],
                        sigma = sig_k,
                        log   = TRUE)
  }
  ## log-sum-exp
  lmax <- apply(lp, 1, max)
  mean(lmax + log(rowSums(exp(lp - lmax))))
}

.barrier <- function(theta, lambda_wt, lambda_sc) {
  K  <- length(theta$pi)
  d  <- nrow(theta$mu)
  A  <- hellinger_affinity_matrix(theta$mu, theta$Sigma)
  b  <- 0

  ## Separation barrier
  for (i in seq_len(K)) {
    for (j in seq_len(i - 1L)) {
      u <- 1 - A[i, j]
      if (u > 1e-12) b <- b - log(u)
      else           b <- b + 30   # large finite value
    }
  }

  ## Weight barrier
  b <- b - lambda_wt * sum(log(pmax(theta$pi, 1e-12)))

  ## Scale barrier (log-determinant)
  if (lambda_sc > 0) {
    for (k in seq_len(K)) {
      chol_k <- tryCatch(chol(theta$Sigma[,, k]),
                          error = function(e) NULL)
      if (!is.null(chol_k))
        b <- b + lambda_sc *
             sum(log(diag(chol_k)))
    }
  }
  b
}

## --- Backtracking line search ---

.backtrack <- function(X, theta_old, theta_new,
                        lambda_n, lambda_wt, lambda_sc,
                        obj_old,
                        alpha = 0.5, max_bt = 20) {
  a <- 1.0
  for (i in seq_len(max_bt)) {
    a <- a * alpha
    theta_try <- .interpolate(theta_old, theta_new, a)
    obj_try   <- .tamd_objective(X, theta_try,
                                   lambda_n, lambda_wt,
                                   lambda_sc)
    if (obj_try >= obj_old - 1e-10)
      return(theta_try)
  }
  theta_old   # fall back to old if no improvement
}

.interpolate <- function(t_old, t_new, a) {
  K <- length(t_old$pi)
  list(
    pi    = (1 - a) * t_old$pi + a * t_new$pi,
    mu    = (1 - a) * t_old$mu + a * t_new$mu,
    Sigma = (1 - a) * t_old$Sigma + a * t_new$Sigma
  )
}

## --- Positive definite correction ---

.make_pd <- function(S, eps = 1e-6) {
  S   <- 0.5 * (S + t(S))   # symmetrize
  eig <- tryCatch(eigen(S, symmetric = TRUE),
                   error = function(e) NULL)
  if (is.null(eig)) return(diag(ncol(S)))
  vals <- pmax(eig$values, eps)
  eig$vectors %*% diag(vals, nrow = length(vals)) %*%
    t(eig$vectors)
}

## --- Covariance update ---
## (symmetric Cholesky-stabilized M-step)

.update_cov <- function(Sk, Sigma_k, G_k, lambda_n) {
  d  <- ncol(Sk)
  Hk <- Sigma_k %*% G_k %*% Sigma_k
  Hk <- 0.5 * (Hk + t(Hk))
  Snew <- Sk + lambda_n * Hk
  .make_pd(Snew)
}
