## ============================================================
## Unit tests for the tamd package
## Run with: devtools::test() or testthat::test_dir("tests")
## ============================================================

test_that("hellinger_affinity is in [0,1]", {
  A <- hellinger_affinity(c(0,0), diag(2), c(3,3), diag(2))
  expect_gte(A, 0)
  expect_lte(A, 1)
})

test_that("hellinger_affinity = 1 for identical components", {
  mu  <- c(1.5, -0.5)
  Sig <- matrix(c(2,0.5,0.5,1), 2, 2)
  A   <- hellinger_affinity(mu, Sig, mu, Sig)
  expect_equal(A, 1, tolerance = 1e-6)
})

test_that("hellinger_affinity is symmetric", {
  A_ij <- hellinger_affinity(c(0,0), diag(2), c(2,1), diag(2))
  A_ji <- hellinger_affinity(c(2,1), diag(2), c(0,0), diag(2))
  expect_equal(A_ij, A_ji, tolerance = 1e-10)
})

test_that("hellinger_affinity_matrix has correct structure", {
  K  <- 3; d <- 2
  mu <- matrix(c(-2,0,0,0,2,0), nrow=d)
  Sg <- array(rep(diag(d), K), dim=c(d,d,K))
  A  <- hellinger_affinity_matrix(mu, Sg)
  expect_equal(dim(A), c(K, K))
  expect_true(isSymmetric(A))
  expect_equal(diag(A), rep(1, K))
  expect_true(all(A[upper.tri(A)] >= 0))
  expect_true(all(A[upper.tri(A)] <= 1))
})

test_that("regularity_index is in (0,1)", {
  K  <- 2; d <- 2
  A  <- matrix(c(1,0.3,0.3,1), 2, 2)
  rho <- regularity_index(A, d, K)
  expect_gte(rho, 0)
  expect_lte(rho, 1)
})

test_that("regularity_index near 1 for well-separated components", {
  K  <- 2; d <- 1
  A  <- matrix(c(1,0.001,0.001,1), 2, 2)
  rho <- regularity_index(A, d, K)
  expect_gte(rho, 0.95)
})

test_that("regularity_index lower for near-coalesced components", {
  K   <- 2; d <- 1
  A_good <- matrix(c(1,0.05,0.05,1), 2, 2)
  A_bad  <- matrix(c(1,0.80,0.80,1), 2, 2)
  rho_good <- regularity_index(A_good, d, K)
  rho_bad  <- regularity_index(A_bad,  d, K)
  expect_gt(rho_good, rho_bad)
})

test_that("simulate_gmm returns matrix of correct dimensions", {
  X <- simulate_gmm(
    n = 200, K = 2,
    pi    = c(0.5, 0.5),
    mu    = matrix(c(-2,0,2,0), nrow=2),
    Sigma = array(rep(diag(2),2), dim=c(2,2,2)),
    seed  = 1)
  expect_equal(dim(X), c(200L, 2L))
})

test_that("tamd returns object of class tamd", {
  set.seed(1)
  X   <- simulate_gmm(100, 2,
           pi=c(.5,.5), mu=matrix(c(-2,0,2,0),2),
           Sigma=array(rep(diag(2),2),c(2,2,2)))
  fit <- tamd(X, K=2, seed=1)
  expect_s3_class(fit, "tamd")
})

test_that("tamd output has required fields", {
  set.seed(1)
  X   <- simulate_gmm(100, 2,
           pi=c(.5,.5), mu=matrix(c(-2,0,2,0),2),
           Sigma=array(rep(diag(2),2),c(2,2,2)))
  fit <- tamd(X, K=2, seed=1)
  required <- c("theta","loglik","objective","affinities",
                "rho","tac","tic","bic","aic",
                "history","converged","n_iter","K","n","d")
  expect_true(all(required %in% names(fit)))
})

test_that("tamd weights sum to 1", {
  set.seed(2)
  X   <- simulate_gmm(150, 3,
           pi=rep(1/3,3),
           mu=matrix(c(-3,0,0,0,3,0),2),
           Sigma=array(rep(diag(2),3),c(2,2,3)))
  fit <- tamd(X, K=3, seed=2)
  expect_equal(sum(fit$theta$pi), 1, tolerance=1e-6)
})

test_that("tamd rho is in (0,1)", {
  set.seed(3)
  X   <- simulate_gmm(100, 2,
           pi=c(.5,.5), mu=matrix(c(-2,0,2,0),2),
           Sigma=array(rep(diag(2),2),c(2,2,2)))
  fit <- tamd(X, K=2, seed=3)
  expect_gte(fit$rho, 0)
  expect_lte(fit$rho, 1)
})

test_that("TAC < BIC for well-separated components", {
  ## TAC should be <= BIC (less penalty = better accuracy)
  set.seed(4)
  X   <- simulate_gmm(300, 2,
           pi=c(.5,.5), mu=matrix(c(-3,0,3,0),2),
           Sigma=array(rep(diag(2),2),c(2,2,2)))
  fit <- tamd(X, K=2, seed=4)
  ## TAC uses geometry-corrected p_eff <= d_theta
  expect_lte(fit$tac, fit$bic + 0.1)
})

test_that("TAMD objective is monotone non-decreasing", {
  set.seed(5)
  X   <- simulate_gmm(200, 3,
           pi=rep(1/3,3),
           mu=matrix(c(-3,0,0,0,3,0),2),
           Sigma=array(rep(diag(2),3),c(2,2,3)))
  fit <- tamd(X, K=3, seed=5)
  diffs <- diff(fit$history)
  expect_true(all(diffs >= -1e-4))  # allow tiny numerical noise
})

test_that("tamd converges for K=1", {
  set.seed(6)
  X   <- matrix(rnorm(200), 100, 2)
  fit <- tamd(X, K=1, seed=6)
  expect_equal(fit$K, 1L)
  expect_equal(fit$rho, 1.0)
})

test_that("tamd_select finds correct K for well-separated data", {
  set.seed(7)
  K_true <- 3
  X <- simulate_gmm(500, K_true,
         pi=rep(1/3,3),
         mu=matrix(c(-4,0,0,0,4,0),2),
         Sigma=array(rep(diag(2),3),c(2,2,3)))
  sel <- tamd_select(X, K_min=1, K_max=6, seed=7)
  expect_equal(sel$K_hat, K_true)
})

test_that("label_match finds correct permutation", {
  mu_true <- matrix(c(-2,0,0,0,2,0), nrow=2)
  ## Permuted version: component 3,1,2
  mu_hat  <- mu_true[, c(3,1,2)]
  res     <- label_match(mu_hat, mu_true)
  expect_lte(res$mse, 1e-10)
})

test_that("rlct_gaussian returns 3/4 for K=2, d=1", {
  expect_equal(rlct_gaussian(2, 1), 3/4)
})

test_that("separation gradient is non-zero for near-coalesced", {
  d <- 2; K <- 2
  ## Near-coalesced
  mu    <- matrix(c(0,0,0.1,0), nrow=d)
  Sigma <- array(rep(diag(d),K), dim=c(d,d,K))
  A     <- hellinger_affinity_matrix(mu, Sigma)
  G     <- separation_gradient_mean(mu, Sigma, A)
  ## Gradient should push components apart
  expect_gt(norm(G, "F"), 0)
  ## Component 1 gradient should point away from component 2
  expect_true(G[1,1] < 0 || G[1,2] > 0)
})
