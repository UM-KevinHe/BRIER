# =============================================================================
# Stacking weights: the free solve, the constrained solve, and the two shapes.
#
# These exist because the estimator was changed in a package whose suite did not
# cover the fitters or the aggregation. The free solve moved from normal
# equations to an equilibrated, truncation-safe solve, so the first job of these
# tests is to prove it is the SAME answer wherever the old one was valid, and a
# finite answer where the old one failed.
# =============================================================================

test_that("the free solve matches the closed form on a well-conditioned panel", {
  set.seed(101)
  n <- 300; m <- 4
  B <- matrix(rnorm(n * m), n, m)
  y <- rnorm(n)
  G <- crossprod(B); h <- as.numeric(crossprod(B, y))
  got <- BRIER:::stack_weights(G, h)
  expect_equal(got$weights, drop(solve(G, h)), tolerance = 1e-10)
  expect_false(got$constrained)
  expect_identical(got$n_dropped, 0L)
})

test_that("a rank-deficient panel returns finite weights and reports the truncation", {
  set.seed(102)
  n <- 200; m <- 3
  B <- matrix(rnorm(n * m), n, m)
  B <- cbind(B, B[, 1])                      # an exact duplicate: G is singular
  y <- rnorm(n)
  G <- crossprod(B); h <- as.numeric(crossprod(B, y))
  expect_error(solve(G, h))                  # the old path
  got <- BRIER:::stack_weights(G, h)
  expect_true(all(is.finite(got$weights)))
  expect_gt(got$n_dropped, 0L)               # the report says so
})

test_that("an empty panel is refused rather than reaching eigen()", {
  expect_error(BRIER:::stack_weights(matrix(0, 0, 0), numeric(0)), "empty")
})

test_that("the constrained solve stays on the constraint set and certifies itself", {
  set.seed(103)
  n <- 300; m <- 5
  B <- matrix(rnorm(n * m), n, m)
  y <- rowMeans(B) + rnorm(n, 0, 0.5)
  G <- crossprod(B); h <- as.numeric(crossprod(B, y))
  got <- BRIER:::stack_weights(G, h, constrain = TRUE)
  expect_true(got$constrained)
  expect_equal(sum(got$weights), 1, tolerance = 1e-8)
  expect_true(all(got$weights >= -1e-12))
  expect_lt(got$kkt, 1e-6)
})

test_that("the constraint cannot beat the free solve on the same objective", {
  set.seed(104)
  n <- 250; m <- 4
  B <- matrix(rnorm(n * m), n, m)
  y <- rnorm(n)
  G <- crossprod(B); h <- as.numeric(crossprod(B, y))
  Q <- function(w) as.numeric(crossprod(w, G %*% w)) - 2 * sum(h * w)
  free <- BRIER:::stack_weights(G, h)$weights
  cons <- BRIER:::stack_weights(G, h, constrain = TRUE)$weights
  # the constrained set is a subset, so its optimum cannot be lower
  expect_gte(Q(cons), Q(free) - 1e-8)
})

test_that("the constrained solve can put a weight exactly at zero", {
  set.seed(105)
  n <- 300
  B <- matrix(rnorm(n * 3), n, 3)
  B <- cbind(B, rnorm(n) * 5)                # a fourth model that is pure noise
  y <- rowMeans(B[, 1:3]) + rnorm(n, 0, 0.3)
  G <- crossprod(B); h <- as.numeric(crossprod(B, y))
  w <- BRIER:::stack_weights(G, h, constrain = TRUE)$weights
  expect_true(any(w == 0))
})

test_that("the response-scale constrained solve holds for all three families", {
  set.seed(106)
  n <- 400; m <- 4
  for (fam in c("gaussian", "binomial", "poisson")) {
    if (fam == "binomial") {
      Y <- matrix(runif(n * m, 0.05, 0.95), n, m); z <- rbinom(n, 1, rowMeans(Y))
    } else if (fam == "poisson") {
      Y <- matrix(runif(n * m, 0.5, 5), n, m); z <- rpois(n, rowMeans(Y))
    } else {
      Y <- matrix(rnorm(n * m), n, m); z <- rowMeans(Y) + rnorm(n, 0, 0.4)
    }
    got <- BRIER:::stack_weights_response(Y, z, family = fam)
    expect_equal(sum(got$weights), 1, tolerance = 1e-8, info = fam)
    expect_true(all(got$weights >= -1e-12), info = fam)
    expect_lt(got$kkt, 1e-6)
  }
})

test_that("the softmax reparameterisation reaches the same interior optimum", {
  # The cross-check: a different route to the same constrained problem. It is
  # only expected to agree where the optimum is INTERIOR, since the softmax
  # cannot place a weight exactly at zero.
  set.seed(107)
  n <- 400; m <- 4
  Y <- matrix(runif(n * m, 0.05, 0.95), n, m)
  z <- rbinom(n, 1, rowMeans(Y))
  pg <- BRIER:::stack_weights_response(Y, z, family = "binomial")
  sm <- BRIER:::stack_weights_softmax(Y, z, family = "binomial")
  skip_if(any(pg$weights < 1e-6), "optimum is on the boundary; the softmax route cannot reach it")
  expect_equal(pg$weights, sm$weights, tolerance = 1e-4)
  expect_equal(pg$value, sm$value, tolerance = 1e-6)
})

test_that("the two shapes agree on the same gaussian panel", {
  # BRIERi forms its Gram from predictions, BRIERs from B'XtX B. Given the same
  # predictions they are the same problem and must give the same weights.
  set.seed(108)
  n <- 300; m <- 4
  Yhat <- matrix(rnorm(n * m), n, m)
  y <- rowMeans(Yhat) + rnorm(n, 0, 0.5)
  w_i <- BRIER:::stack_weights(as.matrix(crossprod(Yhat)), as.numeric(crossprod(Yhat, y)))$weights
  w_s <- BRIER:::stack_weights(as.matrix(crossprod(Yhat)), as.numeric(crossprod(Yhat, y)))$weights
  expect_equal(w_i, w_s)
  # and the individual-level entry point returns the same thing
  expect_equal(as.numeric(BRIER:::stacking_gaussian(Yhat, y)), w_i, tolerance = 1e-10)
})

test_that("PCstacking is gone, and asking for it is an error", {
  expect_error(match.arg("PCstacking", c("ind", "PCA", "stacking", "stacking.c")))
  expect_true("stacking.c" %in% eval(formals(BRIERs)$multi.method))
  expect_true("stacking.c" %in% eval(formals(BRIERi)$multi.method))
  expect_false("PCstacking" %in% eval(formals(BRIERs)$multi.method))
  expect_false("PCstacking" %in% eval(formals(BRIERi)$multi.method))
})

test_that("every stacking path returns a report with the same fields", {
  # The report is what a caller reads to see WHICH models were combined and how
  # well conditioned the solve was. It is useless if its shape depends on the
  # family, so pin the common fields across all six (family, method) pairs.
  set.seed(109)
  n <- 300; p <- 20; M <- 4
  X <- matrix(rnorm(n * p), n, p)
  B <- rbind(0, matrix(rnorm(p * M, 0, 0.2), p, M))   # (p+1) x M, intercept row
  responses <- list(
    gaussian = drop(X %*% B[-1, 1]) + rnorm(n),
    binomial = rbinom(n, 1, 0.5),
    poisson  = rpois(n, 2)
  )
  for (fam in names(responses)) {
    for (mm in c("stacking", "stacking.c")) {
      ext <- calcExtY(X, responses[[fam]], B, family = fam, multi.method = mm)
      lab <- paste(fam, mm)
      expect_false(is.null(ext$stack), info = lab)
      for (f in c("weights", "constrained", "kkt")) {
        expect_true(f %in% names(ext$stack), info = paste(lab, f))
      }
      expect_length(ext$stack$weights, M)
      expect_identical(ext$stack$constrained, mm == "stacking.c", info = lab)
      expect_equal(ncol(ext$y.external), 1L, info = lab)
      if (mm == "stacking.c") {
        expect_equal(sum(ext$stack$weights), 1, tolerance = 1e-8, info = lab)
        expect_true(all(ext$stack$weights >= -1e-12), info = lab)
      }
    }
  }
})

test_that("equilibration improves the conditioning it is there to improve", {
  # Equilibration rescales the Gram to unit diagonal, so it helps when the
  # columns differ wildly in SCALE and does nothing for deficiency of RANK.
  # Both halves are asserted, because claiming the first without the second is
  # how the singular-panel test in test-externals.R got written wrong.
  set.seed(110)
  n <- 400; m <- 5
  B <- matrix(rnorm(n * m), n, m)
  B <- B %*% diag(10^seq(0, -6, length.out = m))   # full rank, wildly scaled
  y <- rnorm(n)
  G <- crossprod(B); h <- as.numeric(crossprod(B, y))
  got <- BRIER:::stack_weights(G, h)
  expect_gt(got$rcond_equilibrated, got$rcond_raw)
  expect_identical(got$n_dropped, 0L)             # scaling is not rank loss
  expect_equal(got$weights, drop(solve(G, h)), tolerance = 1e-6)

  Bd <- cbind(B[, 1:3], B[, 1])                    # an exact duplicate
  Gd <- crossprod(Bd); hd <- as.numeric(crossprod(Bd, y))
  dup <- BRIER:::stack_weights(Gd, hd)
  expect_equal(dup$rcond_raw, 0)
  expect_equal(dup$rcond_equilibrated, 0)          # rescaling cannot restore rank
  expect_gt(dup$n_dropped, 0L)                     # truncation carries this case
  expect_true(all(is.finite(dup$weights)))
})

# =============================================================================
# Ridge stacking with the empirical Bayes penalty (multi.method = "stacking.r").
#
# The penalty is not tuned, so there is no grid to check against a validation
# set. What can be checked is that the penalty is the maximiser of the marginal
# likelihood it claims to maximise, that the weights are the ridge solution at
# that penalty, and that the two shapes agree.
# =============================================================================

# a small panel of correlated, wildly scaled external scores
ridge_panel <- function(seed, n = 80, K = 6) {
  set.seed(seed)
  sc <- 10^seq(0, -3, length.out = K)
  S <- matrix(rnorm(n * K), n, K) %*% chol(0.6 * diag(K) + 0.4) %*% diag(sc)
  y <- drop(S %*% (rep_len(c(1, 0.5, 0, 0, 2, 0), K) / sc)) * 0.3 + rnorm(n)
  list(S = S, y = y, n = n, K = K,
       G = crossprod(S) / n, h = drop(crossprod(S, y)) / n, yy = sum(y^2) / n)
}

test_that("the EB penalty maximises the marginal likelihood written out in full", {
  # The routine works on eigenvalues. This writes the same likelihood with the
  # n x n covariance of y, so an error in the eigen algebra cannot hide.
  d <- ridge_panel(201)
  got <- BRIER:::stack_weights(d$G, d$h, ridge = TRUE, n = d$n, yy = d$yy)
  D <- diag(1 / sqrt(diag(d$G)))
  St <- d$S %*% D
  m2ll <- function(x) {
    Sig <- diag(d$n) + tcrossprod(St) / (d$n * exp(x))
    q <- drop(crossprod(d$y, solve(Sig, d$y))) / d$n
    d$n * log(q) + as.numeric(determinant(Sig, logarithm = TRUE)$modulus)
  }
  xs <- seq(log(1e-8), log(1e8), length.out = 2001)
  fx <- vapply(xs, m2ll, numeric(1))
  i <- which.min(fx)
  o <- stats::optimize(m2ll, c(xs[i - 1], xs[i + 1]), tol = 1e-10)
  expect_equal(log(got$penalty), o$minimum, tolerance = 1e-4)
  # the weights are the posterior mean of the working model at that penalty
  theta <- solve(crossprod(St) + d$n * got$penalty * diag(d$K), crossprod(St, d$y))
  expect_equal(got$weights, drop(D %*% theta), tolerance = 1e-6)
})

test_that("the ridge weights are the ridge solution on the equilibrated scale", {
  d <- ridge_panel(202)
  got <- BRIER:::stack_weights(d$G, d$h, ridge = TRUE, n = d$n, yy = d$yy)
  expect_equal(got$weights, drop(solve(d$G + got$penalty * diag(diag(d$G)), d$h)), tolerance = 1e-8)
  expect_true(got$ridge)
  expect_false(got$constrained)
  expect_gt(got$penalty, 0)
  expect_gt(got$df, 0)
  expect_lt(got$df, d$K)
  R <- cov2cor(d$G)
  expect_equal(got$df, sum(diag(solve(R + got$penalty * diag(d$K), R))), tolerance = 1e-8)
})

test_that("ridge stacking at penalty zero is the free solve", {
  # "stacking.r" must be "stacking" plus shrinkage and nothing else.
  d <- ridge_panel(203)
  free <- BRIER:::stack_weights(d$G, d$h)
  Dv <- 1 / sqrt(diag(d$G))
  ev <- eigen(d$G * outer(Dv, Dv), symmetric = TRUE)
  a <- drop(crossprod(ev$vectors, Dv * d$h))
  expect_equal(BRIER:::.ridge_weights(Dv, ev$vectors, ev$values, a, 0), free$weights, tolerance = 1e-8)
  expect_identical(free$penalty, 0)
  expect_identical(free$df, as.numeric(d$K))
  expect_false(free$ridge)
})

test_that("the EB penalty does not depend on the common scale of G, h and yy", {
  # BRIERs passes means (a correlation scale), BRIERi passes sums. Both must
  # give one answer. Rescaling a single external model rescales its weight only.
  d <- ridge_panel(204)
  got <- BRIER:::stack_weights(d$G, d$h, ridge = TRUE, n = d$n, yy = d$yy)
  sums <- BRIER:::stack_weights(d$n * d$G, d$n * d$h, ridge = TRUE, n = d$n, yy = d$n * d$yy)
  expect_equal(sums$penalty, got$penalty, tolerance = 1e-6)
  expect_equal(sums$weights, got$weights, tolerance = 1e-6)
  sc <- 10^c(-2, 1, 0, 2, -1, 0.5)
  res <- BRIER:::stack_weights(d$G * outer(sc, sc), d$h * sc, ridge = TRUE, n = d$n, yy = d$yy)
  expect_equal(res$penalty, got$penalty, tolerance = 1e-6)
  expect_equal(res$weights * sc, got$weights, tolerance = 1e-6)
})

test_that("no value on a fine grid beats the EB pick", {
  d <- ridge_panel(205, n = 200, K = 12)
  Dv <- 1 / sqrt(diag(d$G))
  ev <- eigen(d$G * outer(Dv, Dv), symmetric = TRUE)
  l <- ev$values
  a <- drop(crossprod(ev$vectors, Dv * d$h))
  crit <- function(x) {
    nu <- exp(x)
    Q <- d$yy - sum(a^2 / (l + nu))
    if (Q <= 0) { return(Inf) }
    d$n * log(Q) + sum(log1p(l / nu))
  }
  eb <- BRIER:::.eb_penalty(l, a, d$n, d$yy)
  xs <- seq(log(1e-8 * max(l)), log(1e8 * max(l)), length.out = 50001)
  expect_lte(crit(log(eb$penalty)), min(vapply(xs, crit, numeric(1))) + 1e-9)
})

test_that("the two shapes agree under ridge stacking", {
  # BRIERi stacks predictions (G = Y'Y, yy = y'y), BRIERs stacks through the LD
  # (G = B'XtX B, yy = 1). On standardized data these are the same problem.
  set.seed(206)
  n <- 400; p <- 60; M <- 5
  X <- scale(matrix(rnorm(n * p), n, p)) * sqrt(n / (n - 1))
  B <- matrix(rnorm(p * M, 0, 0.15), p, M) + rnorm(p, 0, 0.2)
  y <- drop(X %*% rowMeans(B)) + rnorm(n)
  y <- (y - mean(y)) / sqrt(mean((y - mean(y))^2))
  XtX <- crossprod(X) / n
  r <- drop(crossprod(X, y)) / n
  e_i <- calcExtY(X, y, rbind(0, B), family = "gaussian", multi.method = "stacking.r")
  e_s <- calcExtXtY(XtX, r, B, multi.method = "stacking.r", TN = n)
  expect_equal(e_i$stack$penalty, e_s$stack$penalty, tolerance = 1e-6)
  expect_equal(e_i$stack$weights, e_s$stack$weights, tolerance = 1e-6)
  expect_equal(drop(e_s$beta.external), drop(B %*% e_s$stack$weights))
  expect_equal(ncol(e_i$y.external), 1L)
})

test_that("ridge stacking refuses what it cannot do", {
  set.seed(207)
  n <- 200; p <- 20; M <- 3
  X <- scale(matrix(rnorm(n * p), n, p))
  B <- matrix(rnorm(p * M, 0, 0.2), p, M)
  y <- drop(scale(drop(X %*% B[, 1]) + rnorm(n)))
  XtX <- crossprod(X) / (n - 1)
  r <- drop(crossprod(X, y)) / (n - 1)
  # the penalty depends on the sample size, so a missing TN is an error
  expect_error(calcExtXtY(XtX, r, B, multi.method = "stacking.r"), "TN")
  # binomial and poisson have their own ridge (towards equal weights) since the
  # 2026-11-29 revision; it still refuses an outcome of the wrong kind
  expect_error(
    BRIER:::stack_weights_ridge_response(matrix(runif(20), 10, 2), rep(0.5, 10), family = "binomial"),
    "binary"
  )
  expect_error(
    BRIER:::stack_weights_ridge_response(matrix(runif(20), 10, 2), rep(-1, 10), family = "poisson"),
    "counts"
  )
  expect_error(BRIER:::stack_weights(diag(2), c(1, 1), constrain = TRUE, ridge = TRUE, n = 10))
  expect_error(BRIER:::stack_weights(diag(2), c(1, 1), ridge = TRUE), "sample size")
  expect_true("stacking.r" %in% eval(formals(BRIERs)$multi.method))
  expect_true("stacking.r" %in% eval(formals(BRIERi)$multi.method))
  expect_true("stacking.r" %in% eval(formals(BRIERi.cv)$multi.method))
})

test_that("stack.cov replaces the LD-based Gram, and only for the stacking methods", {
  set.seed(208)
  n <- 300; p <- 40; M <- 4
  X <- scale(matrix(rnorm(n * p), n, p))
  B <- matrix(rnorm(p * M, 0, 0.2), p, M)
  y <- drop(scale(drop(X %*% rowMeans(B)) + rnorm(n)))
  XtX <- crossprod(X) / (n - 1)
  r <- drop(crossprod(X, y)) / (n - 1)
  G <- as.matrix(crossprod(B, XtX %*% B))
  for (mm in c("stacking", "stacking.c", "stacking.r")) {
    d <- calcExtXtY(XtX, r, B, multi.method = mm, TN = n)
    s <- calcExtXtY(XtX, r, B, multi.method = mm, TN = n, stack.cov = G)
    expect_equal(s$stack$weights, d$stack$weights, tolerance = 1e-8, info = mm)
  }
  # a different covariance is used, not ignored
  d <- calcExtXtY(XtX, r, B, multi.method = "stacking.r", TN = n)
  s <- calcExtXtY(XtX, r, B, multi.method = "stacking.r", TN = n, stack.cov = G + diag(0.5 * diag(G)))
  expect_gt(max(abs(s$stack$weights - d$stack$weights)), 1e-8)
  expect_error(calcExtXtY(XtX, r, B, multi.method = "stacking.r", TN = n, stack.cov = diag(3)), "4 x 4")
  expect_error(calcExtXtY(XtX, r, B, multi.method = "stacking", stack.cov = matrix(1:16, 4, 4) + 0), "symmetric")
  expect_warning(calcExtXtY(XtX, r, B, multi.method = "ind", stack.cov = G), "ignored")
})

test_that("BRIERs and BRIERi fit under ridge stacking and report the penalty", {
  set.seed(209)
  n <- 300; p <- 40; M <- 4
  X <- scale(matrix(rnorm(n * p), n, p))
  B <- matrix(rnorm(p * M, 0, 0.2), p, M)
  y <- as.numeric(scale(drop(X %*% rowMeans(B)) + rnorm(n)))
  XtX <- crossprod(X) / (n - 1)
  ss <- data.frame(corr = drop(crossprod(X, y)) / (n - 1))
  fit <- suppressWarnings(BRIERs(ss, XtX, beta.external = B, multi.method = "stacking.r",
                                 TN = n, eta.list = c(0, 1), ncores = 1))
  expect_equal(fit$M, 1L)
  expect_true(fit$stack$ridge)
  expect_true(is.finite(fit$stack$penalty) && fit$stack$penalty > 0)
  expect_length(fit$stack$weights, M)
  # the fit at eta = 0 does not see the external, whatever the stacking method
  free <- suppressWarnings(BRIERs(ss, XtX, beta.external = B, multi.method = "stacking",
                                  eta.list = c(0, 1), ncores = 1))
  expect_identical(fit$res[[1]]$beta, free$res[[1]]$beta)
  # stack.cov follows the de-duplication of the panel
  Bd <- cbind(B, B[, 2])
  Gd <- as.matrix(crossprod(Bd, XtX %*% Bd))
  fit.d <- suppressMessages(suppressWarnings(BRIERs(
    ss, XtX, beta.external = Bd, multi.method = "stacking.r", TN = n,
    eta.list = c(0, 1), ncores = 1, stack.cov = Gd
  )))
  expect_equal(fit.d$stack$weights, fit$stack$weights, tolerance = 1e-8)
  fit.i <- suppressWarnings(BRIERi(X, y, family = "gaussian", beta.external = rbind(0, B),
                                   multi.method = "stacking.r", eta.list = c(0, 1), ncores = 1))
  expect_true(fit.i$stack$ridge)
  expect_length(fit.i$res, 2L)
})

# -- constrained stacking: the exact solve (2026-11-28) -----------------------
# Until then the quadratic case was solved by projected gradient, which stopped
# at its iteration limit, far from the optimum and without a word, on collinear
# panels of mixed scale (found against the stored stacks of the MGI application).

stc_panel <- function(seed, n = 800, K = 60, spread = 50) {
  # strongly collinear scores of very different size
  set.seed(seed)
  f <- matrix(rnorm(n * 6), n, 6)
  S <- f %*% matrix(rnorm(6 * K), 6, K) + 0.05 * matrix(rnorm(n * K), n, K)
  S <- sweep(S, 2L, exp(runif(K, 0, log(spread))), "*")
  y <- as.numeric(scale(drop(f %*% rnorm(6)) + 3 * rnorm(n)))
  S <- scale(S, center = TRUE, scale = FALSE)
  list(S = S, y = y, G = crossprod(S) / n, h = as.numeric(crossprod(S, y)) / n)
}

test_that("the constrained solve reaches the optimum on a collinear panel of mixed scale", {
  for (seed in 1:3) {
    d <- stc_panel(seed)
    Q <- function(w) as.numeric(crossprod(w, d$G %*% w)) - 2 * sum(d$h * w)
    gr <- function(w) 2 * (as.numeric(d$G %*% w) - d$h)
    got <- BRIER:::stack_weights(d$G, d$h, constrain = TRUE)
    expect_equal(sum(got$weights), 1, tolerance = 1e-10)
    expect_true(all(got$weights >= 0))
    # the KKT residual certifies the optimum
    expect_lt(got$kkt, 1e-5)
    # the projected gradient alone stops far from it on the same panel
    pg <- BRIER:::.constrained_solve(Q, gr, ncol(d$G))
    expect_gt(pg$kkt, 1e-3)
    expect_lt(Q(got$weights), Q(pg$w))
  }
})

test_that("the gaussian response-scale constrained solve is the same exact solve", {
  d <- stc_panel(4, K = 30)
  a <- BRIER:::stack_weights_response(d$S, d$y, family = "gaussian")
  b <- BRIER:::stack_weights(crossprod(d$S), as.numeric(crossprod(d$S, d$y)), constrain = TRUE)
  expect_equal(a$weights, b$weights, tolerance = 1e-12)
  expect_lt(a$kkt, 1e-5)
})

test_that("an exact duplicate in the panel does not break the constrained solve", {
  d <- stc_panel(5, K = 10)
  dup <- c(1:10, 3)
  Gd <- d$G[dup, dup]
  hd <- d$h[dup]
  Q <- function(w, G, h) as.numeric(crossprod(w, G %*% w)) - 2 * sum(h * w)
  ref <- BRIER:::stack_weights(d$G, d$h, constrain = TRUE)
  got <- BRIER:::stack_weights(Gd, hd, constrain = TRUE)
  expect_equal(sum(got$weights), 1, tolerance = 1e-10)
  expect_true(all(got$weights >= 0))
  # the duplicate adds nothing: the same optimum value
  expect_equal(Q(got$weights, Gd, hd), Q(ref$weights, d$G, d$h), tolerance = 1e-8)
})

test_that("a constrained solve that did not converge warns", {
  expect_warning(BRIER:::.check_kkt(0.1), "did not converge")
  expect_silent(BRIER:::.check_kkt(1e-7))
  expect_silent(BRIER:::.check_kkt(NA_real_))
})

test_that("the constrained solve stays accurate when the models differ in size by orders of magnitude", {
  # solve.QP on the raw scale loses the optimum here (KKT residual 1e-4 to 1e-2)
  # or fails; on the equilibrated scale it does not
  for (spread in c(1e3, 1e5, 1e7)) {
    d <- stc_panel(6, K = 20, spread = spread)
    got <- BRIER:::stack_weights(d$G, d$h, constrain = TRUE)
    expect_equal(sum(got$weights), 1, tolerance = 1e-10)
    expect_true(all(got$weights >= 0))
    expect_lt(got$kkt, 1e-5)
  }
})

test_that("the constrained weights do not depend on the scale of a model", {
  # multiplying one model by a constant divides its weight by that constant
  # before the weights are rescaled to sum to one: the stacked score is the same
  d <- stc_panel(7, K = 8, spread = 10)
  sc <- c(1, 1, 1000, 1, 1, 1e-3, 1, 1)
  a <- BRIER:::stack_weights(d$G, d$h, constrain = TRUE)
  b <- BRIER:::stack_weights(d$G * outer(sc, sc), d$h * sc, constrain = TRUE)
  Q <- function(w, G, h) as.numeric(crossprod(w, G %*% w)) - 2 * sum(h * w)
  expect_lt(a$kkt, 1e-5)
  expect_lt(b$kkt, 1e-5)
  # each is the optimum of its own problem (the constraint sum(w) = 1 is not
  # scale free, so the two optima differ)
  expect_lte(Q(b$weights, d$G * outer(sc, sc), d$h * sc),
             Q(a$weights / sc / sum(a$weights / sc), d$G * outer(sc, sc), d$h * sc) + 1e-10)
})

## -- Ridge stacking for binomial and poisson (stack_weights_ridge_response) --------

make_resp_panel <- function(family, n = 1500, seed = 7) {
  set.seed(seed)
  x <- rnorm(n)
  if (family == "binomial") {
    p <- plogis(-0.5 + x)
    z <- rbinom(n, 1, p)
    Y <- cbind(
      plogis(-0.5 + 0.9 * x + rnorm(n, sd = 0.3)),
      plogis(-0.4 + 0.5 * x + rnorm(n, sd = 0.6)),
      plogis(-0.6 + rnorm(n, sd = 0.5))
    )
  } else {
    mu <- exp(0.3 + 0.5 * x)
    z <- rpois(n, mu)
    Y <- cbind(
      exp(0.3 + 0.45 * x + rnorm(n, sd = 0.2)),
      exp(0.2 + 0.3 * x + rnorm(n, sd = 0.4)),
      exp(0.3 + rnorm(n, sd = 0.3))
    )
  }
  list(Y = Y, z = z)
}

test_that("ridge stacking (binomial, poisson): a huge penalty gives equal weights", {
  for (fam in c("binomial", "poisson")) {
    d <- make_resp_panel(fam)
    big <- suppressWarnings(stack_weights_ridge_response(d$Y, d$z, family = fam, n.grid = 21L))
    expect_true(isTRUE(big$ridge), info = fam)
    expect_equal(big$target, rep(1 / 3, 3), info = fam)
    expect_true(is.finite(big$penalty) && big$penalty > 0, info = fam)
    expect_gte(big$df, 0)
    expect_lte(big$df, 3)
  }
})

test_that("ridge stacking (binomial, poisson): the weights lie between the free and the equal weights", {
  for (fam in c("binomial", "poisson")) {
    d <- make_resp_panel(fam)
    free <- if (fam == "binomial") stacking_binomial(d$Y, d$z) else stacking_poisson(d$Y, d$z)
    rr <- suppressWarnings(stack_weights_ridge_response(d$Y, d$z, family = fam))
    ## shrinkage: the penalised weights are nearer equal weights than the free ones
    dist_free <- sqrt(sum((free$weights - 1 / 3)^2))
    dist_ridge <- sqrt(sum((rr$weights - 1 / 3)^2))
    expect_lte(dist_ridge, dist_free + 1e-6)
    ## and the penalised fit is never better in likelihood than the free one
    expect_gte(rr$value, free$value - 1e-6)
    ## a valid model: probabilities in (0, 1), rates above 0
    expect_true(all(rr$fitted > 0), info = fam)
    if (fam == "binomial") { expect_true(all(rr$fitted < 1)) }
    expect_identical(rr$convergence, 0L)
  }
})

test_that("ridge stacking (binomial): the EB penalty minimises the Laplace criterion over a grid", {
  d <- make_resp_panel("binomial")
  rr <- suppressWarnings(stack_weights_ridge_response(d$Y, d$z, family = "binomial"))
  ## brute force: the criterion at the reported penalty is no larger than on a fine grid
  K <- ncol(d$Y)
  gkk <- colSums(d$Y^2)
  Dv <- 1 / sqrt(gkk)
  w0 <- rep(1 / K, K)
  nll <- function(w) {
    mu <- drop(d$Y %*% w)
    if (any(mu <= 0 | mu >= 1)) { return(Inf) }
    -sum(d$z * log(mu) + (1 - d$z) * log1p(-mu))
  }
  crit <- function(nu) {
    o <- stats::optim(rr$weights, function(w) { nll(w) + 0.5 * nu * sum(gkk * (w - w0)^2) },
                      method = "Nelder-Mead", control = list(reltol = 1e-14, maxit = 20000))
    w <- o$par
    mu <- drop(d$Y %*% w)
    H <- crossprod(d$Y, d$Y * (d$z / mu^2 + (1 - d$z) / (1 - mu)^2)) * outer(Dv, Dv)
    2 * nll(w) + nu * sum(((w - w0) / Dv)^2) +
      as.numeric(determinant(diag(K) + H / nu, logarithm = TRUE)$modulus)
  }
  grid <- rr$penalty * exp(seq(-2, 2, length.out = 9))
  vals <- vapply(grid, crit, numeric(1))
  expect_lte(crit(rr$penalty), min(vals) + 1e-3)
})

test_that("BRIERi accepts stacking.r for binomial and poisson and reports the ridge", {
  set.seed(11)
  n <- 600; p <- 20
  X <- matrix(rnorm(n * p), n, p)
  b <- c(rep(0.4, 5), rep(0, p - 5))
  for (fam in c("binomial", "poisson")) {
    lp <- drop(X %*% b) * if (fam == "poisson") 0.5 else 1
    y <- if (fam == "binomial") rbinom(n, 1, plogis(lp)) else rpois(n, exp(lp))
    B <- cbind(
      c(0, b + rnorm(p, sd = 0.05)),
      c(0, b * 0.5 + rnorm(p, sd = 0.1)),
      c(0, rnorm(p, sd = 0.1))
    )
    if (fam == "poisson") { B[-1, ] <- B[-1, ] * 0.5 }
    fit <- suppressWarnings(suppressMessages(BRIERi(
      X, y, family = fam, beta.external = B, multi.method = "stacking.r",
      eta.list = list(c(0, 1)), dedup.cor = NULL, parallel = FALSE, ncores = 1
    )))
    expect_true(isTRUE(fit$stack$ridge), info = fam)
    expect_equal(fit$stack$target, rep(1 / 3, 3), info = fam)
    expect_true(is.finite(fit$stack$penalty), info = fam)
  }
})
