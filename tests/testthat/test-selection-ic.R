## The information criteria of BRIERi.selection and BRIERs.selection: AIC, HQIC, BIC as
## IC = fit term + kappa df / n, on the scale of the deviance they penalise (v1.4.4), and
## for a Gaussian outcome free of the units of y (v1.4.5): with the residual variance
## taken as known (res.var = "known", the default) or estimated (the log form). BRIERi.eta stores a MEAN deviance (the weights sum to one), so the penalty
## is divided by n. Before v1.4.4 it was not, and every criterion chose the empty model
## on data with real signal.

make_ic_case <- function(family = "gaussian", n = 2000, p = 50, seed = 1) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p)
  b <- c(rep(if (family == "gaussian") 0.1 else 0.25, 10), rep(0, p - 10))
  lp <- drop(X %*% b)
  y <- if (family == "gaussian") lp + rnorm(n) else rbinom(n, 1, plogis(lp))
  fit <- suppressWarnings(suppressMessages(BRIERi(
    X, y, family = family, eta.list = 0, beta.external = rep(0, p + 1),
    parallel = FALSE, ncores = 1
  )))
  list(fit = fit, n = n)
}

nonzero_at <- function(sel) {
  sum(sel$res[[sel$eta.min.index]]$beta[-1, sel$lambda.min.index] != 0)
}

test_that("BIC on a Gaussian outcome recovers real signal, not the empty model", {
  d <- make_ic_case("gaussian")
  s <- suppressMessages(BRIERi.selection(d$fit, criteria = "BIC"))
  expect_gte(nonzero_at(s), 5)
  expect_lte(nonzero_at(s), 25)
})

test_that("res.var = 'estimated' gives the profile-likelihood forms, n log(RSS/n) + kappa df", {
  d <- make_ic_case("gaussian")
  r <- d$fit$res[[1]]
  df <- r$k / (1 + sum(r$eta))
  rss <- d$n * r$deviance
  s <- suppressMessages(BRIERi.selection(d$fit, criteria = "BIC", res.var = "estimated"))
  expect_equal(as.numeric(s$lambda.min.index),
               as.numeric(which.min(d$n * log(rss / d$n) + log(d$n) * df)))
  a <- suppressMessages(BRIERi.selection(d$fit, criteria = "AIC", res.var = "estimated"))
  expect_equal(as.numeric(a$lambda.min.index),
               as.numeric(which.min(d$n * log(rss / d$n) + 2 * df)))
  h <- suppressMessages(BRIERi.selection(d$fit, criteria = "HQIC", res.var = "estimated"))
  expect_equal(as.numeric(h$lambda.min.index),
               as.numeric(which.min(d$n * log(rss / d$n) + 2 * log(log(d$n)) * df)))
})

test_that("the default Gaussian form is mspe / (y.var (1 - h2)) + kappa df / n", {
  d <- make_ic_case("gaussian")
  r <- d$fit$res[[1]]
  n <- d$n
  df <- r$k / (1 + sum(r$eta))
  mspe <- r$deviance
  vy <- stats::var(as.numeric(d$fit$y))
  for (crit in c("AIC", "HQIC", "BIC")) {
    kappa <- switch(crit, AIC = 2, HQIC = 2 * log(log(n)), BIC = log(n))
    s <- suppressMessages(BRIERi.selection(d$fit, criteria = crit))
    by.hand <- mspe / vy + kappa * df / n
    expect_equal(as.numeric(s$lambda.min.index), as.numeric(which.min(by.hand)), info = crit)
    expect_equal(s$eta.lambda$measure.min, min(by.hand), info = crit)
  }
  ## y.var and h2 enter as the residual variance y.var (1 - h2)
  s <- suppressMessages(BRIERi.selection(d$fit, criteria = "BIC", y.var = 2, h2 = 0.25))
  expect_equal(s$eta.lambda$measure.min, min(mspe / (2 * 0.75) + log(n) * df / n))
  ## the three penalties are ordered: AIC keeps the most, BIC the fewest
  a <- nonzero_at(suppressMessages(BRIERi.selection(d$fit, criteria = "AIC")))
  h <- nonzero_at(suppressMessages(BRIERi.selection(d$fit, criteria = "HQIC")))
  b <- nonzero_at(suppressMessages(BRIERi.selection(d$fit, criteria = "BIC")))
  expect_gte(a, h)
  expect_gte(h, b)
})

test_that("with more predictors than samples the known form still discriminates, the log form does not", {
  set.seed(3)
  n <- 60; p <- 200
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X[, 1:5] %*% rep(0.8, 5)) + rnorm(n)
  fit <- suppressWarnings(suppressMessages(BRIERi(
    X, y, eta.list = 0, beta.external = rep(0, p + 1), lambda.min = 1e-4,
    parallel = FALSE, ncores = 1
  )))
  n.lambda <- length(fit$res[[1]]$lambda)
  known <- suppressMessages(BRIERi.selection(fit, criteria = "BIC"))
  est <- suppressMessages(BRIERi.selection(fit, criteria = "BIC", res.var = "estimated"))
  expect_lt(known$lambda.min.index, n.lambda)
  expect_false(known$eta.lambda$lambda.at.end)
  expect_lte(nonzero_at(known), 30)
  ## the log form runs to the end of the path, where the fit is exact
  expect_gt(nonzero_at(est), nonzero_at(known))
})

test_that("Gaussian BIC does not move with the units of y", {
  # v1.4.4 penalised RSS / n directly: y x 10 kept 48 of 50, y x 0.1 the empty model.
  set.seed(1)
  n <- 2000; p <- 50
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X %*% c(rep(0.1, 10), rep(0, p - 10))) + rnorm(n)
  pick <- function(yy) {
    f <- suppressWarnings(suppressMessages(BRIERi(
      X, yy, eta.list = 0, beta.external = rep(0, p + 1), parallel = FALSE, ncores = 1)))
    nonzero_at(suppressMessages(BRIERi.selection(f, criteria = "BIC")))
  }
  k1 <- pick(y)
  expect_identical(pick(0.1 * y), k1)
  expect_identical(pick(10 * y), k1)
  expect_gte(k1, 5)
})

test_that("binary BIC is the total-deviance BIC (dispersion 1)", {
  d <- make_ic_case("binomial")
  r <- d$fit$res[[1]]
  df <- r$k / (1 + sum(r$eta))
  s <- suppressMessages(BRIERi.selection(d$fit, criteria = "BIC"))
  expect_equal(as.numeric(s$lambda.min.index),
               as.numeric(which.min(d$n * r$deviance + log(d$n) * df)))
  ## res.var, y.var and h2 have no effect for a binary outcome
  s2 <- suppressMessages(BRIERi.selection(
    d$fit, criteria = "BIC", res.var = "estimated", y.var = 7, h2 = 0.5
  ))
  expect_identical(s2$lambda.min.index, s$lambda.min.index)
  h <- suppressMessages(BRIERi.selection(d$fit, criteria = "HQIC"))
  expect_equal(as.numeric(h$lambda.min.index),
               as.numeric(which.min(r$deviance + 2 * log(log(d$n)) * df / d$n)))
})

test_that("AIC penalises less than BIC, so it keeps at least as many effects", {
  d <- make_ic_case("gaussian")
  a <- suppressMessages(BRIERi.selection(d$fit, criteria = "AIC"))
  b <- suppressMessages(BRIERi.selection(d$fit, criteria = "BIC"))
  expect_gte(nonzero_at(a), nonzero_at(b))
})

test_that("BIC on a binary outcome recovers real signal too", {
  d <- make_ic_case("binomial")
  s <- suppressMessages(BRIERi.selection(d$fit, criteria = "BIC"))
  expect_gte(nonzero_at(s), 3)
})

test_that("the removed names stop with the replacement, and var.y names y.var", {
  d <- make_ic_case("gaussian")
  expect_error(BRIERi.selection(d$fit, criteria = "Cp"), "AIC")
  expect_error(BRIERi.selection(d$fit, criteria = "GIC"), "BIC")
  expect_error(BRIERi.selection(d$fit, criteria = "AIC", var.y = 1), "y.var")
  expect_error(BRIERi.selection(d$fit, criteria = "AIC", h2 = 1), "h2")
  expect_error(BRIERi.selection(d$fit, criteria = "AIC", h2 = -0.1), "h2")
  expect_error(BRIERi.selection(d$fit, criteria = "AIC", y.var = 0), "y.var")
})

test_that("the removed Cp is the new AIC with the variance known: same pick as the old formula", {
  ## the lines of 1.7.8: dev / var_y + 2 * df / n
  d <- make_ic_case("gaussian")
  r <- d$fit$res[[1]]
  df <- r$k / (1 + sum(r$eta))
  old.cp <- r$deviance / stats::var(as.numeric(d$fit$y)) + 2 * df / d$n
  a <- suppressMessages(BRIERi.selection(d$fit, criteria = "AIC"))
  expect_equal(as.numeric(a$lambda.min.index), as.numeric(which.min(old.cp)))
  expect_equal(a$eta.lambda$measure.min, min(old.cp))
})

make_ic_case_s <- function(n = 1500, p = 40, seed = 2) {
  set.seed(seed)
  X <- scale(matrix(rnorm(n * p), n, p))
  y <- drop(scale(drop(X %*% c(rep(0.15, 8), rep(0, p - 8))) + rnorm(n)))
  XtX <- methods::as(crossprod(X) / (n - 1), "CsparseMatrix")
  sumstats <- data.frame(corr = drop(crossprod(X, y)) / (n - 1))
  fit <- suppressWarnings(suppressMessages(BRIERs(
    sumstats, XtX, family = "gaussian",
    eta.list = list(c(0, 1, 5)), beta.external = matrix(c(rep(0.1, 8), rep(0, p - 8)), ncol = 1)
  )))
  list(fit = fit, n = n)
}

test_that("BRIERs AIC, HQIC, BIC are (b'Rb - 2b'r) + kappa (1 - h2) df / TN", {
  d <- make_ic_case_s()
  TN <- d$n
  for (crit in c("AIC", "HQIC", "BIC")) {
    kappa <- switch(crit, AIC = 2, HQIC = 2 * log(log(TN)), BIC = log(TN))
    for (h2 in c(0, 0.3)) {
      s <- suppressMessages(BRIERs.selection(d$fit, criteria = crit, TN = TN, h2 = h2))
      by.hand <- vapply(d$fit$res, function(r) {
        min(r$deviance + (1 - h2) * kappa * (r$k / (1 + sum(r$eta))) / TN)
      }, numeric(1))
      expect_equal(s$eta.lambda$measure.min, by.hand, info = paste(crit, h2))
      expect_identical(as.integer(s$eta.min.index), which.min(by.hand), info = paste(crit, h2))
    }
  }
  ## h2 defaults to 0, without a warning
  expect_warning(
    s0 <- suppressMessages(BRIERs.selection(d$fit, criteria = "AIC", TN = TN)),
    NA
  )
  s1 <- suppressMessages(BRIERs.selection(d$fit, criteria = "AIC", TN = TN, h2 = 0))
  expect_identical(s0$eta.lambda$measure.min, s1$eta.lambda$measure.min)
})

test_that("BRIERs: the removed names stop, TN is required, h2 is checked", {
  d <- make_ic_case_s()
  expect_error(BRIERs.selection(d$fit, criteria = "Cp", TN = d$n), "AIC")
  expect_error(BRIERs.selection(d$fit, criteria = "GIC", TN = d$n), "BIC")
  expect_error(BRIERs.selection(d$fit, criteria = "HQIC"), "TN")
  expect_error(BRIERs.selection(d$fit, criteria = "BIC", TN = d$n, h2 = 1), "h2")
})

test_that("the selection output flags a pick at the edge of the grid", {
  d <- make_ic_case_s()
  s <- suppressMessages(BRIERs.selection(d$fit, criteria = "BIC", TN = d$n))
  expect_true(all(c("eta.at.max", "lambda.at.end") %in% names(s$eta.lambda)))
  ## the grid is 0, 1, 5: only the last row is at the largest eta
  expect_identical(s$eta.lambda$eta.at.max, c(FALSE, FALSE, TRUE))
  n.lambda <- vapply(d$fit$res, function(r) { length(r$lambda) }, integer(1))
  expect_identical(s$eta.lambda$lambda.at.end, s$eta.lambda$lambda.min.index >= n.lambda)
  ## a single eta value is not a searched grid, so it is never flagged
  one <- make_ic_case("gaussian")
  s1 <- suppressMessages(BRIERi.selection(one$fit, criteria = "BIC"))
  expect_false(s1$eta.lambda$eta.at.max)
})
