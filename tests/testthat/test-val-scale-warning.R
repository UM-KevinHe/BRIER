# A BRIERs model is on the standardized scale with no intercept. Its selection
# functions use the validation data as given, so data passed as collected give
# a meaningless criterion without an error. They now warn when the data are
# clearly not standardized, and change nothing.
#
# expect_warning(x, NA) asserts that NO warning is given (the selection prints its pick, so
# expect_silent would fail on that output).

val_scale_case <- function(seed = 31) {
  set.seed(seed)
  p <- 60; n <- 800; nv <- 300
  maf <- runif(p, 0.05, 0.5)
  geno <- function(m) sapply(maf, function(f) rbinom(m, 2, f))
  b <- c(rnorm(10, 0, 0.3), rep(0, p - 10))
  X <- geno(n); Xv <- geno(nv)
  y <- 170 + 6 * drop(X %*% b) + rnorm(n, 0, 7)
  yv <- 170 + 6 * drop(Xv %*% b) + rnorm(nv, 0, 7)
  Xs <- BRIER:::standardize_X(X)$standardized
  ys <- (y - mean(y)) / stats::sd(y)
  fit <- suppressWarnings(BRIERs(
    data.frame(corr = drop(crossprod(Xs, ys)) / n), crossprod(Xs) / n,
    eta.list = 0, ncores = 1
  ))
  list(fit = fit, X = X, y = y, Xv = Xv, yv = yv,
       Xv.std = BRIER:::standardize_X(Xv)$standardized,
       yv.std = (yv - mean(yv)) / stats::sd(yv))
}

test_that("standardized validation data pass without a warning", {
  d <- val_scale_case()
  expect_warning(suppressMessages(
    BRIERs.selection(d$fit, criteria = "gaussian.mspe", X.val = d$Xv.std, y.val = d$yv.std)
  ), NA)
  # standardized with the training moments instead of their own: not
  # recommended, but not "clearly unstandardized" either, so no warning
  Xv.train <- sweep(sweep(d$Xv, 2, colMeans(d$X), "-"), 2, apply(d$X, 2, stats::sd), "/")
  yv.train <- (d$yv - mean(d$y)) / stats::sd(d$y)
  expect_warning(suppressMessages(
    BRIERs.selection(d$fit, criteria = "gaussian.mspe", X.val = Xv.train, y.val = yv.train)
  ), NA)
})

test_that("validation data as collected are warned about, X and y separately", {
  d <- val_scale_case()
  expect_warning(
    suppressMessages(BRIERs.selection(d$fit, criteria = "gaussian.mspe", X.val = d$Xv, y.val = d$yv.std)),
    "X.val does not look standardized"
  )
  expect_warning(
    suppressMessages(BRIERs.selection(d$fit, criteria = "gaussian.mspe", X.val = d$Xv.std, y.val = d$yv)),
    "y.val does not look standardized"
  )
})

test_that("the warning changes nothing in the result", {
  d <- val_scale_case()
  a <- suppressWarnings(suppressMessages(
    BRIERs.selection(d$fit, criteria = "gaussian.mspe", X.val = d$Xv, y.val = d$yv)
  ))
  # the same numbers as the criterion computed directly on the data as given
  pred <- drop(d$Xv %*% as.matrix(d$fit$res[[1]]$beta)[, a$lambda.min.index])
  expect_equal(a$eta.lambda$measure.min[a$eta.min.index], mean((pred - d$yv)^2), tolerance = 1e-8)
})

test_that("a binary outcome is not asked to be standardized", {
  d <- val_scale_case()
  yb <- as.numeric(d$yv > stats::median(d$yv))
  expect_warning(suppressMessages(
    BRIERs.selection(d$fit, criteria = "binomial.auc", X.val = d$Xv.std, y.val = yb)
  ), NA)
  expect_warning(BRIER:::.warn_val_scale(d$Xv.std, yb, "binomial.dev"), NA)
  expect_warning(BRIER:::.warn_val_scale(d$Xv, yb, "binomial.dev"), "X.val")
})

test_that("y.val is checked under gaussian.mspe only: gaussian.rsq does not depend on its scale", {
  d <- val_scale_case()
  w <- testthat::capture_warnings(suppressMessages(
    BRIERs.selection(d$fit, criteria = "gaussian.rsq", X.val = d$Xv.std, y.val = d$yv)
  ))
  expect_false(any(grepl("does not look standardized", w)))
})
