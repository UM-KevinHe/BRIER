## std.model (BRIERi.eta, BRIERi, BRIERfull) and combineEta().
##
## std.model = TRUE returns the same model on the standardized scale, so:
##   1. predictions on X standardized by its own moments equal the default predictions on X
##      (for a gaussian outcome: the default predictions standardized by y's own moments);
##   2. everything the selection uses (lambda, deviance, k, the selected eta and lambda) is
##      unchanged;
##   3. the default (FALSE) is the coefficient matrix of before.
## combineEta() joins fits of the same inputs made on different eta grids:
##   4. the combined fit equals a single fit of the union grid;
##   5. a repeated eta row is kept once, from the first fit;
##   6. fits of different inputs are an error by default and a warning with check = "warn";
##   7. a tuned input loses its selection and the combined fit selects like the full fit.
## A constant column that is not the last one (the unstandardize step used to shift the
## scale of every later column and give NA):
##   8. the fit equals the fit without that column, in the default and the standardized model.
## The selection functions warn when a standardized model gets validation data as collected.

own_std <- function(X) {
  m <- colMeans(X)
  s <- sqrt(colMeans(sweep(X, 2, m)^2))
  sweep(sweep(X, 2, m), 2, s, "/")
}

lin <- function(beta, X) {
  sweep(X %*% beta[-1, , drop = FALSE], 2, beta[1, ], "+")
}

# y standardized by its own moments (population SD, as the package standardizes)
psd <- function(v) sqrt(mean((v - mean(v))^2))
std_y <- function(v, y) (v - mean(y)) / psd(y)

make_case <- function(seed = 11, n = 300, p = 20, family = "gaussian") {
  set.seed(seed)
  X <- matrix(rnorm(n * p, mean = 1, sd = 2), n, p)
  b <- c(rep(0.3, 5), rep(0, p - 5))
  eta_lin <- drop(X %*% b) - 1.5
  y <- switch(
    family,
    gaussian = eta_lin + rnorm(n),
    binomial = rbinom(n, 1, plogis(eta_lin / 3)),
    poisson = rpois(n, exp(eta_lin / 6))
  )
  be <- c(0, b + rnorm(p, sd = 0.05))
  list(X = X, y = y, be = be, family = family)
}

fitI <- function(d, eta.list, ...) {
  suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = d$family, beta.external = d$be,
    eta.list = eta.list, parallel = FALSE, ncores = 1, ...
  )))
}

## ---- std.model ------------------------------------------------------------------------

test_that("BRIERi.eta: the standardized model predicts the same on standardized X", {
  for (fam in c("gaussian", "binomial", "poisson")) {
    d <- make_case(family = fam)
    ye <- lin(matrix(d$be, ncol = 1), d$X)
    # y.external is on the response scale
    if (fam == "binomial") ye <- plogis(ye)
    if (fam == "poisson") ye <- exp(ye / 6)
    f0 <- suppressWarnings(BRIERi.eta(d$X, d$y, eta = 1, y.external = ye, family = fam))
    f1 <- suppressWarnings(BRIERi.eta(d$X, d$y, eta = 1, y.external = ye, family = fam,
                                      std.model = TRUE))
    expect_equal(rownames(f1$beta)[1], "Intercept")
    # gaussian: the standardized outcome; binomial and poisson: y is left as it is
    want <- lin(f0$beta, d$X)
    if (fam == "gaussian") want <- std_y(want, d$y)
    expect_equal(lin(f1$beta, own_std(d$X)), want, tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(f1$std.y.center, if (fam == "gaussian") mean(d$y) else 0)
    expect_equal(f1$std.y.scale, if (fam == "gaussian") psd(d$y) else 1)
    expect_equal(f1$lambda, f0$lambda)
    expect_equal(f1$deviance, f0$deviance)
    expect_equal(f1$k, f0$k)
    expect_equal(f1$std.scale, sqrt(colMeans(sweep(d$X, 2, colMeans(d$X))^2)))
    expect_false(f0$std.model)
    expect_null(f0$std.center)
  }
})

test_that("BRIERi.eta: the default is the coefficient matrix of before", {
  d <- make_case()
  ye <- lin(matrix(d$be, ncol = 1), d$X)
  f0 <- suppressWarnings(BRIERi.eta(d$X, d$y, eta = 0.5, y.external = ye, family = "gaussian"))
  f2 <- suppressWarnings(BRIERi.eta(d$X, d$y, eta = 0.5, y.external = ye, family = "gaussian",
                                    std.model = FALSE))
  expect_identical(f0$beta, f2$beta)
  expect_error(BRIERi.eta(d$X, d$y, family = "gaussian", std.model = NA), "std.model")
})

test_that("BRIERi: std.model changes the scale only, not the selection", {
  d <- make_case()
  el <- c(0, 0.5, 1, 3)
  f0 <- fitI(d, el)
  f1 <- fitI(d, el, std.model = TRUE)
  expect_true(f1$std.model)
  s0 <- suppressMessages(BRIERi.selection(f0, criteria = "HQIC"))
  s1 <- suppressMessages(BRIERi.selection(f1, criteria = "HQIC"))
  expect_equal(s1$eta.min, s0$eta.min)
  expect_equal(s1$lambda.min, s0$lambda.min)
  expect_equal(drop(predict(s1, own_std(d$X))), std_y(drop(predict(s0, d$X)), d$y),
               tolerance = 1e-8)
})

test_that("BRIERi.eta: weighted fit, y standardized by the same weighted moments as X", {
  d <- make_case()
  set.seed(21)
  w <- runif(nrow(d$X), 0.5, 2)
  f0 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = "gaussian", weights = w))
  f1 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = "gaussian", weights = w, std.model = TRUE))
  wn <- w / sum(w)
  ym <- sum(wn * d$y)
  ys <- sqrt(sum(wn * (d$y - ym)^2))
  # the weighted moments, computed here rather than read off the fit
  xm <- colSums(wn * d$X)
  xs <- sqrt(colSums(wn * sweep(d$X, 2, xm)^2))
  Z <- sweep(sweep(d$X, 2, xm), 2, xs, "/")
  expect_equal(f1$std.center, xm)
  expect_equal(f1$std.scale, xs)
  expect_equal(f1$std.y.center, ym)
  expect_equal(f1$std.y.scale, ys)
  expect_equal(lin(f1$beta, Z), (lin(f0$beta, d$X) - ym) / ys, tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("a constant column in the middle leaves the other coefficients as they are", {
  for (fam in c("gaussian", "binomial")) {
    d <- make_case(family = fam)
    Xc <- cbind(d$X[, 1:7], 1.7, d$X[, 8:ncol(d$X)])
    ref <- suppressWarnings(BRIERi.eta(d$X, d$y, family = fam))
    w <- testthat::capture_warnings(f0 <- BRIERi.eta(Xc, d$y, family = fam))
    expect_true(any(grepl("Constant columns are removed: 8", w)))
    expect_false(anyNA(f0$beta))
    expect_equal(unname(f0$beta[9, ]), rep(0, ncol(f0$beta)))
    expect_equal(f0$beta[-9, ], ref$beta, tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(f0$deviance, ref$deviance, tolerance = 1e-10)
    # the standardized model: the same, with coefficient 0 on the constant column
    ref1 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = fam, std.model = TRUE))
    f1 <- suppressWarnings(BRIERi.eta(Xc, d$y, family = fam, std.model = TRUE))
    expect_equal(unname(f1$beta[9, ]), rep(0, ncol(f1$beta)))
    expect_equal(f1$beta[-9, ], ref1$beta, tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(f1$std.scale[8], 0)
    expect_equal(f1$std.center[8], 1.7)
  }
})

test_that("selection warns when a standardized model gets validation data as collected", {
  set.seed(9)
  d <- make_case()
  Xv <- matrix(rnorm(200 * ncol(d$X), mean = 1, sd = 2), 200, ncol(d$X))
  yv <- drop(Xv %*% c(rep(0.3, 5), rep(0, ncol(d$X) - 5))) - 1.5 + rnorm(200)
  f0 <- fitI(d, c(0, 1))
  f1 <- fitI(d, c(0, 1), std.model = TRUE)
  sel <- function(f, X, y) suppressMessages(BRIERi.selection(f, criteria = "gaussian.mspe",
                                                             X.val = X, y.val = y))
  w <- testthat::capture_warnings(sel(f1, Xv, yv))
  expect_true(any(grepl("X.val does not look standardized", w)))
  expect_true(any(grepl("y.val does not look standardized", w)))
  expect_true(all(grepl("std.model = TRUE", w)))
  expect_warning(s1 <- sel(f1, own_std(Xv), std_y(yv, yv)), NA)
  # the default model takes the data as collected, without a warning, and picks the same
  expect_warning(s0 <- sel(f0, Xv, yv), NA)
  expect_equal(s1$eta.min, s0$eta.min)
})

test_that("BRIERi.cv: the folds are scored on the given scale whatever std.model is", {
  d <- make_case()
  set.seed(3)
  fold <- sample(rep(1:5, length.out = nrow(d$X)))
  cv0 <- suppressWarnings(suppressMessages(BRIERi.cv(
    d$X, d$y, family = "gaussian", beta.external = d$be, eta.list = c(0, 1),
    fold = fold, parallel = FALSE, ncores = 1
  )))
  cv1 <- suppressWarnings(suppressMessages(BRIERi.cv(
    d$X, d$y, family = "gaussian", beta.external = d$be, eta.list = c(0, 1),
    fold = fold, parallel = FALSE, ncores = 1, std.model = TRUE
  )))
  expect_equal(cv1$eta.lambda, cv0$eta.lambda)
})

test_that("BRIERfull: the standardized model is on the target cohort's own scale", {
  set.seed(5)
  n0 <- 200; n1 <- 400; p <- 15
  X0 <- matrix(rnorm(n0 * p, mean = 1, sd = 1), n0, p)
  X1 <- matrix(rnorm(n1 * p, mean = 0, sd = 3), n1, p)
  b <- c(rep(0.4, 4), rep(0, p - 4))
  X <- rbind(X0, X1)
  y <- drop(X %*% b) + rnorm(n0 + n1)
  cohort <- c(rep(0, n0), rep(1, n1))
  f0 <- suppressWarnings(BRIERfull(X, y, cohort, family = "gaussian",
                                   eta.list = list(c(0, 0.5, 2)), parallel = FALSE, ncores = 1))
  f1 <- suppressWarnings(BRIERfull(X, y, cohort, family = "gaussian",
                                   eta.list = list(c(0, 0.5, 2)), parallel = FALSE, ncores = 1,
                                   std.model = TRUE))
  expect_true(f1$std.model)
  y0 <- y[cohort == 0]
  for (i in seq_along(f0$res)) {
    expect_equal(lin(f1$res[[i]]$beta, own_std(X0)), std_y(lin(f0$res[[i]]$beta, X0), y0),
                 tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(f1$res[[i]]$std.center, colMeans(X0))
    expect_equal(f1$res[[i]]$std.y.center, mean(y0))
    expect_equal(f1$res[[i]]$std.y.scale, psd(y0))
    expect_equal(f1$res[[i]]$deviance, f0$res[[i]]$deviance)
  }
})

## ---- combineEta -----------------------------------------------------------------------

test_that("combineEta: two parts equal one fit of the union grid (one external)", {
  d <- make_case()
  e1 <- c(0, 0.5, 1)
  e2 <- c(3, 10)
  full <- fitI(d, list(c(e1, e2)))
  comb <- combineEta(fitI(d, list(e2)), fitI(d, list(e1)))
  expect_s3_class(comb, "BRIER")
  expect_equal(unname(comb$eta.grid[, 1]), c(e1, e2))
  expect_equal(comb$eta.list, full$eta.list)
  expect_true(comb$rectangular)
  for (i in seq_along(full$res)) {
    expect_equal(comb$res[[i]]$beta, full$res[[i]]$beta)
  }
  expect_length(comb$combined.from, 2L)
})

test_that("combineEta: two externals, rows in expand.grid order of the union", {
  set.seed(2)
  d <- make_case()
  d$be <- cbind(d$be, c(0, d$be[-1] * 0.5 + rnorm(length(d$be) - 1, sd = 0.2)))
  full <- fitI(d, list(c(0, 1, 5), c(0, 2)), multi.method = "ind", dedup.cor = NULL)
  comb <- combineEta(
    fitI(d, list(c(0, 1), c(0, 2)), multi.method = "ind", dedup.cor = NULL),
    fitI(d, list(5, c(0, 2)), multi.method = "ind", dedup.cor = NULL)
  )
  expect_equal(unname(comb$eta.grid), unname(full$eta.grid))
  expect_true(comb$rectangular)
  expect_equal(comb$eta.list, list(c(0, 1, 5), c(0, 2)))
  for (i in seq_along(full$res)) {
    expect_equal(comb$res[[i]]$beta, full$res[[i]]$beta)
  }
  # a grid widened on one corner only is not a product of its axes: eta.list would
  # name combinations that were never fitted, so it is NULL and eta.grid is the record
  part <- combineEta(
    fitI(d, list(c(0, 1), c(0, 2)), multi.method = "ind", dedup.cor = NULL),
    fitI(d, list(5, 2), multi.method = "ind", dedup.cor = NULL)
  )
  expect_false(part$rectangular)
  expect_null(part$eta.list)
  expect_equal(nrow(part$eta.grid), 5L)
  expect_equal(unname(part$eta.grid[5, ]), c(5, 2))
})

test_that("combineEta: a repeated eta row is kept once, from the first fit", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1, 10)))
  b <- fitI(d, list(c(10 * (1 + 1e-12), 20)))
  comb <- combineEta(a, b)
  expect_equal(nrow(comb$eta.grid), 4L)
  expect_identical(comb$res[[3]], a$res[[3]])
  expect_identical(comb$res[[4]], b$res[[2]])
})

test_that("combineEta: different inputs are an error by default, a warning on request", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  d2 <- d
  d2$y <- d$y + 0.1
  b <- fitI(d2, list(c(3, 10)))
  expect_error(combineEta(a, b), "not made on the same inputs")
  expect_warning(comb <- combineEta(a, b, check = "warn"), "not made on the same inputs")
  expect_equal(nrow(comb$eta.grid), 4L)
  c2 <- fitI(d, list(c(3, 10)), penalty = "MCP")
  expect_error(combineEta(a, c2), "settings\\$penalty")
  same <- fitI(d, list(c(3, 10)), penalty = "LASSO", alpha = 1)
  expect_silent(combineEta(a, same))
  c3 <- fitI(d, list(c(3, 10)), std.model = TRUE)
  expect_error(combineEta(a, c3), "std.model")
  # observation weights change the model; returnX changes the output only
  set.seed(31)
  w <- runif(nrow(d$X), 0.5, 2)
  aw <- fitI(d, list(c(0, 1)), weights = w)
  expect_error(combineEta(aw, fitI(d, list(c(3, 10)))), "weights")
  expect_silent(combineEta(aw, fitI(d, list(c(3, 10)), weights = w)))
  expect_silent(combineEta(a, fitI(d, list(c(3, 10)), returnX = TRUE)))
})

test_that("combineEta: fits without a signature get the partial check, with a warning", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  b <- fitI(d, list(c(3, 10)))
  a$input.signature <- NULL
  expect_warning(comb <- combineEta(a, b), "no input signature")
  expect_equal(nrow(comb$eta.grid), 4L)
  d2 <- d
  d2$y <- d$y + 0.1
  b2 <- fitI(d2, list(c(3, 10)))
  expect_error(suppressWarnings(combineEta(a, b2)), "differs from input 1 in y")
})

test_that("combineEta: a tuned input is untuned and the result selects like the full fit", {
  set.seed(9)
  d <- make_case()
  Xv <- matrix(rnorm(200 * ncol(d$X), mean = 1, sd = 2), 200, ncol(d$X))
  yv <- drop(Xv %*% c(rep(0.3, 5), rep(0, ncol(d$X) - 5))) - 1.5 + rnorm(200)
  full <- fitI(d, list(c(0, 0.5, 1, 3, 10)))
  s1 <- suppressMessages(BRIERi.selection(fitI(d, list(c(0, 0.5, 1))),
                                          criteria = "gaussian.mspe", X.val = Xv, y.val = yv))
  expect_message(comb <- combineEta(s1, fitI(d, list(c(3, 10)))), "dropped")
  expect_identical(class(comb), "BRIER")
  expect_null(comb$eta.lambda)
  expect_null(comb$eta.min)
  sf <- suppressMessages(BRIERi.selection(full, criteria = "gaussian.mspe", X.val = Xv, y.val = yv))
  sc <- suppressMessages(BRIERi.selection(comb, criteria = "gaussian.mspe", X.val = Xv, y.val = yv))
  expect_equal(sc$eta.min, sf$eta.min)
  expect_equal(sc$lambda.min, sf$lambda.min)
})

test_that("combineEta: BRIERs fits combine too", {
  set.seed(4)
  n <- 500; p <- 15
  X <- own_std(matrix(rnorm(n * p), n, p))
  b <- c(rep(0.3, 4), rep(0, p - 4))
  y <- drop(scale(drop(X %*% b) + rnorm(n)))
  ss <- data.frame(corr = drop(crossprod(X, y)) / n)
  R <- Matrix::Matrix(crossprod(X) / n, sparse = TRUE)
  fs <- function(el) {
    suppressWarnings(suppressMessages(BRIERs(
      ss, R, family = "gaussian", beta.external = b,
      eta.list = el, parallel = FALSE, ncores = 1
    )))
  }
  full <- fs(list(c(0, 1, 4)))
  comb <- combineEta(fs(list(c(0, 1))), fs(list(4)))
  for (i in seq_along(full$res)) {
    expect_equal(comb$res[[i]]$beta, full$res[[i]]$beta)
  }
  ss2 <- ss
  ss2$corr <- ss$corr * 1.01
  other <- suppressWarnings(suppressMessages(BRIERs(
    ss2, R, family = "gaussian", beta.external = b, eta.list = list(4),
    parallel = FALSE, ncores = 1
  )))
  expect_error(combineEta(fs(list(c(0, 1))), other), "data\\$corr")
})

test_that("combineEta: a fit made before std.model and the signature existed still combines", {
  d <- make_case()
  old <- fitI(d, list(c(0, 1)))
  old$input.signature <- NULL
  old$std.model <- NULL
  old$res <- lapply(old$res, function(r) { r$std.model <- NULL; r })
  new <- fitI(d, list(c(3, 10)))
  expect_warning(comb <- combineEta(old, new), "no input signature")
  expect_equal(nrow(comb$eta.grid), 4L)
  # the old fit is the default model: a standardized model is still a real difference
  expect_error(suppressWarnings(combineEta(old, fitI(d, list(c(3, 10)), std.model = TRUE))),
               "std.model")
})

test_that("combineEta: a version difference warns and combines, a real one stops", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  b <- fitI(d, list(c(3, 10)))
  expect_equal(a$input.signature$version, as.character(utils::packageVersion("BRIER")))
  # another version, same inputs: a warning, and the fits are combined
  b1 <- b
  b1$input.signature$version <- "0.0.1"
  expect_warning(comb <- combineEta(a, b1), "different BRIER versions")
  expect_equal(nrow(comb$eta.grid), 4L)
  # another version that did not record a setting: still a warning only
  b2 <- b1
  b2$input.signature$settings$ssr <- NULL
  w <- testthat::capture_warnings(comb <- combineEta(a, b2))
  expect_true(any(grepl("settings\\$ssr is recorded by input .* \\(another version\\)", w)))
  expect_equal(nrow(comb$eta.grid), 4L)
  # the same version with a setting missing on one side is a real difference
  b3 <- b
  b3$input.signature$settings$ssr <- NULL
  expect_error(combineEta(a, b3), "settings\\$ssr")
  # another version does not excuse a real difference
  b4 <- fitI(d, list(c(3, 10)), penalty = "MCP")
  b4$input.signature$version <- "0.0.1"
  expect_error(suppressWarnings(combineEta(a, b4)), "settings\\$penalty")
})

test_that("combineEta: fits of different modules are refused by name", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  set.seed(4)
  n <- 300; p <- 20
  X <- own_std(matrix(rnorm(n * p), n, p))
  y <- drop(scale(drop(X %*% c(rep(0.3, 4), rep(0, p - 4))) + rnorm(n)))
  s <- suppressWarnings(suppressMessages(BRIERs(
    data.frame(corr = drop(crossprod(X, y)) / n), Matrix::Matrix(crossprod(X) / n, sparse = TRUE),
    family = "gaussian", beta.external = rep(0.1, p), eta.list = list(4),
    parallel = FALSE, ncores = 1
  )))
  expect_error(combineEta(a, s), "BRIERs fit and input 1 a BRIERi fit")
  a$input.signature <- NULL
  expect_error(suppressWarnings(combineEta(a, s)), "BRIERs fit and input 1 a BRIERi fit")
})

test_that("BRIERfull: a column constant in the target only is 0 in the standardized model", {
  set.seed(6)
  n0 <- 200; n1 <- 400; p <- 12
  X0 <- matrix(rnorm(n0 * p, mean = 1, sd = 1), n0, p)
  X1 <- matrix(rnorm(n1 * p, mean = 0, sd = 2), n1, p)
  X0[, 3] <- 1
  X <- rbind(X0, X1)
  y <- drop(X %*% c(rep(0.4, 4), rep(0, p - 4))) + rnorm(n0 + n1)
  cohort <- c(rep(0, n0), rep(1, n1))
  el <- list(c(0, 0.5, 2))
  f0 <- suppressWarnings(BRIERfull(X, y, cohort, family = "gaussian", eta.list = el,
                                   parallel = FALSE, ncores = 1))
  w <- testthat::capture_warnings(
    f1 <- BRIERfull(X, y, cohort, family = "gaussian", eta.list = el,
                    parallel = FALSE, ncores = 1, std.model = TRUE)
  )
  expect_equal(sum(grepl("1 column\\(s\\) are constant in the target cohort", w)), 1L)
  y0 <- y[cohort == 0]
  Z0 <- own_std(X0)
  Z0[, 3] <- 0
  for (i in seq_along(f0$res)) {
    expect_false(anyNA(f0$res[[i]]$beta))
    expect_equal(unname(f1$res[[i]]$beta[4, ]), rep(0, ncol(f1$res[[i]]$beta)))
    # target predictions are the default model's: the constant stays in the intercept
    expect_equal(lin(f1$res[[i]]$beta, Z0), std_y(lin(f0$res[[i]]$beta, X0), y0),
                 tolerance = 1e-8, ignore_attr = TRUE)
  }
  # the pooled fit does use the column once the external rows are in
  expect_true(any(f0$res[[3]]$beta[4, ] != 0))
  expect_true(all(f0$res[[1]]$beta[4, ] == 0))
})

test_that("BRIERfull.bopt: the standardized model is BRIERfull's, eta by eta", {
  d <- make_pooled_data()
  local_mocked_bindings(.bopt_optimizer = function() fake_optimizer(list(0.5, 1, 3)))
  Xv <- own_std(d$X.val)
  yv <- std_y(d$y.val, d$y.val)
  bo <- suppressWarnings(BRIERfull.bopt(
    d$X, d$y, d$cohort, family = "gaussian", criteria = "gaussian.mspe",
    X.val = Xv, y.val = yv, init.points = 2, n.iter = 1,
    nlambda = 20, verbose = FALSE, std.model = TRUE
  ))
  expect_true(bo$std.model)
  etas <- as.numeric(bo$eta.grid[, 1])
  full <- suppressWarnings(BRIERfull(
    d$X, d$y, d$cohort, family = "gaussian", eta.list = list(etas),
    nlambda = 20, parallel = FALSE, ncores = 1, std.model = TRUE
  ))
  sel <- suppressMessages(BRIERfull.selection(full, criteria = "gaussian.mspe",
                                              X.val = Xv, y.val = yv))
  for (i in seq_along(etas)) {
    expect_identical(bo$res[[i]]$beta, full$res[[i]]$beta)
    expect_identical(bo$res[[i]]$std.scale, full$res[[i]]$std.scale)
    expect_identical(bo$res[[i]]$std.y.scale, full$res[[i]]$std.y.scale)
  }
  expect_equal(bo$eta.lambda$measure.min, sel$eta.lambda$measure.min)
  expect_equal(as.numeric(bo$eta.min), as.numeric(sel$eta.min))
  expect_equal(bo$lambda.min, sel$lambda.min)
  # validation data as collected: warned, as the selection functions do
  w <- testthat::capture_warnings(BRIERfull.bopt(
    d$X, d$y, d$cohort, family = "gaussian", criteria = "gaussian.mspe",
    X.val = d$X.val * 3 + 2, y.val = d$y.val * 3 + 2, init.points = 2, n.iter = 1,
    nlambda = 20, verbose = FALSE, std.model = TRUE
  ))
  expect_true(any(grepl("X.val does not look standardized", w)))
  expect_error(
    BRIERfull.bopt(d$X, d$y, d$cohort, family = "gaussian", criteria = "gaussian.mspe",
                   X.val = Xv, y.val = yv, verbose = FALSE, std.model = NA),
    "std.model"
  )
})

test_that("BRIERi.bopt: a standardized model warns on validation data as collected", {
  d <- make_individual_data()
  local_mocked_bindings(.bopt_optimizer = function() fake_optimizer(list(0, 0.5, 3, 8)))
  run <- function(X.val, y.val, ...) {
    BRIERi.bopt(
      d$X, d$y, family = "gaussian", beta.external = d$beta.external,
      criteria = "gaussian.mspe", X.val = X.val, y.val = y.val,
      bounds = list(eta_1 = c(0, 10)), init.points = 2, n.iter = 2,
      nlambda = 20, verbose = FALSE, ...
    )
  }
  raw.X <- d$X.val * 3 + 2
  raw.y <- d$y.val * 3 + 2
  w <- testthat::capture_warnings(run(raw.X, raw.y, std.model = TRUE))
  expect_equal(sum(grepl("X.val does not look standardized", w)), 1L)
  expect_equal(sum(grepl("y.val does not look standardized", w)), 1L)
  # standardized validation data, or the default model: no such warning
  w1 <- testthat::capture_warnings(run(own_std(d$X.val), std_y(d$y.val, d$y.val), std.model = TRUE))
  expect_false(any(grepl("does not look standardized", w1)))
  w0 <- testthat::capture_warnings(run(raw.X, raw.y))
  expect_false(any(grepl("does not look standardized", w0)))
})


## ---- std.model: the flag, the refusals, the active set ------------------------------

make_full_case <- function(seed = 5, n0 = 200, n1 = 400, p = 15) {
  set.seed(seed)
  X0 <- matrix(rnorm(n0 * p, mean = 1, sd = 1), n0, p)
  X1 <- matrix(rnorm(n1 * p, mean = 0, sd = 3), n1, p)
  X <- rbind(X0, X1)
  y <- drop(X %*% c(rep(0.4, 4), rep(0, p - 4))) + rnorm(n0 + n1)
  list(X = X, y = y, cohort = c(rep(0, n0), rep(1, n1)), X0 = X0)
}

fitF <- function(d, eta.list = list(c(0, 0.5, 2)), ...) {
  suppressWarnings(BRIERfull(
    d$X, d$y, d$cohort, family = "gaussian", eta.list = eta.list,
    parallel = FALSE, ncores = 1, ...
  ))
}

test_that("BRIERi.cv and BRIERi.bopt record std.model at the top level", {
  d <- make_case()
  set.seed(3)
  fold <- sample(rep(1:5, length.out = nrow(d$X)))
  cv <- function(...) {
    suppressWarnings(suppressMessages(BRIERi.cv(
      d$X, d$y, family = "gaussian", beta.external = d$be, eta.list = c(0, 1),
      fold = fold, parallel = FALSE, ncores = 1, ...
    )))
  }
  expect_false(cv()$std.model)
  cv1 <- cv(std.model = TRUE)
  expect_true(cv1$std.model)
  expect_error(cv(std.model = "yes"), "std.model must be TRUE or FALSE")

  b <- make_individual_data()
  local_mocked_bindings(.bopt_optimizer = function() fake_optimizer(list(0, 0.5, 3, 8)))
  run <- function(...) {
    suppressWarnings(BRIERi.bopt(
      b$X, b$y, family = "gaussian", beta.external = b$beta.external,
      criteria = "gaussian.mspe", X.val = own_std(b$X.val), y.val = std_y(b$y.val, b$y.val),
      bounds = list(eta_1 = c(0, 10)), init.points = 2, n.iter = 2,
      nlambda = 20, verbose = FALSE, ...
    ))
  }
  expect_true(run(std.model = TRUE)$std.model)
  expect_false(run()$std.model)
})

test_that("BRIERfull.selection warns when a standardized model gets data as collected", {
  d <- make_full_case()
  f1 <- fitF(d, std.model = TRUE)
  set.seed(8)
  Xv <- matrix(rnorm(150 * ncol(d$X), mean = 1, sd = 1), 150, ncol(d$X))
  yv <- drop(Xv %*% c(rep(0.4, 4), rep(0, ncol(d$X) - 4))) + rnorm(150)
  w <- testthat::capture_warnings(suppressMessages(BRIERfull.selection(
    f1, criteria = "gaussian.mspe", X.val = Xv, y.val = yv
  )))
  expect_true(any(grepl("X.val does not look standardized", w)))
  expect_true(any(grepl("y.val does not look standardized", w)))
  # gaussian.rsq does not depend on the scale of y.val: only X is checked
  w2 <- testthat::capture_warnings(suppressMessages(BRIERfull.selection(
    f1, criteria = "gaussian.rsq", X.val = own_std(Xv), y.val = yv
  )))
  expect_false(any(grepl("does not look standardized", w2)))
})

test_that("std.model: NULL, an abbreviation, and a y without variation are refused", {
  d <- make_case()
  expect_error(fitI(d, c(0, 1), std.model = NULL), "std.model must be TRUE or FALSE")
  expect_error(BRIERi.eta(d$X, d$y, family = "gaussian", std.model = NULL), "std.model")
  expect_error(fitI(d, c(0, 1), std = TRUE), "give it by its full name")
  f <- make_full_case()
  expect_error(fitF(f, std = TRUE), "give it by its full name")
  # a constant y, also when its floating-point SD is rounding rather than 0
  yc <- rep(0.1, nrow(d$X)) * 3
  expect_error(
    suppressWarnings(BRIERi.eta(d$X, yc, family = "gaussian", std.model = TRUE)),
    "needs a y that varies"
  )
  f$y[f$cohort == 0] <- 0.3
  expect_error(fitF(f, std.model = TRUE), "needs a target y that varies")
})

test_that("BRIERfull: weights passed through ... are ignored with a warning", {
  d <- make_full_case()
  f0 <- fitF(d)
  w <- testthat::capture_warnings(
    fw <- BRIERfull(d$X, d$y, d$cohort, family = "gaussian", eta.list = list(c(0, 0.5, 2)),
                    parallel = FALSE, ncores = 1, weights = runif(nrow(d$X)))
  )
  expect_true(any(grepl("weights passed through ... are ignored", w)))
  for (i in seq_along(f0$res)) expect_equal(fw$res[[i]]$beta, f0$res[[i]]$beta)
  expect_equal(fw$input.signature, f0$input.signature)
})

test_that("predict(type = 'vars') agrees with 'nvars' for a standardized model", {
  # target only: at the top of the path every slope is 0 and the intercept is the mean
  # of y, which is 0 on the standardized scale and still counts in k
  d <- make_case()
  f1 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = "gaussian", std.model = TRUE))
  f0 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = "gaussian"))
  for (j in c(1, 10, length(f1$lambda))) {
    v1 <- predict(f1, type = "vars", which = j)
    expect_equal(length(v1), unname(predict(f1, type = "nvars", which = j)))
    expect_equal(unname(v1), unname(predict(f0, type = "vars", which = j)))
  }
})

test_that("a target-only gaussian fit: std.model leaves k and the deviance as they are", {
  d <- make_case()
  f0 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = "gaussian"))
  f1 <- suppressWarnings(BRIERi.eta(d$X, d$y, family = "gaussian", std.model = TRUE))
  expect_identical(f1$k, f0$k)
  expect_identical(f1$deviance, f0$deviance)
})

test_that("screenExternals refuses a standardized BRIERi fit", {
  d <- make_case()
  f1 <- fitI(d, c(0, 1), std.model = TRUE)
  set.seed(9)
  Xv <- matrix(rnorm(90 * ncol(d$X)), 90, ncol(d$X))
  yv <- rnorm(90)
  expect_error(
    suppressWarnings(screenExternals(cbind(d$be, d$be * 0.5), fit = f1, X.val = Xv, y.val = yv)),
    "std.model = FALSE"
  )
})

## ---- combineEta: more inputs and layouts --------------------------------------------

test_that("combineEta: named inputs combine as unnamed ones", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  b <- fitI(d, list(c(3, 10)))
  expect_equal(combineEta(first = a, second = b)$eta.grid, combineEta(a, b)$eta.grid)
  expect_equal(combineEta(list(x = a, y = b))$eta.grid, combineEta(a, b)$eta.grid)
})

test_that("combineEta: an unsigned third input is checked against the others", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  b <- fitI(d, list(c(3, 10)))
  c3 <- fitI(d, list(20))
  c3$input.signature <- NULL
  expect_warning(comb <- combineEta(a, b, c3), "no input signature")
  expect_equal(nrow(comb$eta.grid), 5L)
  d2 <- d
  d2$y <- d$y + 0.1
  c4 <- fitI(d2, list(20))
  c4$input.signature <- NULL
  expect_error(suppressWarnings(combineEta(a, b, c4)), "in y")
})

test_that("combineEta: a setting is compared across every input that records it", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  b <- fitI(d, list(c(3, 10)))
  c3 <- fitI(d, list(20), ssr = FALSE)
  # the first fit, from another version, does not record ssr; the other two disagree
  a$input.signature$version <- "0.0.1"
  a$input.signature$settings$ssr <- NULL
  expect_error(suppressWarnings(combineEta(a, b, c3)), "settings\\$ssr")
})

test_that("combineEta: an explicit lambda sequence is a difference", {
  d <- make_case()
  a <- fitI(d, list(c(0, 1)))
  lam <- a$res[[1]]$lambda
  b <- fitI(d, list(c(3, 10)), lambda = lam)
  expect_error(combineEta(a, b), "lambda")
  expect_silent(combineEta(fitI(d, list(c(0, 1)), lambda = lam), b))
})

test_that("combineEta: values within tol make a rectangular grid, and subsetEta follows", {
  set.seed(2)
  d <- make_case()
  d$be <- cbind(d$be, c(0, d$be[-1] * 0.5 + rnorm(length(d$be) - 1, sd = 0.2)))
  fi <- function(el) fitI(d, el, multi.method = "ind", dedup.cor = NULL)
  comb <- combineEta(
    fi(list(c(0, 1), c(0, 2))),
    fi(list(5, c(0, 2 * (1 + 1e-12))))
  )
  expect_true(comb$rectangular)
  expect_equal(comb$eta.list, list(c(0, 1, 5), c(0, 2)))
  # a non-rectangular combination subset back to a full grid
  part <- combineEta(fi(list(c(0, 1), c(0, 2))), fi(list(5, 2)))
  sub <- subsetEta(part, which.eta = 1:4)
  expect_true(sub$rectangular)
  expect_equal(sub$eta.list, list(c(0, 1), c(0, 2)))
  expect_null(sub$combined.from)
  # and a full grid subset to a corner
  sub2 <- subsetEta(comb, which.eta = c(1, 2, 4))
  expect_false(sub2$rectangular)
  expect_null(sub2$eta.list)
})

test_that("combineEta: BRIERfull fits combine, and record std.model", {
  d <- make_full_case()
  full <- fitF(d, list(c(0, 0.5, 2, 5)), std.model = TRUE)
  comb <- combineEta(fitF(d, list(c(0, 0.5)), std.model = TRUE),
                     fitF(d, list(c(2, 5)), std.model = TRUE))
  expect_true(comb$std.model)
  expect_equal(comb$eta.list, full$eta.list)
  for (i in seq_along(full$res)) expect_equal(comb$res[[i]]$beta, full$res[[i]]$beta)
  expect_error(combineEta(fitF(d, list(c(0, 0.5))), fitF(d, list(2), std.model = TRUE)),
               "std.model")
})

## ---- input checks that did not complete before ------------------------------------

test_that("a binomial y coded other than 0/1 is converted and fitted", {
  d <- make_case(family = "binomial")
  y2 <- ifelse(d$y == 1, "case", "control")
  y01 <- as.numeric(y2 == "control")
  expect_message(
    f2 <- suppressWarnings(BRIERi.eta(d$X, y2, family = "binomial")),
    "Pr\\(y = control\\)"
  )
  f01 <- suppressWarnings(BRIERi.eta(d$X, y01, family = "binomial"))
  expect_equal(f2$beta, f01$beta)
  g2 <- suppressMessages(fitI(list(X = d$X, y = y2, be = d$be, family = "binomial"), c(0, 1)))
  g01 <- fitI(list(X = d$X, y = y01, be = d$be, family = "binomial"), c(0, 1))
  expect_equal(g2$res[[2]]$beta, g01$res[[2]]$beta)
})

test_that("an X whose columns are all constant stops with a message naming the cause", {
  d <- make_case()
  Xc <- matrix(1.5, nrow(d$X), 3)
  expect_error(
    suppressWarnings(BRIERi.eta(Xc, d$y, family = "gaussian")),
    "Every column of X is constant"
  )
})
