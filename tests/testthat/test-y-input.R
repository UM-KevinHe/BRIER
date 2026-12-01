# The response y may be a plain vector, a one-column matrix or a data frame.
# Until 2026-11-28 a vector that carried attributes (drop(scale(y)) keeps
# "scaled:center" and "scaled:scale") or a one-dimensional array was none of
# these to is.vector(), and the fitters stopped with "argument is of length zero".

y_input_data <- function() {
  set.seed(301)
  n <- 120; p <- 15
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X[, 1:3] %*% c(1, -1, 0.5)) + rnorm(n)
  list(X = X, y = y, n = n, p = p, beta.external = c(0, rnorm(p, 0, 0.1)))
}

test_that("BRIERi takes a response that carries attributes", {
  d <- y_input_data()
  y.attr <- drop(scale(d$y))
  expect_false(is.vector(y.attr))
  y.plain <- as.numeric(y.attr)
  y.array <- array(y.plain, dim = d$n)
  fit <- function(y) {
    suppressWarnings(BRIERi(d$X, y, beta.external = d$beta.external, eta.list = c(0, 1), ncores = 1))
  }
  ref <- fit(y.plain)
  for (y in list(y.attr, y.array, matrix(y.plain), data.frame(y = y.plain))) {
    got <- fit(y)
    expect_equal(length(got$res), length(ref$res))
    for (i in seq_along(ref$res)) {
      expect_identical(as.matrix(got$res[[i]]$beta), as.matrix(ref$res[[i]]$beta))
    }
  }
})

test_that("BRIERi.cv and BRIERfull take a response that carries attributes", {
  d <- y_input_data()
  y.attr <- drop(scale(d$y))
  y.plain <- as.numeric(y.attr)
  fold <- rep(1:3, length.out = d$n)
  cv <- function(y) {
    suppressWarnings(BRIERi.cv(d$X, y, beta.external = d$beta.external, eta.list = c(0, 1),
                               fold = fold, nfolds = 3, ncores = 1))
  }
  expect_identical(cv(y.attr)$cve, cv(y.plain)$cve)
  cohort <- rep(c(1, 0), c(40, d$n - 40))
  full <- function(y) {
    suppressWarnings(BRIERfull(d$X, y, cohort = cohort, eta.list = c(0, 1), ncores = 1))
  }
  a <- full(y.attr)
  b <- full(y.plain)
  expect_identical(as.matrix(a$res[[1]]$beta), as.matrix(b$res[[1]]$beta))
})

test_that("a response with more than one column is still refused", {
  d <- y_input_data()
  expect_error(
    BRIERi(d$X, cbind(d$y, d$y), beta.external = d$beta.external, eta.list = c(0, 1), ncores = 1),
    "single column"
  )
})
