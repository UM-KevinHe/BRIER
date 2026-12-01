## calSumstats(): marginal summary statistics from individual-level data, and the shipped
## list of public resources.

test_that("gaussian calSumstats gives the Pearson correlation and its t-test p-value", {
  set.seed(3)
  n <- 300
  X <- matrix(rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("v", 1:4)))
  y <- 0.4 * X[, 1] - 0.2 * X[, 3] + rnorm(n)
  ss <- calSumstats(X, y, family = "gaussian")
  expect_equal(ss$corr, as.numeric(cor(X, y)))
  expect_equal(ss$pval[1], stats::cor.test(X[, 1], y)$p.value)
  expect_identical(ss$varnames, colnames(X))
  expect_true(all(ss$n == n))
  ## the gaussian correlations equal X'y/n on population-standardized data, as BRIERs takes them
  zs <- function(v) { (v - mean(v)) / sqrt(mean((v - mean(v))^2)) }
  expect_equal(ss$corr, as.numeric(crossprod(apply(X, 2, zs), zs(y))) / n)
})

test_that("binomial and poisson calSumstats convert the marginal p-value with p2cor", {
  set.seed(4)
  n <- 800
  X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, c("a", "b", "c")))
  yb <- rbinom(n, 1, plogis(-0.3 + 0.6 * X[, 1] - 0.3 * X[, 2]))
  yp <- rpois(n, exp(0.2 + 0.4 * X[, 1]))
  for (fam in c("binomial", "poisson")) {
    y <- if (fam == "binomial") yb else yp
    sc <- calSumstats(X, y, family = fam, test = "score")
    wd <- calSumstats(X, y, family = fam, test = "wald")
    ## the correlation is p2cor of the reported p-value and sign
    expect_equal(sc$corr, p2cor(sc$pval, n, sign(sc$corr)), info = fam)
    ## the score and the Wald test agree closely on the strong predictor, and on its sign
    expect_equal(sign(sc$corr), sign(wd$corr), info = fam)
    expect_lt(abs(sc$corr[1] - wd$corr[1]), 0.02)
    ## the Wald p-value is the glm's own
    fam_obj <- if (fam == "binomial") binomial() else poisson()
    p_glm <- summary(glm(y ~ X[, 1], family = fam_obj))$coefficients[2, 4]
    expect_equal(wd$pval[1], p_glm, tolerance = 1e-6)
  }
})

test_that("calSumstats handles a constant predictor and refuses wrong outcomes", {
  set.seed(5)
  X <- cbind(a = rnorm(100), b = rep(1, 100))
  y <- rbinom(100, 1, 0.4)
  ss <- calSumstats(X, y, family = "binomial")
  expect_identical(ss$corr[2], 0)
  expect_identical(ss$pval[2], 1)
  expect_error(calSumstats(X, y + 0.5, family = "binomial"), "binary")
  expect_error(calSumstats(X, -y, family = "poisson"), "counts")
  expect_error(calSumstats(X, y[-1], family = "gaussian"), "same number")
  ## a one-column matrix outcome is accepted
  expect_equal(calSumstats(X, matrix(y), family = "gaussian")$corr,
               calSumstats(X, y, family = "gaussian")$corr)
})

test_that("calSumstats output fits BRIERs with the LD of the same X", {
  set.seed(6)
  n <- 400; p <- 30
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("v", seq_len(p))))
  y <- drop(X[, 1:4] %*% rep(0.3, 4)) + rnorm(n)
  ss <- calSumstats(X, y, family = "gaussian")
  ld <- calLD(X)
  fit <- suppressWarnings(suppressMessages(BRIERs(
    sumstats = ss[, c("corr", "n")], XtX = ld$XtX, family = "gaussian",
    eta.list = list(c(0, 1)), beta.external = matrix(rep(0.1, p), ncol = 1)
  )))
  expect_s3_class(fit, "BRIER")
})

test_that("publicResources lists the LD panels with sizes and checksums, and the folder link", {
  res <- publicResources()
  expect_true(all(c("resource", "kind", "ancestry", "panel", "path", "bytes", "md5", "url") %in% names(res)))
  ld <- publicResources(kind = "ld_panel")
  expect_identical(nrow(ld), 6L)
  expect_true(all(nchar(ld$md5) == 32))
  expect_true(all(ld$bytes > 1e9))
  afr <- publicResources(kind = "ld_panel", ancestry = "afr")
  expect_setequal(afr$panel, c("1000G", "UKBB"))
  expect_match(attr(res, "folder"), "^https://www.dropbox.com/")
  ## a resource without a direct link is not downloaded: the error names the file and the folder
  if (all(is.na(ld$url))) {
    expect_error(downloadPublicResource("LD_AFR_1000G", destdir = tempdir()), "public_ld/LD_AFR_1000G.tar")
  }
  expect_error(downloadPublicResource("LD_XXX"), "Unknown resource")
})
