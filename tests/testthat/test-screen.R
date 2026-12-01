# =============================================================================
# screenExternals: the cascade, and the property that makes it a cascade.
#
# The rules under test come from the ten-trait application, so the tests assert
# the SHAPE of the rule (exclusivity, ordering, the clips) on panels built so
# the right answer is known, rather than re-deriving the application's numbers.
# =============================================================================

# A panel where the truth is known by construction: three models carrying real
# signal, one pure noise, one NEAR-copy of the first at the same scale, one
# RESCALED copy of the first, one all zero.
#
# The near-copy and the rescaled copy are different tests and both are needed.
# dedupExternals measures cosine similarity, which is scale invariant, so it
# calls BOTH duplicates of signal1. The SCREEN does not: its calibration leg
# d2 = 2b'r - b'Rb is scale SENSITIVE, so a 2.5x rescaling overshoots and is
# rejected before dedup ever sees it. Only the same-scale near-copy reaches
# de-duplication, which is what makes it the right fixture for that test.
make_panel <- function(p = 60, seed = 11) {
  set.seed(seed)
  b1 <- c(rnorm(10, 0, 0.3), rep(0, p - 10))
  b2 <- c(rep(0, 5), rnorm(10, 0, 0.3), rep(0, p - 15))
  b3 <- c(rnorm(6, 0, 0.25), rep(0, p - 6))
  noise <- c(rep(0, p - 8), rnorm(8, 0, 0.02))
  nearcopy <- b1 + c(rnorm(10, 0, 0.004), rep(0, p - 10))
  cbind(signal1 = b1, signal2 = b2, signal3 = b3, noise = noise,
        nearcopy = nearcopy, rescaled = 2.5 * b1, empty = rep(0, p))
}

make_summary <- function(p = 60, seed = 11) {
  B <- make_panel(p, seed)
  set.seed(seed + 1)
  n <- 400
  X <- matrix(rnorm(n * p), n, p)
  R <- crossprod(X) / n
  y <- drop(X %*% B[, "signal1"]) + rnorm(n, 0, 0.5)
  r <- as.numeric(crossprod(X, y)) / n
  r <- r / stats::sd(y)
  list(B = B, XtX = R, corr = r, n = 5000)
}

test_that("the two screens are exclusive, and neither silently wins", {
  d <- make_summary()
  expect_error(
    screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                    fit = structure(list(XtY = 1), class = "BRIER"),
                    X.val = matrix(0, 4, 60), y.val = rep(0, 4)),
    "alternatives, not stages"
  )
  expect_error(screenExternals(d$B), "No screen can run")
})

test_that("the validation-free screen removes what carries nothing", {
  d <- make_summary()
  s <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                       family = "gaussian", dedup.cor = NULL)
  e <- s$externals
  expect_identical(s$screen, "validation-free")
  # an all-zero model is degenerate before any screen runs
  expect_true(e$degenerate[e$label == "empty"])
  expect_false(e$keep[e$label == "empty"])
  # the model the outcome was built from must survive
  expect_true(e$keep[e$label == "signal1"])
  # both legs are reported, and keep is exactly their conjunction
  expect_true(all(c("d2", "r2", "inner_product", "prs_variance") %in% names(e)))
  expect_equal(e$keep,
               !e$degenerate & is.finite(e$d2) & e$d2 > 0 &
                 is.finite(e$r2) & e$r2 > s$floor)
})

test_that("the no-signal floor moves with n, and is 1/n for EVERY family", {
  d <- make_summary()
  lo <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = 100,
                        family = "gaussian", dedup.cor = NULL)
  hi <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = 1e6,
                        family = "gaussian", dedup.cor = NULL)
  expect_gt(lo$floor, hi$floor)
  expect_gte(sum(lo$externals$keep), sum(hi$externals$keep))
  # r2 is a squared correlation, not an AUC, so a binary outcome does NOT move
  # the floor to 0.5. v1.4.0 got this wrong and this test asserted the bug.
  bn <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = 5000,
                        family = "binomial", dedup.cor = NULL)
  ga <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = 5000,
                        family = "gaussian", dedup.cor = NULL)
  expect_equal(bn$floor, 1 / 5000)
  expect_identical(bn$externals$keep, ga$externals$keep)
})

test_that("the validation-free screen refuses to guess n", {
  d <- make_summary()
  expect_error(screenExternals(d$B, corr = d$corr, XtX = d$XtX), "sample size")
})

test_that("the calibration leg is scale sensitive, and rejects a rescaled copy", {
  # d2 = 2b'r - b'Rb is measured at the PUBLISHED scale, so a score that is
  # right in shape but wrong in scale fails it even though its scale-free R^2
  # is identical to the original's. That is the chosen rule, not an accident:
  # the alternative is a sign-only leg that cannot see mis-scaling at all.
  d <- make_summary()
  s <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                       family = "gaussian", dedup.cor = NULL)
  e <- s$externals
  sig <- e[e$label == "signal1", ]; res <- e[e$label == "rescaled", ]
  expect_equal(res$r2, sig$r2, tolerance = 1e-8)   # scale free: identical
  expect_lt(res$d2, sig$d2)                        # at scale: worse
  expect_false(res$keep)
})

test_that("de-duplication runs in RANK order, so the better copy survives", {
  # nearcopy is signal1 plus a tiny same-scale perturbation, so cosine
  # similarity is ~1 and both clear the screen. Exactly one may survive dedup,
  # and WHICH one is the point: it must be the higher-ranked of the pair, not
  # whichever came first in the panel.
  d <- make_summary()
  s <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                       family = "gaussian", dedup.cor = 0.9)
  e <- s$externals
  expect_true(e$keep[e$label == "signal1"])
  expect_true(e$keep[e$label == "nearcopy"])       # both reach dedup
  kept <- e$label[e$dedup]
  expect_false(all(c("signal1", "nearcopy") %in% kept))
  expect_gt(s$n.deduplicated, 0L)

  both <- e[e$label %in% c("signal1", "nearcopy"), ]
  winner <- both$label[which.max(both$r2)]
  expect_true(winner %in% kept)
})

test_that("rank is assigned over the final set, in order, best first", {
  d <- make_summary()
  s <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                       family = "gaussian")
  e <- s$externals
  expect_identical(which(!is.na(e$rank)), sort(s$kept))
  expect_identical(e$rank[s$kept], seq_along(s$kept))
  expect_identical(e$dedup, !is.na(e$rank))
  # ordered by the screen's own statistic, decreasing
  expect_false(is.unsorted(rev(e$r2[s$kept])))
  expect_identical(s$rank.statistic, "r2")
})

test_that("top.k cuts the ranked survivors and nothing else", {
  d <- make_summary()
  full <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                          family = "gaussian")
  cut <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                         family = "gaussian", top.k = 2)
  expect_lte(length(cut$kept), 2L)
  expect_identical(cut$kept, utils::head(full$kept, length(cut$kept)))
  # the screen itself is untouched: top.k is a study-design choice, not a screen
  expect_identical(cut$survivors, full$survivors)
})

test_that("an empty panel and a labels mismatch are both refused", {
  d <- make_summary()
  expect_error(screenExternals(d$B[, 0, drop = FALSE], corr = d$corr,
                               XtX = d$XtX, n = d$n), "empty")
  expect_error(screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                               labels = c("a", "b")), "length 2")
  expect_identical(ncol(d$B), 7L)
})


# -- the cross-validated screen -----------------------------------------------

make_cv_case <- function(p = 40, n = 300, seed = 21) {
  set.seed(seed)
  B <- cbind(good = c(rnorm(8, 0, 0.4), rep(0, p - 8)),
             bad  = c(rep(0, p - 6), rnorm(6, 0, 0.5)),
             zero = rep(0, p))
  X <- matrix(rnorm(n * p), n, p)
  y <- drop(X %*% B[, "good"]) + rnorm(n, 0, 0.4)
  y <- as.numeric(scale(y))
  Xv <- matrix(rnorm(n * p), n, p)
  yv <- drop(Xv %*% B[, "good"]) + rnorm(n, 0, 0.4)
  yv <- as.numeric(scale(yv))
  list(B = B, X = X, y = y, X.val = Xv, y.val = yv, p = p)
}

test_that("the cross-validated screen runs, reports both legs, and ranks on loss", {
  d <- make_cv_case()
  base <- suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = 0,
    beta.external = rbind(0, d$B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  s <- suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
    family = "gaussian", nfolds = 3, seed = 1, dedup.cor = NULL
  )))
  expect_identical(s$screen, "cv")
  expect_identical(s$nfolds, 3L)
  expect_identical(s$rank.statistic, "ratio_loss")
  expect_true(all(c("ratio_loss", "ratio_acc") %in% names(s$externals)))
  # the model the outcome was built from beats the noise model on the loss leg
  e <- s$externals
  expect_gt(e$ratio_loss[e$label == "good"], e$ratio_loss[e$label == "bad"])
  # an all-zero model is degenerate here too
  expect_true(e$degenerate[e$label == "zero"])
})

test_that("keep is the conjunction of both legs at the bar", {
  d <- make_cv_case()
  base <- suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = 0,
    beta.external = rbind(0, d$B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  s <- suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
    family = "gaussian", nfolds = 3, seed = 1, dedup.cor = NULL
  )))
  e <- s$externals
  expect_equal(e$keep,
               !e$degenerate &
                 is.finite(e$ratio_loss) & e$ratio_loss >= 1 &
                 is.finite(e$ratio_acc) & e$ratio_acc >= 1)
  # raising the bar can only remove models, never add them
  hard <- suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
    family = "gaussian", nfolds = 3, seed = 1, bar = 1.5, dedup.cor = NULL
  )))
  expect_true(all(which(hard$externals$keep) %in% which(e$keep)))
})

test_that("the CV screen does not depend on the scale y.val is supplied on", {
  # The outcome is standardised within each fold piece, as the application
  # does, so a shifted and rescaled y must give the SAME ratios. v1.4.1 did not
  # standardise, and this is the assertion that would have caught it.
  d <- make_cv_case()
  base <- suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = 0,
    beta.external = rbind(0, d$B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  # standardize = TRUE: the fixture's model was trained on a standardised outcome
  run <- function(yv, cov = NULL) suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = yv, covariates = cov,
    family = "gaussian", nfolds = 3, seed = 1, dedup.cor = NULL, standardize = TRUE
  )))$externals
  a <- run(d$y.val)
  b <- run(10 * d$y.val + 5)
  expect_equal(a$ratio_loss, b$ratio_loss, tolerance = 1e-8)
  expect_equal(a$ratio_acc, b$ratio_acc, tolerance = 1e-8)
  # and covariates are accepted as a data frame, not only a matrix
  cv <- data.frame(age = rnorm(length(d$y.val)), sex = rbinom(length(d$y.val), 1, 0.5))
  withcov <- run(d$y.val, cv)
  expect_true(all(is.finite(withcov$ratio_loss[!withcov$degenerate])))
})

test_that("nfolds is an argument and 3 is only its default", {
  d <- make_cv_case()
  base <- suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = 0,
    beta.external = rbind(0, d$B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  five <- suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
    family = "gaussian", nfolds = 5, seed = 1, dedup.cor = NULL
  )))
  expect_identical(five$nfolds, 5L)
  expect_error(
    screenExternals(d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
                    family = "gaussian", nfolds = 1),
    "at least 2"
  )
  expect_error(
    screenExternals(d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
                    family = "gaussian", nfolds = nrow(d$X.val) + 1),
    "samples"
  )
})


test_that("a binary BRIERi target gives the external an intercept, as it has one", {
  # At 30 percent prevalence an external scored with no intercept is centred at
  # p = 0.5 and loses to the target even when it IS the true model. v1.4.2 did
  # this for every fit; a BRIERi fit has an intercept, so the external gets one.
  set.seed(20261003)
  n <- 900; p <- 20
  X <- matrix(rnorm(n * p), n, p)
  b <- c(rep(0.6, 5), rep(0, p - 5))
  lin <- function(Z) drop(Z %*% b) - 1.2
  y <- rbinom(n, 1, plogis(lin(X)))
  Xv <- matrix(rnorm(n * p), n, p)
  yv <- rbinom(n, 1, plogis(lin(Xv)))
  B <- cbind(true = b, noise = rnorm(p, 0, 0.05), zero = 0)
  base <- suppressWarnings(suppressMessages(BRIERi(
    X, y, family = "binomial", eta.list = 0,
    beta.external = rbind(0, B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  s <- suppressWarnings(suppressMessages(screenExternals(
    B, fit = base, X.val = Xv, y.val = yv,
    family = "binomial", nfolds = 3, seed = 1, dedup.cor = NULL
  )))
  e <- s$externals
  expect_true(e$keep[e$label == "true"])
  expect_gt(e$ratio_loss[e$label == "true"], e$ratio_loss[e$label == "noise"])
  expect_false(e$keep[e$label == "noise"])
  # the intercept is the one the score needs, not a fixed 0
  sc <- drop(X %*% b)
  expect_lt(abs(.offset_intercept(sc, y) - (-1.2)), 0.3)
})

# -- the fallback (min.pass, 2026-11-28) --------------------------------------
# The ten-trait application returns to the whole panel when the screened set
# holds fewer than 5 models. The fallback is off by default.

test_that("min.pass is off by default and changes nothing when it is reached", {
  d <- make_summary()
  ref <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n, family = "gaussian")
  expect_false(ref$fallback)
  expect_identical(ref$n.screened, length(ref$kept))
  # the screened set already holds min.pass models: the same result, no fallback
  same <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n, family = "gaussian",
                          min.pass = length(ref$kept))
  expect_false(same$fallback)
  expect_identical(same$kept, ref$kept)
  expect_identical(same$externals, ref$externals)
})

test_that("below min.pass the whole non-degenerate panel returns, ranked and de-duplicated", {
  d <- make_summary()
  ref <- screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n, family = "gaussian")
  fb <- suppressMessages(screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                                         family = "gaussian", min.pass = length(ref$kept) + 1))
  e <- fb$externals
  expect_true(fb$fallback)
  expect_identical(fb$n.screened, length(ref$kept))
  # the screen's own decision is still on record
  expect_identical(e$keep, ref$externals$keep)
  expect_identical(fb$survivors, ref$survivors)
  # the final set: every non-degenerate model, ranked on the screen's statistic,
  # de-duplicated in that order (computed here step by step)
  all.idx <- which(!e$degenerate)
  all.idx <- all.idx[order(-e$r2[all.idx], e$label[all.idx])]
  dd <- dedupExternals(d$B[, all.idx, drop = FALSE], cor.min = 0.9, labels = e$label[all.idx])
  expect_identical(fb$kept, all.idx[dd$keep])
  expect_identical(fb$n.deduplicated, length(all.idx) - length(dd$keep))
  # a degenerate model never returns
  expect_false(e$dedup[e$label == "empty"])
  # a model the screen rejected is back in the final set
  expect_true(any(e$dedup & !e$keep))
  expect_identical(e$rank[fb$kept], seq_along(fb$kept))
})

test_that("the fallback says so, and top.k still cuts after it", {
  d <- make_summary()
  expect_message(
    screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n, family = "gaussian", min.pass = 50),
    "Falling back to the whole panel"
  )
  fb <- suppressMessages(screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                                         family = "gaussian", min.pass = 50))
  cut <- suppressMessages(screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n,
                                          family = "gaussian", min.pass = 50, top.k = 2))
  expect_identical(cut$kept, utils::head(fb$kept, 2L))
  expect_error(
    screenExternals(d$B, corr = d$corr, XtX = d$XtX, n = d$n, family = "gaussian", min.pass = 0),
    "min.pass"
  )
})

test_that("the cross-validated screen falls back the same way", {
  d <- make_cv_case()
  base <- suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = 0,
    beta.external = rbind(0, d$B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  run <- function(min.pass) {
    suppressWarnings(suppressMessages(screenExternals(
      d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
      family = "gaussian", nfolds = 3, seed = 1, min.pass = min.pass
    )))
  }
  ref <- run(NULL)
  fb <- run(100)
  expect_false(ref$fallback)
  expect_true(fb$fallback)
  expect_identical(fb$externals$keep, ref$externals$keep)
  e <- fb$externals
  all.idx <- which(!e$degenerate)
  v <- e[[fb$rank.statistic]][all.idx]
  v[!is.finite(v)] <- -Inf
  all.idx <- all.idx[order(-v, e$label[all.idx])]
  dd <- dedupExternals(d$B[, all.idx, drop = FALSE], cor.min = 0.9, labels = e$label[all.idx])
  expect_identical(fb$kept, all.idx[dd$keep])
  # the noise model failed the screen and is back; the all-zero model is not
  expect_true(e$dedup[e$label == "bad"])
  expect_false(e$dedup[e$label == "zero"])
})

# -- the scale of the folds (2026-11-29) ---------------------------------------
# A set a model is evaluated on is standardised by its OWN moments. The folds
# are cut inside the screen, so the screen does it: the training folds together,
# the held-out fold separately. Until then the held-out fold carried the
# training folds' moments. A BRIERs fit is always screened on standardised
# folds; a BRIERi fit on the folds as given unless standardize = TRUE.

cv_base <- function(d) {
  suppressWarnings(suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = 0,
    beta.external = rbind(0, d$B[, "zero", drop = FALSE]),
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
}

# the loss ratio of one model, fold by fold, written out
ratio_by_hand <- function(d, base, model, standardized, seed = 1) {
  set.seed(seed)
  fold <- sample(rep_len(1:3, nrow(d$X.val)))
  std <- function(v) (v - mean(v)) / stats::sd(v)
  ratio <- numeric(3)
  for (kf in 1:3) {
    hold <- which(fold == kf)
    trn <- which(fold != kf)
    if (standardized) {
      y.h <- std(d$y.val[hold])
      y.t <- std(d$y.val[trn])
      Xh <- BRIER:::standardize_X(d$X.val[hold, , drop = FALSE])$standardized
      Xt <- BRIER:::standardize_X(d$X.val[trn, , drop = FALSE])$standardized
      null.loss <- 1 - 1 / length(hold)
    } else {
      y.h <- d$y.val[hold]
      y.t <- d$y.val[trn]
      Xh <- d$X.val[hold, , drop = FALSE]
      Xt <- d$X.val[trn, , drop = FALSE]
      null.loss <- mean((y.h - mean(y.t))^2)
    }
    sel <- BRIERi.selection(base, criteria = "gaussian.mspe", X.val = Xt, y.val = y.t)
    p.target <- drop(stats::predict(sel, X = Xh, which.eta = 1L,
                                    which.lambda = sel$lambda.min.index, type = "response"))
    loss.ref <- min(mean((p.target - y.h)^2), null.loss)
    p.ext <- mean(y.t - drop(Xt %*% d$B[, model])) + drop(Xh %*% d$B[, model])
    ratio[kf] <- loss.ref / mean((p.ext - y.h)^2)
  }
  mean(ratio)
}

test_that("standardised folds use each piece's own moments", {
  d <- make_cv_case()
  base <- cv_base(d)
  s <- suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
    family = "gaussian", nfolds = 3, seed = 1, standardize = TRUE
  )))
  expect_true(s$standardized)
  e <- s$externals
  expect_equal(e$ratio_loss[e$label == "good"], ratio_by_hand(d, base, "good", TRUE), tolerance = 1e-10)
  expect_equal(e$ratio_loss[e$label == "bad"], ratio_by_hand(d, base, "bad", TRUE), tolerance = 1e-10)
})

test_that("a BRIERi fit is screened on the folds as given unless told otherwise", {
  d <- make_cv_case()
  # validation data on another scale than standardised: 3 * X + 1 and a model
  # trained on that same scale
  d$X <- 3 * d$X + 1
  d$X.val <- 3 * d$X.val + 1
  d$y <- 50 + 8 * d$y
  d$y.val <- 50 + 8 * d$y.val
  d$B <- d$B * 8 / 3
  base <- cv_base(d)
  s <- suppressWarnings(suppressMessages(screenExternals(
    d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
    family = "gaussian", nfolds = 3, seed = 1
  )))
  expect_false(s$standardized)
  e <- s$externals
  expect_equal(e$ratio_loss[e$label == "good"], ratio_by_hand(d, base, "good", FALSE), tolerance = 1e-10)
  # the model the outcome was built from is still found on the raw scale
  expect_gt(e$ratio_loss[e$label == "good"], e$ratio_loss[e$label == "bad"])
  # covariates need standardised folds, and say so
  cv <- data.frame(age = rnorm(length(d$y.val)))
  expect_error(
    screenExternals(d$B, fit = base, X.val = d$X.val, y.val = d$y.val, covariates = cv,
                    family = "gaussian", nfolds = 3, seed = 1),
    "covariates are only used when the folds are standardised"
  )
  expect_error(
    screenExternals(d$B, fit = base, X.val = d$X.val, y.val = d$y.val,
                    family = "gaussian", standardize = "own"),
    "TRUE or FALSE"
  )
})

test_that("a BRIERs fit is always screened on standardised folds", {
  d <- make_cv_case()
  Xs <- BRIER:::standardize_X(d$X)$standardized
  ss <- data.frame(corr = drop(crossprod(Xs, d$y)) / nrow(Xs))
  base <- suppressWarnings(suppressMessages(BRIERs(
    ss, crossprod(Xs) / nrow(Xs), eta.list = 0, nlambda = 10, ncores = 1
  )))
  run <- function(Xv, standardize) {
    suppressWarnings(suppressMessages(screenExternals(
      d$B, fit = base, X.val = Xv, y.val = d$y.val,
      family = "gaussian", nfolds = 3, seed = 1, standardize = standardize
    )))
  }
  a <- run(d$X.val, FALSE)
  expect_true(a$standardized)
  # the argument does not switch it off, and the scale X.val is supplied on
  # does not matter
  b <- run(3 * d$X.val + 1, FALSE)
  expect_equal(a$externals$ratio_loss, b$externals$ratio_loss, tolerance = 1e-8)
  expect_equal(a$externals$ratio_loss, run(d$X.val, TRUE)$externals$ratio_loss, tolerance = 1e-12)
})
