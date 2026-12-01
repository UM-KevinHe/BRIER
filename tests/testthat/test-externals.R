# Tests for the external-panel preparation: de-duplication, which every
# multi-source fit runs first, and the principal-component reduction that
# reduceExternalsPCA performs on its own.
#
# Both steps read only beta.external, so they are tested directly on small
# hand-built panels where the right answer is known by construction, and then
# once through each fitter to confirm the wiring: that M, the eta grid and the
# per-source settings all follow the panel that survived.


# -- Fixtures ----------------------------------------------------------------
#
# b.sig and b.alt are informative and orthogonal to each other; b.dup is a pure
# rescaling of b.sig, so it is the same model and carries no new information.

ext_panel <- function(p = 25) {
  b.sig <- c(rep(1.2, 5), rep(0, p - 5))
  b.alt <- c(rep(0, p - 5), rep(1, 5))
  list(
    p     = p,
    sig   = b.sig,
    alt   = b.alt,
    dup   = b.sig * 0.5,
    near  = b.sig + 0.05 * b.alt + c(0.01, rep(0, p - 1)),
    # Nearly the negation of b.sig, at a cosine of about -0.99. The extra block
    # keeps it outside the span of b.sig and b.alt, so only the similarity rule
    # can catch it.
    neg   = -b.sig + c(rep(0, 10), rep(0.15, 5), rep(0, p - 15)),
    zero  = rep(0, p)
  )
}

# Three models at cosine 0.94 along a chain: A to B and B to C are both above a
# 0.9 threshold, but A to C is 0.94^2 = 0.884, below it. Each step introduces a
# direction the previous pair does not span.
similarity_chain <- function(p = 25, rho = 0.94) {
  blk <- function(i) { v <- numeric(p); v[i] <- 1 / sqrt(5); v }
  u <- blk(1:5); v <- blk(6:10); w <- blk(11:15)
  s <- sqrt(1 - rho^2)
  A <- u
  B <- rho * u + s * v
  C <- rho * B + s * w
  cbind(A = A, B = B, C = C)
}

# Four distinct models sharing one dominant direction: full rank, so nothing is
# de-duplicated, but the variance concentrates in the leading directions and a
# principal-component reduction has something to truncate.
correlated_panel <- function(p = 25, seed = 7) {
  set.seed(seed)
  common <- c(rep(1.2, 5), rep(0, p - 5))
  B <- sapply(1:4, function(k) common * runif(1, 0.6, 1.4) + rnorm(p, sd = 0.6))
  colnames(B) <- paste0("m", 1:4)
  B
}


# -- dedupExternals ----------------------------------------------------------

test_that("a rescaled copy is dropped and the first occurrence is kept", {
  e <- ext_panel()
  d <- dedupExternals(cbind(a = e$sig, b = e$dup, c = e$alt), cor.min = 0.9)

  expect_true(d$applied)
  expect_equal(d$keep, c(1L, 3L))
  expect_equal(ncol(d$beta.external), 2)
  expect_equal(as.numeric(d$beta.external[, 1]), e$sig)
  expect_equal(d$dropped$index, 2L)
  expect_equal(d$dropped$duplicate.of, "a")
})

test_that("which copy survives is decided by position, not by magnitude", {
  e <- ext_panel()
  # The larger model second: the smaller one still survives, because it came
  # first. The rule must not depend on the coefficients' scale.
  d <- dedupExternals(cbind(e$dup, e$sig, e$alt), cor.min = 0.9)
  expect_equal(d$keep, c(1L, 3L))
  expect_equal(as.numeric(d$beta.external[, 1]), e$dup)
})

test_that("a set of three copies collapses to its first member", {
  e <- ext_panel()
  d <- dedupExternals(cbind(e$sig, e$sig * 2, e$sig * 3, e$alt), cor.min = 0.9)
  expect_equal(d$keep, c(1L, 4L))
  expect_equal(nrow(d$dropped), 2)
})

test_that("the threshold decides what counts as near", {
  e <- ext_panel()
  panel <- cbind(e$sig, e$near, e$alt)
  # e$near sits at a cosine of roughly 0.999 with e$sig.
  expect_equal(dedupExternals(panel, cor.min = 0.9)$keep, c(1L, 3L))
  expect_equal(dedupExternals(panel, cor.min = 0.99999)$keep, 1:3)
})

test_that("a near-copy with its sign flipped is still a duplicate", {
  e <- ext_panel()
  # Similarity is measured in absolute value. A sign-flipped model spans the
  # same direction, so it is just as unidentifiable in the stacking solve, and
  # an exact flip is not required for that to bite.
  d <- dedupExternals(cbind(a = e$sig, b = e$neg, c = e$alt), cor.min = 0.9)
  expect_equal(d$keep, c(1L, 3L))
  expect_equal(d$dropped$duplicate.of, "a")
})

test_that("similarity is measured only against the models still kept", {
  # B is dropped as a copy of A. C is close to B but not to A, so with B gone
  # there is nothing left for C to duplicate and it must survive: dropping it
  # would remove a model on the strength of one that is not in the fit.
  chain <- similarity_chain()
  d <- dedupExternals(chain, cor.min = 0.9)
  expect_equal(d$keep, c(1L, 3L))
  expect_equal(d$dropped$index, 2L)
})

test_that("a column the kept set spans exactly is caught by the backstop", {
  e <- ext_panel()
  # Uncorrelated with either of its parents, so pairwise similarity cannot see
  # it, but the stacking Gram is singular all the same.
  d <- dedupExternals(cbind(e$sig, e$alt, e$sig + e$alt), cor.min = 0.9)
  expect_equal(d$keep, c(1L, 2L))
  expect_true(grepl("linearly dependent", d$dropped$reason))
})

test_that("an all-zero external is dropped", {
  e <- ext_panel()
  d <- dedupExternals(cbind(e$sig, e$zero, e$alt), cor.min = 0.9)
  expect_equal(d$keep, c(1L, 3L))
  expect_true(grepl("all zero", d$dropped$reason))
})

test_that("an entirely zero panel is reported and left alone", {
  e <- ext_panel()
  d <- dedupExternals(cbind(e$zero, e$zero), cor.min = 0.9)
  # Returning a zero-column panel would break the fitter for no gain.
  expect_false(d$applied)
  expect_equal(ncol(d$beta.external), 2)
  expect_true(length(d$note) > 0)
})

test_that("the intercept row is held out of the comparison and carried along", {
  e <- ext_panel()
  panel <- rbind(c(3, 5, 7), cbind(e$sig, e$dup, e$alt))
  d <- dedupExternals(panel, cor.min = 0.9, intercept.row = TRUE)

  expect_equal(d$keep, c(1L, 3L))
  expect_equal(nrow(d$beta.external), e$p + 1)
  expect_equal(as.numeric(d$beta.external[1, ]), c(3, 7))
})

test_that("intercepts alone never make two models look different", {
  e <- ext_panel()
  # Same predictor coefficients, different intercepts. The intercept is not a
  # direction, so these are still the same model.
  panel <- rbind(c(0, 99), cbind(e$sig, e$sig))
  expect_equal(dedupExternals(panel, cor.min = 0.9, intercept.row = TRUE)$keep, 1L)
})

test_that("a single external and a disabled threshold are both no-ops", {
  e <- ext_panel()
  one <- dedupExternals(matrix(e$sig, ncol = 1), cor.min = 0.9)
  expect_false(one$applied)
  expect_equal(ncol(one$beta.external), 1)

  off <- dedupExternals(cbind(e$sig, e$dup), cor.min = NULL)
  expect_false(off$applied)
  expect_equal(off$keep, 1:2)
  expect_equal(dedupExternals(cbind(e$sig, e$dup), cor.min = NA)$keep, 1:2)
})

test_that("an out-of-range threshold is refused", {
  e <- ext_panel()
  panel <- cbind(e$sig, e$alt)
  expect_error(dedupExternals(panel, cor.min = 0), "in \\(0, 1\\]")
  expect_error(dedupExternals(panel, cor.min = 1.5), "in \\(0, 1\\]")
})


# -- reduceExternalsPCA ------------------------------------------------------

test_that("the fewest components reaching the variance target are kept", {
  B <- correlated_panel()
  r <- reduceExternalsPCA(B, pca.var = 0.8)

  expect_true(r$applied)
  expect_true(r$n.pcs < ncol(B))
  expect_true(r$cumulative[r$n.pcs] >= 0.8)
  # Minimal: one component fewer would fall short.
  expect_true(r$n.pcs == 1 || r$cumulative[r$n.pcs - 1] < 0.8)
  expect_equal(ncol(r$beta.external), r$n.pcs)
  expect_equal(colnames(r$beta.external), paste0("PC", seq_len(r$n.pcs)))
})

test_that("pca.var moves the number of components kept", {
  B <- correlated_panel()
  expect_true(reduceExternalsPCA(B, pca.var = 0.5)$n.pcs <=
                reduceExternalsPCA(B, pca.var = 0.95)$n.pcs)
  expect_equal(reduceExternalsPCA(B, pca.var = 1)$n.pcs, ncol(B))
})

test_that("the result is the projection of the models, on the coefficient scale", {
  B <- correlated_panel()
  r <- reduceExternalsPCA(B, pca.var = 0.8)
  # B %*% V, not an orthonormal basis: eta shrinks toward these coefficients, so
  # a rescaled basis would silently rescale what eta means.
  expect_equal(unname(r$beta.external), unname(B %*% r$rotation))
  expect_equal(nrow(r$beta.external), nrow(B))
})

test_that("the decomposition is uncentred", {
  B <- correlated_panel()
  r <- reduceExternalsPCA(B, pca.var = 0.8)
  expect_equal(unname(r$rotation), unname(svd(B)$v[, seq_len(r$n.pcs), drop = FALSE]))
  # A centred decomposition would subtract a mean model, which is not a
  # meaningful reference when each column is a model rather than a draw.
  centred <- prcomp(B, center = TRUE)$rotation[, seq_len(r$n.pcs), drop = FALSE]
  expect_false(isTRUE(all.equal(unname(r$rotation), unname(centred))))
})

test_that("the intercept row is reduced by the same combination as its column", {
  B <- correlated_panel()
  icpt <- c(1, 2, 3, 4)
  r <- reduceExternalsPCA(rbind(icpt, B), pca.var = 0.8, intercept.row = TRUE)

  expect_equal(nrow(r$beta.external), nrow(B) + 1)
  expect_equal(as.numeric(r$beta.external[1, ]), as.numeric(icpt %*% r$rotation))
  expect_equal(unname(r$beta.external[-1, , drop = FALSE]), unname(B %*% r$rotation))
})

test_that("a single external and an invalid target are handled", {
  B <- correlated_panel()
  one <- reduceExternalsPCA(B[, 1, drop = FALSE], pca.var = 0.8)
  expect_false(one$applied)
  expect_equal(ncol(one$beta.external), 1)

  expect_error(reduceExternalsPCA(B, pca.var = 0), "in \\(0, 1\\]")
  expect_error(reduceExternalsPCA(B, pca.var = 2), "in \\(0, 1\\]")
})


# -- The fitters -------------------------------------------------------------

test_that("BRIERi drops a duplicate and the eta grid follows the survivors", {
  d <- make_individual_data()
  e <- ext_panel(d$p)
  panel <- rbind(0, cbind(e$sig, e$dup, e$alt))

  fit <- suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian",
    eta.list = list(c(0, 1), c(0, 2), c(0, 3)),
    beta.external = panel, multi.method = "ind",
    penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1
  ))

  expect_equal(fit$M, 2)
  expect_equal(ncol(fit$eta.grid), 2)
  # The surviving sources keep their own eta grids rather than the fit failing
  # on a length mismatch the caller had no way to anticipate.
  expect_equal(fit$eta.list, list(c(0, 1), c(0, 3)))
  expect_equal(ncol(fit$beta.external), 2)
  expect_equal(fit$external.dedup$dropped$index, 2L)
})

test_that("the de-duplication is announced rather than silent", {
  d <- make_individual_data()
  e <- ext_panel(d$p)
  panel <- rbind(0, cbind(e$sig, e$dup))

  expect_message(
    BRIERi(d$X, d$y, family = "gaussian", eta.list = list(c(0, 1), c(0, 1)),
           beta.external = panel, multi.method = "ind",
           penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1),
    "dedupExternals"
  )
})

test_that("dedup.cor = NULL restores the un-screened panel", {
  d <- make_individual_data()
  e <- ext_panel(d$p)
  panel <- rbind(0, cbind(e$sig, e$dup, e$alt))

  fit <- BRIERi(
    d$X, d$y, family = "gaussian",
    eta.list = list(c(0, 1), c(0, 2), c(0, 3)),
    beta.external = panel, multi.method = "ind", dedup.cor = NULL,
    penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1
  )

  expect_equal(fit$M, 3)
  expect_null(fit$external.dedup)
})

test_that("a panel with nothing redundant is fitted identically either way", {
  d <- make_individual_data()
  e <- ext_panel(d$p)
  panel <- rbind(0, cbind(e$sig, e$alt))
  args <- list(
    X = d$X, y = d$y, family = "gaussian", eta.list = list(c(0, 1), c(0, 1)),
    beta.external = panel, multi.method = "ind",
    penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1
  )

  on.  <- do.call(BRIERi, args)
  off. <- do.call(BRIERi, c(args, list(dedup.cor = NULL)))
  expect_equal(on.$res[[2]]$beta, off.$res[[2]]$beta)
})

test_that("a singular stacking panel is survived, not crashed on, and is reported", {
  # This test used to assert that turning de-duplication OFF made the fit ERROR,
  # because t(B) XtX B is singular the moment two columns carry the same
  # information and solve() refuses it. The solve no longer refuses: it
  # equilibrates, truncates the directions below tolerance, and SAYS SO. So the
  # assertion is now about the report rather than about the error, and
  # de-duplication is the thing that keeps the panel identifiable rather than
  # the thing standing between the user and a crash.
  d <- make_summary_data()
  e <- ext_panel(nrow(d$sumstats))
  panel <- cbind(e$sig, e$dup, e$alt)

  undeduped <- suppressWarnings(suppressMessages(BRIERs(
    d$sumstats, d$XtX, family = "gaussian", eta.list = c(0, 1),
    beta.external = panel, multi.method = "stacking", dedup.cor = NULL,
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  expect_s3_class(undeduped, "BRIER")
  expect_true(all(is.finite(undeduped$stack$weights)))
  # the duplicate column costs exactly one direction, and the report names it
  expect_gt(undeduped$stack$n_dropped, 0L)
  # An EXACT duplicate makes the Gram exactly rank deficient, so both condition
  # numbers are 0 and equilibration cannot help: rescaling fixes disparity of
  # SCALE, not deficiency of RANK, and truncation is what carries this case.
  # The equilibration claim is tested where it bites, in test-stacking.R.
  expect_equal(undeduped$stack$rcond_raw, 0)

  fit <- suppressWarnings(suppressMessages(BRIERs(
    d$sumstats, d$XtX, family = "gaussian", eta.list = c(0, 1),
    beta.external = panel, multi.method = "stacking",
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  expect_s3_class(fit, "BRIER")
  expect_equal(fit$M, 1)
  # with the duplicate gone the panel has full rank and nothing is truncated
  expect_identical(fit$stack$n_dropped, 0L)
})

test_that("BRIERi.cv drops a duplicate too", {
  d <- make_individual_data()
  e <- ext_panel(d$p)
  panel <- rbind(0, cbind(e$sig, e$dup, e$alt))

  fit <- suppressMessages(BRIERi.cv(
    d$X, d$y, family = "gaussian",
    eta.list = list(c(0, 1), c(0, 2), c(0, 3)),
    beta.external = panel, multi.method = "ind",
    penalty = "LASSO", nlambda = 10, nfolds = 3, seed = 1,
    parallel = FALSE, ncores = 1
  ))

  expect_equal(fit$M, 2)
  expect_equal(ncol(fit$eta.grid), 2)
})


# -- multi.method = "stacking.c" ----------------------------------------------
#
# The solver itself is tested in test-stacking.R. What is tested HERE is the
# WIRING: that the constrained method reaches every entry point, collapses the
# panel to one eta, and leaves a fit the rest of the package can consume. That
# is the coverage the removed PCstacking block used to provide, which is why
# these were rewritten rather than deleted.

test_that("stacking.c combines the panel, leaving a single eta", {
  d <- make_individual_data()
  B <- correlated_panel(d$p)
  panel <- rbind(0, B)

  fit <- suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = c(0, 1, 5),
    beta.external = panel, multi.method = "stacking.c",
    penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1
  ))

  expect_equal(fit$M, 1)
  expect_equal(ncol(fit$eta.grid), 1)
  expect_false(is.null(fit$stack))
  expect_true(fit$stack$constrained)
  expect_equal(sum(fit$stack$weights), 1, tolerance = 1e-8)
  expect_true(all(fit$stack$weights >= -1e-12))
  # The stored panel is the one the caller supplied, so plot.box still compares
  # against the real external models rather than against a combination.
  expect_equal(ncol(fit$beta.external), ncol(B))
})

test_that("stacking.c is not the same fit as unconstrained stacking", {
  d <- make_individual_data()
  panel <- rbind(0, correlated_panel(d$p))
  args <- list(
    X = d$X, y = d$y, family = "gaussian", eta.list = c(0, 1),
    beta.external = panel, penalty = "LASSO", nlambda = 10,
    parallel = FALSE, ncores = 1
  )

  con <- suppressMessages(do.call(BRIERi, c(args, list(multi.method = "stacking.c"))))
  stk <- suppressMessages(do.call(BRIERi, c(args, list(multi.method = "stacking"))))
  expect_false(isTRUE(all.equal(con$y.external, stk$y.external)))
  # the constraint is what separates them: the free weights need not sum to one
  expect_equal(sum(con$stack$weights), 1, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(sum(stk$stack$weights), 1, tolerance = 1e-6)))
})

test_that("both stacking methods report their solve through every fitter", {
  # The report is how a user sees that a near-collinear panel was truncated.
  # It is worth nothing if it is present on one entry point and absent on
  # another, so pin it on all of them.
  d <- make_individual_data()
  panel <- rbind(0, correlated_panel(d$p))
  for (mm in c("stacking", "stacking.c")) {
    fit <- suppressMessages(BRIERi(
      d$X, d$y, family = "gaussian", eta.list = c(0, 1),
      beta.external = panel, multi.method = mm,
      penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1
    ))
    expect_false(is.null(fit$stack), info = mm)
    expect_identical(fit$stack$constrained, mm == "stacking.c", info = mm)

    cv <- suppressWarnings(suppressMessages(BRIERi.cv(
      d$X, d$y, family = "gaussian", eta.list = c(0, 1),
      beta.external = panel, multi.method = mm,
      penalty = "LASSO", nlambda = 10, nfolds = 3, seed = 1,
      parallel = FALSE, ncores = 1
    )))
    expect_false(is.null(cv$stack), info = paste("cv", mm))
  }
})

test_that("stacking.c works in the summary module and in cross-validation", {
  ds <- make_summary_data()
  Bs <- correlated_panel(nrow(ds$sumstats))
  s <- suppressWarnings(suppressMessages(BRIERs(
    ds$sumstats, ds$XtX, family = "gaussian", eta.list = c(0, 1),
    beta.external = Bs, multi.method = "stacking.c",
    nlambda = 10, parallel = FALSE, ncores = 1
  )))
  expect_equal(s$M, 1)
  expect_true(s$stack$constrained)
  expect_equal(sum(s$stack$weights), 1, tolerance = 1e-8)

  d <- make_individual_data()
  cv <- suppressWarnings(suppressMessages(BRIERi.cv(
    d$X, d$y, family = "gaussian", eta.list = c(0, 1),
    beta.external = rbind(0, correlated_panel(d$p)), multi.method = "stacking.c",
    penalty = "LASSO", nlambda = 10, nfolds = 3, seed = 1,
    parallel = FALSE, ncores = 1
  )))
  expect_equal(cv$M, 1)
  expect_true(cv$stack$constrained)
})

test_that("a stacking.c fit is a plain BRIER object downstream", {
  d <- make_individual_data()
  fit <- suppressMessages(BRIERi(
    d$X, d$y, family = "gaussian", eta.list = c(0, 1, 5),
    beta.external = rbind(0, correlated_panel(d$p)), multi.method = "stacking.c",
    penalty = "LASSO", nlambda = 10, parallel = FALSE, ncores = 1
  ))

  sel <- BRIERi.selection(fit, criteria = "gaussian.mspe",
                          X.val = d$X.val, y.val = d$y.val)
  expect_length(coef(sel), d$p + 1)
  expect_length(predict(sel, X = d$X.val), nrow(d$X.val))
})


# -- The Bayesian-optimization entry points ----------------------------------

test_that("BRIERi.bopt subsets the search box to the surviving sources", {
  d <- make_individual_data()
  e <- ext_panel(d$p)
  panel <- rbind(0, cbind(e$sig, e$dup, e$alt))

  # Points of length 2, not 3: if the box were not subset with the panel the
  # objective would still expect three arguments and this would not run.
  local_mocked_bindings(
    .bopt_optimizer = function() fake_optimizer(list(c(1, 1), c(0, 2), c(3, 1)))
  )

  fit <- suppressMessages(BRIERi.bopt(
    d$X, d$y, family = "gaussian", beta.external = panel,
    multi.method = "ind", criteria = "BIC",
    bounds = list(eta_1 = c(0, 5), eta_2 = c(0, 5), eta_3 = c(0, 5)),
    init.points = 2, n.iter = 1, nlambda = 10, verbose = FALSE
  ))

  expect_equal(fit$M, 2)
  expect_equal(ncol(fit$eta.grid), 2)
  expect_named(fit$bopt$bounds, c("eta_1", "eta_2"))
  expect_equal(fit$external.dedup$dropped$index, 2L)
})

test_that("BRIERs.bopt accepts stacking.c and searches a single eta", {
  ds <- make_summary_data()
  Bs <- correlated_panel(nrow(ds$sumstats))

  local_mocked_bindings(
    .bopt_optimizer = function() fake_optimizer(list(0.5, 2, 4))
  )

  fit <- suppressWarnings(suppressMessages(BRIERs.bopt(
    ds$sumstats, ds$XtX, family = "gaussian", beta.external = Bs,
    multi.method = "stacking.c", criteria = "gaussian.mspe",
    X.val = ds$X.val, y.val = ds$y.val,
    init.points = 2, n.iter = 1, nlambda = 10, verbose = FALSE
  )))

  expect_equal(fit$M, 1)
  expect_true(fit$stack$constrained)
  expect_equal(sum(fit$stack$weights), 1, tolerance = 1e-8)
  expect_s3_class(fit, "BRIER.bopt")
})

# -- every external model keeps its own intercept (2026-11-29) ----------------
# calcExtY added the intercept row to the n x M matrix of predictions by plain
# recycling, which runs down the rows: with several external models whose
# intercepts differ, most predictions received another model's intercept. One
# external model, or equal intercepts (all zero, as for standardized data), were
# never affected.

test_that("each external model's prediction carries its own intercept", {
  set.seed(401)
  n <- 7; p <- 4
  X <- matrix(rnorm(n * p), n, p)
  y <- rnorm(n)
  B <- rbind(c(10, 20, 30), matrix(rnorm(p * 3), p, 3))
  right <- sweep(X %*% B[-1, ], 2, B[1, ], "+")
  got <- calcExtY(X, y, B, family = "gaussian", multi.method = "ind")$y.external
  expect_equal(unname(got), unname(right), tolerance = 1e-12)
  # one model at a time gives the same columns
  for (k in 1:3) {
    one <- calcExtY(X, y, B[, k, drop = FALSE], family = "gaussian", multi.method = "ind")$y.external
    expect_equal(drop(one), drop(right[, k]), tolerance = 1e-12)
  }
  # binomial: the intercept is inside the link
  yb <- rbinom(n, 1, 0.5)
  Bb <- rbind(c(-1, 0.5, 2), B[-1, ])
  gotb <- calcExtY(X, yb, Bb, family = "binomial", multi.method = "ind")$y.external
  expect_equal(unname(gotb), unname(stats::plogis(sweep(X %*% Bb[-1, ], 2, Bb[1, ], "+"))), tolerance = 1e-12)
})

test_that("stacking uses each model's own intercept", {
  set.seed(402)
  n <- 200; p <- 10
  X <- matrix(rnorm(n * p), n, p)
  b <- rnorm(p, 0, 0.5)
  y <- 50 + drop(X %*% b) + rnorm(n)
  B <- rbind(c(50, 40, 65), cbind(b, b + rnorm(p, 0, 0.3), b + rnorm(p, 0, 0.3)))
  Y <- sweep(X %*% B[-1, ], 2, B[1, ], "+")
  ext <- calcExtY(X, y, B, family = "gaussian", multi.method = "stacking")
  w <- BRIER:::stack_weights(crossprod(Y), as.numeric(crossprod(Y, y)))$weights
  expect_equal(ext$stack$weights, w, tolerance = 1e-10)
  expect_equal(drop(ext$y.external), drop(Y %*% w), tolerance = 1e-10)
})
