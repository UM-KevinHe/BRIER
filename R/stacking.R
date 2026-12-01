# =============================================================================
# Stacking weights: one solver for every shape and family.
#
# Both entry points used to solve NORMAL EQUATIONS directly:
#
#   BRIERs   w = solve(crossprod(B, XtX %*% B), crossprod(B, XtY))   calcExtXtY
#   BRIERi   w = solve(crossprod(Y), crossprod(Y, z))                stacking_gaussian
#
# Normal equations square the condition number. External panels are collinear by
# construction, so even after deduplication the Gram can be near singular and the
# weights then blow up. Measured on the ten-trait height application: the raw Gram
# reached rcond 3.5e-11 on one trait and 7e-16 on another, while the equilibrated
# Gram stayed above 1e-3 in every set.
#
# The fix, and it is the same fix that application used:
#
#   1. EQUILIBRATE. Scale the Gram to unit diagonal, D = diag(G)^(-1/2), and solve
#      on D G D and D h. Jacobi preconditioning: the same solution in exact
#      arithmetic, a far better conditioned system in floating point.
#   2. SOLVE ON THE EIGENDECOMPOSITION, inverting only directions above a relative
#      tolerance. This reduces to the ordinary solve when the Gram is well
#      conditioned and returns a finite, minimum-norm answer when it is not,
#      instead of a wild one.
#   3. REPORT what happened: the condition number before and after equilibration,
#      and how many directions were dropped. A caller should be able to see that
#      truncation occurred rather than infer it from strange weights.
#
# The free solve has no ridge: truncation is parameter free, and a ridge would
# change the estimator rather than the arithmetic (Ray, 2026-09-24).
#
# RIDGE STACKING (multi.method = "stacking.r"; Ray, 2026-11-28) is a separate
# estimator on the same equilibrated eigendecomposition: the weights are shrunk
# towards zero by a penalty nu, and nu is NOT tuned. It is the empirical Bayes
# value, the maximiser of the marginal likelihood of the stacking regression
# (.eb_penalty below). This is the only rule the package offers for nu. It is the
# routine of the MGI application, ported so the package and the manuscript agree.
#
# The constrained variant solves the same quadratic under the constraint
# w >= 0 and sum(w) = 1. A quadratic objective (BRIERs, and BRIERi with a
# gaussian response) is solved EXACTLY by quadprog::solve.QP on the equilibrated
# scale (.constrained_quadratic below). The MGI application used solve.QP on the
# raw scale; the two agree except where the models of a panel differ in size by
# many orders of magnitude, where only the equilibrated solve is accurate.
# The binomial and poisson losses of BRIERi are not quadratic and are
# solved by projected gradient with Armijo backtracking and a Barzilai-Borwein
# trial step, stopped on the KKT residual rather than on the objective.
#
# Until 2026-11-28 the quadratic case used the projected gradient too. On
# strongly collinear panels of very different scale (the unscreened panels of
# the MGI application, 20 to 154 models) it ran into its iteration limit far
# from the optimum and said nothing. Every constrained solve now reports its
# KKT residual and WARNS when the residual shows that it did not converge.
# =============================================================================

#' Projection onto the constrained weight set
#'
#' The constrained set is w >= 0 with sum(w) = 1 (the probability simplex). This
#' is its Euclidean projection, by Duchi et al. (2008): sort descending, find the
#' largest index whose shifted value stays positive, subtract the implied
#' threshold and clamp at zero.
#'
#' @param v A numeric vector.
#' @return A numeric vector of the same length, non-negative and summing to one.
#' @keywords internal
.project_weights <- function(v) {
  K <- length(v)
  if (K == 1L) { return(1) }
  u <- sort(v, decreasing = TRUE)
  cs <- cumsum(u)
  ok <- u - (cs - 1) / seq_len(K) > 0
  rho <- if (any(ok)) max(which(ok)) else 1L
  theta <- (cs[rho] - 1) / rho
  w <- pmax(v - theta, 0)
  s <- sum(w)
  if (!is.finite(s) || s <= 0) { rep(1 / K, K) } else { w / s }
}

#' KKT residual of the constrained problem
#'
#' For min f(w) subject to sum(w) = 1 and w >= 0 the conditions are: some lambda
#' with g_k = lambda wherever w_k > 0, and g_k >= lambda wherever w_k = 0. The
#' residual below is zero exactly at an optimum and is scale free, so it can
#' certify the answer where a stalled objective cannot.
#'
#' @param w A numeric weight vector on the simplex.
#' @param g The gradient at \code{w}.
#' @param active_tol Weights above this are treated as active.
#' @return A non-negative scalar, or NA when no weight is active.
#' @keywords internal
.kkt_residual <- function(w, g, active_tol = 1e-10) {
  on <- w > active_tol
  if (!any(on)) { return(NA_real_) }
  lam <- mean(g[on])
  spread_on <- if (sum(on) > 1L) max(g[on]) - min(g[on]) else 0
  short_off <- if (any(!on)) max(0, lam - min(g[!on])) else 0
  scale <- max(1e-12, max(abs(g)))
  max(spread_on, short_off) / scale
}

#' Projected gradient for the constrained problem
#'
#' Armijo backtracking with a Barzilai-Borwein trial step, stopped on the KKT
#' residual. Convex objective assumed.
#'
#' @param fn Objective, taking a weight vector.
#' @param gr Gradient, taking a weight vector.
#' @param K Number of weights.
#' @param w_init Optional starting point; defaults to equal weights.
#' @param maxit Maximum outer iterations.
#' @param tol Relative objective tolerance for the stall test.
#' @param patience Stop after this many consecutive iterations without a relative
#'   objective improvement above \code{tol}. The KKT residual can plateau just
#'   above \code{kkt_tol} while the weights no longer move, and without this the
#'   solver runs to \code{maxit} for no change in the answer.
#' @param kkt_tol Stop once the KKT residual falls below this.
#' @param step0 Initial step length.
#' @return A list with \code{w}, \code{value}, \code{iters} and \code{kkt}.
#' @keywords internal
.constrained_solve <- function(fn, gr, K, w_init = NULL, maxit = 20000L,
                           tol = 1e-15, kkt_tol = 1e-8, step0 = 1,
                           patience = 50L) {
  w <- if (is.null(w_init)) rep(1 / K, K) else .project_weights(w_init)
  f <- fn(w)
  g <- gr(w)
  step <- step0
  iters <- 0L
  stalled <- 0L
  for (it in seq_len(maxit)) {
    iters <- it
    moved <- FALSE
    for (ls in seq_len(80L)) {
      w_try <- .project_weights(w - step * g)
      d <- w_try - w
      f_try <- fn(w_try)
      if (is.finite(f_try) && f_try <= f + 1e-4 * sum(g * d)) {
        moved <- TRUE
        break
      }
      step <- step / 2
      if (step < 1e-18) { break }
    }
    if (!moved) { break }
    g_try <- gr(w_try)
    sv <- w_try - w
    yv <- g_try - g
    sy <- sum(sv * yv)
    step <- if (is.finite(sy) && sy > 0) {
      max(1e-14, min(1e14, sum(sv * sv) / sy))
    } else {
      step * 2
    }
    delta <- f - f_try
    w <- w_try
    f <- f_try
    g <- g_try
    kk <- .kkt_residual(w, g)
    if (is.finite(kk) && kk < kkt_tol) { break }
    stalled <- if (delta <= tol * max(1, abs(f))) stalled + 1L else 0L
    if (stalled >= patience) { break }
  }
  list(w = w, value = f, iters = iters, kkt = .kkt_residual(w, gr(w)))
}

#' Exact solve of the constrained quadratic problem
#'
#' Minimises \eqn{w'Gw - 2h'w} under \eqn{w \ge 0}, \eqn{\sum_k w_k = 1} by
#' the dual active set method of Goldfarb and Idnani
#' (\code{\link[quadprog]{solve.QP}}).
#'
#' The problem is EQUILIBRATED first, as in the free solve: with
#' \eqn{D = \mathrm{diag}(G)^{-1/2}} and \eqn{w = Du}, it becomes
#' \eqn{\min_u u'(DGD)u - 2(Dh)'u} under \eqn{u \ge 0},
#' \eqn{\sum_k D_k u_k = 1}, where \eqn{DGD} has a unit diagonal. This is the
#' same problem with the same solution, but \code{solve.QP} is accurate on it
#' when the external models differ in size by many orders of magnitude; on the
#' raw scale it is not (it then stops with a KKT residual of 0.01 or more, or
#' fails). A whisker of \eqn{10^{-10}} on the unit diagonal makes the matrix
#' positive definite, as \code{solve.QP} requires. Once \code{solve.QP} has
#' found which weights are zero, the others are recomputed from the linear
#' system they solve, without the whisker.
#'
#' @param G A K x K symmetric positive semi-definite matrix.
#' @param h A numeric vector of length K.
#' @return The weight vector, or \code{NULL} when the problem cannot be
#'   equilibrated or \code{solve.QP} fails (the caller then falls back to
#'   \code{\link{.constrained_solve}}).
#' @keywords internal
.constrained_quadratic <- function(G, h) {
  K <- ncol(G)
  if (K == 1L) { return(1) }
  dg <- diag(G)
  if (any(!is.finite(dg)) || any(dg <= 0)) { return(NULL) }
  Dv <- 1 / sqrt(dg)
  Ge <- G * outer(Dv, Dv)
  qp <- tryCatch(
    quadprog::solve.QP(
      Dmat = 2 * (Ge + diag(1e-10, K)),
      dvec = 2 * Dv * h,
      Amat = cbind(Dv, diag(K)),
      bvec = c(1, rep(0, K)),
      meq = 1L
    ),
    error = function(e) { NULL }
  )
  if (is.null(qp)) { return(NULL) }
  u <- pmax(qp$solution, 0)
  ## constraint 1 is the sum, constraint k + 1 is u_k >= 0: a weight whose
  ## bound is active at the solution is exactly zero
  u[qp$iact[qp$iact > 1L] - 1L] <- 0
  ## refine: once the support is known, its weights solve a linear system, so
  ## they are recomputed directly (without the whisker). With a = Ge^-1 he and
  ## b = Ge^-1 Dv on the support, u = a - m b, and m makes sum(Dv * u) = 1.
  ## Kept only when every refined weight stays positive.
  on <- u > 0
  refined <- tryCatch(
    {
      ch <- chol(Ge[on, on, drop = FALSE])
      a <- backsolve(ch, forwardsolve(t(ch), (Dv * h)[on]))
      b <- backsolve(ch, forwardsolve(t(ch), Dv[on]))
      a - b * (sum(Dv[on] * a) - 1) / sum(Dv[on] * b)
    },
    error = function(e) { NULL }
  )
  if (!is.null(refined) && all(is.finite(refined)) && all(refined > 0)) {
    u[on] <- refined
  }
  w <- Dv * u
  if (!all(is.finite(w)) || sum(w) <= 0) { return(NULL) }
  w / sum(w)
}

#' Warn when a constrained solve did not converge
#'
#' The KKT residual is zero at the optimum and scale free. A converged solve
#' leaves it at 1e-6 or below; a solve that stopped early leaves it orders of
#' magnitude above. The warning is given above \code{1e-4}.
#'
#' @param kkt The KKT residual of the returned weights.
#' @return \code{NULL}, invisibly.
#' @keywords internal
.check_kkt <- function(kkt) {
  if (is.finite(kkt) && kkt > 1e-4) {
    warning(
      "Constrained stacking did not converge (KKT residual ", signif(kkt, 2),
      "): the weights are not the constrained optimum.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Empirical Bayes penalty of ridge stacking
#'
#' Ridge stacking works on the equilibrated scale, where every external score
#' has unit second moment: \eqn{\tilde G = D G D} with
#' \eqn{D = \mathrm{diag}(G)^{-1/2}}, \eqn{\tilde h = D h},
#' \eqn{\tilde G = V \mathrm{diag}(l) V'} and \eqn{a = V'\tilde h}. The working
#' model is \eqn{y = \tilde S\theta + e} with
#' \eqn{\theta \sim N(0, \tau^2 I)} and \eqn{e \sim N(0, \sigma^2 I)}, where
#' \eqn{\tilde S} holds the equilibrated scores of the \eqn{n} training samples.
#' Writing \eqn{\nu = \sigma^2 / (n\tau^2)} and profiling out \eqn{\sigma^2},
#'
#' \deqn{-2\,\mathrm{loglik}(\nu) = n \log Q(\nu) + \sum_k \log(1 + l_k/\nu) + \mathrm{const},
#'   \qquad Q(\nu) = c - \sum_k \frac{a_k^2}{l_k + \nu},}
#'
#' with \eqn{c} the second moment of the outcome on the scale of \eqn{G} and
#' \eqn{h} (\eqn{c = 1} for a standardized outcome and a correlation-scale
#' \eqn{G} and \eqn{h}; \eqn{c = y'y} when \eqn{G = Y'Y} and \eqn{h = Y'y}).
#' Multiplying \eqn{G}, \eqn{h} and \eqn{c} by one constant only adds a constant
#' to the criterion, so the penalty does not depend on that common scale.
#'
#' The criterion need not be unimodal, so it is evaluated on a log grid of 401
#' values from \eqn{10^{-8}} to \eqn{10^{8}} times the largest eigenvalue and then
#' refined between the neighbours of the best grid value.
#'
#' @param l Eigenvalues of the equilibrated Gram (the retained directions).
#' @param a The cross-product vector in the eigen-basis, \eqn{V'\tilde h}.
#' @param n Sample size of the data behind \code{G} and \code{h}.
#' @param yy Second moment of the outcome on the scale of \code{G} and \code{h}.
#'
#' @return A list with \code{penalty} (the empirical Bayes \eqn{\nu}),
#'   \code{value} (the criterion at it) and \code{range} (the two ends of the
#'   search range).
#' @keywords internal
.eb_penalty <- function(l, a, n, yy = 1) {
  ## -2 loglik at nu = exp(x), up to a constant; Inf where the residual
  ## variance Q is not positive
  eb <- function(x) {
    nu <- exp(x)
    Q <- yy - sum(a^2 / (l + nu))
    if (!is.finite(Q) || Q <= 0) { return(Inf) }
    n * log(Q) + sum(log1p(l / nu))
  }
  rng <- log(c(1e-8, 1e8) * max(l))
  xs <- seq(rng[1], rng[2], length.out = 401L)
  fx <- vapply(xs, eb, numeric(1))
  if (!any(is.finite(fx))) {
    stop("The empirical Bayes criterion of ridge stacking is not finite anywhere: ",
         "check that the Gram, the cross-product and the outcome are on the same scale.",
         call. = FALSE)
  }
  i <- which.min(fx)
  lo <- xs[max(1L, i - 1L)]
  hi <- xs[min(length(xs), i + 1L)]
  o <- stats::optimize(eb, c(lo, hi))
  x.min <- if (o$objective <= fx[i]) o$minimum else xs[i]
  list(penalty = exp(x.min), value = min(o$objective, fx[i]), range = exp(rng))
}

#' Ridge stacking weights at a given penalty
#'
#' The weights \eqn{w(\nu) = D V \mathrm{diag}\{1/(l + \nu)\} a}, which minimise
#' \eqn{w'Gw - 2w'h + \nu\, w' \mathrm{diag}(G)\, w}: a ridge on the equilibrated
#' scale, so the penalty does not depend on the scale of each external model.
#' At \eqn{\nu = 0} these are the weights of the free solve.
#'
#' @param Dv The equilibration vector, \eqn{\mathrm{diag}(G)^{-1/2}}.
#' @param V Eigenvectors of the equilibrated Gram (the retained directions).
#' @inheritParams .eb_penalty
#' @param penalty The ridge penalty \eqn{\nu \ge 0}.
#'
#' @return The numeric weight vector, one entry per external model.
#' @keywords internal
.ridge_weights <- function(Dv, V, l, a, penalty) {
  Dv * drop(V %*% (a / (l + penalty)))
}

#' Stacking weights from a Gram matrix and a cross-product vector
#'
#' Solves \eqn{\min_w w'Gw - 2w'h}, which is the stacking least-squares problem
#' in whatever metric the caller supplies: \eqn{G = B' X'X B} and \eqn{h = B'X'y}
#' for the summary-statistic shape, \eqn{G = Y'Y} and \eqn{h = Y'z} for the
#' individual-level shape. One routine so the two shapes cannot drift apart.
#'
#' The unconstrained solve equilibrates the Gram to unit diagonal and inverts
#' only the eigen-directions above a relative tolerance, so a near-singular panel
#' returns a finite minimum-norm answer rather than an arbitrary one. The
#' constrained solve minimises the same quadratic under the constraint, exactly
#' (\code{\link{.constrained_quadratic}}), and warns when its KKT residual
#' shows that the weights are not the optimum. The
#' ridge solve (\code{ridge = TRUE}) shrinks the weights of the same
#' eigendecomposition by the empirical Bayes penalty of
#' \code{\link{.eb_penalty}}; it is unconstrained.
#'
#' @param G A symmetric K x K Gram matrix.
#' @param h A numeric vector of length K.
#' @param constrain Logical. \code{FALSE} (default) for the ordinary solve,
#'   \code{TRUE} to constrain the weights to the probability simplex.
#' @param tol Relative eigenvalue tolerance: directions whose eigenvalue is below
#'   \code{tol} times the largest are dropped. Only used when
#'   \code{constrain = FALSE}.
#' @param kkt_tol Stopping tolerance on the KKT residual of the projected
#'   gradient, which the constrained solve uses only where the exact solve
#'   fails.
#' @param ridge Logical. \code{TRUE} for ridge stacking with the empirical
#'   Bayes penalty. Not together with \code{constrain = TRUE}.
#' @param n Sample size of the data behind \code{G} and \code{h}. Required
#'   when \code{ridge = TRUE}.
#' @param yy Second moment of the outcome on the scale of \code{G} and
#'   \code{h}; only used when \code{ridge = TRUE}. See
#'   \code{\link{.eb_penalty}}.
#'
#' @return A list with:
#' \describe{
#'   \item{weights}{The numeric weight vector, length K.}
#'   \item{constrained}{Whether the constraint was applied.}
#'   \item{rcond_raw}{Reciprocal condition number of \code{G} as supplied.}
#'   \item{rcond_equilibrated}{Reciprocal condition number after equilibration.}
#'   \item{n_dropped}{Eigen-directions dropped by the tolerance (0 when none).}
#'   \item{kkt}{KKT residual of the constrained solve, NA when unconstrained.}
#'   \item{ridge}{Whether the ridge solve was used.}
#'   \item{penalty}{The ridge penalty on the equilibrated scale: the empirical
#'     Bayes value under \code{ridge = TRUE}, 0 for the free solve, NA for the
#'     constrained solve.}
#'   \item{df}{Effective number of external models,
#'     \eqn{\sum_k l_k / (l_k + \nu)}: the number of retained directions for the
#'     free solve, NA for the constrained solve.}
#' }
#'
#' @keywords internal
stack_weights <- function(G, h, constrain = FALSE, tol = 1e-12, kkt_tol = 1e-8,
                          ridge = FALSE, n = NULL, yy = 1) {
  G <- as.matrix(G)
  h <- as.numeric(h)
  K <- ncol(G)
  if (K < 1L) { stop("The external panel is empty: nothing to stack.", call. = FALSE) }
  if (nrow(G) != K) { stop("G must be square.", call. = FALSE) }
  if (length(h) != K) { stop("h must have one entry per column of G.", call. = FALSE) }
  if (ridge && constrain) {
    stop("Ridge stacking is unconstrained: ridge and constrain cannot both be TRUE.", call. = FALSE)
  }
  if (ridge) {
    if (is.null(n) || length(n) != 1L || !is.finite(n) || n <= 0) {
      stop("Ridge stacking needs the training sample size n (one positive number).", call. = FALSE)
    }
    if (length(yy) != 1L || !is.finite(yy) || yy <= 0) {
      stop("yy must be one positive number.", call. = FALSE)
    }
  }
  rc_raw <- tryCatch(rcond(G), error = function(e) NA_real_)

  if (constrain) {
    fn <- function(v) { as.numeric(crossprod(v, G %*% v)) - 2 * sum(h * v) }
    gr <- function(v) { 2 * (as.numeric(G %*% v) - h) }
    ## the exact solve; projected gradient only where the exact solve fails
    w <- .constrained_quadratic(G, h)
    if (is.null(w)) {
      w <- .constrained_solve(fn, gr, K, kkt_tol = kkt_tol)$w
    }
    kkt <- .kkt_residual(w, gr(w))
    .check_kkt(kkt)
    return(list(
      weights = w, constrained = TRUE, rcond_raw = rc_raw,
      rcond_equilibrated = NA_real_, n_dropped = 0L, kkt = kkt,
      ridge = FALSE, penalty = NA_real_, df = NA_real_
    ))
  }

  # equilibrate: unit diagonal, so a fifty-fold spread in model size stops
  # dominating the conditioning
  dg <- diag(G)
  dg[!is.finite(dg) | dg <= 0] <- 1
  Dv <- 1 / sqrt(dg)
  Ge <- G * outer(Dv, Dv)
  Ge <- (Ge + t(Ge)) / 2                     # symmetrise away round-off
  rc_eq <- tryCatch(rcond(Ge), error = function(e) NA_real_)

  ev <- eigen(Ge, symmetric = TRUE)
  lam <- ev$values
  keep <- is.finite(lam) & lam > tol * max(lam, na.rm = TRUE)
  if (!any(keep)) {
    stop("The stacking Gram has no usable directions; the external panel is degenerate.",
         call. = FALSE)
  }
  he <- Dv * h

  # -- Ridge stacking: the same eigendecomposition, shrunk by the EB penalty --
  if (ridge) {
    V <- ev$vectors[, keep, drop = FALSE]
    l <- lam[keep]
    a <- drop(crossprod(V, he))
    eb <- .eb_penalty(l, a, n, yy)
    penalty <- eb$penalty
    if (penalty >= eb$range[2] * (1 - 1e-6)) {
      warning("The empirical Bayes penalty of ridge stacking is at the upper end of its ",
              "search range: the stacked external model is shrunk to (almost) zero.",
              call. = FALSE)
    }
    w <- .ridge_weights(Dv, V, l, a, penalty)
    return(list(
      weights = as.numeric(w), constrained = FALSE, rcond_raw = rc_raw,
      rcond_equilibrated = rc_eq, n_dropped = sum(!keep), kkt = NA_real_,
      ridge = TRUE, penalty = penalty, df = sum(l / (l + penalty))
    ))
  }

  w <- Dv * drop(ev$vectors[, keep, drop = FALSE] %*%
                   ((t(ev$vectors[, keep, drop = FALSE]) %*% he) / lam[keep]))
  list(
    weights = as.numeric(w), constrained = FALSE, rcond_raw = rc_raw,
    rcond_equilibrated = rc_eq, n_dropped = sum(!keep), kkt = NA_real_,
    ridge = FALSE, penalty = 0, df = as.numeric(sum(keep))
  )
}

#' Constrained stacking weights from response-scale predictions
#'
#' The simplex-constrained counterpart of \code{\link{stacking_gaussian}},
#' \code{\link{stacking_binomial}} and \code{\link{stacking_poisson}}: it
#' minimises the same family loss under the constraint \eqn{w \ge 0},
#' \eqn{\sum_j w_j = 1},
#' where the stacked prediction is the convex combination
#' \eqn{\mu_i = \sum_j w_j y_{ij}} on the RESPONSE scale.
#'
#' Losses and their gradients, with \eqn{\partial Q/\partial w_k =
#' \sum_i (\partial Q/\partial \mu_i) y_{ik}}:
#' \describe{
#'   \item{gaussian}{\eqn{Q = \tfrac{1}{2}\sum_i (z_i - \mu_i)^2},
#'     \eqn{\partial Q/\partial \mu_i = \mu_i - z_i}}
#'   \item{binomial}{\eqn{Q = -\sum_i [z_i \log p_i + (1 - z_i)\log(1 - p_i)]},
#'     \eqn{\partial Q/\partial p_i = (p_i - z_i)/(p_i(1 - p_i))}}
#'   \item{poisson}{\eqn{Q = \sum_i [\mu_i - z_i \log \mu_i]},
#'     \eqn{\partial Q/\partial \mu_i = 1 - z_i/\mu_i}}
#' }
#'
#' Each loss is convex in \eqn{\mu} and \eqn{\mu} is linear in \eqn{w}, so the
#' problem is convex on the simplex. The gaussian loss is quadratic and is
#' solved exactly (\code{\link{.constrained_quadratic}}); the binomial and
#' poisson losses are solved by projected gradient
#' (\code{\link{.constrained_solve}}). Either way the KKT residual of the
#' returned weights is reported, and a warning is given when it shows that the
#' solve did not converge.
#'
#' A softmax reparameterisation \eqn{w_k = e^{\alpha_k}/\sum_j e^{\alpha_j}}
#' reaches the same optimum and was used to derive these gradients independently;
#' it is not used here because it cannot put a weight exactly at zero and because
#' it carries a flat direction (adding a constant to every alpha leaves w
#' unchanged).
#'
#' @param Y An n x m matrix of external predictions on the response scale:
#'   probabilities for binomial, positive rates for poisson.
#' @param z The target response, length n.
#' @param family One of "gaussian", "binomial", "poisson".
#' @param w_init Optional starting weights of the projected gradient; defaults
#'   to equal weights.
#' @param kkt_tol Stopping tolerance on the KKT residual of the projected
#'   gradient.
#' @param eps Clamp keeping binomial probabilities inside \code{[eps, 1 - eps]}
#'   and poisson rates above \code{eps}, so the loss stays finite at the boundary.
#'
#' @return A list with \code{weights}, \code{constrained} (always \code{TRUE}),
#'   \code{fitted}, \code{value}, \code{kkt} and \code{iters} (0 for the
#'   exact solve).
#'
#' @keywords internal
stack_weights_response <- function(Y, z, family = c("gaussian", "binomial", "poisson"),
                                   w_init = NULL, kkt_tol = 1e-8, eps = 1e-8) {
  family <- match.arg(family)
  Y <- as.matrix(Y)
  z <- as.numeric(z)
  m <- ncol(Y)
  if (nrow(Y) != length(z)) { stop("Y and z must have the same number of rows.", call. = FALSE) }
  if (m < 2L) {
    return(list(weights = 1, constrained = TRUE, fitted = drop(Y),
                value = NA_real_, kkt = NA_real_, iters = 0L))
  }

  mu_of <- function(w) { drop(Y %*% w) }
  if (family == "gaussian") {
    fn <- function(w) { r <- z - mu_of(w); 0.5 * sum(r * r) }
    gr <- function(w) { as.numeric(crossprod(Y, mu_of(w) - z)) }
  } else if (family == "binomial") {
    fn <- function(w) {
      p <- pmin(pmax(mu_of(w), eps), 1 - eps)
      -sum(z * log(p) + (1 - z) * log1p(-p))
    }
    gr <- function(w) {
      p <- pmin(pmax(mu_of(w), eps), 1 - eps)
      as.numeric(crossprod(Y, (p - z) / (p * (1 - p))))
    }
  } else {
    fn <- function(w) {
      mu <- pmax(mu_of(w), eps)
      sum(mu - z * log(mu))
    }
    gr <- function(w) {
      mu <- pmax(mu_of(w), eps)
      as.numeric(crossprod(Y, 1 - z / mu))
    }
  }

  ## `constrained` is carried on every report, including this one, so a caller
  ## can read $stack without knowing which solver produced it.
  if (family == "gaussian") {
    ## a quadratic loss: the exact solve on G = Y'Y, h = Y'z
    w <- .constrained_quadratic(as.matrix(crossprod(Y)), as.numeric(crossprod(Y, z)))
    if (!is.null(w)) {
      kkt <- .kkt_residual(w, gr(w))
      .check_kkt(kkt)
      return(list(weights = w, constrained = TRUE, fitted = mu_of(w),
                  value = fn(w), kkt = kkt, iters = 0L))
    }
  }
  ft <- .constrained_solve(fn, gr, m, w_init = w_init, kkt_tol = kkt_tol)
  .check_kkt(ft$kkt)
  list(weights = ft$w, constrained = TRUE, fitted = mu_of(ft$w),
       value = ft$value, kkt = ft$kkt, iters = ft$iters)
}

#' Constrained stacking weights by softmax reparameterisation of the constraint
#'
#' An independent route to the same optimum as \code{\link{stack_weights_response}},
#' kept as a cross-check rather than as the implementation. The constraint is
#' absorbed into the parameterisation
#' \eqn{w_k = e^{\alpha_k} / \sum_j e^{\alpha_j}}, so an ordinary unconstrained
#' optimiser can be used. With
#' \eqn{\partial w_k/\partial \alpha_j = w_k(\delta_{kj} - w_j)} the chain rule
#' gives \eqn{\partial \mu_i/\partial \alpha_j = w_j (y_{ij} - \mu_i)} and hence
#'
#' \deqn{\partial Q/\partial \alpha_j = w_j \sum_i (\partial Q/\partial \mu_i)(y_{ij} - \mu_i).}
#'
#' Two reasons this is the cross-check and not the implementation. The weights are
#' strictly positive, so a model that should be dropped only approaches zero as
#' \eqn{\alpha \to -\infty}, and the parameterisation is redundant: adding a
#' constant to every \eqn{\alpha} leaves \eqn{w} unchanged, leaving a flat
#' direction. The last coordinate is therefore pinned at zero as a reference.
#'
#' @inheritParams stack_weights_response
#' @param maxit Maximum iterations for \code{\link[stats]{optim}}.
#' @param reltol Relative convergence tolerance for \code{\link[stats]{optim}}.
#'
#' @return A list with \code{weights}, \code{fitted}, \code{value},
#'   \code{convergence} and \code{alpha}.
#'
#' @keywords internal
stack_weights_softmax <- function(Y, z, family = c("gaussian", "binomial", "poisson"),
                                  maxit = 5000L, reltol = 1e-12, eps = 1e-8) {
  family <- match.arg(family)
  Y <- as.matrix(Y)
  z <- as.numeric(z)
  m <- ncol(Y)
  if (m < 2L) { return(list(weights = 1, fitted = drop(Y), value = NA_real_, convergence = 0L, alpha = 0)) }

  # reference category: alpha_m = 0, removing the flat direction
  w_of <- function(a) { e <- exp(c(a, 0) - max(c(a, 0))); e / sum(e) }
  dQ_dmu <- function(mu) {
    if (family == "gaussian") { mu - z }
    else if (family == "binomial") { p <- pmin(pmax(mu, eps), 1 - eps); (p - z) / (p * (1 - p)) }
    else { m2 <- pmax(mu, eps); 1 - z / m2 }
  }
  obj <- function(a) {
    mu <- drop(Y %*% w_of(a))
    if (family == "gaussian") { r <- z - mu; 0.5 * sum(r * r) }
    else if (family == "binomial") { p <- pmin(pmax(mu, eps), 1 - eps); -sum(z * log(p) + (1 - z) * log1p(-p)) }
    else { m2 <- pmax(mu, eps); sum(m2 - z * log(m2)) }
  }
  grd <- function(a) {
    w <- w_of(a)
    mu <- drop(Y %*% w)
    d <- dQ_dmu(mu)
    # dQ/dalpha_j = w_j sum_i d_i (y_ij - mu_i), for j = 1..m-1
    full <- vapply(seq_len(m), function(j) w[j] * sum(d * (Y[, j] - mu)), numeric(1))
    full[seq_len(m - 1L)]
  }
  op <- stats::optim(
    par = rep(0, m - 1L),
    fn = obj,
    gr = grd,
    method = "BFGS",
    control = list(maxit = maxit, reltol = reltol)
  )
  w <- w_of(op$par)
  list(weights = w, fitted = drop(Y %*% w), value = op$value,
       convergence = op$convergence, alpha = c(op$par, 0))
}

#' Ridge stacking weights for binomial and poisson responses
#'
#' The likelihood counterpart of the ridge solve of \code{\link{stack_weights}}
#' for the response-scale stacking model of \code{\link{stacking_binomial}} and
#' \code{\link{stacking_poisson}}, \eqn{\mu = Y w}. The weights minimise
#'
#' \deqn{-\ell(w) + \frac{\nu}{2} \sum_k G_{kk} (w_k - 1/K)^2,
#'   \qquad G_{kk} = \sum_i y_{ik}^2,}
#'
#' a ridge on the equilibrated scale, as in the gaussian case, with one
#' difference: the weights are shrunk towards equal weights \eqn{1/K}, not towards
#' zero. On the response scale an all-zero weight vector is not a probability
#' (or a rate), whereas equal weights give the average of the external
#' predictions, which always is. A large penalty therefore returns the plain
#' average of the external models, and a penalty of zero returns the weights of
#' \code{"stacking"}.
#'
#' The penalty is set by empirical Bayes, as for the gaussian ridge. On the
#' equilibrated scale \eqn{\theta_k = w_k \sqrt{G_{kk}}} with prior
#' \eqn{\theta \sim N(\theta_0, \nu^{-1} I)}, the Laplace approximation of the
#' marginal likelihood gives, up to a constant,
#'
#' \deqn{-2 \log m(\nu) \approx -2\ell(\hat w_\nu) + \nu \|\hat\theta_\nu - \theta_0\|^2
#'   + \log\det(I + H_\theta / \nu),}
#'
#' with \eqn{H_\theta} the observed information of \eqn{\theta} at the
#' penalised fit. It is minimised over a log grid of \eqn{\nu} from
#' \eqn{10^{-8}} to \eqn{10^{8}} times the largest eigenvalue of the information
#' at equal weights, then refined between the neighbours of the best grid value.
#' The binomial and poisson dispersion is 1, so \eqn{\nu} is on the scale of
#' the log-likelihood (the gaussian penalty of \code{\link{stack_weights}} is on
#' the scale of the residual sum of squares).
#'
#' @param Y An n x m matrix of external predictions on the response scale:
#'   probabilities for binomial, positive rates for poisson.
#' @param z The target response, length n.
#' @param family "binomial" or "poisson".
#' @param n.grid Number of grid values of the penalty.
#' @param eps Bound keeping binomial probabilities inside \code{(eps, 1 - eps)}
#'   and poisson rates above \code{eps}.
#'
#' @return A list with \code{weights}, \code{constrained} (\code{FALSE}),
#'   \code{fitted}, \code{value} (the negative log-likelihood at the weights),
#'   \code{kkt} (\code{NA}), \code{ridge} (\code{TRUE}), \code{penalty} (the
#'   empirical Bayes \eqn{\nu}), \code{df} (effective number of external models,
#'   \eqn{\mathrm{tr}\{H_\theta (H_\theta + \nu I)^{-1}\}}), \code{target}
#'   (the equal weights the ridge shrinks towards) and \code{convergence}
#'   (0 when the final penalised fit converged).
#'
#' @keywords internal
stack_weights_ridge_response <- function(Y, z, family = c("binomial", "poisson"),
                                         n.grid = 121L, eps = 1e-8) {
  family <- match.arg(family)
  Y <- as.matrix(Y)
  z <- as.numeric(z)
  m <- ncol(Y)
  if (nrow(Y) != length(z)) { stop("Y and z must have the same number of rows.", call. = FALSE) }
  if (family == "binomial" && any(!(z %in% c(0, 1)))) {
    stop("z must be binary 0/1.", call. = FALSE)
  }
  if (family == "poisson" && (any(z < 0) || any(abs(z - round(z)) > 1e-8))) {
    stop("z must be nonnegative integer counts.", call. = FALSE)
  }
  w0 <- rep(1 / m, m)
  if (m < 2L) {
    return(list(weights = 1, constrained = FALSE, fitted = drop(Y), value = NA_real_,
                kkt = NA_real_, ridge = TRUE, penalty = NA_real_, df = 1, target = 1,
                convergence = 0L))
  }

  ## equilibration, as in the gaussian ridge: G_kk = sum_i y_ik^2
  gkk <- colSums(Y^2)
  gkk[!is.finite(gkk) | gkk <= 0] <- 1
  Dv <- 1 / sqrt(gkk)

  mu_of <- function(w) { drop(Y %*% w) }
  valid <- function(mu) {
    if (family == "binomial") { all(mu > eps & mu < 1 - eps) } else { all(mu > eps) }
  }
  nll <- function(w) {
    mu <- mu_of(w)
    if (!valid(mu)) { return(Inf) }
    if (family == "binomial") {
      -sum(z * log(mu) + (1 - z) * log1p(-mu))
    } else {
      sum(mu - z * log(mu))
    }
  }
  nll_grad <- function(w) {
    mu <- mu_of(w)
    if (family == "binomial") {
      as.numeric(crossprod(Y, (mu - z) / (mu * (1 - mu))))
    } else {
      as.numeric(crossprod(Y, 1 - z / mu))
    }
  }
  ## observed information of w at w (second derivative of the negative log-likelihood)
  nll_hess <- function(w) {
    mu <- mu_of(w)
    cc <- if (family == "binomial") { z / mu^2 + (1 - z) / (1 - mu)^2 } else { z / mu^2 }
    crossprod(Y, Y * cc)
  }

  ## the penalised fit at penalty nu, from a valid start
  fit_at <- function(nu, start) {
    pen <- function(w) { 0.5 * nu * sum(gkk * (w - w0)^2) }
    fn <- function(w) {
      v <- nll(w)
      if (!is.finite(v)) { return(1e300) }
      v + pen(w)
    }
    gr <- function(w) {
      if (!valid(mu_of(w))) { return(rep(0, m)) }
      nll_grad(w) + nu * gkk * (w - w0)
    }
    o <- stats::optim(start, fn, gr, method = "BFGS",
                      control = list(maxit = 10000L, reltol = 1e-12))
    list(w = o$par, convergence = o$convergence)
  }

  ## -2 log marginal likelihood (Laplace), up to a constant
  criterion <- function(nu, w) {
    th <- (w - w0) / Dv
    Ht <- nll_hess(w) * outer(Dv, Dv)
    ld <- determinant(diag(m) + Ht / nu, logarithm = TRUE)
    if (ld$sign <= 0) { return(Inf) }
    2 * nll(w) + nu * sum(th^2) + as.numeric(ld$modulus)
  }

  l0 <- eigen(nll_hess(w0) * outer(Dv, Dv), symmetric = TRUE, only.values = TRUE)$values
  lmax <- max(l0[is.finite(l0)])
  if (!is.finite(lmax) || lmax <= 0) {
    stop("The information of the stacking weights is not positive at equal weights: ",
         "check the external predictions.", call. = FALSE)
  }
  rng <- log(c(1e-8, 1e8) * lmax)
  xs <- rev(seq(rng[1], rng[2], length.out = n.grid))   # from strong to weak shrinkage
  fx <- numeric(length(xs))
  ws <- matrix(NA_real_, length(xs), m)
  start <- w0
  for (g in seq_along(xs)) {
    ft <- fit_at(exp(xs[g]), start)
    ws[g, ] <- ft$w
    fx[g] <- criterion(exp(xs[g]), ft$w)
    if (is.finite(fx[g])) { start <- ft$w }             # warm start along the path
  }
  if (!any(is.finite(fx))) {
    stop("The empirical Bayes criterion of ridge stacking is not finite anywhere.", call. = FALSE)
  }
  i <- which.min(fx)
  lo <- xs[min(length(xs), i + 1L)]
  hi <- xs[max(1L, i - 1L)]
  crit_x <- function(x) {
    ft <- fit_at(exp(x), ws[i, ])
    criterion(exp(x), ft$w)
  }
  o <- stats::optimize(crit_x, c(lo, hi))
  x.min <- if (is.finite(o$objective) && o$objective <= fx[i]) o$minimum else xs[i]
  penalty <- exp(x.min)
  if (x.min >= rng[2] - 1e-6) {
    warning("The empirical Bayes penalty of ridge stacking is at the upper end of its ",
            "search range: the stacked external model is the plain average of the ",
            "external models.", call. = FALSE)
  }
  ft <- fit_at(penalty, ws[i, ])
  w <- ft$w
  Ht <- nll_hess(w) * outer(Dv, Dv)
  df <- sum(diag(solve(Ht + penalty * diag(m), Ht)))
  list(
    weights = as.numeric(w), constrained = FALSE, fitted = mu_of(w), value = nll(w),
    kkt = NA_real_, ridge = TRUE, penalty = penalty, df = df, target = w0,
    convergence = ft$convergence
  )
}
