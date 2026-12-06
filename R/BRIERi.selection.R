#' Model selection for BRIER.I fits
#'
#' Selects the optimal eta combination and lambda value from a fitted
#' \code{BRIERi} object using either information criteria computed on the
#' training data, or held-out validation data.
#'
#' @param object An object of class \code{"BRIER"} from \code{\link{BRIERi}}.
#' @param criteria A string specifying the selection criterion. One of:
#'   \itemize{
#'     \item Information criteria (training data):
#'       \code{"AIC"}, \code{"HQIC"}, \code{"BIC"}, \code{"gcv"}.
#'     \item Validation criteria (held-out data):
#'       \code{"gaussian.mspe"}, \code{"gaussian.rsq"},
#'       \code{"binomial.dev"}, \code{"binomial.mcfrsq"},
#'       \code{"binomial.tjursq"}, \code{"binomial.auc"},
#'       \code{"poisson.dev"}.
#'   }
#' @param X.val A numeric matrix of validation predictors (n_val x p).
#'   Required for validation criteria.
#'   For a fit made with \code{std.model = TRUE}, pass X.val standardized by its
#'   own moments, and y.val too for a gaussian outcome; a warning is given when
#'   they clearly are not.
#' @param y.val A numeric response vector for validation (length n_val).
#'   Required for validation criteria.
#' @param n Optional integer. Sample size to use for the information
#'   criteria. Defaults to \code{length(object$y)}.
#' @param res.var For a Gaussian outcome under \code{"AIC"}, \code{"HQIC"} or
#'   \code{"BIC"}: how the residual variance enters the criterion.
#'   \code{"known"} (default) takes it as \code{y.var * (1 - h2)}.
#'   \code{"estimated"} estimates it in each model as the mean squared error,
#'   which gives the classical \code{log(mspe)} form; that form fails when
#'   there are more predictors than samples. No effect for a binomial or
#'   Poisson outcome.
#' @param y.var Optional numeric. Variance of the outcome, used when
#'   \code{res.var = "known"}. Defaults to \code{var(object$y)}.
#' @param h2 Proportion of the outcome variance explained by the predictors
#'   (the SNP heritability when the predictors are genotypes), at least 0 and
#'   below 1. Used when \code{res.var = "known"}. Defaults to 0.
#' @param ... Not used. It is here so that a call with the earlier argument
#'   \code{var.y} stops with a message naming \code{y.var}.
#'
#' @details
#' The information criteria are
#' \deqn{IC = fit + \kappa \, df / n,}
#' with \eqn{\kappa = 2} (\code{"AIC"}), \eqn{2 \log \log n}
#' (\code{"HQIC"}) and \eqn{\log n} (\code{"BIC"}). The degrees of freedom
#' \eqn{df} are the count of nonzero coefficients (or the trace of the fit made
#' with \code{df.method}) divided by \eqn{1 + \sum \eta}. The fit term is the
#' mean deviance for a binomial or Poisson outcome. For a Gaussian outcome it
#' is \eqn{mspe / (y.var (1 - h2))} with \code{res.var = "known"} and
#' \eqn{\log(mspe)} with \code{res.var = "estimated"}, where \eqn{mspe} is
#' the residual sum of squares divided by \eqn{n}. With the default
#' \code{h2 = 0} the residual variance is taken as the variance of the
#' outcome, which is too large when the predictors explain much of it, so the
#' criterion then leans to smaller models.
#'
#' The earlier criterion \code{"Cp"} was removed: it is \code{"AIC"} with
#' \code{res.var = "known"}.
#'
#' @return An object of class \code{c("BRIER.selection", "BRIER")} which extends
#'   the input \code{object} with the following added elements:
#' \describe{
#'   \item{criteria}{The selection criterion used.}
#'   \item{eta.min}{The eta combination minimising the criterion.}
#'   \item{eta.min.index}{The corresponding row index in \code{eta.grid}.}
#'   \item{lambda.min}{The lambda value minimising the criterion at \code{eta.min}.}
#'   \item{lambda.min.index}{The corresponding lambda index.}
#'   \item{eta.lambda}{A data.frame summarising the optimal lambda for each eta.
#'     Its columns \code{eta.at.max} and \code{lambda.at.end} flag a row whose
#'     eta is the largest value searched, or whose best lambda is the last one
#'     of its path: a pick with either flag may improve on a wider grid.}
#' }
#'
#' @seealso \code{\link{BRIERi}}, \code{\link{BRIERi.cv}},
#'   \code{\link{BRIERs.selection}}, \code{\link{BRIERfull.selection}},
#'   \code{\link{coef.BRIER}}, \code{\link{predict.BRIER}}
#'
#' @examples
#' \dontrun{
#' fit <- BRIERi(
#'   X, y, family = "gaussian",
#'   eta.list = list(c(0, 0.5, 1, 2)),
#'   beta.external = beta.external,
#'   penalty = "LASSO"
#' )
#'
#' # information criterion
#' sel <- BRIERi.selection(fit, criteria = "HQIC")
#'
#' # validation
#' sel.val <- BRIERi.selection(
#'   fit, criteria = "gaussian.mspe",
#'   X.val = X.val, y.val = y.val
#' )
#'
#' coef(sel)
#' }
#'
#' @export
BRIERi.selection <- function(
  object, 
  criteria = c(
    "gcv", "AIC", "HQIC", "BIC",
    "gaussian.mspe", "gaussian.rsq",
    "binomial.dev", "binomial.mcfrsq", "binomial.tjursq",
    "binomial.auc", "poisson.dev"
  ),
  X.val = NULL, y.val = NULL, 
  n = NULL, res.var = c("known", "estimated"), y.var = NULL, h2 = 0,
  ...
) {

  if (!inherits(object, "BRIER")) {
    stop("Object must be of class 'BRIER', got '", class(object)[1], "'.", call. = FALSE)
  }

  check_removed_criteria(criteria, module = "BRIERi")
  check_removed_args(list(...), "BRIERi.selection")
  criteria <- match.arg(criteria)
  res.var <- match.arg(res.var)
  n.fits <- length(object$res)

  # -- Validation-based criteria (need held-out data) --
  if (criteria %in% c(
    "gaussian.mspe", "gaussian.rsq",
    "binomial.dev", "binomial.mcfrsq", "binomial.tjursq",
    "binomial.auc", "poisson.dev"
  )) {
    if (is.null(X.val) || is.null(y.val)) {
      stop("X.val and y.val are required for validation-based criteria.", call. = FALSE)
    }
    X.val <- as.matrix(X.val)
    y.val <- as.numeric(as.vector(y.val))
    if (nrow(X.val) != length(y.val)) {
      stop("X.val and y.val do not have the same number of observations.", call. = FALSE)
    }
    # a standardized model (std.model = TRUE) needs standardized validation data
    if (.is_std_model(object)) { .warn_val_scale(X.val, y.val, criteria, module = "std.model") }

    eta.lambda <- do.call(rbind, lapply(seq_len(n.fits), function(i) {
      validation(i, object, X.val, y.val, criteria)
    }))

  # -- Information criteria (use training data) --
  } else {
    n <- if (!is.null(n)) n else length(object$y)
    s2 <- residual_variance(y.var, h2, object$y)
    eta.lambda <- do.call(rbind, lapply(seq_len(n.fits), function(i) {
      ic_selection(i, object, n, criteria, res.var = res.var, s2 = s2)
    }))
  }
  eta.lambda <- selection_boundary(eta.lambda, object)

  # -- Find optimal eta and lambda --
  eta.min.index <- which.min(eta.lambda$measure.min)
  eta.min <- object$eta.grid[eta.min.index, ]
  lambda.min.index <- eta.lambda$lambda.min.index[eta.min.index]
  lambda.min <- eta.lambda$lambda.min[eta.min.index]

  if (ncol(object$eta.grid) == 1) {
    cat("Best eta: ", round(eta.min, 3), "\n")
  } else {
    cat("Best eta: (", paste(round(eta.min, 3), collapse = ", "), ")\n")
  }
  cat("Best lambda:", round(lambda.min, 3), "\n")

  # -- Build output: inherit BRIER object and add selection results --
  out <- object
  out$criteria <- criteria
  out$eta.min <- eta.min
  out$eta.min.index <- eta.min.index
  out$lambda.min <- lambda.min
  out$lambda.min.index <- lambda.min.index
  out$eta.lambda <- eta.lambda
  class(out) <- c("BRIER.selection", "BRIER")
  out
}


# -- Internal helper: validation (held-out predictive measures) --

validation <- function(i, object, X.val, y.val, criteria) {

  fit <- object$res[[i]]
  eta <- fit$eta
  lambda <- fit$lambda

  # sanity check: eta stored in fit should match eta.grid
  if (!all(abs(eta - object$eta.grid[i, ]) < 1e-10)) {
    stop(paste0(
      "Mismatch: fit$eta = (", paste(round(eta, 4), collapse = ", "),
      ") but eta.grid[", i, ", ] = (",
      paste(round(object$eta.grid[i, ], 4), collapse = ", "), ")."
    ), call. = FALSE)
  }

  mu.pred <- predict.BRIER.eta(fit, X = X.val, type = "response")
  tol <- 1e-8

  if (grepl("binomial", criteria)) {
    mu.pred <- pmin(pmax(mu.pred, tol), 1 - tol)
    null_prob <- mean(y.val)
    null_prob <- pmin(pmax(null_prob, tol), 1 - tol)
  } else if (grepl("poisson", criteria)) {
    mu.pred <- pmax(mu.pred, tol)
  }

  measure <- if (criteria == "gaussian.mspe") {
    colMeans((mu.pred - as.vector(y.val))^2)

  } else if (criteria == "gaussian.rsq") {
    rsq <- as.vector(-cor(mu.pred, as.vector(y.val))^2)
    rsq[is.na(rsq)] <- 0
    rsq

  } else if (criteria == "binomial.dev") {
    # MEAN deviance per validation observation (v1.7.7), the scale of evalMetric(),
    # calcDev() and BRIERi.cv(). Until v1.7.6 this was the total over the validation
    # rows; the selected (eta, lambda) is the same on either scale.
    apply(mu.pred, 2, function(pred) {
      -2 * mean(y.val * log(pred) + (1 - y.val) * log(1 - pred))
    })

  } else if (criteria == "binomial.mcfrsq") {
    null_loglik <- sum(log(null_prob) * y.val + log(1 - null_prob) * (1 - y.val))
    loglik <- colSums(log(mu.pred) * y.val + log(1 - mu.pred) * (1 - y.val))
    -(1 - loglik / null_loglik)

  } else if (criteria == "binomial.tjursq") {
    m1 <- mu.pred[which(y.val == 1), , drop = FALSE]
    m2 <- mu.pred[which(y.val == 0), , drop = FALSE]
    -(colMeans(m1) - colMeans(m2))

  } else if (criteria == "binomial.auc") {
    -apply(mu.pred, 2, function(x) {
      if (all(is.na(x))) { return(NA) }
      pROC::roc(response = y.val, predictor = x, levels = c(0, 1), direction = "<")$auc
    })

  } else if (criteria == "poisson.dev") {
    # MEAN deviance per validation observation (v1.7.7), as binomial.dev above.
    apply(mu.pred, 2, function(mu) {
      term <- ifelse(y.val == 0, 0, y.val * log(y.val / mu))
      2 * mean(term - (y.val - mu))
    })
  }

  measure[!is.finite(measure)] <- NA
  if (all(is.na(measure))) { stop("All validation measures are NA for fit ", i, ".", call. = FALSE) }

  min.idx <- which.min(replace(measure, is.na(measure), Inf))

  # build output with eta values
  eta_vals <- as.data.frame(t(eta))
  colnames(eta_vals) <- paste0("eta_", seq_along(eta))
  cbind(
    data.frame(eta.index = i),
    eta_vals,
    data.frame(
      criteria         = criteria,
      measure.min      = measure[min.idx],
      lambda.min.index = min.idx,
      lambda.min       = lambda[min.idx]
    )
  )
}


# -- Internal helper: information criteria on training data --

ic_selection <- function(i, object, n, criteria, res.var = "known", s2 = NULL) {

  fit <- object$res[[i]]
  lambda <- fit$lambda
  family <- fit$family
  dev <- fit$deviance
  eta <- fit$eta

  # sanity check: eta stored in fit should match eta.grid
  if (!all(abs(eta - object$eta.grid[i, ]) < 1e-10)) {
    stop(paste0(
      "Mismatch: fit$eta = (", paste(round(eta, 4), collapse = ", "),
      ") but eta.grid[", i, ", ] = (",
      paste(round(object$eta.grid[i, ], 4), collapse = ", "), ")."
    ), call. = FALSE)
  }

  if (is.null(dev)) { stop("fit$deviance is required for model selection.", call. = FALSE) }

  # effective df adjusted for external information. df.eff is the trace df when the
  # fit was made with df.method = "divergence" or "lqa"; else the active count.
  df <- (if (!is.null(fit$df.eff)) fit$df.eff else fit$k) / (1 + sum(eta))

  ## THE CRITERION. IC = -(2 / n) loglik + kappa df / n, with kappa = 2 (AIC),
  ## 2 log(log(n)) (HQIC) and log(n) (BIC). Up to a constant, -(2 / n) loglik is
  ##   binomial, Poisson (dispersion 1)        the mean deviance
  ##   Gaussian, residual variance s2 known    mspe / s2
  ##   Gaussian, variance estimated per model  log(mspe)
  ## THE n SCALE. BRIERi.eta normalises the observation weights to sum to one, so
  ## `dev` is a MEAN deviance (mspe = RSS / n for a Gaussian outcome), and the
  ## penalty is divided by n, as in BRIERs.selection. Before v1.4.4 it was not,
  ## which made every penalty n times too heavy.
  ## THE GAUSSIAN SCALE. mspe on its own ties the pick to the units of y, so it is
  ## divided by the residual variance (res.var = "known": s2 = y.var (1 - h2)), or
  ## its logarithm is taken (res.var = "estimated", the profile likelihood). The
  ## log form needs fewer predictors than samples: once the model can fit the data
  ## exactly, mspe goes to zero along the path and the largest model always wins.
  ## That is why "known" is the default.
  measure <- if (criteria %in% c("AIC", "HQIC", "BIC")) {
    if (criteria == "HQIC" && n < 3) {
      stop("HQIC needs a sample size n of at least 3.", call. = FALSE)
    }
    kappa <- switch(criteria, AIC = 2, HQIC = 2 * log(log(n)), BIC = log(n))
    fit.term <- if (family != "gaussian") {
      dev
    } else if (res.var == "known") {
      if (is.null(s2) || length(s2) != 1L || !is.finite(s2) || s2 <= 0) {
        stop("The residual variance y.var * (1 - h2) must be a positive number.", call. = FALSE)
      }
      dev / s2
    } else {
      if (any(dev <= 0)) { dev[dev <= 0] <- .Machine$double.eps }
      log(dev)
    }
    fit.term + kappa * df / n

  } else if (criteria == "gcv") {
    denom <- (1 - df / n)^2
    denom[denom <= 0] <- NA_real_
    (dev / n) / denom

  } else {
    stop("criteria must be one of 'AIC', 'HQIC', 'BIC', or 'gcv'.", call. = FALSE)
  }

  min.idx <- which.min(measure)

  # build output with eta values
  eta_vals <- as.data.frame(t(eta))
  colnames(eta_vals) <- paste0("eta_", seq_along(eta))
  cbind(
    data.frame(eta.index = i),
    eta_vals,
    data.frame(
      criteria         = criteria,
      measure.min      = measure[min.idx],
      lambda.min.index = min.idx,
      lambda.min       = lambda[min.idx]
    )
  )
}


# -- Internal helper: the criteria names removed with the AIC / HQIC / BIC family --
#
# "Cp" and "GIC" are no longer values of `criteria`. A call that still names one
# stops here with the replacement, before match.arg() can turn it into a generic
# "should be one of" error.

check_removed_criteria <- function(criteria, module = c("BRIERi", "BRIERs")) {
  module <- match.arg(module)
  if (!is.character(criteria) || length(criteria) != 1L) { return(invisible(NULL)) }
  if (criteria == "Cp") {
    stop(
      "criteria = \"Cp\" was removed. Use criteria = \"AIC\": ",
      if (module == "BRIERi") {
        "with res.var = \"known\" (the default) it is the same criterion."
      } else {
        "it is the same criterion."
      },
      call. = FALSE
    )
  }
  if (criteria == "GIC") {
    stop(
      "criteria = \"GIC\" was removed. Use criteria = \"BIC\"",
      if (module == "BRIERs") ": it is the same criterion." else ".",
      call. = FALSE
    )
  }
  invisible(NULL)
}


# -- Internal helper: arguments that were renamed --
#
# `dots` is list(...) of a selection or bopt call. `var.y` was renamed `y.var`.
# With `others.allowed = FALSE` any other argument in `dots` is an error too
# (the selection functions take nothing else); the bopt functions pass their
# own `...` on to the fitter, so they check `var.y` only.

check_removed_args <- function(dots, fn, others.allowed = FALSE) {
  if ("var.y" %in% names(dots)) {
    stop(fn, "(): the argument var.y was renamed y.var.", call. = FALSE)
  }
  if (!others.allowed && length(dots) > 0L) {
    stop(
      fn, "(): unused argument(s): ",
      paste(if (is.null(names(dots))) rep("", length(dots)) else names(dots), collapse = ", "),
      call. = FALSE
    )
  }
  invisible(NULL)
}


# -- Internal helper: the residual variance taken as known, y.var * (1 - h2) --

residual_variance <- function(y.var, h2, y) {
  if (is.null(h2) || length(h2) != 1L || !is.finite(h2) || h2 < 0 || h2 >= 1) {
    stop("h2 must be a single number, at least 0 and below 1.", call. = FALSE)
  }
  y.var <- if (!is.null(y.var)) y.var else stats::var(as.numeric(as.vector(y)))
  if (length(y.var) != 1L || !is.finite(y.var) || y.var <= 0) {
    stop("y.var must be a single positive number.", call. = FALSE)
  }
  as.numeric(y.var) * (1 - h2)
}


# -- Internal helper: flag picks at the edge of the searched grid --
#
# eta.at.max: the row's eta is the largest value searched for at least one
# external source (a source given a single value is not counted).
# lambda.at.end: the best lambda of the row is the last one of its path.
# A pick with either flag may improve on a wider grid.

selection_boundary <- function(eta.lambda, object) {
  grid <- as.matrix(object$eta.grid)
  eta.max <- apply(grid, 2, max)
  searched <- apply(grid, 2, function(x) { length(unique(x)) > 1L })
  at.max <- vapply(seq_len(nrow(grid)), function(i) {
    any(searched & grid[i, ] >= eta.max)
  }, logical(1))
  n.lambda <- vapply(object$res, function(fit) { length(fit$lambda) }, integer(1))
  eta.lambda$eta.at.max <- at.max[eta.lambda$eta.index]
  eta.lambda$lambda.at.end <- eta.lambda$lambda.min.index >= n.lambda[eta.lambda$eta.index]
  eta.lambda
}
