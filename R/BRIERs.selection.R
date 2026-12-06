#' Model selection for BRIER.S fits
#'
#' Selects the optimal eta combination and lambda value from a fitted
#' \code{BRIERs} object using either summary-statistic-based information
#' criteria or held-out validation data.
#'
#' @param object An object of class \code{"BRIER"} from \code{\link{BRIERs}}.
#' @param criteria A string specifying the selection criterion. One of:
#'   \itemize{
#'     \item Summary-stat criteria:
#'       \code{"AIC"}, \code{"HQIC"}, \code{"BIC"} (require \code{TN},
#'       optionally \code{h2});
#'       \code{"pseu.val"} (requires \code{XtX} and \code{sumstats}).
#'     \item Validation criteria (held-out data):
#'       \code{"gaussian.mspe"}, \code{"gaussian.rsq"},
#'       \code{"binomial.dev"}, \code{"binomial.mcfrsq"},
#'       \code{"binomial.tjursq"}, \code{"binomial.auc"},
#'       \code{"poisson.dev"}.
#'   }
#' @param X.val A numeric matrix of validation predictors (n_val x p),
#'   STANDARDIZED by its own moments (for example
#'   \code{standardize_X(X.val)$standardized}). Required for validation
#'   criteria. A \code{BRIERs} model is on the standardized scale and has no
#'   intercept; the data are used as given and are not standardized here. A
#'   warning is given when they are clearly not standardized.
#' @param y.val A numeric response vector for validation (length n_val).
#'   Required for validation criteria. For a gaussian outcome it must be
#'   standardized by its own moments too; a binary or count outcome is passed
#'   as it is.
#' @param XtX A p x p sparse LD matrix. Required for \code{"pseu.val"}.
#' @param sumstats A data.frame of GWAS summary statistics (with \code{corr}
#'   column). Required for \code{"pseu.val"}.
#' @param TN Integer. Training sample size. Required for \code{"AIC"},
#'   \code{"HQIC"} and \code{"BIC"}.
#' @param h2 Heritability of the outcome, at least 0 and below 1, used by
#'   \code{"AIC"}, \code{"HQIC"} and \code{"BIC"}. Defaults to 0.
#'
#' @details
#' The information criteria are
#' \deqn{IC = (b'Rb - 2 b'r) + \kappa \, (1 - h2) \, df / TN,}
#' with \eqn{\kappa = 2} (\code{"AIC"}), \eqn{2 \log \log TN}
#' (\code{"HQIC"}) and \eqn{\log TN} (\code{"BIC"}), where \eqn{b} are the
#' coefficients, \eqn{R} the LD matrix and \eqn{r} the marginal correlations
#' of the fit, and \eqn{df} is the count of nonzero coefficients (or the trace
#' of the fit made with \code{df.method}) divided by \eqn{1 + \sum \eta}.
#' This is the known-variance form on the standardized outcome, whose residual
#' variance is \eqn{1 - h2}.
#'
#' The earlier criteria \code{"Cp"} and \code{"GIC"} were removed: they are
#' \code{"AIC"} and \code{"BIC"}, with the same formulas.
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
#' @seealso \code{\link{BRIERs}}, \code{\link{BRIERi.selection}},
#'   \code{\link{BRIERfull.selection}}, \code{\link{coef.BRIER}},
#'   \code{\link{predict.BRIER}}
#'
#' @examples
#' \dontrun{
#' fit <- BRIERs(
#'   sumstats, XtX, family = "gaussian",
#'   eta.list = list(c(0, 0.5, 1, 2)),
#'   beta.external = beta.external
#' )
#'
#' # summary-stat selection
#' sel <- BRIERs.selection(fit, criteria = "HQIC", TN = 50000, h2 = 0.3)
#'
#' # pseudo-validation
#' sel.pv <- BRIERs.selection(
#'   fit, criteria = "pseu.val",
#'   XtX = XtX, sumstats = sumstats
#' )
#'
#' # validation
#' sel.val <- BRIERs.selection(
#'   fit, criteria = "gaussian.mspe",
#'   X.val = X.val, y.val = y.val
#' )
#'
#' coef(sel)
#' }
#'
#' @export
BRIERs.selection <- function(
  object,
  criteria = c(
    "AIC", "HQIC", "BIC", "pseu.val",
    "gaussian.mspe", "gaussian.rsq",
    "binomial.dev", "binomial.mcfrsq", "binomial.tjursq",
    "binomial.auc", "poisson.dev"
  ),
  X.val = NULL, y.val = NULL,
  XtX = NULL, sumstats = NULL, TN = NULL, h2 = 0
) {

  if (!inherits(object, "BRIER")) {
    stop("Object must be of class 'BRIER', got '", class(object)[1], "'.", call. = FALSE)
  }

  check_removed_criteria(criteria, module = "BRIERs")
  criteria <- match.arg(criteria)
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
    .warn_val_scale(X.val, y.val, criteria)

    # reuse the same validation() function as BRIERi.selection
    eta.lambda <- do.call(rbind, lapply(seq_len(n.fits), function(i) {
      validation(i, object, X.val, y.val, criteria)
    }))

  # -- Summary-based criteria --
  } else {
    if (criteria %in% c("AIC", "HQIC", "BIC") && is.null(TN)) {
      stop("Training sample size TN must be provided for ", criteria, ".", call. = FALSE)
    }
    if (criteria == "pseu.val" && (is.null(XtX) || is.null(sumstats))) {
      stop("XtX and sumstats must be provided for pseudo-validation.", call. = FALSE)
    }

    eta.lambda <- do.call(rbind, lapply(seq_len(n.fits), function(i) {
      ic_selection_S(i, object, XtX, sumstats, TN, h2, criteria)
    }))
  }
  eta.lambda <- selection_boundary(eta.lambda, object)

  # -- Find optimal eta and lambda --
  eta.min.index    <- which.min(eta.lambda$measure.min)
  eta.min          <- object$eta.grid[eta.min.index, ]
  lambda.min.index <- eta.lambda$lambda.min.index[eta.min.index]
  lambda.min       <- eta.lambda$lambda.min[eta.min.index]

  if (ncol(object$eta.grid) == 1) {
    cat("Best eta:", round(eta.min, 3), "\n")
  } else {
    cat("Best eta: (", paste(round(eta.min, 3), collapse = ", "), ")\n")
  }
  cat("Best lambda:", round(lambda.min, 3), "\n")

  # -- Build output: inherit BRIER object and add selection results --
  out <- object
  out$criteria         <- criteria
  out$eta.min          <- eta.min
  out$eta.min.index    <- eta.min.index
  out$lambda.min       <- lambda.min
  out$lambda.min.index <- lambda.min.index
  out$eta.lambda       <- eta.lambda
  class(out) <- c("BRIER.selection", "BRIER")
  out
}


# -- Internal helper: summary-stat information criteria --

ic_selection_S <- function(i, object, XtX, sumstats, TN, h2, criteria) {

  fit    <- object$res[[i]]
  lambda <- fit$lambda
  eta    <- fit$eta
  dev    <- fit$deviance

  # sanity check
  if (!all(abs(eta - object$eta.grid[i, ]) < 1e-10)) {
    stop(paste0(
      "Mismatch: fit$eta = (", paste(round(eta, 4), collapse = ", "),
      ") but eta.grid[", i, ", ] = (",
      paste(round(object$eta.grid[i, ], 4), collapse = ", "), ")."
    ), call. = FALSE)
  }

  if (is.null(dev)) { stop("fit$deviance is required for model selection.", call. = FALSE) }

  # The trace df when the fit was made with df.method = "divergence" or "lqa".
  df <- (if (!is.null(fit$df.eff)) fit$df.eff else fit$k) / (1 + sum(eta))

  ## THE CRITERION. The known-variance form on the standardized outcome:
  ## mspe = 1 - 2 b'r + b'Rb and the residual variance is 1 - h2, so
  ## mspe / (1 - h2) + kappa df / TN orders the models as
  ## (b'Rb - 2 b'r) + kappa (1 - h2) df / TN does (dev is b'Rb - 2 b'r), with
  ## kappa = 2 (AIC), 2 log(log(TN)) (HQIC) and log(TN) (BIC). AIC and BIC are
  ## the formulas the removed names "Cp" and "GIC" computed.
  measure <- if (criteria %in% c("AIC", "HQIC", "BIC")) {
    if (is.null(h2)) { h2 <- 0 }
    if (length(h2) != 1L || !is.finite(h2) || h2 < 0 || h2 >= 1) {
      stop("h2 must be a single number, at least 0 and below 1.", call. = FALSE)
    }
    if (criteria == "HQIC" && TN < 3) {
      stop("HQIC needs a training sample size TN of at least 3.", call. = FALSE)
    }
    kappa <- switch(criteria, AIC = 2, HQIC = 2 * log(log(TN)), BIC = log(TN))
    dev + (1 - h2) * kappa * df / TN

  } else if (criteria == "pseu.val") {
    corr <- as.numeric(as.vector(sumstats$corr))
    -pseudo_validation(fit$beta, XtX, corr)

  } else {
    stop("criteria must be one of 'AIC', 'HQIC', 'BIC', or 'pseu.val'.", call. = FALSE)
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


# -- Internal: warn when validation data for a BRIERs model are not standardized --
#
# A BRIERs model is on the standardized scale and has no intercept, so its
# validation data must be standardized: X.val, and y.val for a gaussian outcome,
# each by ITS OWN moments. The selection functions use the data as given and do
# not standardize them (the caller, or the agent, does). Data passed as
# collected give a meaningless criterion and a wrong pick without any error, so
# this check warns when the data are CLEARLY not standardized. The bounds are
# loose on purpose: validation data standardized with other moments than their
# own (not recommended) still pass. Nothing is changed in the data.
#
# Columns are checked on a spread of at most 2,000 of them, to keep this cheap
# on a genome-wide matrix.
#
# The same check serves a BRIERi or BRIERfull fit made with std.model = TRUE
# (module = "std.model"), which is on the standardized scale too, with an intercept.

.warn_val_scale <- function(X.val, y.val, criteria, module = c("BRIERs", "std.model")) {
  module <- match.arg(module)
  why.x <- if (module == "BRIERs") {
    "A BRIERs model is on the standardized scale and has no intercept"
  } else {
    "This fit is a standardized model (std.model = TRUE)"
  }
  why.y <- if (module == "BRIERs") {
    "For a gaussian outcome a BRIERs model predicts the standardized outcome"
  } else {
    "For a gaussian outcome a standardized model (std.model = TRUE) predicts the standardized outcome"
  }
  cols <- unique(round(seq(1, ncol(X.val), length.out = min(ncol(X.val), 2000L))))
  part <- X.val[, cols, drop = FALSE]
  col.mean <- colMeans(part)
  col.sd <- sqrt(pmax(colMeans(part^2) - col.mean^2, 0))
  col.sd <- col.sd[is.finite(col.sd) & col.sd > 0]
  med.mean <- stats::median(abs(col.mean), na.rm = TRUE)
  med.sd <- if (length(col.sd)) stats::median(col.sd) else NA_real_
  if (isTRUE(med.mean > 0.1) || isTRUE(med.sd < 0.8) || isTRUE(med.sd > 1.25)) {
    warning(
      "X.val does not look standardized (median absolute column mean ", signif(med.mean, 2),
      ", median column SD ", signif(med.sd, 2), "). ", why.x,
      ": standardize X.val by its own moments before selection, ",
      "for example standardize_X(X.val)$standardized.",
      call. = FALSE
    )
  }
  # only the squared error depends on the scale of y.val: the correlation
  # (gaussian.rsq) is the same for y.val in any units
  if (identical(criteria, "gaussian.mspe") && !is.null(y.val)) {
    y.mean <- mean(y.val)
    y.sd <- stats::sd(y.val)
    if (isTRUE(abs(y.mean) > 0.1) || isTRUE(y.sd < 0.8) || isTRUE(y.sd > 1.25)) {
      warning(
        "y.val does not look standardized (mean ", signif(y.mean, 2), ", SD ", signif(y.sd, 2),
        "). ", why.y, ": ",
        "standardize y.val by its own moments before selection.",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

