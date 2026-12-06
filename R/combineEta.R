#' Combine BRIER fits made on different eta grids
#'
#' Joins two or more fits of the SAME data and settings, made on different eta
#' grids, into one fit, as if the union grid had been fitted at once. The typical
#' use is widening a grid whose selection sat at its top: fit only the new eta
#' values, combine, and select again, instead of refitting the whole grid.
#'
#' \itemize{
#'   \item The inputs must match. Every fit records an input signature when it is
#'     made (\code{input.signature}: fingerprints of the target data and of the
#'     external models, and the settings that change the model, everything but
#'     the eta grid). Fits whose signatures differ are an error by default:
#'     combining them would build a grid on which a selection silently compares
#'     different models. \code{check = "warn"} downgrades this to a warning for a
#'     deliberate use. A difference that only reflects the BRIER version (the
#'     fits were made by different versions, including a setting that one of
#'     those versions did not record) is a warning, and the fits are combined;
#'     with the same version, a setting recorded by one fit only is a real
#'     difference. Each setting is compared across every input that records it.
#'     Fits without a signature (made before it existed, or by \code{BRIERi.cv}
#'     or a \code{*.bopt} function, which do not record one) are compared with the
#'     others on the stored fields (\code{y}, the external predictions,
#'     \code{beta.external}, \code{family}, \code{n}, \code{p}, \code{M}, the
#'     observation weights of a BRIERi fit, the penalty settings), with a warning
#'     that the check was partial: it sees X only through the external
#'     predictions (not at all for a BRIERfull fit or a zero external), and it
#'     does not see the lambda settings, \code{multi.method}, \code{ssr},
#'     \code{dedup.cor} or \code{TN}. Fits that do carry a signature are still
#'     compared on it with each other.
#'   \item The rows of the combined grid are ordered as \code{expand.grid()} orders
#'     the union grid (increasing eta, the first column varying fastest), so the
#'     result has the layout of a single fit of the union grid. An eta row present
#'     in more than one fit is kept once, from the FIRST fit given.
#'   \item Selection results are dropped. A tuned input (from a selection
#'     function, \code{BRIERi.cv} or a \code{*.bopt} function) contributes its fits
#'     only: the selected eta and lambda belong to the old grid and are wrong by
#'     construction once rows are added. The result is an untuned fit of class
#'     \code{"BRIER"}; run a selection function on it.
#' }
#'
#' @param ... Two or more objects of class \code{"BRIER"}, or one list of them.
#' @param check \code{"error"} (default) or \code{"warn"}: what to do when the
#'   inputs of the fits differ.
#' @param tol Relative tolerance under which two eta rows count as the same.
#'   Default \code{1e-8}.
#'
#' @return An untuned fit of class \code{"BRIER"} with \code{res} and
#'   \code{eta.grid} combined, \code{combined.from} (the eta grid of each input,
#'   in the order given) and \code{rectangular}: whether the combined grid is the
#'   full product of its per-external eta values (values within \code{tol} of
#'   each other count as one). \code{eta.list} holds those values, one vector per
#'   external in a list as a single fit stores it, when the grid is rectangular,
#'   and is \code{NULL} when it is not (two or more externals widened on part of
#'   the grid only), where \code{eta.grid} is the record of what was fitted.
#'   \code{std.model} is read from the fits themselves.
#'
#' @seealso \code{\link{subsetEta}}, \code{\link{BRIERi.selection}},
#'   \code{\link{BRIERs.selection}}, \code{\link{BRIERfull.selection}}
#'
#' @examples
#' \dontrun{
#' eta1 <- exp(seq(log(0.1), log(10), length.out = 20))
#' fit1 <- BRIERi(X, y, family = "gaussian", eta.list = list(c(0, eta1)),
#'                beta.external = beta.external)
#' # the selection sat at eta = 10: add five points up to 50
#' eta2 <- exp(seq(log(10), log(50), length.out = 6))[-1]
#' fit2 <- BRIERi(X, y, family = "gaussian", eta.list = list(eta2),
#'                beta.external = beta.external)
#' fit <- combineEta(fit1, fit2)
#' sel <- BRIERi.selection(fit, criteria = "gaussian.mspe", X.val = X.val, y.val = y.val)
#' }
#'
#' @export
combineEta <- function(..., check = c("error", "warn"), tol = 1e-8) {

  check <- match.arg(check)
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1]]) && !inherits(fits[[1]], "BRIER")) {
    fits <- fits[[1]]
  }
  if (length(fits) < 2L) {
    stop("Give two or more BRIER fits to combine.", call. = FALSE)
  }
  fits <- unname(fits)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    stop("tol must be one finite number >= 0.", call. = FALSE)
  }
  ok <- vapply(fits, inherits, logical(1), what = "BRIER")
  if (!all(ok)) {
    stop("Every input must be of class 'BRIER'; input(s) ", paste(which(!ok), collapse = ", "),
         " are not.", call. = FALSE)
  }

  bad <- which(vapply(fits, function(f) length(f$res) != NROW(f$eta.grid), logical(1)))
  if (length(bad)) {
    stop("Input(s) ", paste(bad, collapse = ", "), " have a different number of fits (res) ",
         "and eta rows (eta.grid).", call. = FALSE)
  }

  # -- 1. The inputs must match --
  .check_same_inputs(fits, check)

  # -- 2. Tuned inputs contribute their fits only --
  tuned <- vapply(fits, function(f) !is.null(f$eta.lambda), logical(1))
  if (any(tuned)) {
    message(
      "combineEta: the selection results of input(s) ", paste(which(tuned), collapse = ", "),
      " are dropped; the combined fit is untuned, run a selection function on it."
    )
  }

  # -- 3. Stack the grids, keep the first occurrence of a repeated eta row --
  grids <- lapply(fits, function(f) as.matrix(f$eta.grid))
  ncols <- unique(vapply(grids, ncol, integer(1)))
  if (length(ncols) != 1L) {
    stop("The fits have different numbers of eta columns (", paste(ncols, collapse = ", "),
         "); they cannot come from the same data and settings.", call. = FALSE)
  }
  G <- do.call(rbind, grids)
  R <- do.call(c, lapply(fits, `[[`, "res"))
  keep <- rep(TRUE, nrow(G))
  for (i in seq_len(nrow(G) - 1L)) {
    if (!keep[i]) next
    later <- (i + 1L):nrow(G)
    a <- G[later, , drop = FALSE]
    b <- matrix(G[i, ], nrow = length(later), ncol = ncol(G), byrow = TRUE)
    rel <- abs(a - b) / pmax(abs(a), abs(b), .Machine$double.xmin)
    same <- rowSums(rel > tol) == 0
    keep[later[same]] <- FALSE
  }
  G <- G[keep, , drop = FALSE]
  R <- R[keep]
  # values within tol of each other on an axis are one value (two fits can reach the
  # same eta by different arithmetic): snap each to the first of its cluster, so the
  # order, the axes and the rectangular test see one value
  G <- .snap_grid(G, tol)

  # -- 4. Order as expand.grid orders the union grid (first column fastest) --
  ord <- do.call(order, rev(lapply(seq_len(ncol(G)), function(j) G[, j])))
  G <- G[ord, , drop = FALSE]
  colnames(G) <- paste0("eta_", seq_len(ncol(G)))
  rownames(G) <- NULL

  # -- 5. The combined, untuned fit --
  tuned.fields <- c("criteria", "eta.min", "eta.min.index", "lambda.min", "lambda.min.index",
                    "eta.lambda", "eta.subset", "nfolds", "fold", "bopt")
  out <- fits[[1]]
  out[intersect(names(out), tuned.fields)] <- NULL
  out$res <- R[ord]
  out$eta.grid <- G
  # eta.list describes the grid only when the grid is the full product of its axes;
  # a list with one vector per external, as a single fit stores it
  lay <- .grid_layout(G)
  out$rectangular <- lay$rectangular
  out$eta.list <- if (lay$rectangular) lay$axes else NULL
  out$combined.from <- grids
  # a BRIERi.cv or BRIERi.bopt input records std.model on its fits only
  out$std.model <- .is_std_model(out)
  class(out) <- "BRIER"
  out
}


# -- Internal: are the fits made on the same inputs? --
#
# Three classes of difference:
#   1. a REAL difference (the module, the data, a model setting): an error by default,
#      a warning with check = "warn";
#   2. a VERSION difference (the fits were made by different BRIER versions, so a
#      setting may be recorded by one only because the other version did not record
#      it): a warning, and the fits are combined;
#   3. a fit with no signature at all (made before it existed, or by BRIERi.cv or a
#      *.bopt function): a warning, and that fit is compared with the others on the
#      stored fields.
# The signed fits are compared on their signatures with each other whatever the
# unsigned ones are, and each setting is compared across every signed fit that
# records it (against the first that does), so the result does not depend on the
# order of the inputs.

.fit_module <- function(fit) {
  if (!is.null(fit$input.signature$module)) return(fit$input.signature$module)
  if (!is.null(fit$XtY)) return("BRIERs")
  if (!is.null(fit$cohort)) return("BRIERfull")
  "BRIERi"
}

.check_same_inputs <- function(fits, check) {
  sigs <- lapply(fits, `[[`, "input.signature")
  have <- !vapply(sigs, is.null, logical(1))
  problems <- character(0)   # class 1
  notes <- character(0)      # class 2

  modules <- unname(vapply(fits, .fit_module, character(1)))
  for (k in seq_along(fits)[-1]) {
    if (!identical(modules[k], modules[1])) {
      problems <- c(problems, sprintf(
        "input %d is a %s fit and input 1 a %s fit (module)", k, modules[k], modules[1]
      ))
    }
  }

  # -- signed fits, on their signatures --
  signed <- which(have)
  if (length(signed) >= 2L) {
    ver <- lapply(sigs, function(z) if (is.null(z$version)) "(not recorded)" else z$version)
    r0 <- signed[1]
    for (k in signed[-1]) {
      if (!identical(ver[[k]], ver[[r0]])) {
        notes <- c(notes, sprintf("input %d was fitted with BRIER %s and input %d with BRIER %s",
                                  k, ver[[k]], r0, ver[[r0]]))
      }
    }
    for (part in c("data", "settings")) {
      keys <- unique(unlist(lapply(sigs[signed], function(z) names(z[[part]]))))
      for (nm in keys) {
        rec <- signed[vapply(signed, function(k) nm %in% names(sigs[[k]][[part]]), logical(1))]
        ref <- rec[1]
        for (k in rec[-1]) {
          if (!isTRUE(all.equal(sigs[[ref]][[part]][[nm]], sigs[[k]][[part]][[nm]],
                                tolerance = 1e-10))) {
            problems <- c(problems, sprintf("input %d differs from input %d in %s$%s",
                                            k, ref, part, nm))
          }
        }
        for (k in setdiff(signed, rec)) {
          if (identical(ver[[k]], ver[[ref]])) {
            # the same version records the same settings: missing on one side is real
            problems <- c(problems, sprintf(
              "%s$%s is recorded by input %d and not by input %d (same BRIER version)",
              part, nm, ref, k
            ))
          } else {
            notes <- c(notes, sprintf(
              "%s$%s is recorded by input %d and not by input %d (another version); not compared",
              part, nm, ref, k
            ))
          }
        }
      }
    }
  }

  # -- every pair with an unsigned fit, on the stored fields --
  if (any(!have)) {
    warning(
      "combineEta: input(s) ", paste(which(!have), collapse = ", "), " carry no input signature ",
      "(fitted before it existed, or by BRIERi.cv or a *.bopt function), so they were compared ",
      "on the stored fields only, which see X only through the external predictions and do not ",
      "see the lambda settings, multi.method, ssr, dedup.cor or TN.",
      call. = FALSE
    )
    fields <- c("family", "n", "p", "M", "y", "y.external", "XtY", "XtY.external",
                "beta.external", "cohort")
    eta.fields <- c("penalty", "penalty.factor", "alpha", "gamma", "df.method")
    # observation weights are a setting of a BRIERi fit; in BRIERfull they follow eta
    if (!identical(modules[1], "BRIERfull")) eta.fields <- c(eta.fields, "weights")
    pairs <- list()
    for (k in seq_along(fits)[-1]) {
      ref <- if (!have[k]) 1L else which(!have)[1]
      if (ref != k) pairs[[length(pairs) + 1L]] <- c(ref, k)
    }
    for (pr in pairs) {
      r <- pr[1]
      k <- pr[2]
      for (f in fields) {
        if (!isTRUE(all.equal(fits[[r]][[f]], fits[[k]][[f]], tolerance = 1e-10))) {
          problems <- c(problems, sprintf("input %d differs from input %d in %s", k, r, f))
        }
      }
      for (f in eta.fields) {
        if (!isTRUE(all.equal(fits[[r]]$res[[1]][[f]], fits[[k]]$res[[1]][[f]], tolerance = 1e-10))) {
          problems <- c(problems, sprintf("input %d differs from input %d in the fit setting %s",
                                          k, r, f))
        }
      }
      # a fit made before std.model existed has no such field: it is the default model
      if (!identical(isTRUE(fits[[r]]$res[[1]]$std.model), isTRUE(fits[[k]]$res[[1]]$std.model))) {
        problems <- c(problems, sprintf("input %d differs from input %d in the fit setting std.model",
                                        k, r))
      }
    }
  }
  problems <- unique(problems)
  if (length(notes)) {
    warning(
      "combineEta: the fits come from different BRIER versions; they are combined, ",
      "check that this is intended:\n  ", paste(unique(notes), collapse = "\n  "),
      call. = FALSE
    )
  }
  if (length(problems)) {
    msg <- paste0(
      "combineEta: the fits were not made on the same inputs:\n  ",
      paste(problems, collapse = "\n  ")
    )
    if (check == "error") {
      stop(msg, "\nCombine only fits of the same data and settings (check = \"warn\" to override).",
           call. = FALSE)
    }
    warning(msg, call. = FALSE)
  }
  invisible(problems)
}


# -- Internal: the layout of an eta grid --
#
# .snap_grid replaces every value of a column by the first value within a relative
# tol of it (in sorted order), so two values that differ only by arithmetic are one.
# .grid_layout gives the sorted axes and whether the grid is their full product.

.snap_grid <- function(G, tol) {
  for (j in seq_len(ncol(G))) {
    v <- sort(unique(G[, j]))
    if (length(v) < 2L) next
    rep.of <- v
    for (i in seq_along(v)[-1]) {
      prev <- rep.of[i - 1L]
      if (abs(v[i] - prev) <= tol * max(abs(v[i]), abs(prev), .Machine$double.xmin)) {
        rep.of[i] <- prev
      }
    }
    G[, j] <- rep.of[match(G[, j], v)]
  }
  G
}

.grid_layout <- function(G) {
  axes <- lapply(seq_len(ncol(G)), function(j) sort(unique(as.numeric(G[, j]))))
  list(axes = axes, rectangular = nrow(unique(G)) == prod(lengths(axes)) &&
         nrow(G) == prod(lengths(axes)))
}


# -- Internal: is this a standardized model (std.model = TRUE)? BRIERi, BRIERfull and
#    BRIERfull.bopt record it at the top level; read the fits too, for objects that
#    record it there only (older BRIERi.cv and BRIERi.bopt results, combined fits). --

.is_std_model <- function(object) {
  if (isTRUE(object$std.model)) return(TRUE)
  res <- object$res
  if (inherits(object, "BRIER.eta")) return(isTRUE(object$std.model))
  length(res) > 0L && any(vapply(res, function(f) isTRUE(f$std.model), logical(1)))
}

# -- Internal: std.model passed through '...' (BRIERi.cv, BRIERi.bopt), resolved the
#    way R will match it to BRIERi.eta's formal (an abbreviation such as std = TRUE
#    reaches it by partial matching), renamed to its full name and checked. --

.dots_std_model <- function(dots) {
  nm <- names(dots)
  if (!is.null(nm)) {
    formal <- names(formals(BRIERi.eta))
    for (i in which(nzchar(nm) & nm != "std.model")) {
      hit <- pmatch(nm[i], setdiff(formal, nm[nzchar(nm)]))
      if (!is.na(hit) && setdiff(formal, nm[nzchar(nm)])[hit] == "std.model") {
        names(dots)[i] <- "std.model"
      }
    }
  }
  v <- dots$std.model
  if (!is.null(v) && (!is.logical(v) || length(v) != 1L || is.na(v))) {
    stop("std.model must be TRUE or FALSE.", call. = FALSE)
  }
  dots
}


# -- Internal: the input signature a fitter records --
#
# A fingerprint is cheap and order-sensitive: the dimensions, and three products of
# the object with fixed vectors (matrix-vector products only, so a large X is never
# copied). Two fits of the same objects give the same fingerprint, up to rounding
# when the same matrix is stored in another class (a dsCMatrix and a dgCMatrix agree
# to about 1e-10, the tolerance the comparison uses).

.fingerprint <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) x <- as.matrix(x[vapply(x, is.numeric, logical(1))])
  if (!inherits(x, "Matrix") && !is.matrix(x)) x <- matrix(as.numeric(x), ncol = 1L)
  n <- nrow(x)
  p <- ncol(x)
  w1 <- sin(seq_len(p))
  w2 <- cos(seq_len(p)) + 2
  u1 <- sin(seq_len(n) / 7)
  c(
    n = n,
    p = p,
    a = sum(as.numeric(x %*% w1)),
    b = sum(as.numeric(x %*% w2)^2),
    c = sum(as.numeric(Matrix::crossprod(x, u1)))
  )
}

.sig_value <- function(v) {
  if (is.null(v)) return(NULL)
  if (is.list(v)) return(lapply(v, .sig_value))
  if (is.function(v)) return(paste(deparse(v), collapse = "\n"))
  if (is.matrix(v) || inherits(v, "Matrix")) return(.fingerprint(v))
  if ((is.numeric(v) || is.logical(v)) && length(v) > 10L) return(.fingerprint(as.numeric(v)))
  v
}

# The settings passed through '...' to the core fitter, with every argument left out
# filled in from the core fitter's own defaults, so penalty = "LASSO" given and the
# default LASSO left out are the same setting. 'data' holds the objects a default may
# refer to (X for lambda.min, XtY for penalty.factor); data arguments are not settings.
# 'own' are the caller's own arguments of the same name, recorded by the caller itself
# (or, for BRIERfull's weights, not a setting at all).
#
# The dots are read the way do.call() will match them: an abbreviated name is renamed
# to the formal it partially matches, and an unnamed element is kept under its
# position (..1, ...), so it is compared too. An argument with no default (lambda) is
# recorded as NULL when not given, so its absence never reads as "another version".
# Equivalent settings are recorded alike: weights normalized to sum 1 (equal weights
# as NULL), nvar.max NULL as p, and the default lambda.min on the rows with a nonzero
# weight, as the core fitter evaluates it.
.resolved_dots <- function(fun, dots, data, own = character(0)) {
  f <- formals(fun)
  formal <- names(f)
  nm <- names(dots)
  if (is.null(nm)) nm <- rep("", length(dots))
  for (i in which(!nzchar(nm))) nm[i] <- paste0("..", i)
  for (i in which(!(nm %in% formal) & !startsWith(nm, ".."))) {
    pool <- setdiff(formal, nm)
    hit <- pmatch(nm[i], pool)
    if (!is.na(hit)) nm[i] <- pool[hit]
  }
  names(dots) <- nm
  dots <- dots[setdiff(names(dots), own)]
  w <- dots$weights
  if (!is.null(w)) {
    w <- as.numeric(w)
    if (!is.null(data$X) && length(w) == NROW(data$X) && any(w == 0)) {
      data$X <- data$X[w != 0, , drop = FALSE]
    }
    dots$weights <- if (length(unique(w)) == 1L && all(w > 0)) NULL else w / sum(w)
    if (is.null(dots$weights)) dots["weights"] <- list(NULL)
  }
  skip <- c("X", "y", "XtX", "XtY", "eta", "y.external", "XtY.external",
            "family", "varnames", "returnX", "...", own)
  out <- list()
  for (a in setdiff(formal, skip)) {
    if (a %in% names(dots)) {
      out[a] <- list(dots[[a]])
      next
    }
    if (identical(f[[a]], quote(expr = ))) {   # no default (e.g. lambda): NULL
      out[a] <- list(NULL)
      next
    }
    val <- tryCatch(eval(f[[a]], envir = c(out, data)), error = function(e) NULL)
    if (is.character(val) && length(val) > 1L) val <- val[1]
    out[a] <- list(val)
  }
  if ("nvar.max" %in% names(out) && is.null(out$nvar.max) && !is.null(data$X)) {
    out$nvar.max <- ncol(data$X)
  }
  # anything else passed through '...' changes the model and stays; returnX changes
  # the output only
  c(out, dots[setdiff(names(dots), c(names(out), "returnX", own))])
}

.input_signature <- function(module, data, settings) {
  drop <- c("trace", "ncores", "parallel", "eta.list", "eta")
  settings <- settings[setdiff(names(settings), drop)]
  settings <- settings[order(names(settings))]
  list(
    module = module,
    version = as.character(utils::packageVersion("BRIER")),
    data = lapply(data, .fingerprint),
    settings = lapply(settings, .sig_value)
  )
}


# -- Internal: mean and population SD of each column over some rows, in blocks of
#    columns so a large X is never copied whole --

.col_moments <- function(X, rows, block = 2000L) {
  p <- ncol(X)
  center <- scale <- numeric(p)
  for (st in seq(1L, p, by = block)) {
    j <- st:min(p, st + block - 1L)
    xb <- X[rows, j, drop = FALSE]
    m <- colMeans(xb)
    center[j] <- m
    scale[j] <- sqrt(colMeans(sweep(xb, 2L, m)^2))
  }
  list(center = center, scale = scale)
}


# -- Internal: an original-scale coefficient matrix on the standardized scale --
#
# beta is (p + 1) x L, intercept first, on the scale of the X it was fitted on.
# With x standardized as (x - center) / scale, the same linear predictor is
#   b0 + sum_j b_j x_j = (b0 + sum_j b_j center_j) + sum_j (b_j scale_j) z_j.
# A constant column (scale 0) has b_j = 0 after the fit, so it contributes nothing.
# With y standardized as (y - y.center) / y.scale (a gaussian outcome), the linear
# predictor of the standardized outcome is the one above, minus y.center, over y.scale.
# The defaults leave y as it is (binomial, poisson).

.std_beta <- function(beta, center, scale, y.center = 0, y.scale = 1) {
  b <- beta[-1, , drop = FALSE]
  out <- beta
  out[-1, ] <- b * scale / y.scale
  out[1, ] <- (beta[1, ] + as.numeric(crossprod(center, b)) - y.center) / y.scale
  out
}

# -- Internal: the inverse of .std_beta, back to the data's scale. A column with scale 0
#    (constant in the rows the moments came from) has no default-scale slope to recover
#    and is returned as 0. --

.unstd_beta <- function(beta, center, scale, y.center = 0, y.scale = 1) {
  out <- beta
  inv <- ifelse(scale > 0, y.scale / scale, 0)
  b <- beta[-1, , drop = FALSE] * inv
  out[-1, ] <- b
  out[1, ] <- y.center + y.scale * beta[1, ] - as.numeric(crossprod(center, b))
  out
}
