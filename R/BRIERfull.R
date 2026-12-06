#' BRIER.FULL: integration of individual-level external data
#'
#' Fits a penalized regression model that integrates individual-level data from
#' one or more external cohorts with a target cohort. External observations are
#' assigned per-cohort weights (eta) which are tuned over a user-specified grid.
#'
#' @param X A numeric matrix of predictors (n x p) combining all target and external
#'   cohort observations.
#' @param y A numeric response, a vector of length n or a one-column matrix,
#'   combining all target and external cohort observations.
#' @param cohort An integer vector of length n indicating which cohort each observation 
#'   belongs to. Use 0 for the target cohort and 1, 2, ... for external cohorts.
#' @param family A string specifying the response distribution: "gaussian",
#'   "binomial", or "poisson".
#' @param eta.list A list of numeric vectors (one per external cohort) specifying
#'   the eta grid for that cohort. A single numeric vector is replicated for
#'   all external cohorts with a warning.
#' @param ... Additional arguments passed to \code{BRIERi.eta} (e.g. \code{penalty},
#'   \code{alpha}, \code{nlambda}, \code{penalty.factor}).
#' @param trace Logical. If TRUE, prints progress messages during fitting.
#' @param ncores Integer. Number of cores for parallel fitting.
#' @param parallel Logical. If TRUE and on a non-Windows platform, fits the eta
#'   grid in parallel using \code{parallel::mclapply}.
#' @param std.model Logical. \code{FALSE} (default): coefficients on the scale
#'   of the X and y passed in. \code{TRUE}: the standardized model on the TARGET
#'   cohort's scale, coefficients per SD of each column over the target cohort
#'   (cohort 0, its own mean and SD, not the pooled weighted moments the fit uses
#'   internally, which change with eta) with an intercept row in every family.
#'   For a gaussian outcome y is standardized too, by the target cohort's own
#'   mean and SD. \code{predict()} and \code{\link{BRIERfull.selection}} then
#'   expect target X standardized the same way, each set by its own moments, and
#'   y.val too for a gaussian outcome. The moments are stored on each fit as
#'   \code{std.center}, \code{std.scale}, \code{std.y.center} and
#'   \code{std.y.scale}. A column that is constant in the target cohort and
#'   varies in an external cohort has no scale in the target: its standardized
#'   coefficient is 0, with a warning.
#'
#' @return An object of class \code{"BRIER"} containing:
#' \describe{
#'   \item{y}{The response vector.}
#'   \item{y.external}{NULL (placeholder for compatibility with \code{BRIERi}).}
#'   \item{family}{The response family.}
#'   \item{cohort}{The cohort indicator vector.}
#'   \item{eta.list}{The list of per-cohort eta grids.}
#'   \item{eta.grid}{The full combinatorial eta grid (matrix, rows are combinations).}
#'   \item{res}{A list of \code{BRIER.eta} objects, one per eta combination.}
#'   \item{null.dev}{The null deviance computed on the target cohort only.}
#'   \item{std.model}{Whether the coefficients are on the standardized scale.}
#'   \item{input.signature}{Fingerprints of the inputs and the settings, used by
#'     \code{\link{combineEta}}.}
#' }
#'
#' @seealso \code{\link{BRIERi}}, \code{\link{BRIERi.eta}},
#'   \code{\link{BRIERi.selection}}
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n_target <- 200
#' n_ext <- 500
#' p <- 50
#' X <- matrix(rnorm((n_target + n_ext) * p), ncol = p)
#' beta <- c(rep(1, 5), rep(0, p - 5))
#' y <- X %*% beta + rnorm(n_target + n_ext)
#' cohort <- c(rep(0, n_target), rep(1, n_ext))
#'
#' fit <- BRIERfull(
#'   X, y, cohort, family = "gaussian",
#'   eta.list = list(c(0, 0.5, 1, 2)),
#'   penalty = "LASSO"
#' )
#' }
#'
#' @export
BRIERfull <- function(
  X, y, cohort, family = c("gaussian", "binomial", "poisson"),
  eta.list = c(0, exp(seq(log(0.1), log(10), length.out = 20))),
  ...,
  trace = FALSE,
  ncores = max(1L, parallel::detectCores() - 1L),
  parallel = (ncores > 1L),
  std.model = FALSE
) {

  family <- match.arg(family)
  if (!is.logical(std.model) || length(std.model) != 1L || is.na(std.model)) {
    stop("std.model must be TRUE or FALSE.", call. = FALSE)
  }

  # -- Validation of y --
  if (is.data.frame(y)) { y <- as.matrix(y) }
  if (length(dim(y)) != 2L) { y <- matrix(as.vector(y)) }
  if (ncol(y) > 1) { stop("y must be a vector or a single column matrix.", call. = FALSE) }
  if (any(is.na(y))) { stop("Missing data (NA's) detected in y.", call. = FALSE) }

  if (family == "binomial" && typeof(y) != "logical") {
    tab <- table(y)
    if (length(tab) > 2) { stop("Attempting to use family = 'binomial' with non-binary data.", call. = FALSE) }
    if (!identical(names(tab), c("0", "1"))) {
      message(paste0("Logistic regression modeling Pr(y = ", names(tab)[2], ")"))
      y <- matrix(as.double(as.character(y) == names(tab)[2]), ncol = 1)
    }
  }

  if (typeof(y) != "double") {
    tryCatch(
      storage.mode(y) <- "double",
      warning = function(w) {
        stop("y must be numeric or able to be coerced to numeric.", call. = FALSE)
      }
    )
  }

  # -- Validation of X --
  if (!inherits(X, "matrix")) {
    tmp <- try(X <- model.matrix(~ 0 + ., data = X), silent = TRUE)
    if (inherits(tmp, "try-error")) { stop("X must be a matrix or able to be coerced to a matrix.", call. = FALSE) }
  }
  if (storage.mode(X) == "integer") { storage.mode(X) <- "double" }
  if (any(is.na(X))) { stop("Missing data (NA's) detected in X.", call. = FALSE) }
  if (nrow(X) != nrow(y)) { stop("X and y do not have the same number of observations.", call. = FALSE) }

  # -- Validation of cohort --
  cohort <- as.integer(cohort)
  if (length(cohort) != nrow(X)) { stop("Length of cohort must equal nrow(X).", call. = FALSE) }
  if (!any(cohort == 0)) { stop("cohort must contain target cohort coded as 0.", call. = FALSE) }
  if (any(cohort < 0)) { stop("cohort must be >= 0 (0 = target, 1..M = external).", call. = FALSE) }
  ext_cohorts <- sort(unique(cohort[cohort != 0]))
  M <- length(ext_cohorts)
  if (M == 0) { stop("At least one external cohort (cohort > 0) is required. Please use function BRIERi if you don't want to include external information", call. = FALSE) }

  # -- Validate eta.list --
  if (!is.list(eta.list)) {
    if (!is.numeric(eta.list)) { stop("eta.list must be a numeric vector or a list of numeric vectors.", call. = FALSE) }
    warning("eta.list is not a list. Replicating the same eta grid for all ",
            M, " external cohort(s).", call. = FALSE)
    eta.list <- rep(list(eta.list), M)
  }
  if (length(eta.list) != M) {
    stop(paste0("eta.list has ", length(eta.list), " element(s) but there are ",
                M, " external cohort(s)."), call. = FALSE)
  }
  for (k in seq_len(M)) {
    if (!is.numeric(eta.list[[k]])) { stop(paste0("eta.list[[", k, "]] must be numeric."), call. = FALSE) }
  }

  # -- Build eta grid --
  eta.grid <- as.matrix(expand.grid(eta.list))
  colnames(eta.grid) <- paste0("eta_", seq_len(M))
  if (nrow(eta.grid) > 1000) {
    warning("Large eta grid (", nrow(eta.grid), " combinations). ",
            "Consider coarser eta.list grids.", call. = FALSE)
  }
  eta.grid.list <- lapply(seq_len(nrow(eta.grid)), function(i) eta.grid[i, ])
  if (trace) { cat("Total eta combinations:", nrow(eta.grid), "\n") }

  # -- Arguments forwarded to BRIERi.eta: the pooled fit sets std.model and weights
  #    itself, so neither may arrive through ... --
  dots <- .dots_std_model(list(...))
  if (!is.null(dots$std.model)) {
    stop(
      "std.model is an argument of BRIERfull: give it by its full name, ",
      "std.model = TRUE or FALSE.",
      call. = FALSE
    )
  }
  if ("weights" %in% names(dots)) {
    warning(
      "BRIERfull sets the observation weights from cohort and eta.list; ",
      "the weights passed through ... are ignored.",
      call. = FALSE
    )
    dots$weights <- NULL
  }

  # -- Standardized model: the target cohort's moments, computed before the eta loop
  #    so a target y without variation stops before any fit --
  target_idx <- cohort == 0
  mom <- if (std.model) .target_moments(X, y, target_idx, family) else NULL

  # -- Input signature (combineEta): everything that changes the model but the eta grid --
  input.signature <- .input_signature(
    module = "BRIERfull",
    data = list(X = X, y = y, cohort = cohort),
    settings = c(
      list(family = family, std.model = std.model),
      .resolved_dots(BRIERi.eta, dots, list(X = X), own = c("std.model", "weights"))
    )
  )

  # -- Prepare fit args --
  fit.args <- dots
  fit.args$std.model <- FALSE
  fit.args$X <- X
  fit.args$y <- y
  fit.args$family <- family
  fit.args$eta <- 0
  fit.args$y.external <- NULL

  ## Calculate null deviance (target cohort only)
  penalty.factor <- if (!is.null(fit.args$penalty.factor)) {
    fit.args$penalty.factor
  } else {
    rep(1, ncol(X))
  }
  n_target <- sum(target_idx)
  null.dev <- calcNullDev(
    X[target_idx, , drop = FALSE], y[target_idx, , drop = FALSE],
    rep(1, n_target) / n_target, penalty.factor, family
  )

  # -- Single eta fit --
  single_eta_fit <- function(eta_row, fit.args, cohort, ext_cohorts, trace) {
    if (trace) { cat("Fitting at eta = (", paste(round(eta_row, 3), collapse = ", "), ")\n") }

    # build per-observation weights: target = 1, external cohort k = eta_k
    w <- rep(1.0, length(cohort))
    for (k in seq_along(ext_cohorts)) {
      w[cohort == ext_cohorts[k]] <- eta_row[k]
    }

    fit.args$weights <- w
    fit_full <- do.call(BRIERi.eta, fit.args)

    # store eta on the fit object for consistency with BRIERi output
    fit_full$eta <- as.numeric(eta_row)
    fit_full
  }

  # -- Parallel / serial loop --
  use_parallel <- isTRUE(parallel) && ncores > 1L && .Platform$OS.type != "windows"
  if (.Platform$OS.type == "windows" && ncores > 1L) {
    message("Parallel execution not supported on Windows; using serial.")
  }

  if (!use_parallel) {
    res <- lapply(
      eta.grid.list, FUN = single_eta_fit,
      fit.args = fit.args, cohort = cohort,
      ext_cohorts = ext_cohorts, trace = trace
      )
  } else {
    res <- parallel::mclapply(
      eta.grid.list, FUN = single_eta_fit,
      fit.args = fit.args, cohort = cohort,
      ext_cohorts = ext_cohorts, trace = trace,
      mc.cores = ncores
    )
    .stop_on_worker_errors(res, eta.grid.list)
  }

  # -- Standardized model: the target cohort's own moments (population SD, as the
  #    package standardizes), the same for every eta row --
  if (std.model) {
    res <- lapply(res, .std_fit, mom = mom)
  }

  # -- Output: same structure as BRIERi --
  out <- list(
    y             = y,
    y.external    = NULL,
    beta.external = 0,
    family        = family,
    cohort        = cohort,
    eta.list      = eta.list,
    eta.grid      = eta.grid,
    res           = res,
    null.dev      = null.dev, 
    n             = nrow(X),
    p             = ncol(X),
    M             = M,
    std.model     = std.model,
    input.signature = input.signature
  )
  class(out) <- "BRIER"
  out
}


# -- Internal: the standardized model of a pooled fit (std.model = TRUE), shared by
#    BRIERfull and BRIERfull.bopt --
#
# The scale is the TARGET cohort's own: the mean and population SD of each column of
# X over the target rows and, for a gaussian outcome, of the target y. A column that
# is constant in the target but varies in an external cohort has a coefficient in
# the pooled fit and no scale in the target: its standardized coefficient is 0 (its
# constant contribution in the target stays in the intercept), which is said once.

.target_moments <- function(X, y, target_idx, family) {
  mom <- .col_moments(X, target_idx)
  tol <- sqrt(.Machine$double.eps)
  flat <- which(mom$scale <= tol * pmax(1, abs(mom$center)))
  if (length(flat)) {
    varies <- vapply(
      flat,
      function(j) diff(range(X[, j])) > tol * max(1, abs(mom$center[j])),
      logical(1)
    )
    if (any(varies)) {
      warning(
        "std.model = TRUE: ", sum(varies), " column(s) are constant in the target cohort and ",
        "vary in an external cohort (", paste(utils::head(flat[varies], 10), collapse = ", "),
        if (sum(varies) > 10) ", ..." else "", "). The target cohort gives them no scale, so ",
        "their standardized coefficients are 0.",
        call. = FALSE
      )
    }
    mom$scale[flat] <- 0
  }
  y.center <- 0
  y.scale <- 1
  if (family == "gaussian") {
    y.target <- y[target_idx, 1]
    y.center <- mean(y.target)
    y.scale <- sqrt(mean((y.target - y.center)^2))
    if (!is.finite(y.scale) || y.scale <= tol * max(1, abs(y.center))) {
      stop("std.model = TRUE needs a target y that varies.", call. = FALSE)
    }
  }
  list(center = mom$center, scale = mom$scale, y.center = y.center, y.scale = y.scale)
}

.std_fit <- function(fit, mom) {
  fit$beta <- .std_beta(fit$beta, mom$center, mom$scale, mom$y.center, mom$y.scale)
  fit$std.model <- TRUE
  fit$std.center <- mom$center
  fit$std.scale <- mom$scale
  fit$std.y.center <- mom$y.center
  fit$std.y.scale <- mom$y.scale
  fit
}
