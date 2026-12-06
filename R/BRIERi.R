#' BRIER.I: integration of pretrained external models with target individual-level data
#'
#' Fits a penalized regression model that integrates one or more pretrained
#' external prediction models with target individual-level data. External
#' predictions are integrated into the target response via a tunable eta parameter
#' (one per external model), and lambda is selected over a regularisation path.
#'
#' @param X A numeric matrix of predictors (n x p) for the target cohort.
#' @param y A numeric response: a vector of length n or a one-column matrix.
#' @param family A string specifying the response distribution: "gaussian",
#'   "binomial", or "poisson".
#' @param eta.list A list of numeric vectors (one per external model) specifying
#'   the eta grid for that model. A single numeric vector is replicated for
#'   all external models with a warning.
#' @param beta.external A numeric matrix of external model coefficients
#'   ((p+1) x M, where M is the number of external models). Must include the
#'   intercept as the first row.
#' @param multi.method A string specifying how to combine multiple external models:
#'   \itemize{
#'     \item \code{"ind"}: keep external models independent (default).
#'     \item \code{"PCA"}: aggregate using the first principal component of
#'       \code{beta.external}.
#'     \item \code{"stacking"}: aggregate through stacking weights estimated from
#'       the target data.
#'     \item \code{"stacking.c"}: the same stacking loss minimised under the
#'       constraint that the weights are non-negative and sum to one, so
#'       the aggregate is a convex combination of the external models. Weights may
#'       be exactly zero, which names the models that were dropped. Note that the
#'       constraint removes the freedom the free solve uses to absorb a scale
#'       mismatch, so put the externals on a common scale first.
#'     \item \code{"stacking.r"}: ridge stacking, with the penalty set by
#'       empirical Bayes from the target data (no validation data, no tuning).
#'       For \code{family = "gaussian"} the stacking weights are shrunk towards
#'       zero; for binomial and poisson they are shrunk towards equal weights
#'       (the average of the external predictions), because an all-zero weight
#'       vector is not a valid probability or rate. See
#'       \code{\link{stack_weights_ridge_response}}.
#'   }
#' @param optim.args A list of arguments passed to \code{optim()} when using
#'   stacking with binomial or Poisson families.
#' @param ... Additional arguments passed to \code{BRIERi.eta} (e.g.
#'   \code{penalty}, \code{alpha}, \code{nlambda}, \code{penalty.factor}).
#' @param trace Logical. If TRUE, prints progress messages during fitting.
#' @param ncores Integer. Number of cores for parallel fitting.
#' @param parallel Logical. If TRUE and on a non-Windows platform, fits the eta
#'   grid in parallel using \code{parallel::mclapply}.
#' @param pca.var Retained for backward compatibility; unused since the
#'   PCstacking option was removed.
#' @param dedup.cor Similarity threshold for dropping redundant external models
#'   before anything else runs. Any model whose absolute cosine similarity with
#'   an already-kept model reaches this value is removed, and the first
#'   occurrence of each near-identical set is the one kept. \code{NULL} or
#'   \code{NA} disables the step. See \code{\link{dedupExternals}}.
#' @param ssr Logical. Sequential strong rule screening. \code{TRUE} (default)
#'   screens variables with the strong rule at each lambda and repairs any
#'   violation by a KKT check; \code{FALSE} fits without screening. The solutions
#'   agree up to the convergence tolerance for the LASSO and the elastic net,
#'   while MCP and SCAD may reach a different stationary point.
#' @param std.model Logical. \code{FALSE} (default): coefficients on the scale
#'   of the X and y passed in. \code{TRUE}: the standardized model, coefficients
#'   per SD of each column of the training X (its own mean and SD) and, for a
#'   gaussian outcome, per SD of y, with an intercept row in every family;
#'   \code{predict()} then expects X standardized the same way, each set by its
#'   own moments, and for a gaussian outcome returns the standardized outcome.
#'   The deviance and lambda stay on the original scale, so do \code{y.var} and
#'   the information criteria in \code{\link{BRIERi.selection}}.
#'   See \code{\link{BRIERi.eta}}.
#'
#' @return An object of class \code{"BRIER"} containing:
#' \describe{
#'   \item{y}{The response vector.}
#'   \item{y.external}{A matrix of external predictions (n x M, or n x 1 after
#'     PCA or stacking aggregation).}
#'   \item{family}{The response family.}
#'   \item{eta.list}{The list of per-model eta grids.}
#'   \item{eta.grid}{The full combinatorial eta grid (matrix, rows are combinations).}
#'   \item{res}{A list of \code{BRIER.eta} objects, one per eta combination.}
#'   \item{null.dev}{The null deviance.}
#'   \item{external.dedup}{The de-duplication record, or \code{NULL} when nothing
#'     was removed.}
#'   \item{stack}{The stacking report under \code{"stacking"},
#'     \code{"stacking.c"} and \code{"stacking.r"}: the weights, and for the
#'     free gaussian solve the conditioning of the stacking Gram matrix before
#'     and after equilibration plus how many directions were truncated; for the
#'     constrained solve the KKT residual, the iteration count and the objective
#'     value; for ridge stacking also the empirical Bayes penalty and the
#'     effective number of external models (\code{penalty}, \code{df}).
#'     \code{NULL} for other methods.}
#'   \item{external.pca}{Always \code{NULL}. Retained so that objects written
#'     before the PCstacking option was removed still read back.}
#'   \item{std.model}{Whether the coefficients are on the standardized scale.}
#'   \item{input.signature}{Fingerprints of the inputs and the settings, used by
#'     \code{\link{combineEta}} to check that fits can be combined.}
#' }
#'
#' @seealso \code{\link{BRIERi.eta}}, \code{\link{BRIERi.cv}},
#'   \code{\link{BRIERi.selection}}, \code{\link{BRIERfull}},
#'   \code{\link{BRIERs}}
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 200
#' p <- 50
#' X <- matrix(rnorm(n * p), ncol = p)
#' beta_true <- c(rep(1, 5), rep(0, p - 5))
#' y <- X %*% beta_true + rnorm(n)
#'
#' # External model coefficients (intercept + p variables)
#' beta.external <- matrix(c(0, beta_true * 0.8), ncol = 1)
#'
#' fit <- BRIERi(
#'   X, y, family = "gaussian",
#'   eta.list = list(c(0, 0.5, 1, 2)),
#'   beta.external = beta.external,
#'   penalty = "LASSO"
#' )
#' }
#'
#' @export
BRIERi = function(
  X, y, family = c("gaussian", "binomial", "poisson"), 
  eta.list = c(0, exp(seq(log(0.1), log(10), length.out = 20))), 
  beta.external = rep(0, ncol(X) + 1),
  multi.method = c("ind", "PCA", "stacking", "stacking.c", "stacking.r"),
  optim.args = list(),
  ...,
  trace = FALSE,
  ncores = max(1L, parallel::detectCores() - 1L),
  parallel = (ncores > 1L),
  pca.var = 0.8,
  dedup.cor = 0.9,
  ssr = TRUE,
  std.model = FALSE
){

  family <- match.arg(family)
  multi.method <- match.arg(multi.method)
  if (!is.logical(std.model) || length(std.model) != 1L || is.na(std.model)) {
    stop("std.model must be TRUE or FALSE.", call. = FALSE)
  }
  # std.model comes after '...', so an abbreviation (std = TRUE) would reach BRIERi.eta
  # through '...' and clash with the value set here
  if (!is.null(.dots_std_model(list(...))$std.model)) {
    stop(
      "std.model is an argument of BRIERi: give it by its full name, ",
      "std.model = TRUE or FALSE.",
      call. = FALSE
    )
  }

  # -- Validation of response y --

  ## Coerce y to matrix
  if (is.data.frame(y)){ y <- as.matrix(y) }
  if (length(dim(y)) != 2L) { y <- matrix(as.vector(y)) }
  if (ncol(y) > 1) { stop("y must be a vector or a single column matrix", call. = FALSE) }
  if (any(is.na(y))) { stop("Missing data (NA's) detected in y.", call. = FALSE) }

  ## Convert fuzzy binomial data
  if (family == "binomial" && typeof(y) != "logical") {
    tab <- table(y)
    if (length(tab) > 2) { stop("Attemping to use family = 'binomial' with non-binary data", call. = FALSE) }
    if (!identical(names(tab), c("0", "1"))) {
      message(paste0("Logistic regression modeling Pr(y = ", names(tab)[2], ")"))
      y <- matrix(as.double(as.character(y) == names(tab)[2]), ncol = 1)
    } 
  }

  ## Convert to double, if necessary
  if (typeof(y) != "double") {
    tryCatch(
      storage.mode(y) <- "double", 
      warning = function(w){
        stop("y must be numeric or able to be coerced to numeric", call. = FALSE)
      }
    )
  }

  # -- Validation of design X --

  ## Coerce X to matrix
  if (!inherits(X, "matrix")) {
    tmp <- try(X <- model.matrix(~ 0 + ., data = X), silent = TRUE)
    if (inherits(tmp, "try-error")) { stop("X must be a matrix or able to be coerced to a matrix", call. = FALSE) }
  }
  if (storage.mode(X) == "integer") { storage.mode(X) <- "double"} 
  if (any(is.na(X))) { stop("Missing data (NA's) detected in X.", call. = FALSE) }

  ## Checking X and y dimensions
  if (nrow(X) != nrow(y)) { stop("X and y do not have the same number of observations", call. = FALSE) }

  # -- Validation of external info --

  ## Calculate external information from external models
  beta.external <- as.matrix(beta.external)
  if (any(is.na(beta.external))) { stop("Missing data (NA's) detected in beta.external.", call. = FALSE) }
  if (nrow(beta.external) != ncol(X) + 1) { stop("The dimension of external beta and X does not match. Please include intercept.") }

  ## The input signature (combineEta): everything that changes the model but the eta grid.
  input.signature <- .input_signature(
    module = "BRIERi",
    data = list(X = X, y = y, beta.external = beta.external),
    settings = c(
      list(
        family = family,
        multi.method = multi.method,
        optim.args = optim.args,
        dedup.cor = dedup.cor,
        ssr = ssr,
        std.model = std.model
      ),
      .resolved_dots(BRIERi.eta, list(...), list(X = X), own = c("ssr", "std.model"))
    )
  )

  ## Redundant sources go first, before M is read off anywhere: a repeated model
  ## cannot add information, and it only doubles the eta grid under "ind" and
  ## makes the stacking weights unidentifiable under the aggregating methods.
  dedup <- .dedup_and_report(beta.external, dedup.cor, intercept.row = TRUE)
  beta.external <- dedup$beta.external
  if (is.list(eta.list)) { eta.list <- .dedup_follow(eta.list, dedup) }

  ext <- calcExtY(X, y, beta.external, family, multi.method, optim.args, pca.var)
  y.external <- ext$y.external
  M <- ncol(y.external)

  # -- Validate eta.list --
  if (!is.list(eta.list)) {
    if (!is.numeric(eta.list)) { stop("eta.list must be a numeric vector or a list of numeric vectors.", call. = FALSE) }
    warning("eta.list is not a list. Replicating the same eta grid for all ", M, " external model(s).", call. = FALSE)
    eta.list <- rep(list(eta.list), M)
  }
  if (length(eta.list) != M) {
    stop(paste0("eta.list has ", length(eta.list), " element(s) but there are ", M, " external model(s)."), call. = FALSE)
  }
  if (M >= 5) {
    warning(
      "5 or more external models provided. Please consider using ensemble ",
      "weighting to aggregate multiple external models.", call. = FALSE
    )
  }
  for (k in seq_len(M)) {
    if (!is.numeric(eta.list[[k]])) { stop(paste0("eta.list[[", k, "]] must be numeric."), call. = FALSE) }
  }

  # -- Build eta grid --
  eta.grid <- as.matrix(expand.grid(eta.list))
  colnames(eta.grid) <- paste0("eta_", seq_len(M))
  if (nrow(eta.grid) > 1000) {
    warning("Large eta grid (", nrow(eta.grid), " combinations). Consider coarser eta.list grids.", call. = FALSE)
  }
  eta.grid.list <- lapply(seq_len(nrow(eta.grid)), function(i) eta.grid[i, ])
  if (trace) { cat("Total eta combinations:", nrow(eta.grid), "\n") }

  # -- BRIER model fitting --

  fit.args <- list(...)
  fit.args$X <- X
  fit.args$y <- y
  fit.args$family <- family 
  fit.args$y.external <- y.external
  fit.args$ssr <- ssr
  fit.args$std.model <- std.model

  ## Calculate null deviance
  penalty.factor <- if (!is.null(fit.args$penalty.factor)) {
    fit.args$penalty.factor
  } else {
    rep(1, ncol(X)) 
  }
  null.dev <- calcNullDev(X, y, rep(1, nrow(X)) / nrow(X), penalty.factor, family)

  ## Function to run single eta vec
  single_eta_fit <- function(eta, fit.args, trace) {
    if (trace) { cat("Fitting at eta =", paste(round(eta, 3), collapse = ", "), "\n") }
    fit.args$eta <- as.numeric(eta)  # vector of length K
    do.call(BRIERi.eta, fit.args)
  }

  ## Parallel fitting BRIER
  use_parallel <- isTRUE(parallel) && ncores > 1L && .Platform$OS.type != "windows"
  if (.Platform$OS.type == "windows" && ncores > 1L)
    message("Parallel execution not supported on Windows; using serial.")
  if (!use_parallel) {
    res <- lapply(eta.grid.list, FUN = single_eta_fit, fit.args = fit.args, trace = trace)
  } else {
    res <- parallel::mclapply(
      eta.grid.list,
      FUN      = single_eta_fit,
      fit.args = fit.args,
      trace    = trace,
      mc.cores = ncores
    )
    .stop_on_worker_errors(res, eta.grid.list)
  }

  out <- list(
    y = y,
    y.external = y.external,
    beta.external = beta.external,
    family = family,
    eta.list = eta.list,
    eta.grid = eta.grid,
    res = res,
    null.dev = null.dev,
    n = nrow(X),
    p = ncol(X),
    M = M,
    external.dedup = if (dedup$applied) dedup else NULL,
    external.pca = ext$external.pca,
    stack          = ext$stack,
    std.model      = std.model,
    input.signature = input.signature
  )
  class(out) <- "BRIER"
  out
}


#' Core fitting function for BRIER.I
#'
#' Internal function that fits a penalized regression model for a single eta
#' combination vector. Called by \code{\link{BRIERi}}, \code{\link{BRIERfull}},
#' and \code{\link{BRIERi.cv}}. Performs response/predictor validation,
#' standardization, lambda path setup, and dispatches to the appropriate
#' coordinate-descent C++ routine.
#'
#' @param X A numeric matrix of predictors (n x p).
#' @param y A numeric response vector of length n.
#' @param weights Optional numeric vector of observation weights (length n).
#'   Defaults to equal weights.
#' @param eta A numeric vector of external-model weights (length M).
#'   Use \code{eta = 0} to ignore external information.
#' @param y.external Optional numeric matrix of external predictions (n x M).
#' @param family A string: "gaussian", "binomial", or "poisson".
#' @param penalty.factor A numeric vector of per-variable penalty multipliers
#'   (length p). Variables with multiplier 0 are unpenalised.
#' @param penalty A string specifying the penalty: "LASSO", "MCP", or "SCAD".
#' @param alpha A numeric scalar for the elastic net mixing parameter.
#' @param gamma A numeric scalar for MCP and SCAD penalties.
#' @param lambda Optional user-specified lambda sequence.
#' @param nlambda An integer specifying the number of lambda values.
#' @param lambda.min A numeric scalar for the minimum lambda ratio.
#' @param log.lambda Logical. If TRUE, the lambda sequence is log-spaced.
#' @param max.iter An integer specifying the maximum total iterations.
#' @param eps A numeric scalar for the convergence tolerance.
#' @param nvar.max An integer specifying the maximum number of selected variables.
#' @param returnX Logical. If TRUE, the standardised data list is returned in
#'   the output for diagnostics.
#' @param df.method How the degrees of freedom in the information criteria are
#'   computed: \code{"active"} (default, the number of nonzero coefficients, as in
#'   Zhang, Li and Tsai 2010 and ncvreg), \code{"divergence"} (the local Stein df,
#'   \eqn{tr\{(H_A + diag\,p''(|b_A|))^{-1} H_A\}}, equal to the active count for
#'   the LASSO and larger for MCP and SCAD) or \code{"lqa"} (Fan and Li's local
#'   quadratic approximation, \eqn{tr\{(H_A + diag\,p'(|b_A|)/|b_A|)^{-1} H_A\}}).
#'   Where the matrix is not positive definite the active count is used for that
#'   lambda, and \code{df.fallback} counts how often. The df with respect to y is
#'   this divided by \code{1 + sum(eta)}.
#' @param ssr Logical. Sequential strong rule screening. \code{TRUE} (default)
#'   screens variables with the strong rule at each lambda and repairs any
#'   violation by a KKT check; \code{FALSE} fits without screening. The solutions
#'   agree up to the convergence tolerance for the LASSO and the elastic net,
#'   while MCP and SCAD may reach a different stationary point.
#' @param std.model Logical. \code{FALSE} (default) returns the coefficients on
#'   the scale of the X and y passed in, as before. \code{TRUE} returns the same
#'   model on the standardized scale: coefficients per SD of each column of X
#'   (the column standardized by its own weighted mean and SD over these
#'   observations), with an intercept row in every family. For a gaussian
#'   outcome y is standardized too (its own weighted mean and SD over these
#'   observations), so the coefficients are per SD of y and \code{predict()}
#'   returns the standardized outcome; a binomial or poisson outcome is left as
#'   it is. \code{predict()} and the selection functions then expect X
#'   standardized the same way, each set by its own moments, and y.val too for
#'   a gaussian outcome. The moments are returned as \code{std.center},
#'   \code{std.scale}, \code{std.y.center} and \code{std.y.scale} (0 and 1
#'   when y is not rescaled), so the original scale can be recovered. A constant
#'   column has coefficient 0, as in the default model, its mean as
#'   \code{std.center} and scale 0 (nothing to divide by). Only the coefficients
#'   change: lambda, the deviance, k, df, \code{linear.predictor}, \code{y} and
#'   \code{y.external} stay on the scale of the data passed in, so a direct fit
#'   of standardized data matches at lambda / \code{std.y.scale}, and the
#'   information criteria (and their \code{y.var}) stay on the original y
#'   scale.
#'
#' @return An object of class \code{"BRIER.eta"} containing model specification,
#'   coefficients, fit statistics, and data.
#'
#' @seealso \code{\link{BRIERi}}, \code{\link{BRIERfull}},
#'   \code{\link{coef.BRIER.eta}}, \code{\link{predict.BRIER.eta}}
#'
#' @keywords internal
#' @export
BRIERi.eta = function(
  X, y, weights = NULL, eta = 0, y.external = NULL, family = c("gaussian", "binomial", "poisson"), 
  penalty.factor = rep(1, ncol(X)), penalty = c("LASSO", "SCAD", "MCP"), 
  alpha = 1, gamma = ifelse(penalty == "SCAD", 3.7, 3), 
  lambda, nlambda = 100, lambda.min = { if (nrow(X) > ncol(X)) 1e-4 else .05 }, log.lambda = TRUE, 
  max.iter = 1e6, eps = 1e-4, nvar.max = NULL, returnX = FALSE,
  df.method = c("active", "divergence", "lqa"),
  ssr = TRUE,
  std.model = FALSE
){

  family <- match.arg(family)
  penalty <- match.arg(penalty)
  df.method <- match.arg(df.method)
  if (!is.logical(std.model) || length(std.model) != 1L || is.na(std.model)) {
    stop("std.model must be TRUE or FALSE.", call. = FALSE)
  }

  # -- Validation of y --
  if (is.data.frame(y)){ y <- as.matrix(y) }
  if (length(dim(y)) != 2L) { y <- matrix(as.vector(y)) }
  if (ncol(y) > 1) stop("y must be a vector or a single column matrix", call. = FALSE)
  if (any(is.na(y))) stop("Missing data (NA's) detected in y.  Please eliminate missing data (e.g., by removing cases, removing features, or imputation)", call.=FALSE)  
  if (family == "binomial" && typeof(y) != "logical") {
    tab <- table(y)
    if (length(tab) > 2) stop("Attemping to use family = 'binomial' with non-binary data", call. = FALSE)
    if (!identical(names(tab), c("0", "1"))) {
      message(paste0("Logistic regression modeling Pr(y = ", names(tab)[2], ")"))
      y <- matrix(as.double(as.character(y) == names(tab)[2]), ncol = 1)
    } 
  } ## Convert fuzzy binomial data
  if (typeof(y) != "double") {
    tryCatch(
      storage.mode(y) <- "double", 
      warning = function(w){ stop("y must be numeric or able to be coerced to numeric", call. = FALSE) }
    )
  } ## Convert to double, if necessary

  # -- Validation of X --
  if (!inherits(X, "matrix")) {
    tmp <- try(X <- model.matrix(~ 0 + ., data = X), silent = TRUE)
    if (inherits(tmp, "try-error")) { stop("X must be a matrix or able to be coerced to a matrix", call. = FALSE) }
  }
  if (storage.mode(X) == "integer") storage.mode(X) <- "double"
  if (any(is.na(X))) { stop("Missing data (NA's) detected in X.", call.=FALSE) }
  if (nrow(X) != nrow(y)) { stop("X and y do not have the same number of observations", call. = FALSE) }

  # -- Validation of external info --
  eta <- as.vector(eta)
  eta <- as.numeric(eta)
  if (any(!is.finite(eta))) { stop("eta must be finite (no NA/Inf).", call. = FALSE) }
  if (any(eta < 0)) { stop("eta must be >= 0.", call. = FALSE) }
  if (!is.null(y.external)) {                              
    y.external <- as.matrix(y.external) 
    if (nrow(y) != nrow(y.external)) { stop("y and y.external do not have the same number of observations", call. = FALSE) }
    if (length(eta) != ncol(y.external)) { stop("Number of external models and length of eta do not match", call. = FALSE) }
  } else {
    if (any(eta != 0)) { stop("y.external must be provided when any eta != 0.", call. = FALSE) }
  }                                                        

  # -- Normalize weight --
  if(is.null(weights)) { weights <- rep(1, nrow(X)) }
  weights <- as.numeric(weights)
  if (length(weights) != nrow(X)){
    stop(paste0(
      "Number of elements in weights (", length(weights), 
      ") not equal to the number of rows of x (", nrow(X), ")"
    ))
  }
  if (any(!is.finite(weights))) { stop("Observation weights must be finite (no NA/Inf).") }
  if (any(weights < 0)) { stop("Observation weights must be >= 0.") }
  if (all(weights == 0)) { stop("At least one weight must be > 0.") }
  X <- X[weights != 0, , drop = FALSE]
  y <- y[weights != 0, , drop = FALSE]
  if (!is.null(y.external)) { y.external <- y.external[weights != 0, , drop = FALSE] }
  weights <- weights[weights != 0]
  weights <- weights / sum(weights)

  # -- std.model: a gaussian y is standardized by its weighted moments over these rows;
  #    checked here, before the path is fitted. Relative tolerance: the SD of a constant
  #    y computed in floating point is rounding, not exactly 0. --
  std.y.center <- 0
  std.y.scale <- 1
  if (std.model && family == "gaussian") {
    std.y.center <- sum(weights * y)
    std.y.scale <- sqrt(sum(weights * (y - std.y.center)^2))
    if (!is.finite(std.y.scale) ||
        std.y.scale <= sqrt(.Machine$double.eps) * max(1, abs(std.y.center))) {
      stop("std.model = TRUE needs a y that varies.", call. = FALSE)
    }
  }

  # -- Checking penalty factor --
  if (!is.double(penalty.factor)) { penalty.factor <- as.double(penalty.factor) }
  if (any(is.na(penalty.factor))) { stop("Missing data (NA's) detected in penalty.factor.", call. = FALSE) }
  if (any(penalty.factor < 0)) { stop("penalty.factor must be non-negative", call. = FALSE) }
  if (length(penalty.factor) != ncol(X)) { stop("Length of penalty.factor must be the same as the number of columns in X", call. = FALSE) }

  # -- Checking sparse parameters --
  if (nlambda < 2) {
    stop("nlambda must be at least 2", call. = FALSE)
  } else if (nlambda != round(nlambda)){
    stop("nlambda must be a positive integer", call. = FALSE)
  }
  if (alpha <= 0 || alpha > 1)  { stop("alpha must be between [0, 1]; choose a small positive number instead", call. = FALSE) }
  if (gamma <= 1 && penalty == "MCP") { stop("gamma must be greater than 1 for the MCP penalty", call. = FALSE) }
  if (gamma <= 2 && penalty == "SCAD") { stop("gamma must be greater than 2 for the SCAD penalty", call. = FALSE) }
  if (!is.logical(ssr) || length(ssr) != 1L || is.na(ssr)) { stop("ssr must be TRUE or FALSE.", call. = FALSE) }

  initial.p <- ncol(X)
  initial.colnames <- if (is.null(colnames(X))) {
    paste0("V", seq_len(ncol(X)))
  } else {
    colnames(X)
  }

  # -- Process X and y --
  # Remove constant covariates in X; 
  # Perform standardization of X and centering of y (gaussian)
  # Perform sure independence screening if necessary
  XX.list <- newData(X, y, eta, y.external, weights, family, penalty.factor)
  n <- nrow(XX.list$std.X)
  p <- ncol(XX.list$std.X)
  if (p == 0L) {
    stop(
      "Every column of X is constant over the observations with nonzero weight, ",
      "so there is nothing to fit.",
      call. = FALSE
    )
  }
  if (is.null(nvar.max)) nvar.max <- p

  # -- Main algorithm BRIERi.eta  --
  # user.lambda tells cd_wglm_fit_ssr to fit the first lambda too; without it the
  # glm solver assumes lambda[1] is lambda.max and returns the null model there.
  user.lambda <- !missing(lambda)
  if (!user.lambda) {
    lambda.seq <- setupLambda(
      XX.list$std.X, XX.list$yy, n, p, weights, XX.list$penalty.factor, alpha,
      family, lambda.min, log.lambda, nlambda
    )
    lam.max <- lambda.seq[1]
  } else {
    nlambda <- length(lambda)  # Note: lambda can be a single value
    lambda.seq <- as.vector(sort(lambda, decreasing = TRUE))
    lam.max <- -1
  }

  # -- Fit main algorithm  --
  # ssr = FALSE: the same fitters without the strong rule (no lam.max argument)
  if (family == "gaussian"){
    if (ssr) {
      fit <- cd_wgaussian_fit_ssr(
        XX.list$std.X, XX.list$yy, weights, 
        XX.list$penalty.factor, penalty, lambda.seq, alpha, gamma,
        lam.max, max.iter, eps, nvar.max
      )
    } else {
      fit <- cd_wgaussian_fit(
        XX.list$std.X, XX.list$yy, weights, 
        XX.list$penalty.factor, penalty, lambda.seq, alpha, gamma,
        max.iter, eps, nvar.max
      )
    }
    b0 <- fit$beta0 + XX.list$yy.center
    b <- fit$beta
    df <- fit$df
    iter <- fit$iter
  } else {
    if (ssr) {
      fit <- cd_wglm_fit_ssr(
        XX.list$std.X, XX.list$yy, weights, family, 
        XX.list$penalty.factor, penalty, lambda.seq, alpha, gamma,
        lam.max, max.iter, nvar.max, eps, user.lambda
      )
    } else {
      fit <- cd_wglm_fit(
        XX.list$std.X, XX.list$yy, weights, family, 
        XX.list$penalty.factor, penalty, lambda.seq, alpha, gamma,
        max.iter, nvar.max, eps, user.lambda
      )
    }
    b0 <- fit$beta0
    b <- fit$beta
    df <- fit$df
    iter <- fit$iter
  }

  # -- Eliminate saturated lambda values --
  ind <- !is.na(iter) & colSums(!is.finite(b)) == 0 
  b0 <- b0[ind, , drop = FALSE]
  b <- b[, ind, drop = FALSE]
  lambda <- lambda.seq[ind]
  df <- df[ind]
  iter <- iter[ind]
  if (length(iter) == 0 || iter[1] == max.iter){
    stop("Algorithm failed to converge for any values of lambda", call. = FALSE)
  }
  if (any(iter == max.iter)){
    warning("Algorithm failed to converge for some values of lambda", call. = FALSE)
  }

  # -- Degrees of freedom for the information criteria (df.R) --
  # On the standardized scale the path was solved on, before unstandardizing.
  df.eff <- NULL; df.fallback <- 0L
  if (!identical(df.method, "active")) {
    dd <- .df_path_i(XX.list$std.X, b, as.numeric(b0), lambda, XX.list$penalty.factor,
                     alpha, gamma, penalty, family, weights, df.method)
    df.eff <- dd$df; df.fallback <- dd$fallback
  }

  # -- Unstandardize --
  # newData() returns center and scale for the kept (non-constant) columns only, in
  # kept order: use them as they are. Indexing them by nz again shifted the scale of
  # every column after a dropped one and gave NA for the last column and the intercept.
  beta <- matrix(0, nrow = (ncol(X) + 1), ncol = length(lambda))
  bb <- b/as.numeric(XX.list$scale)
  beta[XX.list$nz+1, ] <- bb
  beta[1, ] <- b0 - as.vector(crossprod(as.numeric(XX.list$center), bb))
  varname <- c("Intercept", initial.colnames)
  dimnames(beta) <- list(varname, round(lambda, digits = 4))

  # -- Deviance --
  linear.predictor <- sweep(X %*% beta[-1, , drop = FALSE], 2, beta[1, ], "+")
  colnames(linear.predictor) <- round(lambda, digits = 4)
  mu <- ginv_link(linear.predictor, family)
  deviance <- colSums(calcDev(y, mu, weights, family))

  # -- Degree of freedom --
  k <- colSums(abs(beta) >= 1e-8) 
  df <- df + 1

  # -- Standardized model (std.model = TRUE): the same linear predictor on the scale
  #    the path was solved on. After the deviance and k, which must not depend on it
  #    (k feeds the information criteria). --
  if (std.model) {
    # every column's weighted mean (weights sum to 1 here), a constant column's too, as
    # BRIERfull stores it; scale 0 marks a column with no scale (coefficient 0)
    std.center <- as.numeric(crossprod(X, weights))
    std.scale <- rep(0, ncol(X))
    std.center[XX.list$nz] <- XX.list$center
    std.scale[XX.list$nz] <- XX.list$scale
    # a gaussian outcome is standardized too, by the same weighted moments as X (set
    # and checked above); other families keep y as it is (center 0, scale 1)
    beta <- .std_beta(beta, std.center, std.scale, std.y.center, std.y.scale)
  }

  out <- list(
    # Model Specification
    family = family,
    penalty = penalty,
    penalty.factor = penalty.factor,
    eta = eta,
    lambda = lambda,
    alpha  = alpha,
    gamma  = gamma,

    # Coefficients
    # beta0 = b0,
    beta  = beta,
    df = df, 
    k = k,
    df.method = df.method,
    df.eff = df.eff,
    df.fallback = df.fallback,

    # Fit Statistics
    deviance = deviance,
    linear.predictor = linear.predictor,
    iter = iter,

    # Data
    y = y,
    y.tilde = XX.list$y.tilde,
    y.external = XX.list$y.external,
    weights = weights,
    std.model = std.model
  )
  if (std.model) {
    out$std.center <- std.center
    out$std.scale <- std.scale
    out$std.y.center <- std.y.center
    out$std.y.scale <- std.y.scale
  }
  if (returnX){
    out$XX.list <- XX.list
  }
  class(out) <- "BRIER.eta"
  out
}

#' Compute external linear predictions and aggregate multiple external models
#'
#' Compute external-model linear predictions on a target cohort and, when more
#' than one external model is supplied, aggregate them into a single combined
#' prediction. Aggregation is controlled by \code{multi.method}: \code{"ind"}
#' keeps each model independent, \code{"PCA"} aggregates via the first
#' principal component of the normalised external coefficients,
#' \code{"stacking"} learns optimal stacking weights from the target data via
#' family-specific likelihood maximisation, \code{"stacking.c"} learns those
#' same weights under the constraint that they are non-negative and sum to one,
#' and \code{"stacking.r"} shrinks the stacking weights by a ridge whose
#' penalty is set by empirical Bayes (towards zero for gaussian, towards equal
#' weights for binomial and poisson).
#'
#' Used internally by \code{\link{BRIERi}}, \code{\link{BRIERi.cv}}, and
#' \code{\link{BRIERi.bopt}}, but exposed for users who want to compute external
#' predictions independently of the BRIER fitting framework.
#'
#' @param X An n x p numeric matrix of target-cohort predictors.
#' @param y A numeric response vector of length n.
#' @param beta.external A (p+1) x M matrix of external model coefficients.
#'   The first row is the intercept; remaining rows are predictor coefficients.
#' @param family A string: "gaussian", "binomial", or "poisson".
#' @param multi.method A string: "ind", "PCA", "stacking", "stacking.c", or
#'   "stacking.r".
#' @param optim.args A list of arguments passed to \code{optim()} when using
#'   stacking with binomial or Poisson families. See \code{\link{stacking_binomial}}
#'   and \code{\link{stacking_poisson}} for available options.
#' @param pca.var Retained for backward compatibility; unused since the
#'   PCstacking option was removed.
#'
#' @return A list with four elements (\code{external.pca} is always \code{NULL}):
#' \describe{
#'   \item{beta.external}{The external coefficient matrix. For \code{"PCA"} this
#'     is a (p+1) x 1 aggregated coefficient vector; for \code{"ind"} and both
#'     stacking methods it is the original input, since those combine on the
#'     prediction scale rather than the coefficient scale.}
#'   \item{y.external}{The n x M' matrix of external linear predictions on the
#'     response scale, where M' = 1 for \code{"PCA"} and the three stacking
#'     methods, and M' = M for \code{"ind"}.}
#'   \item{stack}{The stacking report under \code{"stacking"},
#'     \code{"stacking.c"} and \code{"stacking.r"}. For the free and the ridge
#'     gaussian solve it is the
#'     \code{stack_weights()} record (weights, conditioning before and after
#'     equilibration, truncated directions); for binomial and poisson it carries
#'     the weights and \code{optim()}'s convergence code; for the constrained
#'     solve it is the \code{stack_weights_response()} record (weights, KKT
#'     residual, iterations, objective). \code{NULL} otherwise.}
#' }
#'
#' @seealso \code{\link{BRIERi}}, \code{\link{BRIERi.cv}}, \code{\link{BRIERfull}},
#'   \code{\link{stacking_gaussian}}, \code{\link{stacking_binomial}},
#'   \code{\link{stacking_poisson}}
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 200
#' p <- 50
#' X <- matrix(rnorm(n * p), ncol = p)
#' beta_true <- c(rep(1, 5), rep(0, p - 5))
#' y <- X %*% beta_true + rnorm(n)
#'
#' # one external model (intercept + p coefficients)
#' beta.external <- matrix(c(0, beta_true * 0.8), ncol = 1)
#' ext <- calcExtY(X, y, beta.external, family = "gaussian", multi.method = "ind")
#' head(ext$y.external)
#' }
#'
#' @export
calcExtY <- function(
  X, y, beta.external, family,
  multi.method,
  optim.args = list(),
  pca.var = 0.8
) {
  ## "stacking" fits the weights freely, by a Gram solve for gaussian and by the
  ## family likelihood for binomial and poisson. "stacking.c" fits the SAME loss
  ## under the constraint for all three families, so the constrained
  ## estimator means one thing everywhere.
  external.pca <- NULL
  stack.info <- NULL
  if (multi.method == "PCA") {
    bb <- apply(beta.external, 2, function(x) x / sqrt(sum(x^2)))
    w <- prcomp(t(bb) %*% bb)$rotation[, 1]
    beta.external <- beta.external %*% abs(w)
  }
  ## Each model's own intercept goes to its own column. Until 2026-11-29 this was
  ## `X %*% beta.external[-1, ] + beta.external[1, ]`, which recycles the
  ## intercepts down the rows of the n x M matrix: with several external models
  ## whose intercepts differ, most predictions got another model's intercept.
  pred <- sweep(X %*% beta.external[-1, , drop = FALSE], 2, beta.external[1, ], "+")
  y.external <- ginv_link(pred, family)
  if (multi.method == "stacking") {
    optim.args$Y <- y.external
    optim.args$z <- y
    if (family == "gaussian") {
      ## stacking_gaussian() would give the same weights; going through
      ## stack_weights() directly keeps the conditioning record, which is the
      ## one place the free path can fail quietly.
      stack.info <- stack_weights(
        as.matrix(crossprod(y.external)),
        as.numeric(crossprod(y.external, y))
      )
      w <- stack.info$weights
    } else if (family == "binomial") {
      fit <- do.call(stacking_binomial, optim.args)
      w <- fit$weights
      ## the same field names the gaussian and constrained solves use, so a
      ## caller can read $stack without branching on the family
      stack.info <- list(
        weights     = w,
        constrained = FALSE,
        value       = fit$value,
        convergence = fit$convergence,
        kkt         = NA_real_
      )
    } else if (family == "poisson") {
      fit <- do.call(stacking_poisson, optim.args)
      w <- fit$weights
      ## the same field names the gaussian and constrained solves use, so a
      ## caller can read $stack without branching on the family
      stack.info <- list(
        weights     = w,
        constrained = FALSE,
        value       = fit$value,
        convergence = fit$convergence,
        kkt         = NA_real_
      )
    }
    y.external <- y.external %*% w
  } else if (multi.method == "stacking.c") {
    stack.info <- stack_weights_response(y.external, y, family = family)
    w <- stack.info$weights
    y.external <- y.external %*% w
  } else if (multi.method == "stacking.r") {
    ## Ridge stacking. Gaussian: on the Gram of "stacking" (G = Y'Y, h = Y'y),
    ## shrunk towards zero by the empirical Bayes penalty of the gaussian
    ## marginal likelihood; the outcome's second moment on that scale is y'y.
    ## Binomial and poisson: on the likelihood of "stacking" (mu = Y w), shrunk
    ## towards equal weights by the empirical Bayes penalty of the Laplace
    ## approximation (stack_weights_ridge_response).
    if (family == "gaussian") {
      stack.info <- stack_weights(
        as.matrix(crossprod(y.external)),
        as.numeric(crossprod(y.external, y)),
        ridge = TRUE,
        n = length(y),
        yy = sum(as.numeric(y)^2)
      )
    } else {
      stack.info <- stack_weights_ridge_response(y.external, y, family = family)
    }
    w <- stack.info$weights
    y.external <- y.external %*% w
  }
  list(
    beta.external = beta.external,
    y.external    = y.external,
    external.pca  = external.pca,
    stack         = stack.info
  )
}


#' Stacking weights for Gaussian responses
#'
#' Compute closed-form least-squares stacking weights that combine multiple
#' external prediction models into a single linear combination. The optimal
#' weights minimise the residual sum of squares between the stacked prediction
#' Yw and the target response z.
#'
#' @param Y An n x M numeric matrix of external predictions on the response
#'   scale (one column per external model).
#' @param z A numeric response vector of length n.
#'
#' @return A numeric vector of length M of stacking weights.
#'
#' @seealso \code{\link{stacking_binomial}}, \code{\link{stacking_poisson}},
#'   \code{\link{calcExtY}}
#'
#' @keywords internal
stacking_gaussian <- function(Y, z) {
  ## Was solve(t(Y) %*% Y, crossprod(Y, z)): normal equations, which square the
  ## condition number and fail outright on a collinear panel. Same estimator,
  ## solved through the shared routine so the individual-level and summary-level
  ## shapes cannot drift apart.
  stack_weights(as.matrix(crossprod(Y)), as.numeric(crossprod(Y, z)))$weights
}


#' Stacking weights for binary responses
#'
#' Compute stacking weights for combining multiple external prediction models
#' under a binomial likelihood. Weights are estimated by maximising the
#' Bernoulli log-likelihood of the stacked prediction Yw against the binary
#' response z, using \code{\link[stats]{optim}}. Predictions outside
#' \code{[eps, 1 - eps]} are penalised with a large objective value to keep
#' the optimisation in the interior of the unit interval.
#'
#' @param Y An n x M numeric matrix of external predictions on the probability
#'   scale (each column in `[0, 1]`).
#' @param z A numeric vector of binary responses (0/1) of length n.
#' @param w_init Optional numeric vector of initial weights (length M).
#'   Defaults to equal weights \code{rep(1/M, M)}.
#' @param method Optimisation method passed to \code{\link[stats]{optim}}.
#'   Defaults to \code{"BFGS"}.
#' @param maxit Maximum number of iterations for \code{optim()}.
#' @param reltol Relative convergence tolerance for \code{optim()}.
#' @param eps Numerical tolerance: stacked predictions outside
#'   \code{[eps, 1 - eps]} are penalised with \code{big}.
#' @param big Penalty value returned when the stacked prediction falls outside
#'   the valid range. Should be larger than any plausible negative log-likelihood.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{weights}{A numeric vector of length M of estimated stacking weights.}
#'   \item{fitted}{The stacked prediction \code{Y \%*\% weights}.}
#'   \item{value}{The minimised negative log-likelihood.}
#'   \item{convergence}{Convergence code from \code{optim()}; 0 indicates success.}
#'   \item{message}{Convergence message from \code{optim()}.}
#'   \item{optim}{The full \code{optim()} return object.}
#' }
#'
#' @seealso \code{\link{stacking_gaussian}}, \code{\link{stacking_poisson}},
#'   \code{\link{calcExtY}}
#'
#' @keywords internal
stacking_binomial <- function(
  Y, z,
  w_init = NULL, method = "BFGS",
  maxit = 1e6, reltol = 1e-10,
  eps = 1e-6, big = 1e20
) {
  Y <- as.matrix(Y)
  z <- as.numeric(z)

  n <- nrow(Y)
  m <- ncol(Y)

  if (length(z) != n) {
    stop("length(z) must equal nrow(Y).", call. = FALSE)
  }

  if (any(!(z %in% c(0, 1)))) {
    stop("z must be binary 0/1.", call. = FALSE)
  }

  if (is.null(w_init)) {
    w_init <- rep(1 / m, m)
  }

  obj <- function(w, Y, z, eps, big) {
    mu <- as.vector(Y %*% w)
    if (any(mu <= eps) || any(mu >= 1 - eps)) { return(big) }
    -sum(z * log(mu) + (1 - z) * log(1 - mu))
  }

  grad <- function(w, Y, z, eps, big) {
    mu <- as.vector(Y %*% w)
    if (any(mu <= eps) || any(mu >= 1 - eps)) {
      return(rep(NA_real_, ncol(Y)))
    }
    r <- -(z - mu) / (mu * (1 - mu))
    as.vector(crossprod(Y, r))
  }

  fit <- optim(
    par = w_init, fn = obj, gr = grad,
    Y = Y, z = z, eps = eps, big = big,
    method = method,
    control = list(maxit = maxit, reltol = reltol)
  )

  w_hat <- fit$par
  mu_hat <- as.vector(Y %*% w_hat)

  list(
    weights     = w_hat,
    fitted      = mu_hat,
    value       = fit$value,
    convergence = fit$convergence,
    message     = fit$message,
    optim       = fit
  )
}


#' Stacking weights for Poisson responses
#'
#' Compute stacking weights for combining multiple external prediction models
#' under a Poisson likelihood. Weights are estimated by maximising the Poisson
#' log-likelihood of the stacked prediction Yw against the count response z,
#' using \code{\link[stats]{optim}}. Predictions at or below \code{eps} are
#' penalised with a large objective value to maintain a valid log-link.
#'
#' @param Y An n x M numeric matrix of external predictions on the rate scale
#'   (each column non-negative).
#' @param z A numeric vector of nonnegative integer counts of length n.
#' @param w_init Optional numeric vector of initial weights (length M).
#'   Defaults to equal weights \code{rep(1/M, M)}.
#' @param method Optimisation method passed to \code{\link[stats]{optim}}.
#'   Defaults to \code{"BFGS"}.
#' @param maxit Maximum number of iterations for \code{optim()}.
#' @param reltol Relative convergence tolerance for \code{optim()}.
#' @param eps Numerical tolerance: stacked predictions at or below \code{eps}
#'   are penalised with \code{big}.
#' @param big Penalty value returned when the stacked prediction falls outside
#'   the valid range.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{weights}{A numeric vector of length M of estimated stacking weights.}
#'   \item{fitted}{The stacked prediction \code{Y \%*\% weights}.}
#'   \item{value}{The minimised negative log-likelihood.}
#'   \item{convergence}{Convergence code from \code{optim()}; 0 indicates success.}
#'   \item{message}{Convergence message from \code{optim()}.}
#'   \item{optim}{The full \code{optim()} return object.}
#' }
#'
#' @seealso \code{\link{stacking_gaussian}}, \code{\link{stacking_binomial}},
#'   \code{\link{calcExtY}}
#'
#' @keywords internal
stacking_poisson <- function(
  Y, z,
  w_init = NULL, method = "BFGS",
  maxit = 1e6, reltol = 1e-10,
  eps = 1e-6, big = 1e20
) {
  Y <- as.matrix(Y)
  z <- as.numeric(z)

  n <- nrow(Y)
  m <- ncol(Y)

  if (length(z) != n) {
    stop("length(z) must equal nrow(Y).", call. = FALSE)
  }

  if (any(z < 0) || any(abs(z - round(z)) > 1e-8)) {
    stop("z must be nonnegative integer counts.", call. = FALSE)
  }

  if (is.null(w_init)) {
    w_init <- rep(1 / m, m)
  }

  obj <- function(w, Y, z, eps, big) {
    mu <- as.vector(Y %*% w)
    if (any(mu <= eps)) { return(big) }
    sum(mu - z * log(mu))
  }

  grad <- function(w, Y, z, eps, big) {
    mu <- as.vector(Y %*% w)
    if (any(mu <= eps)) { return(rep(NA_real_, ncol(Y))) }
    r <- -(z - mu) / mu
    as.vector(crossprod(Y, r))
  }

  fit <- optim(
    par = w_init, fn = obj, gr = grad,
    Y = Y, z = z, eps = eps, big = big,
    method = method,
    control = list(maxit = maxit, reltol = reltol)
  )

  w_hat <- fit$par
  mu_hat <- as.vector(Y %*% w_hat)

  list(
    weights     = w_hat,
    fitted      = mu_hat,
    value       = fit$value,
    convergence = fit$convergence,
    message     = fit$message,
    optim       = fit
  )
}