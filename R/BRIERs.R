#' BRIER.S: integration of pretrained external models with GWAS summary statistics
#'
#' Fits a penalized regression model that integrates one or more pretrained
#' external prediction models with target-cohort GWAS summary statistics and an
#' LD reference panel. External information is blended into the marginal
#' correlation vector via a tunable eta parameter (one per external model), and
#' lambda is selected over a regularisation path.
#'
#' @param sumstats A data.frame of GWAS summary statistics with at minimum a
#'   \code{corr} column (marginal correlation between genotype and outcome).
#'   Optionally the four columns \code{CHR}, \code{BP}, \code{REF} and
#'   \code{ALT} for variant naming (all four are needed), or a
#'   \code{varnames} column for explicit names.
#' @param XtX A p x p sparse matrix representing the LD reference panel.
#'   Will be coerced to \code{Matrix::sparseMatrix} if not already sparse.
#' @param family A string specifying the response distribution: "gaussian",
#'   "binomial", or "poisson".
#' @param eta.list A list of numeric vectors (one per external model) specifying
#'   the eta grid for that model. A single numeric vector is replicated for
#'   all external models with a warning.
#' @param beta.external A numeric matrix of external model coefficients
#'   (p x M, no intercept). Defaults to a vector of zeros.
#' @param multi.method A string specifying how to combine multiple external
#'   models: "ind", "PCA", "stacking", "stacking.c", or "stacking.r". See
#'   \code{\link{BRIERi}}. \code{"stacking.r"} is ridge stacking: the stacking
#'   weights are shrunk towards zero, with the penalty set by empirical Bayes
#'   from the summary statistics (no validation data, no tuning). It needs
#'   \code{TN}.
#' @param optim.args Not used: summary-level stacking is solved in closed
#'   form. Kept so that the signature parallels \code{\link{BRIERi}}.
#' @param ... Additional arguments passed to \code{BRIERs.eta}.
#' @param trace Logical. If TRUE, prints progress messages during fitting.
#' @param ncores Integer. Number of cores for parallel fitting.
#' @param parallel Logical. If TRUE and on a non-Windows platform, fits the eta
#'   grid in parallel using \code{parallel::mclapply}.
#' @param pca.var Retained for backward compatibility; unused since the
#'   PCstacking option was removed.
#' @param dedup.cor Similarity threshold for dropping redundant external models
#'   before anything else runs, keeping the first occurrence of each
#'   near-identical set. Particularly relevant here, since the stacking weights
#'   are obtained by inverting \code{t(B) XtX B}, which is singular the moment
#'   two external models carry the same information. \code{NULL} or \code{NA}
#'   disables the step. See \code{\link{dedupExternals}}.
#' @param ssr Logical. Sequential strong rule screening. \code{TRUE} (default)
#'   screens variables with the strong rule at each lambda and repairs any
#'   violation by a KKT check; \code{FALSE} fits without screening. The solutions
#'   agree up to the convergence tolerance for the LASSO and the elastic net,
#'   while MCP and SCAD may reach a different stationary point.
#' @param TN Training (GWAS) sample size of \code{sumstats}. Required for
#'   \code{multi.method = "stacking.r"}, where the empirical Bayes penalty
#'   depends on it; not used otherwise.
#' @param stack.cov Optional M x M covariance matrix of the external scores
#'   (\code{cov(X \%*\% beta.external)} on standardized genotypes), used as the
#'   stacking Gram matrix by \code{"stacking"}, \code{"stacking.c"} and
#'   \code{"stacking.r"}. The default \code{NULL} forms it from the LD matrix,
#'   \code{t(beta.external) \%*\% XtX \%*\% beta.external}. Supply it when a
#'   better estimate than the block LD is available, for example from
#'   individual-level genotypes of the training sample. Rows and columns follow
#'   the columns of \code{beta.external} as supplied; models removed by
#'   de-duplication are removed from it too.
#'
#' @return An object of class \code{"BRIER"} containing:
#' \describe{
#'   \item{XtY}{The marginal correlation vector.}
#'   \item{XtY.external}{Computed external summary predictions.}
#'   \item{beta.external}{The external coefficients (possibly aggregated).}
#'   \item{family}{The response family.}
#'   \item{eta.list}{The list of per-model eta grids.}
#'   \item{eta.grid}{The full combinatorial eta grid.}
#'   \item{res}{A list of \code{BRIER.eta} objects, one per eta combination.}
#'   \item{null.dev}{Placeholder set to 1 (null deviance not defined for
#'     summary-stat models).}
#'   \item{varnames}{The variant names.}
#'   \item{external.dedup}{The de-duplication record, or \code{NULL} when nothing
#'     was removed.}
#'   \item{stack}{The stacking report under \code{"stacking"},
#'     \code{"stacking.c"} and \code{"stacking.r"}: the weights, the condition
#'     numbers before and after equilibration, how many eigen-directions were
#'     truncated, the KKT residual of the constrained solve, and for ridge
#'     stacking the empirical Bayes penalty and the effective number of
#'     external models (\code{penalty}, \code{df}). \code{NULL} for other
#'     methods.}
#'   \item{external.pca}{Always \code{NULL}. Retained so that objects written
#'     before the PCstacking option was removed still read back.}
#'   \item{input.signature}{Fingerprints of the inputs and the settings, used by
#'     \code{\link{combineEta}} to check that fits share everything but the eta
#'     grid.}
#' }
#'
#' @seealso \code{\link{BRIERs.eta}}, \code{\link{BRIERs.selection}},
#'   \code{\link{BRIERi}}, \code{\link{BRIERfull}}
#'
#' @examples
#' \dontrun{
#' # sumstats: data.frame with 'corr', 'CHR', 'BP' columns
#' # XtX: sparse p x p LD matrix
#' # beta.external: p x M matrix of external coefficients
#'
#' fit <- BRIERs(
#'   sumstats, XtX, family = "gaussian",
#'   eta.list = list(c(0, 0.5, 1, 2)),
#'   beta.external = beta.external,
#'   penalty = "LASSO"
#' )
#' }
#'
#' @export
BRIERs <- function(
  sumstats, XtX, family = c("gaussian", "binomial", "poisson"),
  eta.list = c(0, exp(seq(log(0.1), log(10), length.out = 20))), 
  beta.external = rep(0, nrow(sumstats)),
  multi.method = c("ind", "PCA", "stacking", "stacking.c", "stacking.r"),
  optim.args = list(),
  ...,
  trace = FALSE,
  ncores = max(1L, parallel::detectCores() - 1L),
  parallel = (ncores > 1L),
  pca.var = 0.8,
  dedup.cor = 0.9,
  ssr = TRUE,
  TN = NULL,
  stack.cov = NULL
) {

  family <- match.arg(family)
  multi.method <- match.arg(multi.method)

  # -- Validate GWAS summary --
  if (is.matrix(sumstats)) { sumstats <- as.data.frame(sumstats) }
  if (!is.data.frame(sumstats)) { stop("sumstats must be a data.frame.", call. = FALSE) }
  if (is.null(sumstats$corr)) { stop("sumstats must contain a 'corr' column.", call. = FALSE) }
  XtY <- as.numeric(as.vector(sumstats$corr))
  if (any(!is.finite(XtY))) { stop("sumstats$corr must be finite (no NA/Inf).", call. = FALSE) }
  p <- length(XtY)

  ## Build variable names
  chr <- sumstats$CHR
  pos <- sumstats$BP
  ref <- sumstats$REF
  alt <- sumstats$ALT
  varnames <- if (!is.null(sumstats$varnames)) {
    sumstats$varnames
  } else if (!is.null(chr) && !is.null(pos) && !is.null(ref) && !is.null(alt)) {
    paste(chr, pos, ref, alt, sep = ":")
  } else {
    paste0("X", seq_len(p))
  }

  # -- Validate XtX --
  if (!inherits(XtX, "Matrix")) { XtX <- Matrix::Matrix(XtX, sparse = TRUE) }
  if (nrow(XtX) != p || ncol(XtX) != p) {
    stop(paste0(
      "XtX dimensions (", nrow(XtX), " x ", ncol(XtX),
      ") do not match sumstats (", p, " variants)."), call. = FALSE
    )
  }

  # -- Validate beta.external --
  beta.external <- as.matrix(beta.external)
  if (any(is.na(beta.external))) { stop("Missing data (NA's) detected in beta.external.", call. = FALSE) }
  if (nrow(beta.external) != p) {
    stop(paste0(
      "beta.external must have ", p, " rows (no intercept). Got ", nrow(beta.external), "."
    ), call. = FALSE)
  }

  ## The input signature (combineEta): everything that changes the model but the eta grid.
  input.signature <- .input_signature(
    module = "BRIERs",
    data = list(corr = XtY, XtX = XtX, beta.external = beta.external, stack.cov = stack.cov),
    settings = c(
      list(
        family = family,
        multi.method = multi.method,
        optim.args = optim.args,
        dedup.cor = dedup.cor,
        ssr = ssr,
        TN = TN
      ),
      .resolved_dots(BRIERs.eta, list(...), list(XtY = XtY), own = "ssr")
    )
  )

  ## Redundant sources go first, before M is read off anywhere. The stacking
  ## solve here inverts t(B) XtX B, which is singular the moment two columns
  ## carry the same information, so this is not merely a saving.
  stack.cov <- .check_stack_cov(stack.cov, ncol(beta.external), multi.method)
  dedup <- .dedup_and_report(beta.external, dedup.cor, intercept.row = FALSE)
  beta.external <- dedup$beta.external
  if (is.list(eta.list)) { eta.list <- .dedup_follow(eta.list, dedup) }
  if (!is.null(stack.cov) && dedup$applied) {
    stack.cov <- stack.cov[dedup$keep, dedup$keep, drop = FALSE]
  }

  # -- Compute external summary predictions --
  ext <- calcExtXtY(XtX, XtY, beta.external, multi.method, pca.var, TN, stack.cov)
  XtY.external <- ext$XtY.external
  M <- ncol(XtY.external)

  # -- Validate eta.list --
  if (!is.list(eta.list)) {
    if (!is.numeric(eta.list)) { stop("eta.list must be a numeric vector or a list of numeric vectors.", call. = FALSE) }
    warning("eta.list is not a list. Replicating the same eta grid for all ",
            M, " external model(s).", call. = FALSE)
    eta.list <- rep(list(eta.list), M)
  }
  if (length(eta.list) != M) {
    stop(paste0("eta.list has ", length(eta.list), " element(s) but there are ",
                M, " external model(s)."), call. = FALSE)
  }
  for (k in seq_len(M)) {
    if (!is.numeric(eta.list[[k]])) { stop(paste0("eta.list[[", k, "]] must be numeric."), call. = FALSE) }
  }
  if (M >= 5) {
    warning("5 or more external models provided. Please consider using ensemble ",
            "weighting to aggregate multiple external models.", call. = FALSE)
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

  # -- Prepare fit args --
  fit.args <- list(...)
  fit.args$XtX <- XtX
  fit.args$XtY <- XtY
  fit.args$XtY.external <- XtY.external
  fit.args$family <- family
  fit.args$varnames <- varnames
  fit.args$ssr <- ssr

  # -- Single eta fit --
  single_eta_fit <- function(eta_row, fit.args, trace) {
    if (trace) { cat("Fitting at eta = (", paste(round(eta_row, 3), collapse = ", "), ")\n") }
    fit.args$eta <- as.numeric(eta_row)
    do.call(BRIERs.eta, fit.args)
  }

  # -- Parallel / serial loop --
  use_parallel <- isTRUE(parallel) && ncores > 1L && .Platform$OS.type != "windows"
  if (.Platform$OS.type == "windows" && ncores > 1L) {
    message("Parallel execution not supported on Windows; using serial.")
  }

  if (!use_parallel) {
    res <- lapply(eta.grid.list, FUN = single_eta_fit, fit.args = fit.args, trace = trace)
  } else {
    res <- parallel::mclapply(
      eta.grid.list, FUN = single_eta_fit,
      fit.args = fit.args, trace = trace,
      mc.cores = ncores
    )
    .stop_on_worker_errors(res, eta.grid.list)
  }

  # -- Output: same structure as BRIERi --
  out <- list(
    XtY            = XtY,
    XtY.external   = XtY.external,
    beta.external  = beta.external,
    family         = family,
    eta.list       = eta.list,
    eta.grid       = eta.grid,
    res            = res,
    null.dev       = 1,
    p              = nrow(XtX),
    M              = M,
    varnames       = varnames,
    external.dedup = if (dedup$applied) dedup else NULL,
    external.pca   = ext$external.pca,
    stack          = ext$stack,
    input.signature = input.signature
  )
  class(out) <- "BRIER"
  out
}


#' Core fitting function for BRIER.S (summary statistics)
#'
#' Internal workhorse that fits a penalized regression model for a single eta
#' vector using GWAS summary statistics and an LD reference panel. Called by
#' \code{\link{BRIERs}}. No intercept is included since summary statistics
#' have no observation-level structure.
#'
#' @param XtX A p x p sparse LD matrix.
#' @param XtY A numeric vector of marginal correlations (length p).
#' @param eta A numeric vector of external-model weights. Use \code{eta = 0}
#'   to ignore external information.
#' @param XtY.external Optional p x M matrix of external summary predictions.
#' @param family A string: "gaussian", "binomial", or "poisson".
#' @param penalty A string: "LASSO", "MCP", or "SCAD".
#' @param penalty.factor A numeric vector of per-variable penalty multipliers
#'   (length p).
#' @param alpha A numeric scalar for the elastic net mixing parameter.
#' @param gamma A numeric scalar for MCP and SCAD penalties.
#' @param lambda Optional user-specified lambda sequence.
#' @param nlambda An integer specifying the number of lambda values.
#' @param lambda.min A numeric scalar for the minimum lambda ratio.
#' @param log.lambda Logical. If TRUE, the lambda sequence is log-spaced.
#' @param max.iter An integer specifying the maximum total iterations.
#' @param eps A numeric scalar for the convergence tolerance.
#' @param nvar.max An integer specifying the maximum number of selected variables.
#' @param varnames Optional character vector of variant names (length p).
#' @param df.method How the degrees of freedom in the information criteria are
#'   computed: \code{"active"} (default, the number of nonzero coefficients, as in
#'   Zhang, Li and Tsai 2010 and ncvreg), \code{"divergence"} (the local Stein df,
#'   \eqn{tr\{(R_{AA} + diag\,p''(|b_A|))^{-1} R_{AA}\}}, equal to the active count for
#'   the LASSO and larger for MCP and SCAD) or \code{"lqa"} (Fan and Li's local
#'   quadratic approximation, \eqn{tr\{(R_{AA} + diag\,p'(|b_A|)/|b_A|)^{-1} R_{AA}\}}).
#'   Where the matrix is not positive definite the active count is used for that
#'   lambda, and \code{df.fallback} counts how often. The df with respect to y is
#'   this divided by \code{1 + sum(eta)}. With no intercept, the
#'   Hessian is the LD block of the active set.
#' @param ssr Logical. Sequential strong rule screening. \code{TRUE} (default)
#'   screens variables with the strong rule at each lambda and repairs any
#'   violation by a KKT check; \code{FALSE} fits without screening. The solutions
#'   agree up to the convergence tolerance for the LASSO and the elastic net,
#'   while MCP and SCAD may reach a different stationary point.
#'
#' @return An object of class \code{"BRIER.eta"} containing model specification,
#'   coefficients, fit statistics, and data. The \code{summary = TRUE} flag
#'   indicates a summary-stat model (no intercept).
#'
#' @seealso \code{\link{BRIERs}}, \code{\link{coef.BRIER.eta}},
#'   \code{\link{predict.BRIER.eta}}
#'
#' @keywords internal
#' @export
BRIERs.eta <- function(
  XtX, XtY, eta = 0, XtY.external = NULL,
  family = c("gaussian", "binomial", "poisson"),
  penalty = c("LASSO", "MCP", "SCAD"),
  penalty.factor = rep(1, length(XtY)),
  alpha = 1, gamma = ifelse(penalty == "SCAD", 3.7, 3),
  lambda, nlambda = 100, lambda.min = 0.001, log.lambda = TRUE,
  max.iter = 1e6, eps = 1e-4, nvar.max = NULL,
  varnames = NULL, df.method = c("active", "divergence", "lqa"),
  ssr = TRUE
) {

  penalty <- match.arg(penalty)
  df.method <- match.arg(df.method)
  family <- match.arg(family)

  XtY <- as.numeric(as.vector(XtY))
  p <- length(XtY)

  # -- Validate eta --
  eta <- as.numeric(as.vector(eta))
  if (any(!is.finite(eta))) { stop("eta must be finite (no NA/Inf).", call. = FALSE) }
  if (any(eta < 0)) { stop("eta must be >= 0.", call. = FALSE) }

  # -- Validate XtY.external --
  if (!is.null(XtY.external)) {
    XtY.external <- as.matrix(XtY.external)
    if (nrow(XtY.external) != p) {
      stop(paste0("XtY.external must have ", p, " rows. Got ", nrow(XtY.external), "."), call. = FALSE)
    }
    if (length(eta) != ncol(XtY.external)) {
      stop("Length of eta must match number of columns in XtY.external.", call. = FALSE)
    }
  } else {
    if (any(eta != 0)) { stop("XtY.external must be provided when any eta != 0.", call. = FALSE) }
  }

  # -- Validate dimensions --
  if (!inherits(XtX, "Matrix")) { XtX <- Matrix::Matrix(XtX, sparse = TRUE) }
  if (nrow(XtX) != p || ncol(XtX) != p) {
    stop(paste0("XtX must be ", p, " x ", p, "."), call. = FALSE)
  }

  # -- Validate penalty.factor --
  if (!is.double(penalty.factor)) { penalty.factor <- as.double(penalty.factor) }
  if (any(is.na(penalty.factor))) { stop("Missing data (NA's) detected in penalty.factor.", call. = FALSE) }
  if (length(penalty.factor) != p) { stop("Length of penalty.factor must equal length of XtY.", call. = FALSE) }
  if (any(penalty.factor < 0)) { stop("penalty.factor must be non-negative.", call. = FALSE) }

  # -- Checking sparse parameters --
  if (nlambda < 2) {
    stop("nlambda must be at least 2", call. = FALSE)
  } else if (nlambda != round(nlambda)){
    stop("nlambda must be a positive integer", call. = FALSE)
  }
  if (alpha <= 0 || alpha > 1)  { stop("alpha must be between (0, 1]; choose a small positive number instead", call. = FALSE) }
  if (gamma <= 1 && penalty == "MCP") { stop("gamma must be greater than 1 for MCP.", call. = FALSE) }
  if (gamma <= 2 && penalty == "SCAD") { stop("gamma must be greater than 2 for SCAD.", call. = FALSE) }
  if (is.null(nvar.max)) { nvar.max <- p }
  if (!is.logical(ssr) || length(ssr) != 1L || is.na(ssr)) { stop("ssr must be TRUE or FALSE.", call. = FALSE) }

  # -- Variable names --
  if (is.null(varnames)) { varnames <- paste0("X", seq_len(p)) }

  # -- Compute summary XtY.tilde --
  if (all(eta == 0) || is.null(XtY.external)) {
    XtY.tilde <- XtY
  } else {
    XtY.tilde <- (XtY + XtY.external %*% eta) / (1 + sum(eta))
  }

  # -- Lambda sequence --
  # With ssr, lambda.max is computed also for a user lambda: the strong rule
  # uses it as the previous lambda of the first fitted one.
  if (ssr || missing(lambda)) {
    lambda.max <- maxlambda_summary(
      XtY.tilde, XtX,
      penalty.factor, alpha, eps, max.iter
    )
  }
  if (missing(lambda)) {

    if (log.lambda) {
      if (lambda.min == 0) {
        lambda.seq <- c(exp(seq(log(lambda.max), log(0.001 * lambda.max), length = nlambda - 1)), 0)
      } else {
        lambda.seq <- exp(seq(log(lambda.max), log(lambda.min * lambda.max), length = nlambda))
      }
    } else {
      if (lambda.min == 0) {
        lambda.seq <- c(seq(lambda.max, 0.001 * lambda.max, length = nlambda - 1), 0)
      } else {
        lambda.seq <- seq(lambda.max, lambda.min * lambda.max, length = nlambda)
      }
    }
    user <- FALSE
  } else {
    nlambda <- length(lambda)
    lambda.seq <- as.vector(sort(lambda, decreasing = TRUE))
    user <- TRUE
  }

  # -- Fit --
  if (ssr) {
    res <- cd_summary_fit_ssr(
      XtY.tilde, XtX, 
      penalty.factor, penalty, lambda.seq,
      alpha, gamma, lambda.max, eps, max.iter, nvar.max, user
    )
  } else {
    res <- cd_summary_fit(
      XtY.tilde, XtX, 
      penalty.factor, penalty, lambda.seq,
      alpha, gamma, eps, max.iter, nvar.max, user
    )
  }

  b      <- res$beta
  iter   <- res$iter
  df     <- res$df

  # -- Eliminate saturated lambdas --
  ind <- !is.na(iter) & colSums(!is.finite(b)) == 0
  b      <- b[, ind, drop = FALSE]
  lambda <- lambda.seq[ind]
  df     <- df[ind]
  iter   <- iter[ind]

  if (length(iter) == 0 || iter[1] == max.iter) {
    stop("Algorithm failed to converge for any values of lambda.", call. = FALSE)
  }
  if (any(iter == max.iter)) {
    warning("Algorithm failed to converge for some values of lambda.", call. = FALSE)
  }

  # -- Build full beta matrix --
  beta <- b
  dimnames(beta) <- list(varnames, round(lambda, 4))
  # deviance <- colSums(beta * (XtX %*% beta)) - 2 * crossprod(beta, XtY)[, 1]
  XtXbeta <- as.matrix(XtX %*% beta)
  beta_mat <- as.matrix(beta)
  deviance <- colSums(beta_mat * XtXbeta) - 2 * as.numeric(crossprod(beta_mat, XtY))

  # -- Degree of freedom --
  k <- colSums(abs(beta) >= eps)
  df.eff <- NULL; df.fallback <- 0L
  if (!identical(df.method, "active")) {
    dd <- .df_path_s(XtX, as.matrix(beta), lambda, penalty.factor, alpha, gamma,
                     penalty, eps, df.method)
    df.eff <- dd$df; df.fallback <- dd$fallback
  }

  out <- list(
    # Model specification
    family         = family,
    penalty        = penalty,
    penalty.factor = penalty.factor,
    eta            = eta,
    lambda         = lambda,
    alpha          = alpha,
    gamma          = gamma,

    # Coefficients
    beta           = beta,
    df             = df,
    k              = k,
    df.method      = df.method,
    df.eff         = df.eff,
    df.fallback    = df.fallback,

    # Fit statistics
    deviance       = deviance,
    iter           = iter,

    # Data
    XtY = XtY, 
    XtY.tilde = XtY.tilde,
    XtY.external = XtY.external,
    summary        = TRUE
  )
  class(out) <- "BRIER.eta"
  out
}


#' Compute external XtY predictions and aggregate multiple external models
#'
#' Compute external-model XtY predictions in the summary-statistics setting and,
#' when more than one external model is supplied, aggregate them into a single
#' combined prediction. Aggregation is controlled by \code{multi.method}:
#' \code{"ind"} keeps each model independent, \code{"PCA"} aggregates via the
#' first principal component of the normalised external coefficients,
#' \code{"stacking"} learns optimal stacking weights by minimising the
#' summary-statistic least-squares criterion using \code{XtX} and \code{XtY},
#' \code{"stacking.c"} minimises that same quadratic under the constraint
#' that the weights are non-negative and sum to one, and \code{"stacking.r"}
#' is ridge stacking: the weights of that quadratic shrunk towards zero, with
#' the penalty set by empirical Bayes (see \code{\link{BRIERs}}).
#'
#' Used internally by \code{\link{BRIERs}}, but exposed for users who want to
#' compute external XtY predictions independently of the BRIER fitting
#' framework.
#'
#' @param XtX A p x p sparse LD reference matrix.
#' @param XtY A numeric vector of marginal correlations (length p).
#' @param beta.external A p x M matrix of external model coefficients
#'   (no intercept).
#' @param multi.method A string: "ind", "PCA", "stacking", "stacking.c", or
#'   "stacking.r".
#' @param pca.var Retained for backward compatibility; unused since the
#'   PCstacking option was removed.
#' @param TN Training (GWAS) sample size, required for \code{"stacking.r"}.
#' @param stack.cov Optional M x M covariance matrix of the external scores,
#'   used as the stacking Gram matrix in place of
#'   \code{t(beta.external) \%*\% XtX \%*\% beta.external}. See
#'   \code{\link{BRIERs}}.
#'
#' @return A list with four elements (\code{external.pca} is always \code{NULL}):
#' \describe{
#'   \item{beta.external}{The external coefficient matrix. For \code{"PCA"} and
#'     the three stacking methods this is a p x 1 aggregated coefficient
#'     vector; for \code{"ind"} it is the original input.}
#'   \item{XtY.external}{A p x M' matrix of external XtY predictions, where
#'     M' = 1 for \code{"PCA"} and the three stacking methods, and M' = M for
#'     \code{"ind"}.}
#'   \item{stack}{For the three stacking methods, the record returned by
#'     \code{stack_weights()}: the weights, whether the constraint was imposed,
#'     the conditioning of the stacking Gram matrix before and after
#'     equilibration, how many directions were truncated, the KKT residual, and
#'     the ridge penalty and effective number of external models.
#'     \code{NULL} otherwise.}
#' }
#'
#' @seealso \code{\link{BRIERs}}, \code{\link{calLD}}, \code{\link{calcExtY}}
#'
#' @examples
#' \dontrun{
#' # XtX: sparse p x p LD matrix
#' # XtY: length-p marginal correlation vector
#' # beta.external: p x M external coefficient matrix
#'
#' ext <- calcExtXtY(XtX, XtY, beta.external, multi.method = "ind")
#' dim(ext$XtY.external)
#' }
#'
#' @export
calcExtXtY <- function(
  XtX, XtY, beta.external, multi.method,
  pca.var = 0.8,
  TN = NULL,
  stack.cov = NULL
) {
  ## The stacking weights minimise ||y - X B w||^2 through the sufficient
  ## statistics the summary shape already holds: G = B' XtX B and h = B' XtY.
  ## "stacking" solves that freely, "stacking.c" solves it under the
  ## constraint that the weights are non-negative and sum to one. Family never enters here: at the summary level the aggregation only
  ## ever sees G and h.
  ## "stacking.r" shrinks the free solution by a ridge whose penalty is the
  ## empirical Bayes value. XtY is a correlation and G a covariance of scores of
  ## standardized genotypes, so the outcome's second moment on that scale is 1.
  ## stack.cov, when supplied, replaces G for all three stacking methods.
  stack.cov <- .check_stack_cov(stack.cov, NCOL(beta.external), multi.method)
  external.pca <- NULL
  stack.info <- NULL
  if (multi.method == "PCA") {
    bb <- apply(beta.external, 2, function(x) x / sqrt(sum(x^2)))
    w <- prcomp(t(bb) %*% bb)$rotation[, 1]
    beta.external <- beta.external %*% abs(w)
  } else if (multi.method %in% c("stacking", "stacking.c", "stacking.r")) {
    G <- if (is.null(stack.cov)) {
      as.matrix(crossprod(beta.external, XtX %*% beta.external))
    } else {
      stack.cov
    }
    h <- as.numeric(crossprod(beta.external, XtY))
    if (multi.method == "stacking.r") {
      if (is.null(TN)) {
        stop("Training sample size TN must be provided for multi.method = \"stacking.r\".",
             call. = FALSE)
      }
      stack.info <- stack_weights(G, h, ridge = TRUE, n = TN, yy = 1)
    } else {
      stack.info <- stack_weights(G, h, constrain = (multi.method == "stacking.c"))
    }
    w <- stack.info$weights
    beta.external <- beta.external %*% w
  }

  XtY.external <- as.matrix(XtX %*% beta.external)
  list(
    beta.external = beta.external,
    XtY.external  = XtY.external,
    external.pca  = external.pca,
    stack          = stack.info
  )
}


# -- Internal: validate a user-supplied stacking Gram matrix --
#
# stack.cov is the M x M covariance of the external scores, in the column order
# of beta.external. It only enters the three stacking methods; supplying it for
# another method is reported, since it would otherwise be ignored silently.

.check_stack_cov <- function(stack.cov, M, multi.method) {
  if (is.null(stack.cov)) { return(NULL) }
  if (!multi.method %in% c("stacking", "stacking.c", "stacking.r")) {
    warning("stack.cov is only used by the stacking methods; it is ignored for multi.method = \"",
            multi.method, "\".", call. = FALSE)
    return(NULL)
  }
  stack.cov <- as.matrix(stack.cov)
  if (!is.numeric(stack.cov) || any(!is.finite(stack.cov))) {
    stop("stack.cov must be a numeric matrix with finite entries.", call. = FALSE)
  }
  if (nrow(stack.cov) != M || ncol(stack.cov) != M) {
    stop(paste0(
      "stack.cov must be ", M, " x ", M, " (one row and column per external model). Got ",
      nrow(stack.cov), " x ", ncol(stack.cov), "."
    ), call. = FALSE)
  }
  if (max(abs(stack.cov - t(stack.cov))) > 1e-8 * max(abs(stack.cov))) {
    stop("stack.cov must be symmetric.", call. = FALSE)
  }
  unname((stack.cov + t(stack.cov)) / 2)
}
