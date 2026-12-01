#' Marginal summary statistics from individual-level data
#'
#' Computes the \code{sumstats} input of \code{\link{BRIERs}} from an
#' individual-level predictor matrix and outcome, so an individual-level target
#' can be fitted by the summary-statistic module (for example when there are far
#' more predictors than samples and the external models are dense, and the LD is
#' regularized by blocks or shrinkage). The LD should then come from the same
#' matrix \code{X} (\code{\link{calLD}}), so the fit sees the training data only.
#'
#' For each predictor the marginal association with the outcome is turned into a
#' marginal correlation:
#' \itemize{
#'   \item \code{family = "gaussian"}: the Pearson correlation of the predictor
#'     and the outcome.
#'   \item \code{family = "binomial"} or \code{"poisson"}: a marginal test of the
#'     predictor in a generalized linear model with an intercept, whose two-sided
#'     p-value and sign are converted with \code{\link{p2cor}}, the conversion
#'     used for GWAS summary statistics. \code{test = "score"} (default) uses the
#'     score test at the intercept-only model, which needs no fit per predictor;
#'     \code{test = "wald"} fits \code{glm(y ~ x)} for each predictor (slower,
#'     for checking).
#' }
#' A predictor that does not vary gets a correlation of 0 and a p-value of 1.
#'
#' @param X A numeric matrix (n x p) of predictors, with column names.
#' @param y A numeric outcome: a vector of length n or a one-column matrix.
#'   Binary (0/1) for \code{family = "binomial"}; non-negative counts for
#'   \code{family = "poisson"}.
#' @param family One of \code{"gaussian"}, \code{"binomial"}, \code{"poisson"}.
#' @param test For binomial and poisson: \code{"score"} (default) or
#'   \code{"wald"}. Not used for gaussian.
#'
#' @return A data.frame with one row per predictor: \code{varnames},
#'   \code{corr} (the marginal correlation), \code{pval} (the two-sided p-value of
#'   the marginal test), \code{n} (the sample size). It can be passed to
#'   \code{\link{BRIERs}} as \code{sumstats}.
#'
#' @seealso \code{\link{p2cor}}, \code{\link{calLD}}, \code{\link{BRIERs}}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 5), 200, 5, dimnames = list(NULL, paste0("v", 1:5)))
#' y <- rbinom(200, 1, plogis(X[, 1]))
#' ss <- calSumstats(X, y, family = "binomial")
#' head(ss)
#'
#' @export
calSumstats <- function(X, y, family = c("gaussian", "binomial", "poisson"),
                        test = c("score", "wald")) {
  family <- match.arg(family)
  test <- match.arg(test)
  X <- as.matrix(X)
  if (!is.numeric(X)) { stop("X must be a numeric matrix.", call. = FALSE) }
  if (is.data.frame(y)) { y <- as.matrix(y) }
  if (length(dim(y)) == 2L) {
    if (ncol(y) != 1L) { stop("y must be a vector or a single column matrix.", call. = FALSE) }
  }
  y <- as.numeric(as.vector(y))
  n <- nrow(X)
  if (length(y) != n) {
    stop("X and y do not have the same number of observations.", call. = FALSE)
  }
  if (anyNA(X) || anyNA(y)) { stop("X and y must not contain missing values.", call. = FALSE) }
  if (n < 3L) { stop("At least 3 observations are needed.", call. = FALSE) }
  if (family == "binomial" && any(!(y %in% c(0, 1)))) {
    stop("For family = \"binomial\", y must be binary 0/1.", call. = FALSE)
  }
  if (family == "poisson" && (any(y < 0) || any(abs(y - round(y)) > 1e-8))) {
    stop("For family = \"poisson\", y must be non-negative integer counts.", call. = FALSE)
  }
  if (stats::var(y) == 0) { stop("y does not vary.", call. = FALSE) }
  varnames <- colnames(X)
  if (is.null(varnames)) { varnames <- paste0("X", seq_len(ncol(X))) }

  ## centred predictors and their sums of squares; a constant column is set aside
  xc <- sweep(X, 2, colMeans(X), "-")
  ssx <- colSums(xc^2)
  varies <- ssx > 1e-12 * pmax(1, colSums(X^2))

  corr <- numeric(ncol(X))
  pval <- rep(1, ncol(X))

  if (family == "gaussian") {
    yc <- y - mean(y)
    r <- as.numeric(crossprod(xc, yc)) / sqrt(ssx * sum(yc^2))
    r[!varies] <- 0
    corr <- r
    tt <- r * sqrt((n - 2) / pmax(1 - r^2, .Machine$double.eps))
    pval <- 2 * stats::pt(abs(tt), df = n - 2, lower.tail = FALSE)
    pval[!varies] <- 1
  } else {
    if (test == "score") {
      ## score test of the predictor at the intercept-only model: U = sum (x - xbar)(y - ybar),
      ## Var(U) = v(ybar) sum (x - xbar)^2, with v(mu) = mu (1 - mu) or mu
      ybar <- mean(y)
      vmu <- if (family == "binomial") ybar * (1 - ybar) else ybar
      u <- as.numeric(crossprod(xc, y - ybar))
      z <- u / sqrt(vmu * ssx)
    } else {
      fam <- if (family == "binomial") stats::binomial() else stats::poisson()
      z <- vapply(seq_len(ncol(X)), function(j) {
        if (!varies[j]) { return(0) }
        cf <- summary(suppressWarnings(stats::glm(y ~ X[, j], family = fam)))$coefficients
        if (nrow(cf) < 2L) { return(0) }
        cf[2, 3]
      }, numeric(1))
    }
    z[!varies] <- 0
    pval <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
    ## p-values that underflow to 0 are kept at the smallest positive double, so p2cor
    ## returns a finite correlation of the right sign
    pval <- pmax(pval, .Machine$double.xmin)
    corr <- p2cor(pval, n, sign = ifelse(z >= 0, 1, -1))
    corr[!varies] <- 0
    pval[!varies] <- 1
  }

  data.frame(varnames = varnames, corr = as.numeric(corr), pval = as.numeric(pval),
             n = n, stringsAsFactors = FALSE)
}
