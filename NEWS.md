# BRIER (development version)

## New features

* `std.model`: `BRIERi()`, `BRIERi.eta()`, `BRIERfull()` and `BRIERfull.bopt()` take
  `std.model = TRUE` to return the standardized model: coefficients per SD of each column of X
  and, for a gaussian outcome, per SD of y, with an intercept row in every family. `BRIERi.cv()`
  and `BRIERi.bopt()` take it through `...`. The moments are returned (`std.center`, `std.scale`,
  `std.y.center`, `std.y.scale`). Only the coefficients change: lambda, the deviance, `k`, `df` and
  the information criteria stay on the data's scale, so the selection is the same as with the
  default model. A BRIERfull fit is standardized by the target cohort's own moments, the same for
  every eta.
  * `predict()`, the selection functions and the `plot.*()` functions then expect X (and y for a
    gaussian outcome) standardized by its own moments, and warn when the data do not look
    standardized. `plot.box()` puts the external model on the fit's standardized scale.
  * `predict(type = "vars")` reads the active set on the data's scale, so it agrees with
    `type = "nvars"`.
  * `screenExternals()` refuses a BRIERi fit made with `std.model = TRUE`: screen against the
    default fit.
* `combineEta()` joins fits of the same data and settings made on different eta grids into one
  untuned fit, as if the union grid had been fitted at once (for example, widening a grid whose
  selection sat at its top). Every fitter records an `input.signature`, and fits whose inputs
  differ are an error by default. `subsetEta()` on a combined fit recomputes `rectangular` and
  drops `combined.from`.

## Changes that alter results of earlier code

* `BRIERi.eta()` (and so `BRIERi()`, `BRIERi.cv()`, `BRIERfull()` and the `*.bopt()` functions):
  when X has a constant column, the coefficients of every later column were rescaled by the SD of
  the column next to it, and the last coefficient and the intercept came out `NA`. Fits with no
  constant column are unchanged.
* `BRIERi()`, `BRIERi.eta()`, `BRIERi.cv()`, `BRIERfull()` and the `*.bopt()` functions: a binomial
  `y` coded other than 0/1 (for example 1/2, or "case"/"control") is converted as the message says,
  instead of stopping with "argument is of length zero". An X whose columns are all constant stops
  with a message naming the cause.
* `BRIERs.selection()` and `BRIERs.bopt()` check that `y.val` looks standardized only under
  `"gaussian.mspe"`: `"gaussian.rsq"` does not depend on the scale of `y.val`.
* `BRIERfull()` and `BRIERfull.bopt()`: weights passed through `...` were silently replaced by the
  cohort weights; they are now dropped with a warning.

# BRIER 1.8.0

## Changes that alter results of earlier code

* Model selection without a validation set: `BRIERi.selection()`, `BRIERs.selection()`,
  `BRIERi.bopt()` and `BRIERs.bopt()` offer one family of information criteria for both modules,
  `"AIC"`, `"HQIC"` and `"BIC"`: the fit term plus `kappa * df / n`, with `kappa` = 2,
  `2 log(log(n))` and `log(n)`.
  * `"Cp"` and `"GIC"` are removed and stop with a message naming the replacement. In BRIERs the old
    `"Cp"` and `"GIC"` are exactly the new `"AIC"` and `"BIC"`. In BRIERi the old `"Cp"` is the new
    `"AIC"` with `res.var = "known"`.
  * BRIERi, gaussian outcome: new argument `res.var`. `"known"` (the default) uses
    `mspe / (y.var * (1 - h2))`; `"estimated"` uses the earlier `log(mspe)` form, which fails when
    there are more predictors than samples. The default `AIC` and `BIC` of a gaussian BRIERi fit
    therefore pick differently from 1.7.8.
  * BRIERi: new `h2` (default 0); the argument `var.y` is renamed `y.var` and the old name stops with
    a message.
  * BRIERs: `h2` defaults to 0 without a warning.
  * The selection output gains two columns in `eta.lambda`: `eta.at.max` (the pick is at the largest
    eta searched) and `lambda.at.end` (the pick is the last lambda of its path).
  * `BRIERs.selection()` and `BRIERs.bopt()` default to `"AIC"` (was `"Cp"`, the same formula).
* `screenExternals()`: within-fold standardization, each piece by its own moments (the training
  folds together, the held-out fold alone). BRIERs fits are always standardized; BRIERi fits use the
  folds as given unless `standardize = TRUE`.

## New features

* `multi.method = "stacking.r"`: ridge stacking, with the penalty set by empirical Bayes (no tuning,
  no validation data). In `BRIERs()` and `BRIERs.bopt()` it needs the training sample size `TN`. In
  `BRIERi()`, all three families: gaussian shrinks the weights towards zero; binomial and poisson
  shrink them towards equal weights (the average of the external predictions), with the penalty from
  a Laplace approximation of the marginal likelihood.
* `BRIERs()` takes `stack.cov`, a covariance of the external scores used in place of the fit's own LD
  for the stacking weights.
* `multi.method = "stacking.c"` (constrained stacking) is solved exactly by quadratic programming for
  a quadratic loss, with a warning when the KKT residual shows the weights are not the optimum. New
  dependency: `quadprog`.
* `screenExternals()`: `min.pass` (fall back to every non-degenerate model when fewer pass), `top.k`,
  `seed`, `standardize`; output fields `fallback`, `n.screened`, `min.pass`, `standardized`.
* `BRIERs.selection()` and `BRIERs.bopt()` warn when the validation data look unstandardized.
* `calSumstats()`: marginal summary statistics (`corr`, `pval`, `n`) from individual-level data, so an
  individual-level target can be fitted by `BRIERs()` with the LD of the same data. Gaussian: the Pearson
  correlation. Binomial and poisson: the p-value and sign of a marginal test (a score test by default,
  `test = "wald"` for a `glm()` per predictor), converted with `p2cor()`.
* `publicResources()` lists the BRIER public resource shipped with the package (the six LD panel archives
  with sizes and md5 checksums, and the worked examples), with the shared Dropbox folder link;
  `downloadPublicResource()` downloads one by its direct link and checks its checksum (resources without a
  direct link name the file and the folder instead). New import: `tools` (for the checksum).

## Bug fixes

* `calcExtY()` added the intercepts of several external models to the wrong rows (the intercepts
  were recycled down the rows of the n x M prediction matrix). Each model's own intercept now goes to
  its own column. Results with a single external model, or with intercepts all zero, are unchanged;
  `Data_BRIERi` has three external models with nonzero intercepts, so the tutorial outputs that use
  two or more of them change.
* `y` given as a one-column matrix (or a data frame column) is accepted by `BRIERi()`, `BRIERi.cv()`,
  the bopt functions and `BRIERfull()`.

## Documentation

* The README, `llms.txt`, the pkgdown index, the ten vignettes and the help pages were checked against
  the code and corrected: no Cox or time-to-event support is claimed, the LD reference panels are on
  Dropbox (the package ships LD block coordinates only), and the standardization rule is stated
  wherever data are passed in: each validation or test set is standardized by its own moments.
* The TCGA example standardizes the validation and test sets by their own moments.
