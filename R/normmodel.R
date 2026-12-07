# Parent class `cnp_normmodel`: generics and shared methods.
#
# See dev/DESIGN.md §2-§3. Every fitted normative model (cnp_crawfordhowell_sc,
# cnp_rci, ...) inherits from `cnp_normmodel`. A class implements the internal
# contract (`.ref_cdf()` and its default classification, `.classify_defaults()`);
# the verbs written here on the parent class then work for it unchanged.

## =====================================================================
## 1. Internal contract
## =====================================================================

#' Reference cdf of a fitted normative model (internal contract)
#'
#' The core of every `cnp` normative model. For each case it returns the
#' **estimated percentile**: the proportion of the reference population scoring
#' at or below the case's score, \eqn{P(Y \le y \mid x)}.
#'
#' The percentile is **always lower tail**: there is no `lower.tail`
#' argument. Direction is decided later, where it means something:
#' `alternative` when a p-value is reported (see [p_alternative()]) and
#' `higher_is_better` when a verdict is made (see [classify.cnp_normmodel()]).
#' See `dev/DESIGN.md` §2 ("Four quantities").
#'
#' Methods for models that have a statistical test also return the test
#' statistic `stat`, its degrees of freedom `df` and the one-tailed lower
#' p-value `p`. Methods without a test (e.g. empirical percentile norms) return
#' only `percentile`, never an invented p-value.
#'
#' Current methods: `cnp_crawfordhowell_sc` (see [crawfordhowell_sc()]).
#'
#' @param object A fitted `cnp` normative model.
#' @param newdata A data.frame of covariates, one row per case, or `NULL` for
#'   models without covariates.
#' @param y Numeric: the case's (patients') observed score(s).
#' @param ... Passed to methods.
#' @return A data.frame with one row per case and a column `percentile`
#'   (between 0 and 1); plus `stat`, `df` and `p` for methods with a test.
#' @keywords internal
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#' cnp:::.ref_cdf(fit, y = 8)
.ref_cdf <- function(object, newdata, y, ...) {
  UseMethod(".ref_cdf")
}

#' Reference quantile of a fitted normative model (internal contract)
#'
#' The inverse of [.ref_cdf()]: for each probability in `probs` it returns the
#' score \eqn{y} such that \eqn{P(Y \le y \mid x) =} `probs`, i.e. the score
#' below which that proportion of the reference population falls. Lower tail,
#' the same convention as `.ref_cdf()`.
#'
#' Used to turn percentile thresholds into raw-score cut-offs (the future
#' `cutoff()` verb and norm tables). Round trip:
#' `.ref_cdf(object, newdata, y = .ref_quantile(object, newdata, probs))$percentile`
#' equals `probs`.
#'
#' Current methods: `cnp_crawfordhowell_sc` (see [crawfordhowell_sc()]).
#'
#' @param object A fitted `cnp` normative model.
#' @param newdata A data.frame of covariates, one row per case, or `NULL` for
#'   models without covariates.
#' @param probs Numeric vector of probabilities, between 0 and 1. Named as in
#'   [stats::quantile()]; never `p`, so it cannot be confused with a p-value.
#' @param ... Passed to methods.
#' @return For models without covariates, a numeric vector with one score per
#'   element of `probs`. Models with covariates (e.g. the planned
#'   `crawford_reg()`) will return one row per case of `newdata`.
#' @keywords internal
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#' cnp:::.ref_quantile(fit, probs = c(0.05, 0.5))
.ref_quantile <- function(object, newdata, probs, ...) {
  UseMethod(".ref_quantile")
}

# Default classification for a model class: list(breaks, labels, right), used
# by classify.cnp_normmodel() when the user gives no `breaks`. Each class
# supplies a method; the default method asks the user for explicit breaks.
#' @noRd
.classify_defaults <- function(object, alpha, higher_is_better, ...) {
  UseMethod(".classify_defaults")
}

#' @export
#' @noRd
.classify_defaults.default <- function(object, alpha, higher_is_better, ...) {
  stop("No default classification for an object of class '",
       class(object)[1], "': give `breaks` and `labels`.", call. = FALSE)
}

## =====================================================================
## 2. Verbs
## =====================================================================

#' Interpret a new case with a fitted `cnp` normative model
#'
#' The third verb in the package workflow, after *estimate* (the constructor,
#' e.g. [crawfordhowell_sc()] or [rci()]) and *apply* ([predict()]).
#' `predict()` returns continuous values; `classify()` turns them into a
#' categorical clinical verdict. It is kept separate from `predict()` so the
#' continuous values are always available and the classification choices
#' (`alpha` or `breaks`, labels, direction of "better") stay explicit.
#'
#' Methods:
#' * [classify.cnp_normmodel()] -- the default for every normative model:
#'   cuts the estimated percentile at `breaks` (see `dev/DESIGN.md` §2).
#' * [classify.cnp_rci()] -- reliable decline / no change / reliable
#'   improvement (draft; to be moved onto the parent method).
#' * a future `classify.cnp_adjscores()` would return the Equivalent Score
#'   class.
#'
#' @param object A fitted `cnp` model.
#' @param ... Passed to methods.
#' @return A factor of verdicts, one per case.
#' @keywords internal
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#' cnp:::classify(fit, y = c(2, 8))
classify <- function(object, ...) UseMethod("classify")

#' Classify cases by their estimated percentile
#'
#' The default `classify()` method for every normative model. It computes each
#' case's estimated percentile (lower tail, see [.ref_cdf()]) and cuts it at
#' `breaks`. A percentile is available for every method, so this works the
#' same way for parametric models (Crawford, RCI) and empirical percentile
#' norms.
#'
#' If `breaks` is `NULL`, the model class supplies default breaks and labels
#' built from `alpha` and `higher_is_better` (for
#' [crawfordhowell_sc()]: `c(0, alpha, 1)`, "impaired" / "normal"). If you
#' give `breaks`, you must also give `labels`.
#'
#' For the Crawford methods, classifying at `alpha` gives the same verdict as
#' the one-tailed test at `alpha`, because the one-tailed p equals the
#' percentile.
#'
#' @param object A fitted `cnp` normative model.
#' @param newdata A data.frame of covariates, one row per case, or `NULL` for
#'   models without covariates.
#' @param y Numeric: the case's (patients') observed score(s).
#' @param alpha Numeric(1) between 0 and 1: the proportion of the reference
#'   population classified as abnormal by the default breaks.
#' @param higher_is_better Logical. `TRUE` (default) if higher scores are
#'   better, so the abnormal tail is the lower one. Set `FALSE` for scores where
#'   higher means worse (e.g. error counts, reaction times): the default breaks
#'   then move to the upper tail.
#' @param breaks Optional numeric vector of cut points on the percentile scale,
#'   from 0 to 1 (e.g. `c(0, .05, .10, 1)`). Overrides the class default.
#' @param labels Character vector of category names, one fewer than `breaks`.
#'   Required when `breaks` is given; otherwise overrides the default labels.
#' @param ... Unused.
#' @return An ordered factor of verdicts, one per case, with the estimated
#'   percentiles as attribute `"percentile"`.
#' @seealso [crawfordhowell_sc()], [predict.cnp_crawfordhowell_sc()]
#' @export
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#'
#' # Default: below the 5th percentile is "impaired"
#' v <- cnp:::classify(fit, y = c(2, 8))
#' v
#' attr(v, "percentile")
#'
#' # A more lenient threshold
#' cnp:::classify(fit, y = 8, alpha = 0.10)
#'
#' # Scores where higher is worse (e.g. errors): the upper tail is abnormal
#' cnp:::classify(fit, y = c(2, 26), higher_is_better = FALSE)
#'
#' # Custom categories, e.g. with a borderline band
#' cnp:::classify(fit, y = c(2, 8, 14),
#'                breaks = c(0, .05, .10, 1),
#'                labels = c("impaired", "borderline", "normal"))
classify.cnp_normmodel <- function(object, newdata = NULL, y, alpha = 0.05,
                                   higher_is_better = TRUE,
                                   breaks = NULL, labels = NULL, ...) {
  stopifnot(is.numeric(alpha), length(alpha) == 1, alpha > 0, alpha < 1,
            is.logical(higher_is_better), length(higher_is_better) == 1)
  pct <- .ref_cdf(object, newdata, y)$percentile

  if (is.null(breaks)) {
    def <- .classify_defaults(object, alpha = alpha,
                              higher_is_better = higher_is_better)
    breaks <- def$breaks
    if (is.null(labels)) labels <- def$labels
    right <- def$right
  } else {
    if (is.null(labels)) {
      stop("`labels` must be given when `breaks` is given.", call. = FALSE)
    }
    right <- TRUE
  }

  out <- cut(pct, breaks = breaks, labels = labels, include.lowest = TRUE,
             right = right, ordered_result = TRUE)
  attr(out, "percentile") <- pct
  out
}


## =====================================================================
## 3. Helpers
## =====================================================================

#' Convert a one-tailed lower p-value to the requested alternative
#'
#' Models with a test return the **one-tailed lower** p-value (see
#' [.ref_cdf()]), whatever the direction of interest. This helper converts it
#' where a p-value is reported, for example in a one-call `*_test()` wrapper.
#' Use it only for models that have a test: a percentile from a model without
#' one is not a p-value.
#'
#' @param p Numeric: one-tailed lower p-value(s), \eqn{P(T \le t)}.
#' @param alternative `"less"` (the lower tail, `p` unchanged), `"greater"`
#'   (`1 - p`) or `"two.sided"` (`2 * min(p, 1 - p)`).
#' @return Numeric, same length as `p`.
#' @keywords internal
#' @examples
#' cnp:::p_alternative(0.03, "less")       # 0.03
#' cnp:::p_alternative(0.03, "greater")    # 0.97
#' cnp:::p_alternative(0.03, "two.sided")  # 0.06
p_alternative <- function(p, alternative = c("less", "greater", "two.sided")) {
  alternative <- match.arg(alternative)
  switch(alternative,
    less      = p,
    greater   = 1 - p,
    two.sided = 2 * pmin(p, 1 - p)
  )
}
