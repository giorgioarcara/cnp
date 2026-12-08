# Parent class `cnp_normmodel`: generics and shared methods.
#
# See dev/DESIGN.md §2-§3. Every fitted normative model (cnp_crawfordhowell_sc,
# cnp_rci, ...) inherits from `cnp_normmodel`. A class implements the internal
# contract (`.ref_cdf()`, `.ref_quantile()` and its default breaks,
# `.default_breaks()`); the verbs written here on the parent class
# (`classify()`, `cutoff()`) then work for it unchanged.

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

# Default breaks of a model class: list(breaks, labels, at_boundary) on the
# percentile scale, built from `alpha` and `higher_is_better`. Each class
# supplies one method; both verbs read it through .resolve_breaks(), so a class
# states its defaults once. The default method asks the user for `breaks`.
#' @noRd
.default_breaks <- function(object, alpha, higher_is_better, ...) {
  UseMethod(".default_breaks")
}

#' @export
#' @noRd
.default_breaks.default <- function(object, alpha, higher_is_better, ...) {
  stop("No default breaks for an object of class '", class(object)[1],
       "': give `breaks` (and, for classify(), `labels`).", call. = FALSE)
}

# Turn what the user typed into the breaks both verbs use (dev/DESIGN.md §2,
# "Thresholds"). Either the shortcut (`alpha`, `higher_is_better`), which the
# class turns into its default breaks, or explicit `breaks` on the percentile
# scale; not both. `shortcut_given` must be computed by the calling verb with
# missing(), because only the verb can see whether its arguments were typed.
# Returns list(breaks, labels, at_boundary); `labels` is NULL if the user gave
# `breaks` without labels (cutoff() needs none).
#' @noRd
.resolve_breaks <- function(object, alpha, higher_is_better, breaks = NULL,
                            labels = NULL, at_boundary = NULL,
                            shortcut_given = FALSE) {
  if (is.null(breaks)) {
    if (!is.null(at_boundary)) {
      stop("`at_boundary` can only be given with `breaks`: with ",
           "`alpha`/`higher_is_better` the model class sets it.",
           call. = FALSE)
    }
    stopifnot(is.numeric(alpha), length(alpha) == 1, alpha > 0, alpha < 1,
              is.logical(higher_is_better), length(higher_is_better) == 1,
              !is.na(higher_is_better))
    out <- .default_breaks(object, alpha = alpha,
                           higher_is_better = higher_is_better)
    if (!is.null(labels)) out$labels <- labels
    out$at_boundary <- .check_at_boundary(out$at_boundary)
    return(out)
  }

  if (shortcut_given) {
    stop("Give either `breaks`, or `alpha`/`higher_is_better`, not both: ",
         "`alpha` and `higher_is_better` only build the default breaks.",
         call. = FALSE)
  }
  if (!is.numeric(breaks) || length(breaks) < 3 || anyNA(breaks) ||
      breaks[1] != 0 || breaks[length(breaks)] != 1 || any(diff(breaks) <= 0)) {
    stop("`breaks` must be increasing percentiles from 0 to 1, with at least ",
         "one cut point in between (e.g. `c(0, .05, 1)`).", call. = FALSE)
  }
  # By default a percentile exactly at a break goes in the interval above it:
  # values strictly below a break belong to the previous class, so in the lower
  # tail the threshold is not impaired. Use "below" for upper-tail breaks.
  if (is.null(at_boundary)) at_boundary <- "above"
  list(breaks = breaks, labels = labels,
       at_boundary = .check_at_boundary(at_boundary))
}

# `at_boundary` says which interval a percentile exactly at a break goes in:
# "below" (the interval below the break) or "above". Checked here so a typo
# in a class's .default_breaks() is an error, not a silent wrong category.
#' @noRd
.check_at_boundary <- function(at_boundary) {
  if (!is.character(at_boundary) || length(at_boundary) != 1 ||
      !at_boundary %in% c("below", "above")) {
    stop("`at_boundary` must be \"below\" or \"above\".", call. = FALSE)
  }
  at_boundary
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
#' There are two ways to set the threshold, and you can use only one:
#' * the shortcut, `alpha` and `higher_is_better`: the model class turns them
#'   into its default breaks and labels (for [crawfordhowell_sc()]:
#'   `c(0, alpha, 1)`, "impaired" / "normal");
#' * explicit `breaks` on the percentile scale, with `labels`.
#'
#' Giving `breaks` together with `alpha` or `higher_is_better` is an error,
#' because the threshold would be ambiguous. The breaks are always
#' percentiles, never p-values; `alpha` is what links them to a test.
#'
#' For the Crawford methods, classifying at `alpha` gives the same verdict as
#' the one-tailed test at `alpha`, because the one-tailed p equals the
#' percentile. A score is classified as abnormal exactly when it is on the
#' abnormal side of [cutoff()][cutoff.cnp_normmodel]: the two verbs share the
#' same breaks.
#'
#' **The threshold itself is never abnormal.** A score exactly at the cut-off
#' is "normal", in both directions: with `higher_is_better = TRUE` a score is
#' abnormal when its percentile is below `alpha`, with `FALSE` when it is above
#' `1 - alpha` (as in "p < alpha", or in the clinical labels where e.g. a
#' standard score of 70 is no longer "exceptionally low"). With explicit
#' `breaks`, set the same rule with `at_boundary`.
#'
#' @param object A fitted `cnp` normative model.
#' @param newdata A data.frame of covariates, one row per case, or `NULL` for
#'   models without covariates.
#' @param y Numeric: the case's (patients') observed score(s).
#' @param alpha Numeric(1) between 0 and 1: the proportion of the reference
#'   population classified as abnormal by the default breaks. Not with
#'   `breaks`.
#' @param higher_is_better Logical. `TRUE` (default) if higher scores are
#'   better, so the abnormal tail is the lower one. Set `FALSE` for scores where
#'   higher means worse (e.g. error counts, reaction times): the default breaks
#'   then move to the upper tail. Not with `breaks`.
#' @param breaks Optional numeric vector of cut points on the percentile scale,
#'   increasing from 0 to 1 (e.g. `c(0, .05, .10, 1)`). Replaces the class
#'   default; then don't give `alpha` or `higher_is_better`.
#' @param labels Character vector of category names, one fewer than `breaks`.
#'   Required when `breaks` is given; otherwise overrides the default labels.
#' @param at_boundary Only with `breaks`: the category a percentile exactly at
#'   a break goes in, `"above"` (default: values strictly below a break belong
#'   to the previous category) or `"below"`. Use `"below"` when the abnormal
#'   categories are in the upper tail (e.g. errors), so that a score at the
#'   threshold is not abnormal. With `alpha`/`higher_is_better` the model class
#'   sets it, and giving it is an error.
#' @param ... Unused.
#' @return An ordered factor of verdicts, one per case, with the estimated
#'   percentiles as attribute `"percentile"`.
#' @seealso [cutoff.cnp_normmodel()] for the raw scores at the same breaks;
#'   [crawfordhowell_sc()], [predict.cnp_crawfordhowell_sc()]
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
#'
#' # Custom categories in the upper tail (e.g. errors): "below" keeps a score
#' # exactly at a threshold out of the more abnormal category
#' cnp:::classify(fit, y = c(14, 20, 26),
#'                breaks = c(0, .90, .95, 1),
#'                labels = c("normal", "borderline", "impaired"),
#'                at_boundary = "below")
classify.cnp_normmodel <- function(object, newdata = NULL, y, alpha = 0.05,
                                   higher_is_better = TRUE,
                                   breaks = NULL, labels = NULL,
                                   at_boundary = NULL, ...) {
  br <- .resolve_breaks(object, alpha = alpha,
                        higher_is_better = higher_is_better,
                        breaks = breaks, labels = labels,
                        at_boundary = at_boundary,
                        shortcut_given = !missing(alpha) ||
                          !missing(higher_is_better))
  if (is.null(br$labels)) {
    stop("`labels` must be given when `breaks` is given.", call. = FALSE)
  }

  pct <- .ref_cdf(object, newdata, y)$percentile
  out <- cut(pct, breaks = br$breaks, labels = br$labels,
             include.lowest = TRUE,
             # cut()'s `right = TRUE` closes intervals on the right, so a value
             # at a break goes in the interval below it.
             right = br$at_boundary == "below", ordered_result = TRUE)
  attr(out, "percentile") <- pct
  out
}

#' Cut-off scores of a fitted `cnp` normative model
#'
#' The inverse of [classify()]. `classify()` starts from a patient's score and
#' asks on which side of the threshold it falls; `cutoff()` starts from the
#' threshold and returns the raw score where it lies, with no patient
#' involved. Both use the same `breaks`, so a score is classified as abnormal
#' exactly when it is on the abnormal side of the cut-off.
#'
#' Called on a grid of covariates (e.g. `expand.grid(age = ..., edu = ...)`),
#' for models that have covariates, it will produce a norm table: one cut-off
#' per profile, the table clinicians use.
#'
#' Methods:
#' * [cutoff.cnp_normmodel()] -- the default for every normative model: the
#'   reference quantile at each interior break (see `dev/DESIGN.md` §2).
#'
#' @param object A fitted `cnp` model.
#' @param ... Passed to methods.
#' @return The cut-off score(s); see the methods.
#' @keywords internal
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#' cnp:::cutoff(fit)
cutoff <- function(object, ...) UseMethod("cutoff")

#' Cut-off scores at the classification breaks
#'
#' The default `cutoff()` method for every normative model. It resolves the
#' breaks exactly as [classify.cnp_normmodel()] does, keeps the interior ones
#' (0 and 1 correspond to minus and plus infinity) and returns the score at
#' each of them, using the reference quantile (see [.ref_quantile()]).
#'
#' As in `classify()`, set the threshold either with the shortcut, `alpha` and
#' `higher_is_better` (the model class turns them into its default breaks), or
#' with explicit `breaks` on the percentile scale; not both. The breaks are
#' always percentiles, never p-values: a two-sided p-value would correspond to
#' two scores. For a one-sided Crawford test, `alpha` is both the
#' significance level and the percentile.
#'
#' A score **equal** to a cut-off is never abnormal, in both directions: with
#' `higher_is_better = TRUE`, scores strictly below the cut-off are abnormal;
#' with `FALSE`, scores strictly above it.
#'
#' There is no `y` (no patient is involved) and no `labels` (the result is
#' scores, not categories).
#'
#' @param object A fitted `cnp` normative model.
#' @param newdata A data.frame of covariates, one row per profile, or `NULL`
#'   for models without covariates.
#' @param alpha Numeric(1) between 0 and 1: the proportion of the reference
#'   population classified as abnormal by the default breaks. Not with
#'   `breaks`.
#' @param higher_is_better Logical. `TRUE` (default) if higher scores are
#'   better, so the cut-off is in the lower tail; `FALSE` puts it in the upper
#'   tail. Not with `breaks`.
#' @param breaks Optional numeric vector of cut points on the percentile scale,
#'   increasing from 0 to 1 (e.g. `c(0, .05, .10, 1)`). Replaces the class
#'   default; then don't give `alpha` or `higher_is_better`.
#' @param ... Unused.
#' @return For models without covariates, a numeric vector with one score per
#'   interior break, named by its percentile as in [stats::quantile()]
#'   (e.g. `"5%"`).
#' @seealso [classify.cnp_normmodel()] for verdicts at the same breaks.
#' @export
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#'
#' # Default: scores below the 5th percentile are "impaired"
#' cnp:::cutoff(fit)
#'
#' # A more lenient threshold
#' cnp:::cutoff(fit, alpha = 0.10)
#'
#' # Scores where higher is worse (e.g. errors): the cut-off is in the upper tail
#' cnp:::cutoff(fit, higher_is_better = FALSE)
#'
#' # Explicit breaks, e.g. with a borderline band: two cut-offs
#' cnp:::cutoff(fit, breaks = c(0, .05, .10, 1))
#'
#' # The two verbs agree: a score at the cut-off is not impaired
#' # (the first "normal" score), one just below it is
#' cnp:::classify(fit, y = cnp:::cutoff(fit) - c(0, 0.01))
cutoff.cnp_normmodel <- function(object, newdata = NULL, alpha = 0.05,
                                 higher_is_better = TRUE, breaks = NULL, ...) {
  br <- .resolve_breaks(object, alpha = alpha,
                        higher_is_better = higher_is_better,
                        breaks = breaks,
                        shortcut_given = !missing(alpha) ||
                          !missing(higher_is_better))
  probs <- br$breaks[-c(1, length(br$breaks))]   # interior breaks only (Exclude outer thresholds that will return -Inf and Inf)
  out <- .ref_quantile(object, newdata, probs = probs)
  names(out) <- paste0(formatC(100 * probs, format = "fg", width = 1,
                               digits = 7), "%")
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
