# Single-case inference: Crawford & Howell (1998).
#
# One patient's score compared with a (small) control sample, accounting for
# the sampling error of the control mean and SD. Class `cnp_crawfordhowell_sc`
# implements the `cnp_normmodel` contract (R/normmodel.R, dev/DESIGN.md §3):
# `.ref_cdf()`, `.ref_quantile()` and `.default_breaks()`; `classify()` and
# `cutoff()` come from the parent.
#
# This class has no covariates, so `newdata` is unused and the score is `y`.
# The formula version, `crawford_reg(score ~ 1, data)`, is planned
# (dev/DESIGN.md §8.2) and will use `newdata`.

## =====================================================================
## 1. Computational core -- pure functions (dev/DESIGN.md §3, Layer 1)
## =====================================================================

#' Standard error for a new case, Crawford & Howell (1998)
#'
#' The denominator of the Crawford & Howell *t*: the SD of the difference
#' between a new case and the control mean, which adds the sampling error of
#' the mean to the spread of individual scores,
#' \deqn{SE = s \sqrt{1 + 1/n}.}
#' Computed once when the model is built and stored in the object as `se`
#' (dev/DESIGN.md §5); methods read `object$se`.
#'
#' @param sd Numeric. Standard deviation of the control sample.
#' @param n Integer. Size of the control sample.
#' @return Numeric, same length as `sd`.
#' @references Crawford, J. R., & Howell, D. C. (1998). Comparing an
#'   individual's test score against norms derived from small samples.
#'   *The Clinical Neuropsychologist*, 12(4), 482--486.
#' @keywords internal
#' @examples
#' cnp:::crawfordhowell_se(sd = sqrt(10), n = 5)   # sqrt(12) = 3.464
crawfordhowell_se <- function(sd, n) {
  sd * sqrt(1 + 1 / n)
}

## =====================================================================
## 2. Object layer
## =====================================================================

#' Constructor for a Crawford & Howell model (internal, low-level)
#'
#' Stamps the class on the summary statistics of the control sample. No checks:
#' use [crawfordhowell_sc()] to fit a model from data. The only calculation is
#' the default for `se`, done by the helper [crawfordhowell_se()], so an object
#' built here always has an SE consistent with its `sd` and `n`.
#'
#' @param mean Numeric(1). Mean of the control sample.
#' @param sd Numeric(1). Standard deviation of the control sample.
#' @param n Integer(1). Size of the control sample.
#' @param se Numeric(1). Standard error for a new case. Leave the default.
#' @param call The originating `match.call()`, or `NULL`.
#' @return An object of class `c("cnp_crawfordhowell_sc", "cnp_normmodel")`: a
#'   list with elements `mean`, `sd`, `n`, `se` and `call`.
#' @keywords internal
#' @examples
#' # Equivalent to crawfordhowell_sc(c(10, 12, 14, 16, 18)), without the call
#' cnp:::new_crawfordhowell_sc(mean = 14, sd = sqrt(10), n = 5)
new_crawfordhowell_sc <- function(mean, sd, n, se = crawfordhowell_se(sd, n),
                                  call = NULL) {
  structure(
    list(mean = mean, sd = sd, n = n, se = se, call = call),
    class = c("cnp_crawfordhowell_sc", "cnp_normmodel")
  )
}

#' Crawford & Howell (1998) single-case model: estimate from controls
#'
#' Fits the reference model for comparing a single patient's score with a
#' small control sample (Crawford & Howell, 1998). Apply the fitted model to
#' one or more patients with [predict()][predict.cnp_crawfordhowell_sc] and
#' turn the result into a verdict with `classify()`
#' ([classify.cnp_normmodel()]).
#'
#' @details
#' The control mean and SD are estimates, not population values, so the
#' patient's score is compared with them using a *t* distribution:
#' \deqn{t = \frac{y - \bar{x}}{s \sqrt{1 + 1/n}}, \quad df = n - 1,}
#' where \eqn{\bar{x}}, \eqn{s} and \eqn{n} are the control mean, SD and
#' sample size.
#'
#' The estimated **percentile**, \eqn{P(T \le t)}, is the estimated proportion
#' of the control population scoring at or below the patient (the point
#' estimate of abnormality). For this method it equals the one-tailed lower
#' p-value of the test, so `predict()` returns both with the same value.
#'
#' **Classification.** By default `classify()` calls a score "impaired" when
#' its percentile is below `alpha` (breaks `c(0, alpha, 1)`). With
#' `higher_is_better = FALSE` (e.g. error counts) the abnormal tail is the
#' upper one: breaks `c(0, 1 - alpha, 1)`, labels "normal" / "impaired", and a
#' score is "impaired" when its percentile is above `1 - alpha`. A percentile
#' exactly at the threshold is never "impaired".
#'
#' The model has no covariates, so `newdata` is unused in its methods: pass the
#' patient's score(s) as `y`.
#'
#' @param controls Numeric vector of control scores, one per person (no
#'   repeated measures). At least 3 values.
#' @return An object of class `c("cnp_crawfordhowell_sc", "cnp_normmodel")`.
#' @references Crawford, J. R., & Howell, D. C. (1998). Comparing an
#'   individual's test score against norms derived from small samples.
#'   *The Clinical Neuropsychologist*, 12(4), 482--486.
#' @seealso [predict.cnp_crawfordhowell_sc()], [classify.cnp_normmodel()],
#'   [print.cnp_crawfordhowell_sc()]
#' @export
#' @examples
#' controls <- c(10, 12, 14, 16, 18)   # mean 14, SD sqrt(10)
#' fit <- crawfordhowell_sc(controls)
#' fit
#'
#' # Two patients, scoring 2 and 8
#' predict(fit, y = c(2, 8))
#'
#' # Verdicts, and the raw-score cut-off they correspond to
#' # (classify() and cutoff() are not exported yet)
#' cnp:::classify(fit, y = c(2, 8))
#' cnp:::cutoff(fit)
crawfordhowell_sc <- function(controls) {
  stopifnot(is.numeric(controls), length(controls) > 2)
  new_crawfordhowell_sc(
    mean = mean(controls),
    sd   = stats::sd(controls),
    n    = length(controls),
    call = match.call()
  )
}

#' Print a Crawford & Howell model
#'
#' @param x An object from [crawfordhowell_sc()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#' fit          # auto-printing calls this method
#' print(fit)   # the same, explicitly
print.cnp_crawfordhowell_sc <- function(x, ...) {
  cat("<cnp_crawfordhowell_sc> Crawford & Howell (1998) model\n")
  cat("  control mean : ", round(x$mean, 3), "\n", sep = "")
  cat("  control SD   : ", round(x$sd, 3), "\n", sep = "")
  cat("  control n    : ", x$n, "\n", sep = "")
  invisible(x)
}

# Contract method (see .ref_cdf() in R/normmodel.R): t statistic, df, and the
# lower-tail percentile; for this method the one-tailed lower p is the same
# number.
#' @export
#' @noRd
.ref_cdf.cnp_crawfordhowell_sc <- function(object, newdata = NULL, y, ...) {
  if (!is.null(newdata)) {
    warning("`newdata` is ignored: this model has no covariates. ",
            "Pass the score(s) as `y`.", call. = FALSE)
  }
  stat <- (y - object$mean) / object$se
  df   <- object$n - 1
  percentile <- stats::pt(stat, df)
  data.frame(stat = stat, df = df, percentile = percentile, p = percentile)
}

# Default breaks (used by classify() and cutoff()): one-sided at `alpha`, in
# the abnormal tail. `at_boundary` puts a percentile exactly at the break in
# the normal category, in both directions: the threshold is never impaired.
#' @export
#' @noRd
.default_breaks.cnp_crawfordhowell_sc <- function(object, alpha,
                                                  higher_is_better, ...) {
  if (higher_is_better) {
    list(breaks = c(0, alpha, 1), labels = c("impaired", "normal"),
         at_boundary = "above")
  } else {
    list(breaks = c(0, 1 - alpha, 1), labels = c("normal", "impaired"),
         at_boundary = "below")
  }
}

#' Apply a Crawford & Howell model to new cases
#'
#' Compares each patient's score with the control sample (Crawford & Howell,
#' 1998). See [crawfordhowell_sc()] for the formula.
#'
#' @param object An object from [crawfordhowell_sc()].
#' @param newdata Unused (the model has no covariates); leave `NULL`.
#' @param y Numeric: the patients' observed score(s).
#' @param ... Unused.
#' @return A data.frame with one row per element of `y`:
#'   \describe{
#'     \item{`expected`}{the control mean.}
#'     \item{`se`}{the standard error for a new case, \eqn{s\sqrt{1 + 1/n}}.}
#'     \item{`stat`}{the *t* statistic.}
#'     \item{`df`}{its degrees of freedom, \eqn{n - 1}.}
#'     \item{`percentile`}{the estimated proportion of the control population
#'       scoring at or below the patient (lower tail).}
#'     \item{`p`}{the one-tailed lower p-value; for this method equal to
#'       `percentile`.}
#'   }
#' @seealso [classify.cnp_normmodel()] for verdicts.
#' @export
#' @examples
#' fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
#'
#' # One patient: t = -6 / sqrt(12) = -sqrt(3), df = 4
#' predict(fit, y = 8)
#'
#' # Several patients at once
#' res <- predict(fit, y = c(2, 8, 14, 20))
#' res
#'
#' # For this method the one-tailed p equals the percentile
#' all.equal(res$p, res$percentile)
predict.cnp_crawfordhowell_sc <- function(object, newdata = NULL, y, ...) {
  data.frame(
    expected = object$mean,
    se       = object$se,
    .ref_cdf(object, newdata, y)
  )
}


# Contract method (see .ref_quantile() in R/normmodel.R): the inverse of
# .ref_cdf.cnp_crawfordhowell_sc(). Turns each probability into a t quantile,
# then back to the raw-score scale: y = mean + t * se.
#' @export
#' @noRd
.ref_quantile.cnp_crawfordhowell_sc <- function(object, newdata = NULL, probs,
                                                ...) {
  if (!is.null(newdata)) {
    warning("`newdata` is ignored: this model has no covariates.",
            call. = FALSE)
  }
  object$mean + stats::qt(probs, df = object$n - 1) * object$se
}
