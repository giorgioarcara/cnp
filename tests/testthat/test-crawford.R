# Tests for the Crawford & Howell (1998) class (R/crawford.R).
#
# Worked example, checkable by hand: controls 10, 12, 14, 16, 18 have
# mean 14, SD sqrt(10), n 5, so the SE for a new case is
# sqrt(10) * sqrt(1 + 1/5) = sqrt(12). A patient scoring 8 has
# t = -6 / sqrt(12) = -sqrt(3), df = 4.

make_fit <- function() crawfordhowell_sc(c(10, 12, 14, 16, 18))

# --- constructor / fit -------------------------------------------------------

test_that("crawfordhowell_sc stores the control summary statistics", {
  fit <- make_fit()
  expect_s3_class(fit, c("cnp_crawfordhowell_sc", "cnp_normmodel"),
                  exact = TRUE)
  expect_equal(fit$mean, 14)
  expect_equal(fit$sd, sqrt(10))
  expect_equal(fit$n, 5)
  expect_equal(fit$se, sqrt(12))   # stored once, by the constructor
})

test_that("crawfordhowell_se matches the closed-form formula", {
  expect_equal(crawfordhowell_se(sd = sqrt(10), n = 5), sqrt(12))
  expect_equal(crawfordhowell_se(sd = 2, n = 4), 2 * sqrt(1.25))
})

test_that("crawfordhowell_sc rejects too few or non-numeric controls", {
  expect_error(crawfordhowell_sc(c(1, 2)))
  expect_error(crawfordhowell_sc(c("a", "b", "c")))
})

test_that("print shows the class and returns the object invisibly", {
  fit <- make_fit()
  expect_output(out <- withVisible(print(fit)), "cnp_crawfordhowell_sc")
  expect_false(out$visible)
  expect_identical(out$value, fit)
})

# --- contract: .ref_cdf -----------------------------------------------------

test_that(".ref_cdf matches the hand-computed Crawford-Howell t", {
  res <- .ref_cdf(make_fit(), y = 8)
  expect_equal(res$stat, -sqrt(3))
  expect_equal(res$df, 4)
  expect_equal(res$percentile, pt(-sqrt(3), 4))
  expect_equal(res$p, res$percentile)
})

test_that(".ref_cdf gives one row per patient, with df repeated", {
  res <- .ref_cdf(make_fit(), y = c(8, 14, 20))
  expect_equal(nrow(res), 3)
  expect_equal(res$df, c(4, 4, 4))
  expect_equal(res$percentile[2], 0.5)
  expect_equal(res$percentile[1], 1 - res$percentile[3])  # symmetry
})

test_that(".ref_cdf warns that newdata is ignored", {
  expect_warning(.ref_cdf(make_fit(), newdata = data.frame(age = 70), y = 8),
                 "ignored")
})

# --- predict ----------------------------------------------------------------

test_that("predict returns the documented columns", {
  res <- predict(make_fit(), y = 8)
  expect_named(res, c("expected", "se", "stat", "df", "percentile", "p"))
  expect_equal(res$expected, 14)
  expect_equal(res$se, sqrt(12))
  expect_equal(res$stat, -sqrt(3))
})

# --- classify (parent method) ---------------------------------------------

test_that("classify uses the one-sided default at alpha", {
  v <- classify(make_fit(), y = c(2, 8))   # percentiles 0.0129, 0.079
  expect_equal(as.character(v), c("impaired", "normal"))
  expect_true(is.ordered(v))
  expect_equal(attr(v, "percentile"), pt(c(-12, -6) / sqrt(12), 4))
})

test_that("classify respects alpha", {
  expect_equal(as.character(classify(make_fit(), y = 8, alpha = 0.10)),
               "impaired")
})

test_that("higher_is_better = FALSE moves the abnormal tail up", {
  v <- classify(make_fit(), y = c(2, 26), higher_is_better = FALSE)
  expect_equal(as.character(v), c("normal", "impaired"))
})

test_that("a percentile exactly at the boundary is not impaired", {
  fit <- make_fit()
  p8  <- .ref_cdf(fit, y = 8)$percentile
  expect_equal(as.character(classify(fit, y = 8, alpha = p8)), "normal")
  expect_equal(as.character(classify(fit, y = 7.99, alpha = p8)), "impaired")
  # Upper tail: 8 is at the 1 - p8 boundary when higher scores are worse
  p20 <- .ref_cdf(fit, y = 20)$percentile   # = 1 - p8, by symmetry
  expect_equal(as.character(classify(fit, y = 20, alpha = 1 - p20,
                                     higher_is_better = FALSE)), "normal")
  expect_equal(as.character(classify(fit, y = 20.01, alpha = 1 - p20,
                                     higher_is_better = FALSE)), "impaired")
  # The boundary goes in the normal interval: above it in the lower tail,
  # below it in the upper tail
  expect_equal(.default_breaks(fit, 0.05, higher_is_better = TRUE)$at_boundary,
               "above")
  expect_equal(.default_breaks(fit, 0.05, higher_is_better = FALSE)$at_boundary,
               "below")
  # Explicit breaks: by default a value at a break goes in the interval above
  expect_equal(as.character(classify(fit, y = 8, breaks = c(0, p8, 1),
                                     labels = c("a", "b"))), "b")
})

test_that("at_boundary sets the boundary side for explicit breaks", {
  fit <- make_fit()
  p20 <- .ref_cdf(fit, y = 20)$percentile
  # Upper-tail categories: "below" keeps the threshold out of "impaired"
  expect_equal(as.character(classify(fit, y = 20, breaks = c(0, p20, 1),
                                     labels = c("normal", "impaired"),
                                     at_boundary = "below")), "normal")
  expect_equal(as.character(classify(fit, y = 20, breaks = c(0, p20, 1),
                                     labels = c("normal", "impaired"))),
               "impaired")
  expect_error(classify(fit, y = 20, at_boundary = "below"),
               "only be given with `breaks`")
  expect_error(classify(fit, y = 20, breaks = c(0, p20, 1),
                        labels = c("normal", "impaired"),
                        at_boundary = "upper"),
               "at_boundary")
})

test_that("classify accepts custom breaks and labels", {
  v <- classify(make_fit(), y = c(2, 8, 14),
                breaks = c(0, .05, .10, 1),
                labels = c("impaired", "borderline", "normal"))
  expect_equal(as.character(v), c("impaired", "borderline", "normal"))
})

# --- contract: .ref_quantile -----------------------------------------------

test_that(".ref_quantile matches the hand-computed cut-offs", {
  # y = 14 + qt(probs, 4) * sqrt(12)
  q <- .ref_quantile(make_fit(), probs = c(.05, .10))
  expect_equal(q, c(6.615066, 8.688818), tolerance = 1e-6)
  expect_equal(.ref_quantile(make_fit(), probs = 0.5), 14)  # the median
})

test_that("round trip from percentiles to quantiles and back", {
  fit   <- make_fit()
  probs <- c(.01, .05, .5, .9)
  y     <- .ref_quantile(fit, probs = probs)
  expect_equal(.ref_cdf(fit, y = y)$percentile, probs)
})

test_that(".ref_quantile warns that newdata is ignored", {
  expect_warning(.ref_quantile(make_fit(), newdata = data.frame(age = 70),
                               probs = .05),
                 "ignored")
})

# --- cutoff (parent method) -------------------------------------------------

test_that("cutoff gives the hand-computed cut-off scores", {
  fit <- make_fit()
  # y = 14 + qt(probs, 4) * sqrt(12)
  expect_equal(unname(cutoff(fit)), 6.615066, tolerance = 1e-6)
  expect_equal(unname(cutoff(fit, alpha = 0.10)), 8.688818, tolerance = 1e-6)
  expect_equal(unname(cutoff(fit, higher_is_better = FALSE)), 21.38493,
               tolerance = 1e-6)
  expect_equal(unname(cutoff(fit, breaks = c(0, .05, .10, 1))),
               c(6.615066, 8.688818), tolerance = 1e-6)
})

test_that("cutoff names each score by its percentile, as quantile() does", {
  expect_named(cutoff(make_fit()), "5%")
  expect_named(cutoff(make_fit(), breaks = c(0, .025, .10, 1)),
               c("2.5%", "10%"))
})

test_that("cutoff warns that newdata is ignored", {
  expect_warning(cutoff(make_fit(), newdata = data.frame(age = 70)),
                 "ignored")
})

test_that("classify and cutoff agree at the boundary, in both directions", {
  fit <- make_fit()
  # The threshold itself is never impaired
  lo <- cutoff(fit)
  expect_equal(as.character(classify(fit, y = lo)), "normal")
  expect_equal(as.character(classify(fit, y = lo - 0.01)), "impaired")

  hi <- cutoff(fit, higher_is_better = FALSE)
  expect_equal(as.character(classify(fit, y = hi, higher_is_better = FALSE)),
               "normal")
  expect_equal(as.character(classify(fit, y = hi + 0.01,
                                     higher_is_better = FALSE)), "impaired")

  # With explicit breaks: three categories, two cut-offs; just below each
  # cut-off is the lower category, just above it the upper one
  br <- c(0, .05, .10, 1)
  co <- cutoff(fit, breaks = br)
  lab <- c("impaired", "borderline", "normal")
  expect_equal(as.character(classify(fit, y = co - 0.01, breaks = br,
                                     labels = lab)),
               c("impaired", "borderline"))
  expect_equal(as.character(classify(fit, y = co + 0.01, breaks = br,
                                     labels = lab)),
               c("borderline", "normal"))
})
