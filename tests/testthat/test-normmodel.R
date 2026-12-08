# Tests for the parent class helpers (R/normmodel.R).

test_that("p_alternative converts a one-tailed lower p", {
  expect_equal(p_alternative(0.03, "less"), 0.03)
  expect_equal(p_alternative(0.03, "greater"), 0.97)
  expect_equal(p_alternative(0.03, "two.sided"), 0.06)
  expect_equal(p_alternative(0.97, "two.sided"), 0.06)
  expect_equal(p_alternative(c(0.2, 0.5)), c(0.2, 0.5))  # default "less"
})

test_that("p_alternative rejects an unknown alternative", {
  expect_error(p_alternative(0.03, "both"))
})

test_that("classify requires labels when breaks are given", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  expect_error(classify(fit, y = 8, breaks = c(0, .05, 1)), "labels")
})

test_that("classify validates alpha", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  expect_error(classify(fit, y = 8, alpha = 1.5))
})

test_that(".default_breaks errors clearly without a class method", {
  obj <- structure(list(), class = c("cnp_unknown", "cnp_normmodel"))
  expect_error(.default_breaks(obj, alpha = 0.05, higher_is_better = TRUE),
               "No default breaks")
})

# --- .resolve_breaks ---------------------------------------------------------

test_that(".resolve_breaks uses the class defaults when no breaks are given", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  br <- .resolve_breaks(fit, alpha = 0.05, higher_is_better = TRUE)
  expect_equal(br$breaks, c(0, 0.05, 1))
  expect_equal(br$labels, c("impaired", "normal"))
  expect_equal(br$at_boundary, "above")
})

test_that(".resolve_breaks passes explicit breaks through, labels optional", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  br <- .resolve_breaks(fit, alpha = 0.05, higher_is_better = TRUE,
                        breaks = c(0, .05, .10, 1))
  expect_equal(br$breaks, c(0, .05, .10, 1))
  expect_null(br$labels)
  expect_equal(br$at_boundary, "above")
})

test_that(".resolve_breaks takes at_boundary only with explicit breaks", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  br <- .resolve_breaks(fit, alpha = 0.05, higher_is_better = TRUE,
                        breaks = c(0, .05, 1), at_boundary = "below")
  expect_equal(br$at_boundary, "below")
  expect_error(.resolve_breaks(fit, alpha = 0.05, higher_is_better = TRUE,
                               at_boundary = "below"),
               "only be given with `breaks`")
  expect_error(.resolve_breaks(fit, alpha = 0.05, higher_is_better = TRUE,
                               breaks = c(0, .05, 1), at_boundary = "lower"),
               "at_boundary")
})

test_that(".check_at_boundary accepts only \"below\" or \"above\"", {
  expect_equal(.check_at_boundary("below"), "below")
  expect_equal(.check_at_boundary("above"), "above")
  expect_error(.check_at_boundary("lower"), "at_boundary")
  expect_error(.check_at_boundary(TRUE), "at_boundary")
  expect_error(.check_at_boundary(NULL), "at_boundary")
})

test_that(".resolve_breaks rejects breaks together with the shortcut", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  expect_error(.resolve_breaks(fit, alpha = 0.10, higher_is_better = TRUE,
                               breaks = c(0, .05, 1), shortcut_given = TRUE),
               "not both")
})

test_that(".resolve_breaks rejects malformed breaks", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  bad <- list(c(0, 1), c(.01, .05, 1), c(0, .05, .9), c(0, .10, .05, 1),
              c(0, NA, 1), c("0", ".05", "1"))
  for (b in bad) {
    expect_error(.resolve_breaks(fit, 0.05, TRUE, breaks = b), "breaks")
  }
})

# --- classify / cutoff: the threshold rules ---------------------------------

test_that("classify rejects breaks together with alpha or higher_is_better", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  expect_error(classify(fit, y = 8, alpha = .10, breaks = c(0, .05, 1),
                        labels = c("a", "b")), "not both")
  expect_error(classify(fit, y = 8, higher_is_better = FALSE,
                        breaks = c(0, .95, 1), labels = c("a", "b")),
               "not both")
  # Typing the default value still counts as giving it
  expect_error(classify(fit, y = 8, alpha = 0.05, breaks = c(0, .05, 1),
                        labels = c("a", "b")), "not both")
})

test_that("cutoff rejects breaks together with alpha or higher_is_better", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  expect_error(cutoff(fit, alpha = .10, breaks = c(0, .05, 1)), "not both")
  expect_error(cutoff(fit, higher_is_better = FALSE, breaks = c(0, .95, 1)),
               "not both")
  expect_no_error(cutoff(fit, breaks = c(0, .05, 1)))  # defaults alone are fine
})

test_that("cutoff validates alpha", {
  fit <- crawfordhowell_sc(c(10, 12, 14, 16, 18))
  expect_error(cutoff(fit, alpha = 1.5))
  expect_error(cutoff(fit, alpha = 0))
})
