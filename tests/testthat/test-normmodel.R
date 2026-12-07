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

test_that(".classify_defaults errors clearly without a class method", {
  obj <- structure(list(), class = c("cnp_unknown", "cnp_normmodel"))
  expect_error(.classify_defaults(obj, alpha = 0.05, higher_is_better = TRUE),
               "No default classification")
})
