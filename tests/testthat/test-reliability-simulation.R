test_that("simulate_scores returns n rows with true.s and obs.s", {
  set.seed(1)
  sim <- simulate_scores(n = 50, rel = 0.7, mu_true = 10, sd_true = 2)
  expect_s3_class(sim, "data.frame")
  expect_named(sim, c("true.s", "obs.s"))
  expect_equal(nrow(sim), 50)
})

test_that("simulate_scores reproduces the requested reliability", {
  set.seed(1)
  sim <- simulate_scores(n = 1e5, rel = 0.7, mu_true = 10, sd_true = 2)
  expect_equal(stats::cor(sim$true.s, sim$obs.s)^2, 0.7, tolerance = 0.01)
  expect_equal(stats::var(sim$true.s) / stats::var(sim$obs.s), 0.7, tolerance = 0.01)
})

test_that("simulate_scores rejects reliability outside (0, 1)", {
  expect_error(simulate_scores(n = 10, rel = 0), "rel must be in")
  expect_error(simulate_scores(n = 10, rel = 1), "rel must be in")
  expect_error(simulate_scores(n = 10, rel = 1.5), "rel must be in")
})

test_that("simulate_obs returns n observed scores around Ts", {
  set.seed(1)
  x <- simulate_obs(Ts = 5, n = 20, rel = 0.8, mu_true = 8, sd_true = 2, plot_res = FALSE)
  expect_type(x, "double")
  expect_length(x, 20)

  set.seed(1)
  big <- simulate_obs(Ts = 5, n = 1e5, rel = 0.8, mu_true = 8, sd_true = 2, plot_res = FALSE)
  expect_equal(mean(big), 5, tolerance = 0.01)
  expect_equal(stats::sd(big), 2 * sqrt(0.2 / 0.8), tolerance = 0.01)
})
