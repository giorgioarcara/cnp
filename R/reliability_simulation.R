# Reliability simulation (Classical Test Theory measurement error).
#
# Moved from the ONDAutils package. In both functions the error SD is derived
# from reliability as rel = var(T) / (var(T) + var(E)), i.e.
# sd_error = sd_true * sqrt((1 - rel) / rel).

#' Simulate true and observed scores with a given reliability
#'
#' Simulates `n` true scores from a normal population and adds independent,
#' normally-distributed measurement error, following Classical Test Theory
#' (\eqn{X = T + E}). The error standard deviation is chosen so that the
#' reliability of the observed scores (the ratio of true-score variance to
#' observed-score variance) equals `rel`:
#' \eqn{SD_E = SD_T \sqrt{(1 - rel) / rel}}.
#'
#' @param n Integer. Number of observations (simulated individuals).
#' @param rel Numeric, strictly between 0 and 1. Reliability of the observed
#'   scores.
#' @param mu_true Numeric. Mean of the true scores in the population.
#' @param sd_true Numeric. Standard deviation of the true scores in the
#'   population.
#'
#' @return A data.frame with `n` rows and two columns: `true.s` (true scores)
#'   and `obs.s` (observed scores, true score plus measurement error).
#' @export
#' @family reliability simulation
#' @examples
#' set.seed(1)
#' sim <- simulate_scores(n = 1000, rel = 0.7, mu_true = 10, sd_true = 1)
#' head(sim)
#' # the squared true-observed correlation approximates the reliability
#' cor(sim$true.s, sim$obs.s)^2
simulate_scores <- function(n, rel, mu_true = 0, sd_true = 1) {
  if (rel <= 0 || rel >= 1) stop("rel must be in (0,1).")
  sd_error <- sd_true * sqrt((1 - rel) / rel)

  True  <- rnorm(n, mean = mu_true, sd = sd_true)
  Error <- rnorm(n, mean = 0,       sd = sd_error)
  Obs   <- True + Error

  df <- data.frame(true.s = True, obs.s = Obs)

  return(df)
}


#' Simulate repeated observed scores of one individual given a true score
#'
#' Simulates `n` repeated measurements of a single individual whose true
#' score is `Ts`, adding to it normally-distributed measurement error whose
#' standard deviation is derived from the reliability `rel` and the
#' population standard deviation `sd_true`
#' (\eqn{SD_E = SD_T \sqrt{(1 - rel) / rel}}). Optionally plots the observed
#' scores against the true score, which is useful to show how lower
#' reliability spreads the observations around the true score.
#'
#' When `plot_thresh = TRUE`, a cut-off is drawn at
#' `mu_true - 1.64 * sd_true` (the 5th percentile of the population), and
#' observations at or below it are drawn as filled points.
#'
#' @param Ts Numeric. The individual's true score, around which observed
#'   scores are generated.
#' @param n Integer. Number of observations (repeated measurements).
#' @param rel Numeric, between 0 and 1. Reliability of the measure.
#' @param mu_true Numeric. Mean of the true scores in the population (used
#'   for the cut-off and the plot limits).
#' @param sd_true Numeric. Standard deviation of the true scores in the
#'   population.
#' @param label Character. Title of the plot.
#' @param plot_res Logical. If `TRUE` (default), plots the observed scores
#'   with a horizontal line at the true score.
#' @param plot_thresh Logical. If `TRUE`, also plots the cut-off (dashed
#'   line) and fills the points at or below it.
#' @param ... Further arguments passed to [graphics::plot()] (e.g. `xlab`,
#'   `ylab`).
#'
#' @return A numeric vector of length `n` with the simulated observed scores.
#'   If `plot_res = TRUE`, a plot is also produced as a side effect.
#' @export
#' @family reliability simulation
#' @examples
#' set.seed(1)
#' simulate_obs(Ts = 5, n = 20, rel = 0.8, mu_true = 8, sd_true = 2)
#' simulate_obs(Ts = 5, n = 20, rel = 0.4, mu_true = 8, sd_true = 2,
#'              label = "Low reliability", plot_thresh = TRUE)
simulate_obs <- function(Ts, n, rel = 0.7, mu_true, sd_true, label = "True - observed relationship",
                         plot_res = TRUE, plot_thresh = FALSE, ...) {

  sd_error <- sd_true * sqrt((1 - rel) / rel)
  Xs <- Ts + rnorm(n, mean = 0, sd = sd_error)

  # cut-off relative to the hypothetical population mean (mu_true)
  cut_off <- mu_true - 1.64 * sd_true
  ylims <- c(min(Ts, mu_true) - 3 * sd_true, max(Ts, mu_true) + 3 * sd_true)

  # fill the points at or below the cut-off (if requested)
  if (plot_thresh) {
    curr_bg <- ifelse(Xs <= cut_off, "black", "white")
  } else {
    curr_bg <- "white"
  }

  if (plot_res) {
    # plot observed scores as compared to the true score
    graphics::plot(1:n, Xs, ylim = ylims, pch = 21, bg = curr_bg, main = label, ...)
    graphics::lines(1:n, Xs)
    graphics::abline(h = Ts)
    if (plot_thresh) {
      graphics::abline(h = cut_off, lty = 2)
    }
  }

  return(Xs)
}
