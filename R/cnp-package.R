#' cnp: Clinical NeuroPsychology normative data methods
#'
#' Functions for psychometric normative data in clinical neuropsychology,
#' including regression-based adjustment methods (Arcara 2024, Capitani
#' 1987), the Equivalent Scores classification method, data-simulation
#' helpers for testing/teaching these methods, and helpers to simulate true
#' and observed scores with a given reliability (Classical Test Theory).
#'
#' @keywords internal
#' @importFrom stats lm coef residuals AIC step na.omit rnorm dnorm pnorm qnorm pbeta poly
#' @importFrom car Anova
"_PACKAGE"
