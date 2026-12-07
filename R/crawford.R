# Crawford functions

#' Crawford class for single case statistics from Crawford & Howell (1998) article.
#' 
#' @param mean mean of the normative group 
#' @param sd standard deviation of the normative group
#' @param n number of observations (typically participants) of the control group
#' @return `NULL`; 
#' @export

new_crawfordhowell_sc <- function(mean, sd, n, call = NULL) {
structure(
  list(mean = mean, sd = sd, n = n, call = call),
  class = c("cnp_crawfordhowell_sc", "cnp_normmodel")
)
}

#' Crawford sigle case function Crawford & Howell (1998) article.
#' 
#' @param controls a vector of numeric variables, each from a separate statistical units (no repeated measure)
#' @return an object of type cnp_crawfordhowell_sc and cnp_normmodel; 
#' @export

crawfordhowell_sc <- function(controls) {
  stopifnot(is.numeric(controls), length(controls) > 2)
  new_crawfordhowell_sc(
    mean = mean(controls),
    sd   = stats::sd(controls),
    n    = length(controls),
    call = match.call()
  )
}


#' Method for Crawford sigle case function Crawford & Howell (1998) article.
#' 
#' @param x a cnp_crawfordhowell_sc type object
#' @param controls a vector of numeric variables, each from a separate statistical units (no repeated measure)
#' @return an object of type cnp_crawfordhowell_sc and cnp_normmodel
#' @export

print.cnp_crawfordhowell_sc <- function(x, ...) {
  cat("<cnp_singlecase> Crawford & Howell (1998) model\n")
  cat("  control mean : ", round(x$mean, 3), "\n", sep = "")
  cat("  control SD   : ", round(x$sd, 3), "\n", sep = "")
  cat("  control n    : ", x$n, "\n", sep = "")
  invisible(x)   # print methods return the object invisibly
}


# cumulative density function
# specify tails

# Cumulative distribution function: the patient's estimated percentile
.ref_cdf.cnp_crawfordhowell_sc <- function(object, new_x, lower.tail = TRUE, ...) {
  ifelse(lower.tail, tail = "lower", tail="upper")
  stat <- (new_x - object$mean) / (object$sd * sqrt(1 + 1 / object$n))
  df   <- object$n - 1
  pt <- stats::pt(stat, df)
  data.frame(stat = stat, df = df, percentile = pt, tail)
}

#' Method for predicting Crawford sigle case function Crawford & Howell (1998) article.
#' 
#' @param object a cnp_crawfordhowell_sc type object
#' @param new_x the new observation to be predicted
#' @return an object of type cnp_crawfordhowell_sc and cnp_normmodel
#' @export

predict.cnp_crawfordhowell_sc  <- function(object, new_x, ...) {
  
}




#' Method for predicting Crawford sigle case function Crawford & Howell (1998) article.
#' 
#' @param object a cnp_crawfordhowell_sc type object
#' @param new_x the new observation to be predicted
#' @return an object of type cnp_crawfordhowell_sc and cnp_normmodel
#' @export

classify.cnp_crawfordhowell_sc  <- function(object, new_x, ...) {
  pred <- predict(object, new_x, ...)
  
}

