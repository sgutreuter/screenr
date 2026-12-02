################################################################################
##     R Script: confint-methods.R
##
##      Package: screenr
##
##  Description: S3 methods for confint of screenr objects:
##               confint.logreg_screenr
##               confint.gee_screenr
##
##       Author: Steve Gutreuter
##               sgutreuter@gmail.com
################################################################################


## Function confint.logreg_screenr
##
#' An S3 Method to Compute Confidence Limits from \code{logreg_screenr} Objects
#'
#' @description
#' \code{confint.logreg_screenr} returns the logistic model parameter estimates
#' and their profile-likelihood confidence limits from \code{logreg_screenr}-class
#' objects.
#'
#' @param object an object of class \code{logreg_screenr}.
#'
#' @param intercept (logical) retain (\code{TRUE}, default) or drop
#' (\code{FALSE}) the intercept coefficients.
#'
#' @param or return odds ratios if \verb{TRUE}. Default: FALSE (returns
#' logit-scale coefficients).
#'
#' @param conf_level confidence level for profile-likelihood confidence
#' intervals. Default: 0.95.
#'
#' @param digits number of decimal places to be printed. Default: 4.
#'
#' @param ... optional arguments passed to \code{predict} methods.
#'
#' @return \code{confint.logreg_screenr} returns a dataframe containing the
#' estimated coefficients (or odds ratios) and their profile-likelihood
#' lower and upper confidence limits (lcl and ucl, respectively).
#'
#' @examples
#' \dontrun{
#' confint(uniobj2, or = TRUE)
#' }
#'
#' @importFrom stats confint
#' @export
confint.logreg_screenr <- function(object, ..., intercept =  TRUE, or = FALSE,
                                conf_level =  0.95, digits = 4) {
    coef_ <- object[["ModelFit"]][["coefficients"]]
    plci_ <- confint(get_what(object, what = "ModelFit"), level = conf_level)
    if(intercept == FALSE) {
        coef_ <- coef_[-1]
        plci_ <- plci_[-1, ]
        }
    if(or == TRUE ) {
        coef_ <- exp(coef_)
        plci_ <- exp(plci_)
    }
    result <- data.frame(covariate = row.names(plci_),
                         estimate = round(coef_, digits = digits),
                         lcl = round(plci_[, 1], digits = digits),
                         ucl = round(plci_[, 2], digits = digits))
    row.names(result) <- NULL
    result
}
<<<<<<< HEAD



## Function confint.gee_screenr
##
#' An S3 Method to Compute Confidence Limits from \code{gee_screenr} Objects
#'
#' @description
#' \code{confint.logreg_screenr} returns the logistic model parameter estimates
#' and their and Wald-type confidence limits from \code{gee_screenr}-class
#' objects.
#'
#' @param object an object of class \code{gee_screenr}.
#'
#' @param intercept (logical) retain (\code{TRUE}, default) or drop
#' (\code{FALSE}) the intercept coefficients.
#'
#' @param or return odds ratios if \verb{TRUE}. Default: FALSE (returns
#' logit-scale coefficients).
#'
#' @param conf_level confidence level for normal-theory Wald-type confidence
#' intervals. Default: 0.95.
#'
#' @param digits number of decimal places to be printed. Default: 4.
#'
#' @param ... optional arguments passed to \code{predict} methods.
#'
#' @return \code{confint.gee_screenr} returns a dataframe containing the
#' coefficient estimates (or odds ratios) and their Wald-type
#' lower and upper confidence limits (lcl and ucl, respectively).
#'
#' @examples
#' \dontrun{
#' confint(uniobj3, or = TRUE)
#' }
#'
#' @importFrom stats qnorm vcov
#' @export
confint.gee_screenr <- function(object, ..., intercept =  TRUE, or = FALSE,
                                conf_level =  0.95, digits = 4) {
    mf <- get_what(object, what = "ModelFit")
    estimate <- coef(mf)
    se  <- sqrt(diag(vcov(mf)))
    z <- qnorm(1 - ((1 - conf_level) / 2))
    if (intercept == FALSE){
        estimate <- estimate[-1]
        se <- se[-1]
    }
    lcl <- estimate - z * se
    ucl <-  estimate + z * se
    if (or == TRUE ){
        estimate <- exp(estimate)
        lcl <- exp(lcl)
        ucl <- exp(ucl)
    }
    estimate <- round(estimate, digits = digits)
    lcl <- round(lcl, digits = digits)
    ucl <- round(ucl, digits = digits)
    data.frame(estimate = estimate, lcl = lcl, ucl = ucl)
}
=======
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
