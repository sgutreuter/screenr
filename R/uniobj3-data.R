#' A \code{gee_screenr object}
#'
#' The result of
#' \preformatted{
#'  uniobj3 <- gee_screenr(testresult ~ Q1 + Q2 + Q3 + Q5 + Q6 + Q7, id = clinic,
#'                      data = unicorns, link = "logit", Nfolds = 10, seed = 123)
#' }
#' @docType data
#'
#' @format An object of class \code{gee_screenr}
#'
#' @examples
#' \dontrun{
#' summary(uniobj3)
#'}
"uniobj3"
