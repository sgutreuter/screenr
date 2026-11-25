#################################################################################
##      R PROGRAM: test_gee_screenr.R
##
##        PROJECT: screenr Package
##
##    DESCRIPTION: Testing sandbox for logreg_screenr
##
##     WRITTEN BY: Steve Gutreuter
##                 E-mail:  sgutreuter@gmail.com
#################################################################################

library(tidyverse)
library(geepack)

#################################################################################
## Set paths and working directory
workpath <- file.path(Sys.getenv("DEVEL", "screenr/maintenance"))
pkgpath <- file.path(Sys.getenv("DEVEL"), "screenr")
codepath <- file.path(pkgpath, "R")
datapath <- file.path(pkgpath, "data")
setwd(workpath)

#################################################################################
## Source the screenr R code for experimentation and testing
#################################################################################
source(file.path(codepath, "gee_screenr.R"))
source(file.path(codepath, "easy_tool.R"))
source(file.path(codepath, "confint-methods.R"))
source(file.path(codepath, "coef-methods.R"))
source(file.path(codepath, "plot-methods.R"))
source(file.path(codepath, "print-methods.R"))
source(file.path(codepath, "summary-methods.R"))
source(file.path(codepath, "ntpp-methods.R"))
source(file.path(codepath, "predict-methods.R"))
source(file.path(codepath, "get_what-methods.R"))
source(file.path(codepath, "helper_functions.R"))
load(file.path(datapath, "unicorns.rda"))
load(file.path(datapath, "uniobj2.rda"))  ## for testing w/ logreg_screenr


#################################################################################
## Create and save gee_screenr object
#################################################################################
uniobj3 <- gee_screenr(testresult ~ Q1 + Q2 + Q3 + Q5 + Q6 + Q7, id = clinic,
                       data = unicorns, link = "logit", Nfolds = 10, seed = 123)
summary(uniobj3)
save(uniobj3, file =  file.path(datapath, "uniobj3.rda" ) )
load(file.path(datapath, "uniobj3.rda") )

#################################################################################
## Create new data for prediction
################################################################################
new_corns <- data.frame(ID = c("Alice D.", "Bernie P."),
                        testresult = c(NA, NA), Q1 = c(0, 0), Q2 = c(0, 0),
                        Q3 = c(0, 0), Q4 = c(0, 0), Q5 = c(0, 1), Q6 = c(0, 1 ),
                        Q7 = c(0, 1), clinic =  c(5, 10))

#################################################################################
## Methods testing
#################################################################################

## coef
coef(uniobj3)

## confint
confint(uniobj3)
confint(uniobj3, or = TRUE, intercept = FALSE)

## getWhat
mfit <- get_what(from = uniobj3, what = "ModelFit")
mfit$coef

## ntpp
ntpp(uniobj3)

## plot
plot(uniobj3)
plot(uniobj3, plot_ci = FALSE)

## predict
(preds <- predict(uniobj3, newdata = new_corns, type = "response"))

## print
print(uniobj3)

## summary
summary(uniobj3)

#################################################################################
## Misc functions
#################################################################################
## inverseLink (helperFunctions.R)
mfit <- get_what(from = uniobj3, what = "ModelFit")
coefs <- mfit$coefficients
lp <- as.matrix(cbind(rep(1, nrow(new_corns)), new_corns[, 3:8])) %*%
            as.matrix(coefs, ncol =  1)
inverse_link(lp, link = "logit")
#################################################################################
## easy_tool
#################################################################################
(et3 <- easy_tool(uniobj3 ) )

#################################  End of File  #################################
