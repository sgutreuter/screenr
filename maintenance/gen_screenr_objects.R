#################################################################################
##      R PROGRAM: simpleScreening_testing.R
##
##        PROJECT: screenr Package
##
##    DESCRIPTION: Generate uniobj1, uniobj2 and uniobj3
##
##     WRITTEN BY: Steve Gutreuter
##                 E-mail:  sgutreuter@gmail.gov
#################################################################################

#################################################################################
## Set paths and working directory
#################################################################################
codepath <- file.path(Sys.getenv("DEVEL"), "screenr/R")
datapath <- file.path(Sys.getenv("DEVEL"), "screenr/data")
workpath <- file.path(Sys.getenv("DEVEL"), "screenr/maintenance")
setwd(workpath)

library(pROC)
library(tidyverse)

#################################################################################
## Source the screenr R code for experimentation and testing
#################################################################################
source(file.path(codepath, "simple_screenr.R"))
source(file.path(codepath, "lasso_screenr.R"))
source(file.path(codepath, "logreg_screenr.R"))
source(file.path(codepath, "helper_functions.R"))
source(file.path(codepath, "coef-methods.R"))
source(file.path(codepath, "get_what-methods.R"))
source(file.path(codepath, "ntpp-methods.R"))
source(file.path(codepath, "predict-methods.R"))
source(file.path(codepath, "plot-methods.R"))
source(file.path(codepath, "print-methods.R"))
source(file.path(codepath, "summary-methods.R"))
load(file.path(datapath, "unicorns.rda"))

#################################################################################
## uniobj1  A lasso_screenr-class object
#################################################################################
uniobj1 <- lasso_screenr(testresult ~ Q1 + Q2 + Q3 + Q4 + Q5 + Q6 + Q7,
                         data = unicorns, Nfolds = 10, seed = 123,
                         partial_auc = c(0.9, 1),
                         partial_auc_focus = "sensitivity",
                         partial_auc_correct = TRUE,
                         conf_level = 0.95)
summary(uniobj1)
save(uniobj1, file = file.path(datapath, "uniobj1.rda"), compress = "xz")

#################################################################################
## uniobj2  A logreg_screenr-class object
#################################################################################
uniobj2 <- uniobj2 <- logreg_screenr(testresult ~ Q1 + Q2 + Q3 + Q5 + Q6 + Q7,
                                     data = unicorns, Nfolds = 10, seed = 123,
                                     link = "logit",
                                     partial_auc = c(0.9, 1),
                                     partial_auc_focus = "sensitivity",
                                     partial_auc_correct = TRUE,
                                     conf_level = 0.95)
summary(uniobj2)
save(uniobj2, file = file.path(datapath, "uniobj2.rda"), compress = "xz")


#################################################################################
## uniobj3  A gee_screenr-class and gee_screenr-class object
#################################################################################
uniobj3 <- gee_screenr(testresult ~ Q1 + Q2 + Q3 + Q5 + Q6 + Q7, id = clinic,
                       data = unicorns, Nfolds = 10, seed = 123,
                       link = "logit",
                       partial_auc = c(0.9, 1),
                       partial_auc_focus = "sensitivity",
                       partial_auc_correct = TRUE,
                       conf_level = 0.95)
summary(uniobj3)
save(uniobj3, file =  file.path(datapath, "uniobj3.rda"), compress = "xz")
