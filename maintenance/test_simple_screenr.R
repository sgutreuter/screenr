#################################################################################
##      R PROGRAM: simpleScreening_testing.R
##
##        PROJECT: screenr Package
##
##    DESCRIPTION: Testing sandbox for simpleScreening
##
##     WRITTEN BY: Steve Gutreuter
##                 E-mail:  sgutreuter@gmail.gov
#################################################################################
<<<<<<< HEAD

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
source(file.path(codepath, "helper_functions.R"))
source(file.path(codepath, "coef-methods.R"))
source(file.path(codepath, "get_what-methods.R"))
source(file.path(codepath, "ntpp-methods.R"))
source(file.path(codepath, "predict-methods.R"))
source(file.path(codepath, "plot-methods.R"))
source(file.path(codepath, "print-methods.R"))
source(file.path(codepath, "summary-methods.R"))
load(file.path(datapath, "unicorns.rda"))
=======
library(devtools)

################################################################################
## Set paths and working directory
#################################################################################
codepath <- file.path(Sys.getenv("DEVEL"), "screenr/R")
workpath <- file.path(Sys.getenv("DEVEL"), "screenr/maintenance")
datapath <- file.path(Sys.getenv("DEVEL"), "screenr/data")
setwd(workpath)
#################################################################################
## Simulate loading the screenr package
#################################################################################
devtools::load_all()
attach(unicorns)
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
#################################################################################
## or attach the package
#################################################################################
##library(screenr)

#################################################################################
## Create a simpleScreenr object
#################################################################################
simp <- simple_screenr(testresult ~ Q1 + Q2 + Q3 + Q4 + Q5 + Q6, data = unicorns)
str(simp)

#################################################################################
## Methods testing
#################################################################################

## getWhat
roc <- get_what(from = simp, what = "isROC" )
plot(roc)

## ntpp
ntpp(simp)

## plot
plot(simp)
plot(simp, plot_ci = FALSE)
plot(simp, print_auc = FALSE, plot_ci = FALSE)

## print
print(simp)

## summary
summary(simp )

#################################  End of File  #################################
