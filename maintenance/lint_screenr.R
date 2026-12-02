#################################################################################
##      R PROGRAM: lint_screenr.R
##
##        PROJECT: screenr Package
##
##    DESCRIPTION: Lint the entire screenr package
##
##     WRITTEN BY: Steve Gutreuter
##                 E-mail:  sgutreuter@gmail.gov
#################################################################################

#################################################################################
## Set paths and working directory
codepath <- file.path(Sys.getenv("DEVEL"), "screenr/R")
<<<<<<< HEAD
workpath <- file.path(Sys.getenv("DEVEL"), "screenr_maintenance")
=======
workpath <- file.path(Sys.getenv("DEVEL"), "screenr/maintenance")
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
setwd(workpath)

#################################################################################
## Lint the screenr package
#################################################################################
library(lintr)
lint_dir(codepath)

#################################  End of File  #################################
