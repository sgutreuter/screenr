################################################################################
##     R Script: builder.R
##
##      Package: screenr
##
##  Description: Code for building the screenr package
##
##       Author: Steve Gutreuter
##               E-mail:  sgutreuter@gmail.gov
################################################################################
rm(list =  ls())

library(devtools)
library(roxygen2)
library(rmarkdown)
library(knitr)
library(tools)

## library(screenr)

pkgpath <- file.path(Sys.getenv("DEVEL"), "screenr" )
codepath <- file.path(pkgpath, "R")
workpath <- file.path(Sys.getenv("DEVEL" ), "screenr/maintenance")
manpath <- file.path(pkgpath, "man")
datapath <- file.path(pkgpath, "data")
setwd(pkgpath)

#################################################################################
## Verify whether or not screenr is attached, and detach it if it is
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")

#################################################################################
## Simulate package loading
#################################################################################
##load_all(pkgpath)
##load(file.path(pkgpath, "data/unicorns.rda"))  ####  Load data

#################################################################################
## Compile the vignette
#################################################################################
demo_ <- file.path(pkgpath, "vignettes/screenr_Tutorial.Rmd")
## refs <- read.bib(file.path(pkgpath, "vignettes/screenr_refs.bib")
## keys <- names(refs)
rmarkdown::render(input = demo_)

#################################################################################
## Always (re)generate NAMESPACE and documentation, and then check package from
## source tree
#################################################################################
if(file.exists(file.path(pkgpath, "NAMESPACE"))) {
    file.remove(file.path(pkgpath, "NAMESPACE"))}
#################################################################################
## (Re)generate License
#################################################################################
use_mit_license()
#################################################################################
## (Re)generate Documentation
#################################################################################
usethis::use_package_doc()
devtools::document()
#################################################################################
## Check package
#################################################################################
## devtools::check()
devtools::check(vignettes = FALSE, manual = FALSE)
devtools::build_vignettes( )
##
## NOTE: To build the PDF version of the vignette, see
##       ~/Devel/screenr_maintenance/vignettes/screenr_Tutorial.Rnw.
##       Yes, the duplication is awkward and Rmarkdown is deficient!
##
#################################################################################
## Build README.md
#################################################################################
##devtools::build_readme(file.path(workpath, "README.Rmd"), path = pkgpath)
render(file.path(workpath,  "README.Rmd"),
       output_file = file.path(pkgpath, "README.md"))

#################################################################################
## Build the package manual (pdf)
##
## Execute the following command from a terminal and then look inside the
## ~/.Rd2pdfnnnn that it creates:
## 'R CMD Rd2pdf --no-clean ~/Documents/Computing/Devel/screenr'
## The log may show some errors, but the pdf should be there.  Building using
## system2(), as below, also seems to work.
#################################################################################
man_result <- system2("R", args = c("CMD", "Rd2pdf", "--no-clean",
                                        "~/Documents/Computing/Devel/screenr"),
                      stdout = TRUE, stderr = TRUE)


#################################################################################
## Install screenr from the source tree
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")
##install.packages(pkgpath, repos = NULL, type = "source")
install_local(pkgpath, repos =  NULL, build_vignettes =  TRUE,
              build_manual =  TRUE, force = TRUE)
#################################################################################
## Install screenr from GitHub
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")
## devtools::install_github("sgutreuter/screenr", ref = "master", force = TRUE,
##                          build_vignettes = TRUE, build_manual = TRUE)
## devtools::install_github("sgutreuter/screenr", ref = "master", force = TRUE,
##                          build_vignettes = FALSE, build_manual = FALSE)
pak::pkg_install("sgutreuter/screenr")
#################################################################################
## Reload screenr (if needed)
#################################################################################
reload("screenr")

#################################################################################
## Remove screenr package
#################################################################################
##remove.packages("screenr")
