<<<<<<< HEAD
#################################################################################
=======
################################################################################
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
##     R Script: builder.R
##
##      Package: screenr
##
##  Description: Code for building the screenr package
##
##       Author: Steve Gutreuter
##               E-mail:  sgutreuter@gmail.gov
<<<<<<< HEAD
#################################################################################
library(devtools)
library(pak)
=======
################################################################################
rm(list =  ls())

library(devtools)
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
library(roxygen2)
library(rmarkdown)
library(knitr)
library(tools)
<<<<<<< HEAD
## library(screenr)

rm(list =  ls())  ## Clear the deck for safety (always)

pkgpath <- file.path(Sys.getenv("DEVEL"), "screenr" )
codepath <- file.path(pkgpath, "R")
workpath <- file.path(Sys.getenv("DEVEL" ), "screenr/maintenance")
=======
library(qpdf)

pkgpath <- file.path(Sys.getenv("DEVEL"), "screenr" )
codepath <- file.path(pkgpath, "R")
workpath <- file.path(pkgpath, "maintenance")
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
manpath <- file.path(pkgpath, "man")
datapath <- file.path(pkgpath, "data")
setwd(pkgpath)

#################################################################################
<<<<<<< HEAD
## Verify whether or not screenr is attached, and detach it if it is (always)
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")

#################################################################################
## Simulate package loading (when needed)
#################################################################################
##load_all(pkgpath)
##load(file.path(pkgpath, "data/unicorns.rda"))  ####  Load data


#################################################################################
## Generate License (when needed)
#################################################################################
use_mit_license()

#################################################################################
## Generate NAMESPACE and documentation (always)
#################################################################################
if(file.exists(file.path(pkgpath, "NAMESPACE"))) {
    file.remove(file.path(pkgpath, "NAMESPACE"))}

#################################################################################
## Generate Documentation (always)
#################################################################################
usethis::use_package_doc()
devtools::document()

#################################################################################
## Check package (always)
#################################################################################
## devtools::check()
devtools::check(vignettes = FALSE, manual = FALSE)

#################################################################################
## Compile the vignette (when needed)
=======
## Simulate package loading
#################################################################################
##load_all(pkgpath)

#################################################################################
## Compile the vignette
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
#################################################################################
demo_ <- file.path(pkgpath, "vignettes/screenr_Tutorial.Rmd")
## refs <- read.bib(file.path(pkgpath, "vignettes/screenr_refs.bib")
## keys <- names(refs)
rmarkdown::render(input = demo_)

#################################################################################
<<<<<<< HEAD
## Build vignettes (when needed)
#################################################################################
pak::local_install_dev_deps()
devtools::build_vignettes( )

#################################################################################
## Create PDF version of the vignette (when needed)
##
=======
## Always (re)generate NAMESPACE and documentation, and then check package from
## source tree
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")
if(file.exists(file.path(pkgpath, "NAMESPACE"))) {
    file.remove(file.path(pkgpath, "NAMESPACE"))}
use_mit_license()
devtools::document()
tools::Rdindex(manpath, outFile = file.path(pkgpath, "INDEX"))
devtools::check()
##devtools::check(cran = FALSE)
devtools::check(vignettes = FALSE )
devtools::build_vignettes( )
#################################################################################
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
## NOTE: To build the PDF version of the vignette, see
##       ~/Devel/screenr_maintenance/vignettes/screenr_Tutorial.Rnw.
##       Yes, the duplication is awkward and Rmarkdown is deficient!
#################################################################################
<<<<<<< HEAD

#################################################################################
## Build README.md (when needed)
#################################################################################
##devtools::build_readme(file.path(workpath, "README.Rmd"), path = pkgpath)
render(file.path(workpath,  "README.Rmd"),
       output_file = file.path(pkgpath, "README.md"))

#################################################################################
## Build the PDF version of the package manual (when needed)
##
## Execute the following command from a terminal and then look inside the
## ./.Rd2pdfnnnn that it creates:
## 'R CMD Rd2pdf --no-clean ~/Documents/Computing/Devel/screenr'
## The log may show some errors, but the pdf should be there.  Building using
## system2(), as below, also seems to work.
##
## NOTE: Remove ./.Rd2pdfnnnn after moving ./.Rd2.pdf to ./inst/screenr.pdf
##
#################################################################################
pdf_man_result <- system2("R", args = c("CMD", "Rd2pdf", "--no-clean",
                                        "~/Documents/Computing/Devel/screenr"),
                      stdout = TRUE, stderr = TRUE)

#################################################################################
## Install screenr from the source tree (when needed)
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")
pak::pak(pkgpath)

#################################################################################
## Install screenr from GitHub (when needed)
#################################################################################
if("package:screenr" %in% search( )) detach("package:screenr")
pak::pkg_install("sgutreuter/screenr")

#################################################################################
## Reload screenr (when needed)
=======
#################################################################################
## Build README.md
#################################################################################
##devtools::build_readme(file.path(pkgpath, "inst/README.Rmd"), path = pkgpath)
##render(file.path(pkgpath, "inst/README.Rmd"), output_file = file.path(pkgpath, "README.md"))
#################################################################################
## Build the package manual (pdf)
#################################################################################
build_manual(pkg = pkgpath, path = pkgpath)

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
devtools::install_github("sgutreuter/screenr", ref = "master", force = TRUE,
                         build_vignettes = TRUE, build_manual = TRUE)
#################################################################################
## Reload screenr (if needed)
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
#################################################################################
reload("screenr")

#################################################################################
<<<<<<< HEAD
## Remove screenr package (when needed)
=======
## Remove screenr package
>>>>>>> 28768ac41e1e635848289fd5d1c39f8119e075d4
#################################################################################
##remove.packages("screenr")
