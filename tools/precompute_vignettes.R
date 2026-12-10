# Precomputes the podocyte vignette, from the repository root:
#   Rscript tools/precompute_vignettes.R <folder with the Zenodo example data>
#
# vignettes/podocyte_example.Rmd.orig is the source. Knitting it with the example data
# (doi:10.5281/zenodo.24712393) writes vignettes/podocyte_example.Rmd, with the results as text and
# the figures as vignettes/podocyte_example-*.png. Commit all three: the vignette then shows results
# and figures in vignette(), on the website and on GitHub, without the data. Rerun after changes to
# the .orig file or to functions the vignette uses. Takes about 10 minutes on a laptop.

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript tools/precompute_vignettes.R <example data folder>")
Sys.setenv(SIGSEMBLE_EXAMPLE_DATA = normalizePath(args[1], mustWork = TRUE))
# the commit the results come from, printed on the page ("+ local changes" if R/ is not committed)
sha <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE), error = function(e) "unknown")
dirty <- length(tryCatch(system2("git", c("status", "--porcelain", "--", "R", "DESCRIPTION"), stdout = TRUE),
                         error = function(e) character()))
Sys.setenv(SIGSEMBLE_COMMIT = paste0(sha, if (dirty) " + local changes" else ""))

devtools::install(upgrade = FALSE, build_vignettes = FALSE, quiet = TRUE)   # the current code
old <- setwd("vignettes")
on.exit(setwd(old))
unlink(Sys.glob("podocyte_example-*.png"))
knitr::knit("podocyte_example.Rmd.orig", "podocyte_example.Rmd", envir = new.env())
message("figures: ", paste(Sys.glob("podocyte_example-*.png"), collapse = ", "))
