# Builds the pkgdown website into site/ (git-ignored), from the repository root:
#   Rscript tools/build_site.R
# The podocyte article is precomputed (tools/precompute_vignettes.R), so no data are needed here.
#
# pkgdown renders every Markdown file in the repository root; local agent notes (AGENTS.md,
# CLAUDE.md, git-ignored) are removed from the site after the build.

pkgdown::check_pkgdown()
pkgdown::build_site(preview = FALSE, install = TRUE, new_process = FALSE)
internal <- c("AGENTS", "CLAUDE")
gone <- file.path("site", c(paste0(internal, ".html"), paste0(internal, ".md")))
unlink(gone)
sm <- file.path("site", "sitemap.xml")
if (file.exists(sm)) writeLines(grep(paste(internal, collapse = "|"), readLines(sm), value = TRUE, invert = TRUE), sm)
llms <- file.path("site", "llms.txt")
if (file.exists(llms)) writeLines(grep(paste(internal, collapse = "|"), readLines(llms), value = TRUE, invert = TRUE), llms)
message("site built in site/; removed: ", paste(basename(gone), collapse = ", "))
