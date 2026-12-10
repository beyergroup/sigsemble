# LEGACY exporter: writes version 1 of the example data (Zenodo record 24374140: PDS DE tables and GSE146912 podocytes). Version 2
# (record 24590352) replaces the GSE146912 podocytes with GSE184652 podocyte nuclei, exported by
# validation/21_example_data_gse184652.R in the analysis repository of the STAR Protocols paper. Version 3 writes the DE
# tables again with the rows that have no p-value (left out below, see the last line of de_out), exported by
# validation/23_example_de_tables.R there (record 24712393). Those two scripts are the current recipe; this one is kept to
# document version 1.
#
# Example data for the vignette and the STAR Protocols workflow, exported on the lab workstation for deposit on
# Zenodo (public data only; the files are reviewed before the upload).
#
#   1. pds_de_tables.rds: the DE tables the PDS was derived from (a named list of data.frames:
#      gene, log2FoldChange, pvalue and, where the table has one, stat), values rounded to 6
#      significant digits. --exclude-de drops tables that are not public.
#   2. gse146912_podocytes.rds: podocytes of GSE146912 (Chung et al. 2020; scRNA-seq of mouse
#      glomeruli in several podocyte injury models), a list with `counts` (genes x cells, integer
#      dgCMatrix) and `meta` (cell, model, condition, sample); at most --max-per-sample cells per
#      sample. Labels matching --control (a regular expression, case-insensitive) become
#      "control"; the others are kept as they are. The mapping is logged; check it before upload.
#   3. MANIFEST.tsv: file, size, MD5 and description; README.txt; log.txt; sessionInfo.txt.
#
# Run on the lab workstation, from the sigsemble repository root:
#   Rscript data-raw/example_data_export.R \
#     --de <DElist .rda/.rds> [--exclude-de REGEX] [--replace "name=file.tsv,..."] \
#     --podocytes "btbr=<obj.rds>,cd2ap=<obj.rds>,nephr_d1=<obj.rds>" \
#     [--label-col gtypeDE] [--control "^(control|ctrl|wt|normal|healthy)$"] [--sample-col sample] \
#     [--max-per-sample 300] [--seed 1] [--out DIR]
# One object holding several models is split by its labels: "model=<obj.rds>@<label regex>", e.g.
#     --podocytes "btbr=<obj.rds>@^BTBR_,cd2ap=<obj.rds>@^CD2AP_" (the object is read once).
# or, with all studies in one list of Seurat objects (one element per study):
#     --podocyte-list <list .rda/.rds> --podocytes "btbr=<element name>,cd2ap=<element name>,..."
# --podocyte-list <file> --list-only prints the element names, classes and metadata columns, and stops.

source(file.path("data-raw", "export_helpers.R"))
args <- commandArgs(TRUE)
podo_list_file <- opt("podocyte-list")
if (!is.null(podo_list_file) && "--list-only" %in% args) {
  lst <- read_input(podo_list_file)
  cat("object: class ", paste(class(lst), collapse = "/"), ", length ", length(lst),
      ", names: ", if (is.null(names(lst))) "none" else "yes", "\n", sep = "")
  describe <- function(x) {
    md <- tryCatch(if (inherits(x, "Seurat")) x@meta.data else as.data.frame(SummarizedExperiment::colData(x)),
                   error = function(e) NULL)
    list(n = if (is.null(md)) "?" else nrow(md), md = md)
  }
  if (inherits(lst, c("Seurat", "SummarizedExperiment"))) {
    # one merged object: show the metadata columns and the values of the columns with few levels
    d <- describe(lst)
    cat(d$n, "cells; metadata columns:\n")
    for (cn in names(d$md)) {
      v <- d$md[[cn]]
      u <- unique(as.character(v))
      cat(sprintf("  %-24s %s\n", cn, if (length(u) <= 40) paste(utils::head(sort(u), 40), collapse = ", ")
                  else paste0(length(u), " distinct values")))
    }
  } else {
    nm <- if (is.null(names(lst))) as.character(seq_along(lst)) else names(lst)
    for (i in seq_along(lst)) {
      x <- lst[[i]]
      d <- describe(x)
      cat(sprintf("%-4d %-28s %-12s %6s cells  metadata: %s\n", i, nm[i], class(x)[1], d$n,
                  if (is.null(d$md)) "-" else paste(utils::head(names(d$md), 15), collapse = ",")))
    }
  }
  quit(save = "no")
}
de_file <- opt("de")
podo_spec <- opt("podocytes")
if (is.null(de_file) || is.null(podo_spec)) stop("--de and --podocytes are required.")
label_col <- opt("label-col", "gtypeDE")
control_re <- opt("control", "^(control|ctrl|wt|normal|healthy)$")
sample_col <- opt("sample-col", "sample")
max_per_sample <- as.integer(opt("max-per-sample", "300"))
seed <- as.integer(opt("seed", "1"))
out <- opt("out", file.path("data-raw", "output_local", paste0(format(Sys.Date()), "_example_data")))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
logf <- start_log(out)
load_sigsemble()
logf("example data export, sigsemble ", tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) "?"))

# ---- 1. DE tables ---------------------------------------------------------------------------
to_df <- function(x) {
  if (!isS4(x) && is.data.frame(x)) return(x)
  if (isS4(x) && !is.null(attr(x, "listData"))) {
    df <- as.data.frame(lapply(attr(x, "listData"), as.vector), stringsAsFactors = FALSE)
    rn <- attr(x, "rownames")
    if (!is.null(rn) && length(rn) == nrow(df)) rownames(df) <- make.unique(as.character(rn))
    return(df)
  }
  as.data.frame(x)
}
de_list <- read_input(de_file)
de_list <- lapply(de_list, to_df)
exclude <- opt("exclude-de")
if (!is.null(exclude)) {
  drop <- grepl(exclude, names(de_list))
  logf("excluding ", sum(drop), " DE tables: ", paste(names(de_list)[drop], collapse = ", "))
  de_list <- de_list[!drop]
}
# --replace "name=file.tsv,...": swap tables for re-derived versions (as in the paper repository's
# 05_test_signature_real.R); a name that is not in the list is added
replace <- opt("replace")
if (!is.null(replace)) {
  for (s in strsplit(strsplit(replace, ",")[[1]], "=")) {
    n <- trimws(s[1]); f <- trimws(s[2])
    if (!file.exists(f)) stop("--replace: no file ", f)
    logf(if (n %in% names(de_list)) "replacing " else "adding ", n, " with ", f)
    de_list[[n]] <- utils::read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
  }
}
de_out <-lapply(names(de_list), function(n) {
  d <- suppressWarnings(sigsemble::read_de(de_list[[n]]))
  x <- data.frame(gene = d$gene, log2FoldChange = signif(d$lfc, 6), pvalue = signif(d$pvalue, 6))
  if (!all(is.na(d$stat))) x$stat <- signif(d$stat, 6)
  # duplicated gene IDs: keep the first occurrence, as sigsemble does (match()), so results don't change
  dup <- duplicated(x$gene)
  if (any(dup)) logf(n, ": dropped ", sum(dup), " rows with duplicated gene IDs (first occurrence kept)")
  x <- x[!dup, , drop = FALSE]
  x[!is.na(x$gene) & !is.na(x$pvalue), , drop = FALSE]
})
names(de_out) <- names(de_list)
saveRDS(de_out, file.path(out, "pds_de_tables.rds"), compress = "xz")
logf("DE tables: ", length(de_out), " (", paste(names(de_out), collapse = ", "), ")")

# ---- 2. GSE146912 podocytes -----------------------------------------------------------------
specs <- strsplit(strsplit(podo_spec, ",")[[1]], "=")
set.seed(seed)
podo_list <- if (is.null(podo_list_file)) NULL else read_input(podo_list_file)
# counts and metadata of one Seurat / SummarizedExperiment object from the list
from_object <- function(obj) {
  if (inherits(obj, "Seurat")) {
    counts <- tryCatch(SeuratObject::LayerData(obj, layer = "counts"), error = function(e) {
      SeuratObject::LayerData(SeuratObject::JoinLayers(obj), layer = "counts")
    })
    list(counts = counts, meta = obj@meta.data[colnames(counts), , drop = FALSE])
  } else if (inherits(obj, "SummarizedExperiment")) {
    list(counts = SummarizedExperiment::assay(obj, "counts"), meta = as.data.frame(SummarizedExperiment::colData(obj)))
  } else stop("unsupported object class ", class(obj)[1])
}
loaded <- list()   # one object can serve several models (model=<file>@<label regex>)
parts <- lapply(specs, function(s) {
  model <- trimws(s[1]); path <- trimws(s[2])
  label_re <- NULL
  if (grepl("@", path, fixed = TRUE)) {
    label_re <- sub("^[^@]*@", "", path); path <- sub("@.*$", "", path)
  }
  if (is.null(loaded[[path]])) {
    loaded[[path]] <<- if (is.null(podo_list)) load_counts(path, logf = logf) else {
      # an element name, or its number for an unnamed list
      el <- if (path %in% names(podo_list)) path else if (grepl("^[0-9]+$", path)) as.integer(path) else
        stop("No element '", path, "' in the podocyte list; it holds ", paste(names(podo_list), collapse = ", "))
      from_object(podo_list[[el]])
    }
  }
  d <- loaded[[path]]
  meta <- d$meta
  for (col in c(label_col, sample_col)) if (!col %in% names(meta)) stop(model, ": no metadata column '", col, "'")
  if (!is.null(label_re)) {
    sel <- grepl(label_re, as.character(meta[[label_col]]))
    if (!any(sel)) stop(model, ": no cells with a label matching '", label_re, "'")
    logf(model, ": labels matching '", label_re, "': ", paste(sort(unique(as.character(meta[[label_col]][sel]))), collapse = ", "))
    d <- list(counts = d$counts[, sel, drop = FALSE], meta = meta[sel, , drop = FALSE])
    meta <- d$meta
  }
  cells <- colnames(d$counts)
  keep <- unlist(lapply(split(seq_along(cells), meta[[sample_col]]), function(i) {
    if (length(i) > max_per_sample) sample(i, max_per_sample) else i
  }))
  keep <- sort(keep)
  counts <- d$counts[, keep, drop = FALSE]
  if (!methods::is(counts, "dgCMatrix")) counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "CsparseMatrix")
  counts@x <- round(counts@x)
  colnames(counts) <- paste(model, colnames(counts), sep = "_")
  m <- data.frame(cell = colnames(counts), model = model,
                  condition = as.character(meta[[label_col]][keep]),
                  sample = paste(model, meta[[sample_col]][keep], sep = "_"), stringsAsFactors = FALSE)
  orig <- m$condition
  m$condition[grepl(control_re, orig, ignore.case = TRUE)] <- "control"
  logf(model, ": labels ", paste(unique(paste0(orig, " -> ", m$condition)), collapse = "; "))
  if (!"control" %in% m$condition) stop(model, ": no label matches --control '", control_re, "'")
  if (any(tapply(m$condition, m$sample, function(v) length(unique(v))) > 1))
    stop(model, ": some samples have more than one label")
  logf(model, ": ", ncol(counts), " cells, ", length(unique(m$sample)), " samples; conditions ",
       paste(names(table(m$condition)), table(m$condition), sep = "=", collapse = ", "))
  list(counts = counts, meta = m)
})
genes <- Reduce(union, lapply(parts, function(p) rownames(p$counts)))
pad <- function(m) {
  miss <- setdiff(genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(),
                                                         dims = c(length(miss), ncol(m)),
                                                         dimnames = list(miss, colnames(m))))
  m[genes, , drop = FALSE]
}
counts <- do.call(cbind, lapply(parts, function(p) pad(p$counts)))
meta <- do.call(rbind, lapply(parts, `[[`, "meta"))
stopifnot(identical(colnames(counts), meta$cell))
# genes without a count in any exported cell carry no information (the scores drop them anyway)
nz <- Matrix::rowSums(counts > 0) > 0
logf("dropped ", sum(!nz), " genes without counts; ", sum(nz), " kept")
counts <- counts[nz, , drop = FALSE]
saveRDS(list(counts = counts, meta = meta), file.path(out, "gse146912_podocytes.rds"), compress = "xz")
logf("GSE146912 podocytes: ", nrow(counts), " genes x ", ncol(counts), " cells")

# ---- 3. manifest -----------------------------------------------------------------------------
files <- c("pds_de_tables.rds", "gse146912_podocytes.rds")
man <- data.frame(file = files, bytes = file.size(file.path(out, files)),
                  md5 = unname(tools::md5sum(file.path(out, files))),
                  description = c(paste0("DE tables behind the PDS v3 (", length(de_out), " studies or models)"),
                                  paste0("GSE146912 podocytes, ", ncol(counts), " cells, ", length(parts), " models")))
write_tsv(man, out, "MANIFEST.tsv")
writeLines(c(
  "Example data for the sigsemble package (https://github.com/beyergroup/sigsemble).",
  "pds_de_tables.rds: differential-expression tables of the podocyte injury studies from which the",
  "  podocyte damage signature (PDS) of Padvitski et al., Cell Genomics 2026, was derived, in the",
  "  version of the updated PDS v3 (sigsemble: get_signature(\"PDS\", version = \"v3\")).",
  "gse146912_podocytes.rds: podocytes from GEO GSE146912 (Chung et al., JASN 2020), raw counts and",
  "  cell metadata (model, condition, sample).",
  "Read with readRDS(); see MANIFEST.tsv for checksums."), file.path(out, "README.txt"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))
print(man, row.names = FALSE)
logf("done; outputs in ", out)
