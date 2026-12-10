# Helpers for data-raw/example_data_export.R, taken from the validation scripts' common.R at
# the validation scripts' helpers (the validation scripts are now in the analysis repository of the STAR Protocols paper).
# Sourced, not part of the package API.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) return(TRUE)
  args[i + 1]
}

# A table from .xlsx/.xls (readxl; sheet --meta-sheet, default the first) or a text table:
# tab-separated if the header line holds a tab (also for files named .csv), else commas for .csv
# and tabs otherwise.
read_table_file <- function(path, sheet = opt("meta-sheet", 1)) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Reading ", basename(path), " needs the readxl package (or save the sheet as TSV).")
    }
    if (grepl("^[0-9]+$", sheet)) sheet <- as.integer(sheet)
    return(as.data.frame(readxl::read_excel(path, sheet = sheet), check.names = FALSE))
  }
  header <- readLines(path, n = 1L, warn = FALSE)
  sep <- if (grepl("\t", header)) "\t" else if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
  utils::read.table(path, header = TRUE, sep = sep, quote = "\"", stringsAsFactors = FALSE,
                    check.names = FALSE, comment.char = "")
}

# Per-sample covariates from a separate table (--covariate-file, sheet --covariate-sheet), one
# row per sample. Its ID column is --covariate-id-col, else the column that matches the most

load_sigsemble <- function() {
  if (requireNamespace("sigsemble", quietly = TRUE)) {
    suppressPackageStartupMessages(library(sigsemble))
  } else {
    pkgload::load_all(".", quiet = TRUE)
  }
  asNamespace("sigsemble")
}

start_log <- function(out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out, "log.txt")
  logf <- function(...) {
    msg <- paste0(format(Sys.time(), "%H:%M:%S"), " ", ...)
    message(msg)
    cat(msg, "\n", file = log_file, append = TRUE, sep = "")
  }
  # errors also go to the log, so the log alone explains a failed run
  options(error = function() {
    logf("error: ", trimws(geterrmessage()))
    if (!interactive()) quit(status = 1, save = "no")
  })
  logf
}

is_counts_object <- function(x) {
  inherits(x, c("Seurat", "SummarizedExperiment", "DGEList", "matrix", "Matrix", "data.frame"))
}

# TRUE if the file starts with an RData header ("RDX2"/"RDX3"/"RDA..", gzip-, bzip2- or
# xz-compressed or not).
is_rdata_file <- function(path) {
  con <- gzfile(path, "rb")  # gzfile also reads bzip2/xz and uncompressed files
  on.exit(close(con))
  b <- readBin(con, "raw", 5L)
  grepl("^RD[ABX][0-9]", rawToChar(b[b != 0]))
}

# The object in --input: .rds; .rda/.RData (the one count-like object in it, or --object NAME);
# or a count table .tsv/.csv/.txt (genes x samples, gene IDs in the first column).
read_input <- function(input, object = opt("object")) {
  # .rda files written by saveRDS() (no RData header) are read as .rds
  if (grepl("\\.(rda|rdata)$", input, ignore.case = TRUE) && !is_rdata_file(input)) {
    message(basename(input), " is not an RData file; read with readRDS()")
    return(readRDS(input))
  }
  if (grepl("\\.(rda|rdata)$", input, ignore.case = TRUE)) {
    env <- new.env()
    nms <- load(input, envir = env)
    if (is.null(object)) {
      object <- Filter(function(n) is_counts_object(env[[n]]), nms)
      if (length(object) != 1) {
        stop(basename(input), " holds ", paste0(nms, " (", vapply(nms, function(n) class(env[[n]])[1], ""),
                                               ")", collapse = ", "), "; choose one with --object")
      }
    } else if (!object %in% nms) {
      stop("No object '", object, "' in ", basename(input), "; it holds ", paste(nms, collapse = ", "))
    }
    return(env[[object]])
  }
  if (grepl("\\.(tsv|csv|txt)(\\.gz)?$", input, ignore.case = TRUE)) return(read_table_file(input))
  readRDS(input)
}

# A data.frame of counts as a matrix: gene IDs from the first non-numeric column (else the row
# names), numeric columns as samples; other annotation columns are dropped.
counts_from_table <- function(df, logf = message) {
  num <- vapply(df, is.numeric, logical(1))
  chr <- which(!num)
  genes <- if (length(chr)) as.character(df[[chr[1]]]) else rownames(df)
  if (length(chr) > 1) logf("dropped non-numeric columns: ", paste(names(df)[chr[-1]], collapse = ", "))
  m <- as.matrix(df[, num, drop = FALSE])
  if (anyDuplicated(genes)) {
    logf(sum(duplicated(genes)), " duplicated gene IDs; their counts are summed")
    m <- rowsum(m, genes)
  } else {
    rownames(m) <- genes
  }
  m
}

# Metadata rows matched to the count columns. The ID column is --meta-id-col, else the row names
# or the column that matches the most count column names. Count columns without metadata are
# dropped (logged).
match_meta <- function(counts, meta, id_col = opt("meta-id-col"), logf = message) {
  if (is.null(id_col) && all(colnames(counts) %in% rownames(meta))) id_col <- ".rownames"
  cand <- c(list(.rownames = rownames(meta)), lapply(meta, as.character))
  if (is.null(id_col)) {
    hits <- vapply(cand, function(v) sum(colnames(counts) %in% v), numeric(1))
    id_col <- names(which.max(hits))
    if (max(hits) == 0) {
      stop("No metadata column matches the count column names (e.g. ",
           paste(utils::head(colnames(counts), 3), collapse = ", "), "); metadata columns and their ID formats: ",
           paste0(names(meta), " (", vapply(meta, function(v) paste(utils::head(unique(id_shape(v)), 2), collapse = "/"), ""),
                  ")", collapse = ", "), ". Set --meta-id-col or --colname-strip.")
    }
    if (id_col != ".rownames") logf("metadata matched to the counts by column '", id_col, "'")
  } else if (!id_col %in% names(cand)) {
    stop("No metadata column '", id_col, "'.")
  }
  ids <- cand[[id_col]]
  keep <- colnames(counts) %in% ids
  if (sum(keep) < 2) stop("Fewer than 2 count columns have metadata.")
  if (!all(keep)) logf("dropped ", sum(!keep), " of ", length(keep), " count columns without metadata")
  counts <- counts[, keep, drop = FALSE]
  meta <- meta[match(colnames(counts), ids), , drop = FALSE]
  rownames(meta) <- colnames(counts)
  list(counts = counts, meta = meta)
}

# Counts (genes x cells or samples) and metadata from a Seurat / SummarizedExperiment
# (incl. SingleCellExperiment) / edgeR DGEList object, or from a matrix or count table plus
# --meta (TSV, CSV or xlsx).
load_counts <- function(input, meta_path = NULL, logf = message) {
  obj <- read_input(input)
  meta <- NULL
  if (inherits(obj, "Seurat")) {
    counts <- tryCatch(SeuratObject::LayerData(obj, layer = "counts"),
                       error = function(e) {
                         obj <- SeuratObject::JoinLayers(obj)
                         SeuratObject::LayerData(obj, layer = "counts")
                       })
    meta <- obj@meta.data
  } else if (inherits(obj, "SummarizedExperiment")) {
    counts <- SummarizedExperiment::assay(obj, "counts")
    meta <- as.data.frame(SummarizedExperiment::colData(obj))
  } else if (inherits(obj, "DGEList")) {
    counts <- obj$counts
    meta <- obj$samples
  } else if (is.data.frame(obj)) {
    counts <- counts_from_table(obj, logf)
  } else {
    counts <- obj
  }
  rm(obj)
  if (!is.null(meta_path)) {
    meta <- read_table_file(meta_path)
  } else if (is.null(meta)) {
    stop("Matrix or table input needs --meta.")
  }
  # --meta-filter col=value[,col=value...]: only metadata rows with these values (e.g. one study of
  # a shared sheet whose sample names repeat across studies, and sex=male); case-insensitive
  mf <- opt("meta-filter")
  if (!is.null(mf)) {
    for (cond in strsplit(mf, ",", fixed = TRUE)[[1]]) {
      kv <- strsplit(cond, "=", fixed = TRUE)[[1]]
      if (length(kv) != 2 || !kv[1] %in% names(meta)) stop("--meta-filter needs col=value with a metadata column: ", cond)
      keep <- tolower(as.character(meta[[kv[1]]])) == tolower(kv[2])
      logf("--meta-filter ", cond, ": ", sum(keep, na.rm = TRUE), " of ", nrow(meta), " metadata rows")
      meta <- meta[which(keep), , drop = FALSE]
    }
  }
  counts <- map_gene_ids(counts, logf)
  # --colname-strip REGEX: removed from the count column names before matching the metadata,
  # e.g. "_S[0-9]+$" for Illumina sample-number suffixes (109583_S16 -> 109583)
  cstrip <- opt("colname-strip")
  if (!is.null(cstrip)) {
    colnames(counts) <- gsub(cstrip, "", colnames(counts))
    logf("--colname-strip ", cstrip, ": count columns now e.g. ", paste(utils::head(colnames(counts), 3), collapse = ", "))
  }
  d <- match_meta(counts, meta, logf = logf)
  # --sample-extract REGEX: the --sample-col values become the part matching REGEX, e.g.
  # "[0-9]+-[0-9]+" turns PID.01-00035..rep2 into 01-00035 (replicates pooled per patient)
  scol <- opt("sample-col")
  if (!is.null(scol) && scol %in% names(d$meta)) d$meta[[scol]] <- sample_extract(d$meta[[scol]], logf, scol)
  logf("loaded ", nrow(d$counts), " genes x ", ncol(d$counts), " cells")
  d
}

# --gene-map: Ensembl gene IDs (rows) to symbols. Either a TSV/CSV with the Ensembl ID in the
# first column and the symbol in the second, or the name of an org.*.eg.db package (e.g.
# org.Mm.eg.db). Version suffixes (.12) are dropped; rows without a symbol are dropped; counts of
# IDs with the same symbol are summed. All logged.
map_gene_ids <- function(counts, logf = message) {
  src <- opt("gene-map")
  if (is.null(src)) return(counts)
  ens <- sub("[.][0-9]+$", "", rownames(counts))
  if (file.exists(src)) {
    tab <- read_table_file(src)
    sym <- as.character(tab[[2]])[match(ens, sub("[.][0-9]+$", "", as.character(tab[[1]])))]
  } else {
    if (!requireNamespace(src, quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE)) {
      stop("--gene-map ", src, ": neither a file nor an installed annotation package (needs AnnotationDbi).")
    }
    sym <- unname(suppressMessages(AnnotationDbi::mapIds(get(src, envir = asNamespace(src)), keys = ens,
                                                         keytype = "ENSEMBL", column = "SYMBOL",
                                                         multiVals = "first")))
  }
  ok <- !is.na(sym) & nzchar(sym)
  logf("--gene-map ", basename(src), ": ", sum(ok), " of ", length(ok), " gene IDs mapped to symbols; ",
       sum(duplicated(sym[ok])), " duplicate symbols summed")
  m <- counts[ok, , drop = FALSE]
  if (anyDuplicated(sym[ok])) {
    m <- if (methods::is(m, "sparseMatrix")) Matrix::Matrix(rowsum(as.matrix(m), sym[ok]), sparse = TRUE) else rowsum(m, sym[ok])
  } else {
    rownames(m) <- sym[ok]
  }
  m
}

# Sample IDs reduced to the part matching --sample-extract (unchanged without the option, or
# where the pattern does not match).
sample_extract <- function(v, logf = message, what = "sample") {
  rx <- opt("sample-extract")
  v <- as.character(v)
  if (is.null(rx)) return(v)
  m <- regexpr(rx, v)
  before <- length(unique(v))
  v[m > 0] <- regmatches(v, m)
  logf("--sample-extract ", rx, ": ", before, " -> ", length(unique(v)), " values in ", what,
       if (any(m < 0)) paste0(" (", sum(m < 0), " unmatched, kept)") else "")
  v
}

# The shape of an ID with digits as 9 and letters as a/A (e.g. "PID.01-00035" -> "AAA.99-99999"):
# shows the format of sample IDs without the IDs themselves.
id_shape <- function(x) {
  x <- gsub("[0-9]", "9", as.character(x))
  x <- gsub("[a-z]", "a", x)
  gsub("[A-Z]", "A", x)
}


write_tsv <- function(x, out, file) {
  utils::write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
