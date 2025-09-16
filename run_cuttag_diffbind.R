#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DiffBind)
  library(ggplot2)
})

# =========================
# Default arguments
# =========================
args <- list(
  samples      = "sample_meta.txt",   # Input: 5 columns (bam  group  protein  peak_type  rep), no header
  comparisons  = "comparison.txt",    # Input: Ctrl\tCase, no header
  peaks_dir    = "5.peaks",           # Peak files: <group>_<protein>_<rep>_peaks.<ext>
  bams_dir     = "2.bam",             # BAM files directory
  minOverlap   = 2,
  summits      = -1,
  score        = "DBA_SCORE_TMM_READS_EFFECTIVE",
  bUseSummarizeOverlaps = TRUE,
  design_formula = "~ Condition",
  fdr_cutoff   = 0.05,
  lfc_cutoff   = 0,
  disp         = 0.1,                 # edgeR dispersion when no replicates
  threads      = max(1, parallel::detectCores()-1),
  outdir       = "diffbind_out",
  # —— Optional: ChIPseeker annotation ——
  do_annot     = FALSE,
  genome       = "mm10",
  txdb_pkg     = "TxDb.Mmusculus.UCSC.mm10.knownGene",
  orgdb_pkg    = "org.Mm.eg.db"
)

# =========================
# Utility functions
# =========================
msg <- function(...) cat(sprintf(...), "\n")

.trim_slash <- function(p) ifelse(nzchar(p), sub("/+$","", p), p)

# =========================
# Argument parsing
# =========================
argv <- commandArgs(trailingOnly = TRUE)

.type_map <- list(
  minOverlap = "integer", threads = "integer", summits = "integer",
  fdr_cutoff = "numeric", lfc_cutoff = "numeric", disp = "numeric",
  do_annot = "logical", bUseSummarizeOverlaps = "logical"
)

.strip_quotes <- function(x) sub('^["\\\']?(.*?)[\"\\\']?$', '\\1', x)
.to_logical <- function(x) {
  x <- tolower(trimws(as.character(x)))
  if (x %in% c("true","t","1","yes","y","on"))  return(TRUE)
  if (x %in% c("false","f","0","no","n","off")) return(FALSE)
  if (x %in% c("na","nan")) return(NA)
  stop(sprintf("Cannot coerce to logical: %s", x))
}
.to_integer <- function(x) ifelse(x %in% c("","na","NA"), NA_integer_, as.integer(x))
.to_numeric <- function(x) ifelse(x %in% c("","na","NA"), NA_real_, as.numeric(x))

.coerce_by_type <- function(val, key) {
  if (identical(val, "") || is.na(val)) return(NULL)
  val <- .strip_quotes(val)
  tp <- .type_map[[key]]
  if (is.null(tp)) return(val)
  switch(tp,
    logical = .to_logical(val),
    integer = .to_integer(val),
    numeric = .to_numeric(val),
    val
  )
}

if (length(argv)) {
  for (kv in argv) {
    if (!grepl("=", kv)) next
    k <- sub("=.*", "", kv)
    v <- sub(".*=", "", kv)
    if (!(k %in% names(args))) {
      message(sprintf("⚠️ Ignored unknown argument: %s", k))
      next
    }
    newv <- tryCatch(.coerce_by_type(v, k), error = function(e) {
      stop(sprintf("Failed to parse %s: %s", k, e$message))
    })
    if (!is.null(newv)) args[[k]] <- newv
  }
}

args$bams_dir  <- .trim_slash(args$bams_dir)
args$peaks_dir <- .trim_slash(args$peaks_dir)
args$outdir    <- .trim_slash(args$outdir)

# =========================
# Output directories
# =========================
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
subdirs <- file.path(args$outdir, c("diff","plots","meta","counts","sig_bed","annot"))
invisible(lapply(subdirs, dir.create, showWarnings = FALSE, recursive = TRUE))

# =========================
# Main pipeline
# =========================
source("pipeline_core.R")  # Main logic is implemented in pipeline_core.R

# Save session info for reproducibility
capture.output(sessionInfo(),
               file = file.path(args$outdir, "sessionInfo.txt"))

msg("\nDone. Results are saved in: %s\n- diff/: differential results\n- counts/: count matrices\n- plots/: MA/volcano plots\n- annot/: optional ChIPseeker annotation", args$outdir)