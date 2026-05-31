#!/usr/bin/env Rscript

suppressMessages({
  library(getopt)
  library(data.table)
})

spec <- matrix(c(
  "samples",       "s", 1, "character",
  "bam_dir",       "b", 1, "character",
  "bam_suffix",    NA,  1, "character",
  "peak_dir",      "p", 1, "character",
  "peak_suffix",   NA,  1, "character",
  "input_bam",     "i", 1, "character",
  "ignore_input",  NA,  1, "character",
  "peak_caller",   NA,  1, "character",
  "output",        "o", 1, "character",
  "help",          "h", 0, "logical"
), byrow = TRUE, ncol = 4)

opt <- getopt(spec)

if (!is.null(opt$help)) {
  cat("
Usage:
  Rscript make_DiffBind_sampleSheet.R [options]

Required:
  -s, --samples        samples.txt (NO header; columns: group sample)
  -b, --bam_dir        BAM file directory
  -p, --peak_dir       Peak file directory
      --peak_suffix    Peak file suffix (e.g. _peaks.narrowPeak)

Optional:
      --bam_suffix     BAM file suffix [default: .bam]
  -i, --input_bam      Input/control BAM file
      --ignore_input   Regex to ignore input/control rows
      --peak_caller    Peak caller name [default: macs]
  -o, --output         Output sampleSheet CSV
")
  q(status = 0)
}

if (is.null(opt$bam_suffix))   opt$bam_suffix  <- ".bam"
if (is.null(opt$peak_caller))  opt$peak_caller <- "macs"
if (is.null(opt$output))       opt$output      <- "DiffBind_sampleSheet.csv"

required <- c("samples", "bam_dir", "peak_dir", "peak_suffix")
missing <- required[!required %in% names(opt) | sapply(opt[required], is.null)]
if (length(missing) > 0) {
  stop("Missing required arguments: ", paste(missing, collapse = ", "))
}

samples <- fread(
  opt$samples,
  header = FALSE,
  col.names = c("group", "sample")
)

if (ncol(samples) < 2) {
  stop("samples.txt must contain at least two columns: group and sample")
}

samples <- samples[, .(group, sample)]

if (!is.null(opt$ignore_input)) {
  pattern <- opt$ignore_input
  samples <- samples[
    !grepl(pattern, group,  ignore.case = TRUE) &
    !grepl(pattern, sample, ignore.case = TRUE)
  ]
  if (nrow(samples) == 0) {
    stop("No samples left after applying --ignore_input filter")
  }
}

samples[, SampleID := sample]
samples[, Condition := group]
samples[, Replicate := seq_len(.N), by = group]

samples[, bamReads :=
          file.path(opt$bam_dir, paste0(sample, opt$bam_suffix))]

samples[, Peaks :=
          file.path(opt$peak_dir, paste0(sample, opt$peak_suffix))]

if (!is.null(opt$input_bam)) {
  control_base <- basename(opt$input_bam)
  control_id   <- sub(paste0(opt$bam_suffix, "$"), "", control_base)
  samples[, ControlID := control_id]
  samples[, bamControl := opt$input_bam]
}

samples[, PeakCaller := opt$peak_caller]

# Check files exist (relative to working directory)
missing_bam   <- samples[!file.exists(bamReads), bamReads]
missing_peaks <- samples[!file.exists(Peaks), Peaks]
if (length(missing_bam) > 0) {
  stop("Missing BAM files:\n", paste(missing_bam, collapse = "\n"))
}
if (length(missing_peaks) > 0) {
  stop("Missing peak files:\n", paste(missing_peaks, collapse = "\n"))
}

fwrite(samples, file = opt$output, sep = ",", quote = FALSE)
message("DiffBind sampleSheet generated: ", opt$output)
