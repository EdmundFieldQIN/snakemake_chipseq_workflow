suppressMessages(library(DiffBind))
suppressMessages(library(getopt))
suppressMessages(library(dplyr))

spec <- matrix(c(
  "samplesheet", "s", 1, "character", "Path to DiffBind sampleSheet CSV",
  "gtf",         "g", 1, "character", "Path to gtf file",
  "outdir",      "o", 1, "character", "Output directory",
  "prefix",      "p", 1, "character", "Output file prefix",
  "control",     "c", 1, "character", "Control condition name",
  "treatment",   "t", 1, "character", "Treatment condition name",
  "help",        "h", 0, "logical",   "Show help"
), byrow = TRUE, ncol = 5)

opt <- getopt(spec)

if (!is.null(opt$help) ||
    is.null(opt$samplesheet) ||
    is.null(opt$gtf) ||
    is.null(opt$outdir) ||
    is.null(opt$prefix) ||
    is.null(opt$control) ||
    is.null(opt$treatment)) {

  cat("
Usage:
  Rscript diffbind_v3.R \\
    --samplesheet <sampleSheet.csv> \\
    --gtf <gtf> \\
    --outdir <output_dir> \\
    --prefix <prefix> \\
    --control <ControlName> \\
    --treatment <TreatmentName>
")
  q(status = 1)
}

samplesheet <- opt$samplesheet
gtf         <- opt$gtf
outdir      <- opt$outdir
prefix      <- opt$prefix
control     <- opt$control
treatment   <- opt$treatment

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cat(">>> Loading sample sheet:", samplesheet, "\n")
sampleSheet <- read.csv(samplesheet, stringsAsFactors = FALSE)
sampleSheet <- sampleSheet %>%
  filter(Condition %in% c(control, treatment))

ChIP <- dba(sampleSheet = sampleSheet)

# QC plot
pdf(file.path(outdir, paste0(prefix, "_cor_origin.pdf")), 8, 8)
plot(ChIP)
dev.off()

# Count
ChIP <- dba.count(ChIP, bUseSummarizeOverlaps = TRUE)

pdf(file.path(outdir, paste0(prefix, "_cor_counted.pdf")), 8, 8)
plot(ChIP)
dev.off()

# Normalize
ChIP <- dba.normalize(ChIP, normalize = DBA_NORM_TMM)

pdf(file.path(outdir, paste0(prefix, "_cor_normalized.pdf")), 8, 8)
plot(ChIP)
dev.off()

# Differential analysis
cat(">>> Differential analysis:", treatment, "vs", control, "\n")

ChIP <- dba.contrast(
  ChIP,
  design   = "~Condition",
  contrast = c("Condition", treatment, control)
)

ChIP <- dba.analyze(ChIP)
dba.show(ChIP, bContrasts = TRUE)

# Visualizations
pdf(file.path(outdir, paste0(prefix, "_PCA_all.pdf")), 8, 8)
dba.plotPCA(ChIP, attributes = DBA_CONDITION, label = DBA_ID)
dev.off()

pdf(file.path(outdir, paste0(prefix, "_PCA_diff.pdf")), 8, 8)
dba.plotPCA(ChIP, attributes = DBA_CONDITION, label = DBA_ID, contrast = 1)
dev.off()

pdf(file.path(outdir, paste0(prefix, "_Volcano.pdf")), 8, 8)
dba.plotVolcano(ChIP, contrast = 1)
dev.off()

pdf(file.path(outdir, paste0(prefix, "_Heatmap.pdf")), 8, 8)
dba.plotHeatmap(
  ChIP,
  contrast = 1,
  correlations = FALSE,
  maxSites = 10000,
  score = DBA_SCORE_NORMALIZED
)
dev.off()

# Save RDS
saveRDS(ChIP, file = file.path(outdir, paste0(prefix, "_DiffBind.rds")))

# Export differential peaks
diffPeaks <- dba.report(ChIP) %>%
  data.frame() %>%
  mutate(type = case_when(
    Fold >= 1 & FDR < 0.05 ~ "sigUp",
    Fold <= -1 & FDR < 0.05 ~ "sigDown",
    TRUE ~ "nonSig"
  ))

table(diffPeaks$type)

write.csv(
  diffPeaks,
  file = file.path(outdir, paste0(prefix, "_diffbind_peak_diffAll.csv")),
  row.names = FALSE,
  quote = FALSE
)

# Annotation with ChIPseeker
suppressMessages(library(ChIPseeker))
suppressMessages(library(txdbmaker))

txdb <- txdbmaker::makeTxDbFromGFF(file = gtf, format = "gtf")

alldiffPeaks <- diffPeaks %>%
  GenomicRanges::makeGRangesFromDataFrame(
    seqnames.field = "seqnames",
    start.field = "start",
    end.field = "end",
    keep.extra.columns = TRUE
  )

peakAnno_all <- annotatePeak(alldiffPeaks, tssRegion = c(-3000, 3000),
                             TxDb = txdb)
peakAnno_all_df <- as.data.frame(peakAnno_all)
write.csv(peakAnno_all_df,
          file.path(outdir, paste0(prefix, '_diffbind_allPeak_anno.csv')),
          row.names = FALSE)

pdf(file.path(outdir, paste0(prefix, "_diffbind_allPeak_anno_barplot.pdf")), width = 6, height = 4)
plotAnnoBar(peakAnno_all)
dev.off()

# Significant peak annotation
sigdiff <- diffPeaks %>%
  dplyr::filter(type != "nonSig") %>%
  GenomicRanges::makeGRangesFromDataFrame(
    seqnames.field = "seqnames",
    start.field = "start",
    end.field = "end",
    keep.extra.columns = TRUE
  )

peakAnno <- annotatePeak(sigdiff, tssRegion = c(-3000, 3000),
                         TxDb = txdb)
peakAnno_df <- as.data.frame(peakAnno)
write.csv(peakAnno_df,
          file.path(outdir, paste0(prefix, '_diffbind_sigPeak_anno.csv')),
          row.names = FALSE)

pdf(file.path(outdir, paste0(prefix, "_diffbind_sigPeak_anno_barplot.pdf")), width = 6, height = 4)
plotAnnoBar(peakAnno)
dev.off()

# Export BED files for sigUp, sigDown, nonSig
types <- c("sigUp", "sigDown", "nonSig")
for (t in types) {
  tmp <- diffPeaks %>%
    dplyr::filter(type == t) %>%
    dplyr::select(seqnames, start, end)
  write.table(tmp,
              file = file.path(outdir, paste0(prefix, "_", t, ".bed")),
              quote = FALSE, col.names = FALSE, row.names = FALSE, sep = "\t")
}

cat(">>> DiffBind analysis finished successfully.\n")
