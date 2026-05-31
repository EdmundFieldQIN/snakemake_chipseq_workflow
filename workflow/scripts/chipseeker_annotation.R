suppressMessages(suppressWarnings(library(tidyverse)))
suppressMessages(suppressWarnings(library(ChIPseeker)))
suppressMessages(suppressWarnings(library(GenomicFeatures)))
suppressMessages(suppressWarnings(library(getopt)))

spec <- matrix(c(
  'help',   'h', 0, 'logical',   'Help Document',
  'gtf',    'g', 1, 'character', 'Input gtf file path',
  'peak',   'p', 1, 'character', 'Input peak file (narrowPeak)',
  'name',   'n', 1, 'character', 'Sample name',
  'outdir', 'o', 1, 'character', 'Output directory'
), byrow = TRUE, ncol = 5)
opt <- getopt(spec)

if (!is.null(opt$help) | is.null(opt$gtf) | is.null(opt$peak)) {
  cat('Rscript Chipseeker_annotation.R --gtf gene.gtf --peak peaks.narrowPeak --name Sample --outdir ChIPseeker\n')
  q(status = 1)
}
if (is.null(opt$outdir)) { opt$outdir <- "ChIPseeker" }
if (is.null(opt$name))   { opt$name <- "Sample" }
if (!file.exists(opt$outdir)) { dir.create(opt$outdir, recursive = TRUE) }

txdb <- GenomicFeatures::makeTxDbFromGFF(opt$gtf, format = "gtf")
peaks <- readPeakFile(opt$peak)

peakAnno <- annotatePeak(
  peaks,
  tssRegion = c(-2000, 50),
  TxDb = txdb,
  level = "gene",
  flankDistance = 5000,
  genomicAnnotationPriority = c("Promoter", "5UTR", "3UTR", "Exon", "Intron", "Downstream", "Intergenic")
)

peakAnno_df <- as_tibble(peakAnno)
write.table(peakAnno_df,
            file = paste0(opt$outdir, "/", opt$name, "_ChIPseeker_annotation.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

pdf(file = paste0(opt$outdir, "/", opt$name, "_Pie_ChIPseeker_annotation.pdf"), width = 8, height = 6)
plotAnnoPie(peakAnno)
dev.off()

pdf(file = paste0(opt$outdir, "/", opt$name, "_Bar_ChIPseeker_annotation.pdf"), width = 8, height = 6)
plotAnnoBar(peakAnno)
dev.off()

pdf(file = paste0(opt$outdir, "/", opt$name, "_ChIPseeker_distribution.pdf"), width = 8, height = 6)
plotDistToTSS(peakAnno, title = "Distribution of transcription factor-binding loci\nrelative to TSS")
dev.off()
