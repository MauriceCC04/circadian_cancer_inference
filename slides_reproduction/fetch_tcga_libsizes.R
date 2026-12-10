#!/usr/bin/env Rscript
# Library sizes and DESeq2-style size factors for the full TCGA cohorts (depth-normalised checks of
# slides 7-9). Reads the GDC STAR files that fetch_tcga_cohort.R cached under data/full/GDCdata;
# GDCdownload only fetches files missing from that cache.
#
# Cohorts: BRCA, and CRC = COAD + READ pooled (slide 8 pools them), so CRC size factors share one
# reference. Size factor = median over genes of count / per-gene geometric mean, using protein-coding
# genes with a nonzero count in every sample of the cohort (rule of bulk_raw_counts/raw_count_check.py).
#
# Usage, from slides_reproduction/:  Rscript fetch_tcga_libsizes.R data/full
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript fetch_tcga_libsizes.R OUTPUT_DIR (e.g. data/full)")
outdir <- args[[1]]
cache <- file.path(outdir, "GDCdata")
for (p in c("TCGAbiolinks", "SummarizedExperiment")) if (!requireNamespace(p, quietly = TRUE)) stop("Install ", p)

pc_counts <- function(project) {
  q <- TCGAbiolinks::GDCquery(project = project, data.category = "Transcriptome Profiling",
                              data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts",
                              sample.type = c("Primary Tumor", "Solid Tissue Normal"))
  TCGAbiolinks::GDCdownload(q, directory = cache, method = "api", files.per.chunk = 25)
  se <- TCGAbiolinks::GDCprepare(q, directory = cache)
  gt <- as.character(SummarizedExperiment::rowData(se)$gene_type)
  if (!length(gt)) stop("rowData has no gene_type column")
  x <- SummarizedExperiment::assay(se, "unstranded")[gt == "protein_coding", , drop = FALSE]
  message(project, ": ", nrow(x), " protein-coding genes x ", ncol(x), " samples")
  x
}

write_cohort <- function(name, x) {
  if (anyDuplicated(colnames(x))) stop("duplicate barcodes in ", name)
  keep <- rowSums(x > 0) == ncol(x)
  lg <- log(x[keep, , drop = FALSE])
  sf <- exp(apply(lg - rowMeans(lg), 2, median))
  out <- file.path(outdir, paste0(name, "_libsizes.tsv"))
  write.table(data.frame(barcode = colnames(x), pc_library = colSums(x), size_factor = sf,
                         genes_used_for_size_factor = sum(keep), cohort = name),
              out, quote = FALSE, sep = "\t", row.names = FALSE)
  writeLines(c(paste("date:", Sys.Date()), paste("cohort:", name),
               paste("samples:", ncol(x)), paste("genes used for size factors:", sum(keep)),
               capture.output(sessionInfo())), paste0(out, ".provenance.txt"))
  message("Saved ", out)
}

write_cohort("brca", pc_counts("TCGA-BRCA"))
coad <- pc_counts("TCGA-COAD"); read <- pc_counts("TCGA-READ")
common <- intersect(rownames(coad), rownames(read))
write_cohort("crc", cbind(coad[common, , drop = FALSE], read[common, , drop = FALSE]))
