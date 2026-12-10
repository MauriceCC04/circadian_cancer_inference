#!/usr/bin/env Rscript
# Library sizes and DESeq2-style size factors for the full TCGA cohorts, from the GDC files that
# fetch_tcga_cohort.R already cached (no new download if the cache is complete). Needed for the
# depth-normalised slide 7-9 checks: the clock-gene count files alone cannot be depth-normalised.
# Size factors: median of ratios to the per-gene geometric mean, over protein-coding genes with a
# nonzero count in every sample of the project (same rule as bulk_raw_counts/raw_count_check.py).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript fetch_tcga_libsizes.R OUTPUT_TSV TCGA-BRCA|TCGA-COAD|TCGA-READ")
out <- args[[1]]; project <- args[[2]]
if (!project %in% c("TCGA-BRCA", "TCGA-COAD", "TCGA-READ")) stop("Unexpected TCGA project.")
q <- TCGAbiolinks::GDCquery(project = project, data.category = "Transcriptome Profiling",
                            data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts",
                            sample.type = c("Primary Tumor", "Solid Tissue Normal"))
TCGAbiolinks::GDCdownload(q, directory = file.path(dirname(out), "GDCdata"), method = "api", files.per.chunk = 25)
se <- TCGAbiolinks::GDCprepare(q, directory = file.path(dirname(out), "GDCdata"))
rd <- SummarizedExperiment::rowData(se)
pc <- which(as.character(rd$gene_type) == "protein_coding")
x <- SummarizedExperiment::assay(se, "unstranded")[pc, , drop = FALSE]
lib <- colSums(x)
keep <- rowSums(x > 0) == ncol(x)
lg <- log(x[keep, , drop = FALSE])
sf <- exp(apply(lg - rowMeans(lg), 2, median))
write.table(data.frame(barcode = colnames(x), pc_library = lib, size_factor = sf,
                       genes_used_for_size_factor = sum(keep)),
            file = out, quote = FALSE, sep = "\t", row.names = FALSE)
writeLines(c(paste("date:", Sys.Date()), paste("project:", project), capture.output(sessionInfo())),
           paste0(out, ".provenance.txt"))
message("Saved library sizes for ", ncol(x), " samples to ", out)
