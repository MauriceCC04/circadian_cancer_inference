#!/usr/bin/env Rscript
# Query GDC STAR counts for all primary tumor and solid tissue normal samples.
# Output is genes x samples for one assay: tpm_unstrand (default) or unstranded (raw counts,
# the recipe that reproduces slides 6-9; see bulk_raw_counts/). Download requires internet/R packages.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L)) stop("Usage: Rscript fetch_tcga_cohort.R OUTPUT_TSV TCGA-BRCA|TCGA-COAD|TCGA-READ [tpm_unstrand|unstranded]")
if (!requireNamespace("TCGAbiolinks", quietly = TRUE) ||
    !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  stop("Install TCGAbiolinks and SummarizedExperiment with BiocManager::install().")
}

out <- args[[1]]
project <- args[[2]]
if (!project %in% c("TCGA-BRCA", "TCGA-COAD", "TCGA-READ")) stop("Unexpected TCGA project.")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
query_args <- list(project = project,
                   data.category = "Transcriptome Profiling",
                   data.type = "Gene Expression Quantification",
                   workflow.type = "STAR - Counts")
q <- do.call(TCGAbiolinks::GDCquery,
             c(query_args, list(sample.type = c("Primary Tumor", "Solid Tissue Normal"))))
# GDCdownload can take substantial space/time; it reuses cached files on reruns.
TCGAbiolinks::GDCdownload(q, directory = file.path(dirname(out), "GDCdata"),
                          method = "api", files.per.chunk = 25)
se <- TCGAbiolinks::GDCprepare(q, directory = file.path(dirname(out), "GDCdata"))
assays_available <- SummarizedExperiment::assayNames(se)
message("Available assays: ", paste(assays_available, collapse = ", "))
assay_name <- if (length(args) == 3L) args[[3]] else "tpm_unstrand"
if (!assay_name %in% c("tpm_unstrand", "unstranded")) stop("Assay must be tpm_unstrand or unstranded.")
if (!(assay_name %in% assays_available)) stop("Expected assay '", assay_name, "' missing; inspect GDC assay names.")
symbols <- SummarizedExperiment::rowData(se)$gene_name
if (is.null(symbols)) symbols <- SummarizedExperiment::rowData(se)$external_gene_name
if (is.null(symbols)) stop("Missing rowData gene_name/external_gene_name.")
symbols <- as.character(symbols)
script_flag <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[1]))) else "."
genes <- scan(file.path(script_dir, "slide_clock_genes.txt"), what = "", quiet = TRUE)
idx <- which(symbols %in% genes)
if (length(idx) != length(genes) || anyDuplicated(symbols[idx])) {
  stop("Clock gene absent or duplicated in GDC annotation; inspect rowData rather than choosing a row.")
}
tpm <- SummarizedExperiment::assay(se, assay_name)[idx, , drop = FALSE]
rownames(tpm) <- symbols[idx]
tpm <- tpm[genes, , drop = FALSE]
if (anyNA(tpm) || any(!is.finite(tpm)) || any(tpm < 0)) stop("Invalid expression values.")
if (anyDuplicated(colnames(tpm))) stop("GDC returned duplicate sample barcodes.")
write.table(data.frame(gene = genes, tpm, check.names = FALSE), file = out,
            quote = FALSE, sep = "\t", row.names = FALSE)
writeLines(c(paste("GDC download date:", Sys.Date()),
             paste("project:", project),
             paste("assay:", assay_name),
             paste("all barcodes:", paste(colnames(tpm), collapse = ",")),
             capture.output(sessionInfo())), paste0(out, ".provenance.txt"))
message("Saved ", length(genes), " genes and ", ncol(tpm), " sample columns to ", out)
