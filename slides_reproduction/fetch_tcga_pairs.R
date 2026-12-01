#!/usr/bin/env Rscript
# Query current GDC STAR TPM for TCGA patients with a normal RNA sample.
# Output is genes x samples, untransformed TPM. Download requires internet/R packages.
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(1L, 2L))) stop("Usage: Rscript fetch_tcga_pairs.R OUTPUT_TSV [TCGA-BRCA|TCGA-COAD|TCGA-READ]")
if (!requireNamespace("TCGAbiolinks", quietly = TRUE) ||
    !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  stop("Install TCGAbiolinks and SummarizedExperiment with BiocManager::install().")
}

out <- args[[1]]
project <- if (length(args) == 2L) args[[2]] else "TCGA-BRCA"
if (!project %in% c("TCGA-BRCA", "TCGA-COAD", "TCGA-READ")) stop("Unexpected TCGA project.")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
query_args <- list(project = project,
                   data.category = "Transcriptome Profiling",
                   data.type = "Gene Expression Quantification",
                   workflow.type = "STAR - Counts")
q_norm <- do.call(TCGAbiolinks::GDCquery,
                  c(query_args, list(sample.type = "Solid Tissue Normal")))
norm_files <- TCGAbiolinks::getResults(q_norm)
if (!"cases" %in% names(norm_files)) stop("GDC normal query lacks cases; inspect getResults().")
norm_barcodes <- unlist(strsplit(as.character(norm_files$cases), "[,; ]+"))
norm_barcodes <- norm_barcodes[grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", norm_barcodes)]
patients <- sort(unique(substr(norm_barcodes, 1, 12)))
if (length(patients) == 0L) stop("No normal-case TCGA barcodes found.")
message("Normal-case patient IDs: ", length(patients))

q <- do.call(TCGAbiolinks::GDCquery,
             c(query_args, list(sample.type = c("Primary Tumor", "Solid Tissue Normal"),
                                barcode = patients)))
# GDCdownload can take substantial space/time; it reuses cached files on reruns.
TCGAbiolinks::GDCdownload(q, directory = file.path(dirname(out), "GDCdata"),
                          method = "api", files.per.chunk = 25)
se <- TCGAbiolinks::GDCprepare(q, directory = file.path(dirname(out), "GDCdata"))
assays_available <- SummarizedExperiment::assayNames(se)
message("Available assays: ", paste(assays_available, collapse = ", "))
assay_name <- "tpm_unstrand"
if (!(assay_name %in% assays_available)) stop("Expected 'tpm_unstrand' missing; inspect GDC assay names.")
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
if (anyNA(tpm) || any(!is.finite(tpm)) || any(tpm < 0)) stop("Invalid TPM values.")
if (anyDuplicated(colnames(tpm))) stop("GDC returned duplicate sample barcodes.")
write.table(data.frame(gene = genes, tpm, check.names = FALSE), file = out,
            quote = FALSE, sep = "\t", row.names = FALSE)
writeLines(c(paste("GDC download date:", Sys.Date()),
             paste("project:", project),
             paste("assay:", assay_name),
             paste("all barcodes:", paste(colnames(tpm), collapse = ",")),
             capture.output(sessionInfo())), paste0(out, ".provenance.txt"))
message("Saved ", length(genes), " genes and ", ncol(tpm), " sample columns to ", out)
