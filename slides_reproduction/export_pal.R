#!/usr/bin/env Rscript
# Inspect an original Seurat RDS, or export selected cells with full RNA library size.
args <- commandArgs(trailingOnly = TRUE)
help <- paste(
  "Usage:",
  "  Rscript export_pal.R inspect OBJECT.rds",
  "  Rscript export_pal.R export OBJECT.rds OUTPUT.tsv.gz DONOR_COL|- SAMPLE_COL CELLTYPE_COL normal|malignant",
  "    [--donor-map verified_sample_to_donor.tsv] [--keep-col COLUMN --keep-value VALUE] [--type-label LABEL] [--genes PANEL.txt]",
  sep = "\n")
if (length(args) < 2L || !args[1] %in% c("inspect", "export")) stop(help)
if (!requireNamespace("Seurat", quietly = TRUE) || !requireNamespace("Matrix", quietly = TRUE)) {
  stop("Install Seurat and Matrix in R.")
}
obj <- readRDS(args[2])
if (!inherits(obj, "Seurat")) stop("Expected one Seurat object; inspect RDS list separately.")
# The published Pal objects were saved by Seurat 3. Current Seurat class
# definitions include slots (such as 'images') absent from those saved RDS
# files; even ncol(obj) fails until the object is migrated. Only the in-memory
# copy is updated, leaving the downloaded RDS unchanged.
obj <- tryCatch(
  SeuratObject::UpdateSeuratObject(obj),
  error = function(e) stop("Could not update legacy Seurat object: ",
                           conditionMessage(e), call. = FALSE)
)
metadata <- obj@meta.data
if (args[1] == "inspect") {
  cat("Cells:", ncol(obj), "\n")
  cat("Assays:", paste(names(obj@assays), collapse = ", "), "\n")
  cat("Metadata columns:\n")
  print(names(metadata))
  cat("First rows (metadata only):\n")
  print(utils::head(metadata[, seq_len(min(ncol(metadata), 10L)), drop = FALSE], 3))
  for (nm in names(metadata)) {
    if (is.character(metadata[[nm]]) || is.factor(metadata[[nm]])) {
      if (length(unique(metadata[[nm]])) <= 100L)
        cat("Values for", nm, ":", paste(unique(metadata[[nm]]), collapse = ", "), "\n")
    }
  }
  quit(save = "no")
}
if (length(args) < 7L) stop(help)
out <- args[3]
donor_col <- args[4]; sample_col <- args[5]; type_col <- args[6]; group <- args[7]
if (!group %in% c("normal", "malignant")) stop("Group must be 'normal' or 'malignant'.")
needed <- c(if (donor_col != "-") donor_col, sample_col, type_col)
if (!all(needed %in% names(metadata))) stop("Metadata fields missing: ", paste(setdiff(needed, names(metadata)), collapse = ", "))
extra <- args[-seq_len(7L)]
if (length(extra) %% 2L != 0L) stop(help)
options <- if (length(extra)) stats::setNames(extra[seq(2L, length(extra), by = 2L)],
                                               extra[seq(1L, length(extra), by = 2L)]) else character()
if (anyDuplicated(names(options)) ||
    !all(names(options) %in% c("--keep-col", "--keep-value", "--type-label", "--donor-map", "--genes"))) stop(help)
if (xor("--keep-col" %in% names(options), "--keep-value" %in% names(options))) stop("Provide both --keep-col and --keep-value.")
if ("--keep-col" %in% names(options)) {
  if (!options[["--keep-col"]] %in% names(metadata)) stop("Filter column not found.")
  metadata <- metadata[!is.na(metadata[[options[["--keep-col"]]]]) &
                         as.character(metadata[[options[["--keep-col"]]]]) == options[["--keep-value"]], , drop = FALSE]
}
if (!nrow(metadata)) stop("No selected cells.")
if (donor_col == "-") {
  if (!"--donor-map" %in% names(options)) stop("No donor metadata column: provide a verified --donor-map TSV.")
  mapping <- read.delim(options[["--donor-map"]], colClasses = "character", check.names = FALSE)
  if (!all(c("sample_id", "donor_id") %in% names(mapping)) ||
      anyDuplicated(mapping$sample_id) || anyNA(mapping$donor_id) ||
      any(mapping$donor_id == "")) stop("Donor map must have unique sample_id and nonempty donor_id.")
  metadata$verified_donor_id <- mapping$donor_id[match(as.character(metadata[[sample_col]]), mapping$sample_id)]
  if (anyNA(metadata$verified_donor_id)) stop("Missing sample IDs in donor map; verify against source patient manifest.")
  donor_col <- "verified_donor_id"
} else if ("--donor-map" %in% names(options)) {
  stop("Use either a donor metadata column or --donor-map, not both.")
}
if (!"RNA" %in% names(obj@assays)) stop("No RNA assay; verify counts provenance.")
counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
script_flag <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[1]))) else "."
genes_path <- if ("--genes" %in% names(options)) options[["--genes"]] else
  file.path(script_dir, "slide_clock_genes.txt")
genes <- scan(genes_path, what = "", quiet = TRUE)
if (length(genes) < 3L || anyDuplicated(genes)) stop("Invalid gene panel: ", genes_path)
if (!all(genes %in% rownames(counts)) || anyDuplicated(rownames(counts)[match(genes, rownames(counts))])) {
  stop("Some panel genes are not measured; inspect feature names before exporting: ",
       paste(setdiff(genes, rownames(counts)), collapse = ", "))
}
cells <- rownames(metadata)
if (!all(cells %in% colnames(counts))) stop("Metadata cell IDs not found in RNA counts.")
if (anyNA(metadata[[donor_col]]) || anyNA(metadata[[sample_col]]) ||
    any(as.character(metadata[[donor_col]]) == "") || any(as.character(metadata[[sample_col]]) == "")) {
  stop("Missing donor or sample IDs.")
}
if (anyNA(metadata[[type_col]])) stop("Missing cell type annotations.")
lib <- Matrix::colSums(counts[, cells, drop = FALSE])
if (any(lib <= 0)) stop("Found zero full-transcriptome library size.")
id <- paste(as.character(metadata[[sample_col]]), cells, sep = "::")
if (anyDuplicated(id)) stop("Duplicate cell IDs within export.")
typ <- if ("--type-label" %in% names(options)) rep(options[["--type-label"]], length(cells)) else as.character(metadata[[type_col]])
result <- data.frame(cell_id = id, donor_id = as.character(metadata[[donor_col]]),
                     sample_id = as.character(metadata[[sample_col]]), group = group,
                     cell_type = typ, library_size = as.numeric(lib),
                     t(as.matrix(counts[genes, cells, drop = FALSE])),
                     check.names = FALSE)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
# A top-level on.exit() does not close a connection at the end of Rscript.
# Finish the gzip stream before replacing the output or claiming success.
write_gzip_table <- function(data, path) {
  tmp <- tempfile(pattern = paste0(".", basename(path), "."),
                  tmpdir = dirname(path), fileext = ".gz")
  on.exit(unlink(tmp), add = TRUE)
  con <- gzfile(tmp, "wt")
  tryCatch(
    utils::write.table(data, con, quote = FALSE, sep = "\t", row.names = FALSE),
    finally = close(con)
  )
  if (!file.rename(tmp, path)) stop("Unable to replace output file: ", path)
}
write_gzip_table(result, out)
message("Exported ", nrow(result), " selected cells, ", length(unique(result$donor_id)),
        " donors and ", length(unique(result$sample_id)), " samples to ", out)
