# Run the official CHIRAL (naef-lab/CHIRAL, Pkg/CHIRAL/R/CHIRAL.R, base R only) on one matrix.
# Usage: Rscript chiral_phases.R CHIRAL.R matrix.tsv genes.txt seed out.tsv
#   matrix.tsv: genes on rows (first column = gene symbol), samples on columns, log expression
#   genes.txt:  one gene symbol per line (CHIRAL's `clockgenes`)
# Writes sample, phi (radians, [0, 2pi)) and CHIRAL's iteration count. CHIRAL is run with its
# defaults (500 iterations, two-state model, mean centring), as in the package README.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
source(args[1])
E <- as.matrix(read.delim(args[2], row.names = 1, check.names = FALSE))
genes <- readLines(args[3])
set.seed(as.integer(args[4]))
out <- CHIRAL(E, clockgenes = genes, pbar = FALSE)
if (is.null(out$phi)) stop("CHIRAL returned no phases (it stops early on a numerical failure)")
keep <- colnames(E)[colSums(is.na(E)) == 0]
write.table(data.frame(sample = keep, phi = out$phi %% (2 * pi), iter = out$iter),
            args[5], sep = "\t", quote = FALSE, row.names = FALSE)
