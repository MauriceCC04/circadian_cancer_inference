# TimeMachine (Huang & Braun, 2023; https://github.com/pepperhuang/TimeMachine, commit 122d095d) run through
# its official TimeStampFns.R, with donor-level folds supplied by the caller. Used by independent.py.
#
#   Rscript timemachine.R fit     <timemachine_dir> <train_expr.tsv> <train_meta.tsv> <kind> <alphas|fixed> <s|tune> <out.rds> <seed>
#   Rscript timemachine.R predict <timemachine_dir> <fit.rds> <test_expr.tsv> <batches.tsv> <out.tsv>
#
# expr files: genes x samples, log2 expression, first column = gene symbol.
# train_meta: columns sample, donor, hours, foldid (foldid = donor-level fold, 1..k).
# kind: "ratio" (pairwise log2 differences of the 37 genes) or "zscore" (each sample centred and scaled over
#   the 37 genes). Both are computed on each sample alone, as in Figure1.R lines 111-135.
# alphas: comma-separated grid; with s = "tune" each alpha is fitted with cv.glmnet on the given folds and the
#   (alpha, lambda.min) pair with the lowest cross-validated error is kept (glmnet's own criterion).
#   With s numeric and one alpha, the fit is the paper's fixed setting (no tuning).
# predict: every batch (column "batch" of batches.tsv) is transformed and predicted on its own, so a sample's
#   prediction can be compared when it is scored alone, with the whole target cohort, or with a subset.

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
tm_dir <- args[2]
source(file.path(tm_dir, "TimeStampFns.R"))
suppressMessages(library(glmnet))

read_expr <- function(path) {
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(d[, -1, drop = FALSE])
  rownames(m) <- d[[1]]
  storage.mode(m) <- "double"
  m
}

# Per-sample features, exactly as Figure1.R; written so that a one-sample matrix keeps its shape
# (apply() on one column returns a vector, which the original script never meets).
features <- function(expr, kind) {
  expr[is.na(expr)] <- 0
  if (kind == "ratio") {
    out <- apply(expr, 2, function(xx) {
      tmp <- outer(xx, xx, "-")
      tmp[upper.tri(tmp)]
    })
    out <- matrix(out, ncol = ncol(expr))
    lab <- outer(rownames(expr), rownames(expr), "paste")
    rownames(out) <- lab[upper.tri(lab)]
  } else if (kind == "zscore") {
    m <- apply(expr, 2, mean)
    s <- apply(expr, 2, sd)
    out <- sweep(sweep(expr, 2, m, "-"), 2, s, "/")  # = Figure1.R lines 129-135
  } else {
    stop("unknown kind ", kind)
  }
  colnames(out) <- colnames(expr)
  out
}

xy_hours <- function(p) XY2dectime(matrix(p, ncol = 2))  # predTimeStamp, robust to one row

if (mode == "fit") {
  expr <- read_expr(args[3])
  meta <- read.delim(args[4], stringsAsFactors = FALSE)
  kind <- args[5]
  alphas <- as.numeric(strsplit(args[6], ",")[[1]])
  s_arg <- args[7]
  out_rds <- args[8]
  seed <- as.integer(args[9])
  stopifnot(identical(colnames(expr), meta$sample))
  feat <- features(expr, kind)
  tuning <- data.frame()
  best <- NULL
  for (a in alphas) {
    set.seed(seed)  # trainTimeStamp draws a training subset with sample(); trainFrac = 1 keeps everyone
    s_use <- if (s_arg == "tune") "lambda.min" else as.numeric(s_arg)
    fit <- tryCatch(
      trainTimeStamp(expr = feat, subjIDs = meta$donor, times = meta$hours, trainFrac = 1, recalib = FALSE,
                     a = a, s = s_use, foldid = meta$foldid, plot = FALSE),
      error = function(e) NULL)
    if (is.null(fit)) {
      # trainTimeStamp's coefficient bookkeeping fails when the chosen lambda keeps no gene (an intercept-only
      # model, seen under the time-shift null). Refit with the same call it makes (TimeStampFns.R line 92).
      fit <- list(cv.fit = cv.glmnet(t(feat), time2XY(meta$hours), keep = TRUE, alpha = a, family = "mgaussian",
                                     foldid = meta$foldid), coef = matrix(nrow = 0, ncol = 2))
      fit$pred <- XY2dectime(matrix(predict(fit$cv.fit, t(feat), s = s_use)[, , 1], ncol = 2))
    }
    lam <- if (s_arg == "tune") fit$cv.fit$lambda.min else as.numeric(s_arg)
    cvm <- fit$cv.fit$cvm[which.min(abs(fit$cv.fit$lambda - lam))]
    nz <- sum(rowSums(as.matrix(do.call(cbind, coef(fit$cv.fit, s = lam)))[-1, , drop = FALSE] != 0) > 0)
    tuning <- rbind(tuning, data.frame(alpha = a, lambda = lam, cvm = cvm, nonzero = nz))
    if (is.null(best) || cvm < best$cvm) best <- list(fit = fit, s = lam, alpha = a, cvm = cvm)
  }
  if (is.null(best)) stop("no alpha could be fitted")
  saveRDS(list(cv.fit = best$fit$cv.fit, s = best$s, alpha = best$alpha, kind = kind, genes = rownames(expr),
               tuning = tuning, train_pred = best$fit$pred), out_rds)
  write.table(tuning, sub("\\.rds$", "_tuning.tsv", out_rds), sep = "\t", quote = FALSE, row.names = FALSE)
} else if (mode == "predict") {
  obj <- readRDS(args[3])
  expr <- read_expr(args[4])
  batches <- read.delim(args[5], stringsAsFactors = FALSE)
  stopifnot(identical(colnames(expr), batches$sample), identical(rownames(expr), obj$genes))
  pred <- rep(NA_real_, ncol(expr))
  for (b in unique(batches$batch)) {
    idx <- which(batches$batch == b)
    f <- features(expr[, idx, drop = FALSE], obj$kind)
    p <- predict(obj$cv.fit, t(f), s = obj$s)
    pred[idx] <- xy_hours(p[, , 1])
  }
  write.table(data.frame(sample = colnames(expr), hours = pred), args[6], sep = "\t", quote = FALSE,
              row.names = FALSE)
} else {
  stop("mode must be fit or predict")
}
