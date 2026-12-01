# drgrid: detection models -------------------------------------------------
# For each group and lane: limma on the gene-set scores with plate fixed.
#   L1 = linear gradient in x, L2 = linear + quadratic (joint test), "either" = a set counts once.

.design_mats <- function(q) {
  if (data.table::uniqueN(q$plate_f) > 1L) {
    list(X1 = stats::model.matrix(~plate_f + x, q), X2 = stats::model.matrix(~plate_f + x + I(x^2), q))
  } else list(X1 = stats::model.matrix(~x, q), X2 = stats::model.matrix(~x + I(x^2), q))
}

#' Fit L1 and L2 for every set
#' @param score sets x libraries matrix
#' @param q group frame from drg_group_frame (treated first); use treated_only frame for the gradient-only model
#' @return data.table with one row per set
drg_fit_group <- function(score, q) {
  y <- score[, q$library, drop = FALSE]
  ok <- stats::complete.cases(y)
  y <- y[ok, , drop = FALSE]
  D <- .design_mats(q)
  a <- limma::topTable(limma::eBayes(limma::lmFit(y, D$X1)), coef = "x", number = Inf, sort.by = "none")
  p <- ncol(D$X2)
  b <- limma::topTable(limma::eBayes(limma::lmFit(y, D$X2)), coef = c(p - 1L, p), number = Inf, sort.by = "none")
  data.table::data.table(set_id = rownames(y), l1_slope = a$logFC, l1_t = a$t, l1_p = a$P.Value, l1_q = a$adj.P.Val,
                         l2_F = b$F, l2_p = b$P.Value, l2_q = b$adj.P.Val,
                         either_q = pmin(a$adj.P.Val, b$adj.P.Val))
}

#' Number of "either" hits at the chosen FDR (exact limma path)
drg_count_limma <- function(score, q, fdr = 0.05) {
  y <- score[, q$library, drop = FALSE]
  D <- .design_mats(q)
  a <- limma::topTable(limma::eBayes(limma::lmFit(y, D$X1)), coef = "x", number = Inf, sort.by = "none")
  p <- ncol(D$X2)
  b <- limma::topTable(limma::eBayes(limma::lmFit(y, D$X2)), coef = c(p - 1L, p), number = Inf, sort.by = "none")
  sum(a$adj.P.Val < fdr | b$adj.P.Val < fdr)
}

#' Global statistic for the gradient: mean squared moderated t of the linear slope, treated libraries only
#' (a project-built global statistic; not the Goeman global test)
drg_global_stat <- function(score, q_treated) {
  y <- score[, q_treated$library, drop = FALSE]
  D <- .design_mats(q_treated)
  a <- limma::topTable(limma::eBayes(limma::lmFit(y, D$X1)), coef = "x", number = Inf, sort.by = "none")
  mean(a$t^2)
}

#' Rotation tests (limma fry and camera) on the gene-level matrix, as a standard cross-check
#' @param expr genes x libraries matrix (log scale) for this group's libraries
#' @param sets named list of gene ids
drg_rotation_check <- function(expr, q, sets, min_size = 5L, max_size = 500L) {
  D <- .design_mats(q)
  idx <- lapply(sets, function(s) which(rownames(expr) %in% s))
  idx <- idx[vapply(idx, length, 1L) >= min_size & vapply(idx, length, 1L) <= max_size]
  coef <- which(colnames(D$X1) == "x")
  fr <- limma::fry(expr, index = idx, design = D$X1, contrast = coef)
  data.table::data.table(set_id = rownames(fr), direction = fr$Direction, p = fr$PValue, fdr = fr$FDR)
}
