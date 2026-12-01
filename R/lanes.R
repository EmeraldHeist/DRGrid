# drgrid: lanes (processing recipes) ----------------------------------------
# A lane is a named recipe: count scale, gene filter, normalization/transform, scope (pooled or per group),
# then one GSVA score per library per gene set. Scores are cached in the run folder.

.scale_counts <- function(z, s) if (isTRUE(all.equal(s, 1))) z else round(z * s)

.normalize <- function(z, norm) {
  if (norm == "none") return(z)
  if (norm == "deseq2_vst") {
    dd <- DESeq2::DESeqDataSetFromMatrix(round(z), data.frame(intercept = rep(1, ncol(z)), row.names = colnames(z)), ~1)
    return(SummarizedExperiment::assay(DESeq2::vst(dd, blind = TRUE)))
  }
  if (norm == "tmm_logcpm") {
    dge <- edgeR::calcNormFactors(edgeR::DGEList(z), method = "TMM")
    return(log2(edgeR::cpm(dge, normalized.lib.sizes = TRUE) + 1))
  }
  stop("unknown norm: ", norm)
}

.gsva_scores <- function(expr, sets, cfg) {
  suppressMessages(GSVA::gsva(GSVA::gsvaParam(expr, sets, minSize = cfg$gsva$minSize, maxSize = cfg$gsva$maxSize,
                                              kcdf = cfg$gsva$kcdf), verbose = FALSE))
}

#' Build one lane
#' @param lane a lane recipe from the configuration
#' @param dat inputs
#' @param cfg configuration
#' @param cache_dir cache folder in the run folder
#' @return list(name, scope, score or score_by_group, expr (pooled lanes), genes_kept, note)
drg_build_lane <- function(lane, dat, cfg, cache_dir) {
  key <- paste0("lane_", lane$name)
  h <- drg_hash(list(lane = lane, gsva = cfg$gsva, counts_sha = dat$validation$sha256, ng = length(dat$sets)))
  drg_cached(cache_dir, key, h, {
    t0 <- proc.time()[["elapsed"]]
    if (!is.null(lane$saved_scores)) {
      sc <- readRDS(lane$saved_scores)
      out <- list(name = lane$name, scope = "pooled", score = sc, expr = NULL, genes_kept = NA_integer_,
                  note = "scores reused from a saved file (not recomputed)")
    } else if (lane$scope == "pooled") {
      z <- .scale_counts(dat$counts, lane$count_scale)
      keep <- rep(TRUE, nrow(z))
      if (lane$filter == "pooled_count") keep <- rowSums(z >= lane$filter_min_count) >= lane$filter_min_libs
      if (lane$filter == "pooled_count" && isTRUE(lane$filter_before_norm)) z <- z[keep, , drop = FALSE]
      expr <- .normalize(z, lane$norm)
      if (lane$filter == "pooled_count" && !isTRUE(lane$filter_before_norm)) expr <- expr[keep, , drop = FALSE]
      sc <- .gsva_scores(expr, dat$sets, cfg)
      out <- list(name = lane$name, scope = "pooled", score = sc, expr = expr, genes_kept = nrow(expr),
                  note = paste0("pooled; scale ", lane$count_scale, "; filter ", lane$filter, "; norm ", lane$norm))
    } else if (lane$scope == "per_group") {
      sbg <- list(); gk <- integer()
      for (g in names(dat$groups)) {
        q <- drg_group_frame(dat, g)
        z <- .scale_counts(dat$counts[, q$library, drop = FALSE], lane$count_scale)
        dge <- edgeR::DGEList(z)
        keep <- edgeR::filterByExpr(dge, group = q$plate)
        dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
        expr <- log2(edgeR::cpm(dge, normalized.lib.sizes = TRUE) + 1)
        sbg[[g]] <- .gsva_scores(expr, dat$sets, cfg); gk[g] <- sum(keep)
      }
      out <- list(name = lane$name, scope = "per_group", score_by_group = sbg, expr = NULL, genes_kept = gk,
                  note = "per group: filterByExpr, TMM, log2(CPM+1), GSVA on that group's libraries only")
    } else stop("unknown lane scope: ", lane$scope)
    out$seconds <- proc.time()[["elapsed"]] - t0
    out$universe <- length(dat$sets)
    out
  })
}

#' Scores for one group from a built lane
drg_lane_scores <- function(lane_obj, g, libs) {
  sc <- if (lane_obj$scope == "pooled") lane_obj$score else lane_obj$score_by_group[[g]]
  sc[, libs, drop = FALSE]
}
