# drgrid: optional modules that use extra packages --------------------------
# Each module checks that its package is installed and is skipped with a note when it is not.
#   ComplexHeatmap  step-correlation heatmaps annotated by control block
#   variancePartition (falls back to lme4)  variance share by group, plate, carrier and control status
#   fgsea           permutation gene-set test as a labelled sensitivity (ignores gene correlation: can be optimistic)
#   globaltest      Goeman global test: one p per group, and per gene set
#   sva             hidden-batch check: number of surrogate variables per group
#   built-in simulator (polyester is not available for this R/Bioconductor version): calibration of the status rule

drg_have <- function(pkg) requireNamespace(pkg, quietly = TRUE)

drg_pkg_versions <- function(pkgs) {
  v <- vapply(pkgs, function(p) if (drg_have(p)) as.character(utils::packageVersion(p)) else "not installed", "")
  data.table::data.table(package = pkgs, version = v)
}

# ---- heatmap of correlations between groups, annotated by control block -------------
#' @param vecs sets x groups matrix of vectors (step vectors or gradient slopes)
#' @param blocks named vector group -> control block
#' @param vehicles named vector group -> vehicle
drg_corr_heatmap <- function(vecs, blocks, vehicles, title, path) {
  if (!drg_have("ComplexHeatmap") || !drg_have("circlize")) return(invisible(NULL))
  Rm <- stats::cor(vecs, method = "spearman")
  bl <- blocks[colnames(Rm)]; vh <- vehicles[colnames(Rm)]
  bcol <- stats::setNames(scales::hue_pal()(length(unique(bl))), sort(unique(bl)))
  vcol <- stats::setNames(c("#6b6b66", "#c98a00", "#2e7d4f", "#2166ac")[seq_along(unique(vh))], sort(unique(vh)))
  ann <- ComplexHeatmap::HeatmapAnnotation(block = bl, vehicle = vh, col = list(block = bcol, vehicle = vcol), annotation_name_side = "left")
  lann <- ComplexHeatmap::rowAnnotation(block = bl, col = list(block = bcol), show_legend = FALSE, show_annotation_name = FALSE)
  col <- circlize::colorRamp2(c(-1, 0, 1), c("#2166ac", "white", "#b2182b"))
  ht <- ComplexHeatmap::Heatmap(Rm, name = "Spearman", col = col, top_annotation = ann, left_annotation = lann, column_title = title,
                                cell_fun = function(j, i, x, y, w, h, fill) grid::grid.text(sprintf("%.2f", Rm[i, j]), x, y, gp = grid::gpar(fontsize = 5)))
  grDevices::png(path, width = 2100, height = 1800, res = 220); ComplexHeatmap::draw(ht); grDevices::dev.off()
  invisible(path)
}

# ---- variance partition ----------------------------------------------------------------
#' Share of each gene's variance explained by group, plate, vehicle and control status
#' Uses variancePartition when it works; otherwise fits the same random-effects model with lme4.
drg_varpart <- function(expr, meta, n_genes = 1000L, seed = 1L, cores = 1L) {
  m <- data.table::copy(meta[match(colnames(expr), library)])
  m[, control_status := factor(ifelse(is_control, "control", "treated"))]
  m[, vehicle := factor(ifelse(is.na(vehicle), "unknown", vehicle))]; m[, group := factor(group)]; m[, plate := factor(plate)]
  set.seed(seed); ok <- which(apply(expr, 1, stats::var) > 0)
  gi <- sample(ok, min(n_genes, length(ok))); e <- expr[gi, , drop = FALSE]
  res <- NULL; method <- "variancePartition"; note <- ""
  if (drg_have("variancePartition")) {
    res <- tryCatch(as.data.frame(variancePartition::fitExtractVarPartModel(e, ~ (1 | group) + (1 | plate) + (1 | vehicle) + (1 | control_status),
                                                                           `rownames<-`(as.data.frame(m), m$library), quiet = TRUE)),
                    error = function(err) { note <<- paste("variancePartition failed:", substr(conditionMessage(err), 1, 120)); NULL })
  } else note <- "variancePartition not installed"
  if (is.null(res)) {
    method <- "lme4 (same model)"
    one <- function(i) {
      d <- data.frame(y = e[i, ], group = m$group, plate = m$plate, vehicle = m$vehicle, control_status = m$control_status)
      fit <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(y ~ 1 + (1 | group) + (1 | plate) + (1 | vehicle) + (1 | control_status), d, REML = TRUE,
                                      control = lme4::lmerControl(check.conv.singular = "ignore", check.conv.grad = "ignore", check.conv.hess = "ignore")))), error = function(e) NULL)
      if (is.null(fit)) return(rep(NA_real_, 5))
      vc <- as.data.frame(lme4::VarCorr(fit)); v <- stats::setNames(vc$vcov, vc$grp)
      tot <- sum(v); c(group = v[["group"]], plate = v[["plate"]], vehicle = v[["vehicle"]], control_status = v[["control_status"]], Residuals = v[["Residual"]]) / tot
    }
    r <- if (cores > 1L) parallel::mclapply(seq_len(nrow(e)), one, mc.cores = cores) else lapply(seq_len(nrow(e)), one)
    res <- as.data.frame(do.call(rbind, r)); colnames(res) <- c("group", "plate", "vehicle", "control_status", "Residuals"); rownames(res) <- rownames(e)
  }
  list(per_gene = data.table::as.data.table(res, keep.rownames = "gene"), method = method, note = note, n_genes = nrow(e))
}

# ---- fgsea (sensitivity) ---------------------------------------------------------------------
#' Gene-label permutation gene-set test on the moderated t of the treated-only gradient
drg_fgsea_group <- function(expr, q_treated, sets, min_size = 5L, max_size = 500L, seed = 1L) {
  D <- .design_mats(q_treated)
  fit <- limma::eBayes(limma::lmFit(expr[, q_treated$library, drop = FALSE], D$X1))
  tt <- stats::setNames(fit$t[, "x"], rownames(expr))
  pw <- lapply(sets, function(s) intersect(s, names(tt)))
  set.seed(seed)
  fg <- suppressWarnings(fgsea::fgseaMultilevel(pathways = pw, stats = tt, minSize = min_size, maxSize = max_size))
  data.table::data.table(set_id = fg$pathway, NES = fg$NES, p = fg$pval, padj = fg$padj)
}

# ---- global test (Goeman) -----------------------------------------------------------------------
#' One p for the whole transcriptome and a p per gene set, adjusting for plate; treated libraries only
drg_globaltest_group <- function(expr, q_treated, sets, min_size = 5L, max_size = 500L) {
  e <- t(expr[, q_treated$library, drop = FALSE])
  all_p <- globaltest::p.value(globaltest::gt(response = q_treated$x, alternative = e, null = ~plate_f, data = q_treated, model = "linear"))
  ss <- lapply(sets, function(s) intersect(s, colnames(e)))
  ss <- ss[vapply(ss, length, 1L) >= min_size & vapply(ss, length, 1L) <= max_size]
  pg <- globaltest::p.value(globaltest::gt(response = q_treated$x, alternative = e, null = ~plate_f, data = q_treated, model = "linear", subsets = ss))
  list(all_genes_p = as.numeric(all_p), sets = data.table::data.table(set_id = names(pg), p = as.numeric(pg), fdr = drg_bh(as.numeric(pg))))
}

# ---- sva: hidden batch -----------------------------------------------------------------------------
#' Number of surrogate variables beyond plate and dose, and how they line up with plate and dose
drg_sva_group <- function(expr, q, top = 5000L) {
  e <- expr[, q$library, drop = FALSE]; v <- apply(e, 1, stats::var); e <- e[order(-v)[seq_len(min(top, sum(v > 0)))], , drop = FALSE]
  D <- .design_mats(q); mod <- D$X1; mod0 <- if (ncol(mod) > 2) mod[, setdiff(colnames(mod), "x"), drop = FALSE] else matrix(1, nrow(q), 1)
  n <- tryCatch(sva::num.sv(e, mod, method = "leek"), error = function(err) NA_integer_)
  r2p <- r2d <- NA_real_
  if (!is.na(n) && n >= 1L) {
    sv <- tryCatch(sva::sva(e, mod, mod0, n.sv = n)$sv, error = function(err) NULL)
    if (!is.null(sv)) { r2p <- summary(stats::lm(sv[, 1] ~ q$plate_f))$r.squared; r2d <- summary(stats::lm(sv[, 1] ~ q$x))$r.squared }
  }
  data.table::data.table(n_sv = n, sv1_r2_plate = r2p, sv1_r2_dose = r2d)
}

# ---- simulator and calibration -------------------------------------------------------------------------
#' Dataset-based parameters for the simulator: per-gene mean (per unit size factor) and fitted dispersion
drg_sim_base <- function(counts) {
  dd <- DESeq2::DESeqDataSetFromMatrix(round(counts), data.frame(i = rep(1, ncol(counts)), row.names = colnames(counts)), ~1)
  dd <- DESeq2::estimateSizeFactors(dd)
  dd <- suppressMessages(tryCatch(DESeq2::estimateDispersions(dd, fitType = "parametric", quiet = TRUE), error = function(e) DESeq2::estimateDispersions(dd, fitType = "local", quiet = TRUE)))
  sf <- DESeq2::sizeFactors(dd); disp <- SummarizedExperiment::mcols(dd)$dispFit
  disp[!is.finite(disp) | disp <= 0] <- stats::median(disp[is.finite(disp) & disp > 0])
  list(mu = rowMeans(sweep(counts, 2, sf, "/")), disp = disp, sf = sf / exp(mean(log(sf))), genes = rownames(counts))
}

#' One simulated group: 3 plates x 7 doses (+ one control per plate), negative binomial counts, planted gradient in chosen gene sets
#' @param beta log fold change per log10 dose step (0 = no effect)
drg_sim_dataset <- function(base, sets, beta, planted, seed, plate_sd = 0.1) {
  set.seed(seed)
  doses <- c(0.1, 0.3, 1, 3, 10, 30, 100); plates <- c("P1", "P2", "P3")
  meta <- data.table::rbindlist(list(
    data.table::CJ(plate = plates, dose = doses)[, `:=`(group = "SIM", is_control = FALSE)],
    data.table::data.table(plate = plates, dose = 0, group = "CONTROL", is_control = TRUE)))
  meta[, `:=`(library = paste0("L", seq_len(.N)), block = "SB", vehicle = "SIM", well = NA_character_, raw_reads = NA_real_, reference_total = NA_real_)]
  n <- nrow(meta); G <- length(base$mu)
  depth <- sample(base$sf, n, replace = TRUE)
  pe <- matrix(exp(stats::rnorm(G * 3, 0, plate_sd)), G, 3, dimnames = list(NULL, plates))
  eff <- matrix(1, G, n); names(base$mu) <- base$genes
  if (beta != 0 && length(planted)) {
    sgn <- sample(c(-1, 1), length(planted), replace = TRUE); done <- logical(G); names(done) <- base$genes
    for (k in seq_along(planted)) {
      gk <- setdiff(intersect(sets[[planted[k]]], base$genes), names(done)[done]); done[gk] <- TRUE
      x <- ifelse(meta$is_control, 0, log10(meta$dose / min(doses))); eff[match(gk, base$genes), ] <- exp(sgn[k] * beta * rep(x, each = length(gk)))
    }
  }
  mu <- base$mu * pe[, meta$plate, drop = FALSE] * eff * rep(depth, each = G)
  counts <- matrix(stats::rnbinom(G * n, mu = mu, size = 1 / base$disp), G, n, dimnames = list(base$genes, meta$library))
  list(counts = counts, meta = meta)
}

#' Calibration: how often does the status rule say pass, borderline, fails when there is no effect, and when a gradient is planted?
#' @param dat inputs of the real dataset (gene universe and gene sets come from it)
#' @param cfg configuration (engine and adaptive settings are used as configured)
#' @param sim list(n_null, n_alt, betas, n_planted_sets, seed, cores)
drg_calibration <- function(dat, cfg, sim) {
  base <- drg_sim_base(dat$counts)
  sets <- dat$sets; sz <- vapply(sets, function(s) length(intersect(s, base$genes)), 1L)
  pool <- names(sets)[sz >= 20 & sz <= 150]
  lane <- list(name = "sim", scope = "per_group", count_scale = 1)
  cfg_s <- cfg; cfg_s$nulls$engine <- "fast"
  jobs <- rbind(data.frame(beta = 0, rep = seq_len(sim$n_null)),
                do.call(rbind, lapply(sim$betas, function(b) data.frame(beta = b, rep = seq_len(sim$n_alt)))))
  one <- function(i) {
    b <- jobs$beta[i]; s <- sim$seed + i * 17L
    set.seed(s); planted <- sample(pool, sim$n_planted_sets)
    ds <- drg_sim_dataset(base, sets, b, planted, s)
    d <- list(counts = ds$counts, meta = ds$meta, sets = sets, groups = list(SIM = list(group = "SIM", block = "SB", treated = ds$meta[is_control == FALSE, library], controls = ds$meta[is_control == TRUE, library])),
              validation = list(sha256 = as.character(s)))
    ln <- suppressMessages(drg_build_lane(utils::modifyList(lane, list(name = paste0("sim", i))), d, cfg, tempfile()))
    q <- drg_group_frame(d, "SIM"); sc <- drg_lane_scores(ln, "SIM", q$library)
    cfg_s$nulls$seed_base <- as.integer(cfg$nulls$seed_base) + 100000L * i
    r <- drg_null_either(sc, q, cfg_s, engine = "fast")
    data.table::data.table(beta = b, rep = jobs$rep[i], real = r$real, null_p95 = r$p95, p = r$p, status = r$status, n_shuffles = r$n)
  }
  out <- if (sim$cores > 1L) parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = sim$cores, mc.preschedule = FALSE) else lapply(seq_len(nrow(jobs)), one)
  bad <- vapply(out, inherits, TRUE, what = "try-error"); if (any(bad)) stop("simulation job failed")
  data.table::rbindlist(out)
}

#' Summarise the calibration: proportion of each status by planted effect size
drg_calibration_summary <- function(cal) {
  cal[, .(sims = .N, pass = mean(status == "pass"), borderline = mean(status == "borderline"), fails = mean(status == "fails"),
          median_hits = stats::median(real)), by = beta][order(beta)]
}

# ---- driver for the optional modules ----------------------------------------------------------------------
#' Run the optional modules that are switched on in the configuration and whose packages are installed
#' @return R (the results list) with an `extras` element
drg_run_extras <- function(dat, cfg, lanes, fits_t, ref_lane, W, fdir, R) {
  ex <- cfg$extras; if (!isTRUE(ex$enabled)) return(R)
  drg_log("extras: optional modules")
  groups <- names(dat$groups); cores <- max(1L, as.integer(cfg$run$cores))
  pooled <- names(lanes)[vapply(lanes, function(l) l$scope == "pooled" && !is.null(l$expr), TRUE)]
  E <- list(); notes <- list()
  pk <- c("ComplexHeatmap", "variancePartition", "lme4", "fgsea", "globaltest", "sva", "svglite", "naniar", "polyester")
  E$packages <- drg_pkg_versions(pk); W(E$packages, "extras_packages")
  fdr <- cfg$design$fdr
  mapply_par <- function(X, FUN) if (cores > 1L) parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = FALSE) else lapply(X, FUN)

  # heatmaps of step and gradient correlations between groups
  if (isTRUE(ex$heatmap) && !is.null(R$step_vecs)) {
    if (drg_have("ComplexHeatmap")) {
      bl <- vapply(dat$groups, function(g) g$block, ""); vh <- vapply(names(dat$groups), function(g) as.character(dat$meta[group == g, vehicle][1]), "")
      names(vh) <- names(dat$groups)
      for (nm in names(R$step_vecs)) {
        v <- R$step_vecs[[nm]]; v <- v[stats::complete.cases(v), , drop = FALSE]
        drg_corr_heatmap(v, bl, vh, paste0("Correlation between groups: ", gsub("_", " ", nm), " (lane ", ref_lane, ")"), file.path(fdir, paste0("heatmap_", nm, ".png")))
        writeLines("Spearman correlation across gene sets between every pair of groups, annotated by control block (colours) and vehicle. If groups that share a block form bright squares for the step but not for the gradient, the step comes from the shared controls.", file.path(fdir, paste0("heatmap_", nm, ".caption.txt")))
      }
    } else notes$heatmap <- "ComplexHeatmap not installed: heatmaps skipped"
  }

  # variance partition
  if (isTRUE(ex$variance_partition$enabled) && !is.null(lanes[[ref_lane]]$expr)) {
    vp <- drg_varpart(lanes[[ref_lane]]$expr, dat$meta, ex$variance_partition$n_genes, seed = 1L, cores = cores)
    E$varpart <- vp; W(vp$per_gene, "extras_variance_partition_per_gene")
    sm <- data.table::melt(vp$per_gene, id.vars = "gene", variable.name = "component", value.name = "fraction")[!is.na(fraction)]
    sm_tab <- sm[, .(median = stats::median(fraction), mean = mean(fraction), q90 = stats::quantile(fraction, 0.9)), by = component]; W(sm_tab, "extras_variance_partition_summary"); E$varpart_summary <- sm_tab
    p <- ggplot2::ggplot(sm, ggplot2::aes(component, fraction, fill = component)) + ggplot2::geom_violin(scale = "width", colour = NA) + ggplot2::geom_boxplot(width = 0.12, outlier.size = 0.3, fill = "white") +
      ggplot2::scale_fill_brewer(palette = "Set2", guide = "none") + ggplot2::labs(x = NULL, y = "share of a gene's variance", title = "Variance partition across genes", subtitle = paste0(vp$n_genes, " random genes; method: ", vp$method)) + drg_theme()
    drg_save_plot(p, file.path(fdir, "variance_partition"), "Each violin is the distribution over genes of the share of variance explained by that factor. The design is nested (a carrier can coincide with a control block), so read this as descriptive.", 8, 4.5)
    if (nzchar(vp$note)) notes$variance_partition <- vp$note
  }

  # fgsea sensitivity
  if (isTRUE(ex$fgsea$enabled)) {
    if (drg_have("fgsea")) {
      fl <- if (is.null(ex$fgsea$lanes)) ref_lane else ex$fgsea$lanes; fl <- intersect(fl, pooled)
      jobs <- expand.grid(lane = fl, group = groups, stringsAsFactors = FALSE)
      res <- mapply_par(seq_len(nrow(jobs)), function(i) {
        ln <- jobs$lane[i]; g <- jobs$group[i]; qt <- drg_group_frame(dat, g, treated_only = TRUE)
        fg <- drg_fgsea_group(lanes[[ln]]$expr, qt, dat$sets, cfg$gsva$minSize, cfg$gsva$maxSize, seed = 1L + i)
        ft <- fits_t[[ln]][[g]]; a <- fg[padj < fdr, set_id]; b <- ft[l1_q < fdr, set_id]
        data.table::data.table(lane = ln, group = g, sets_tested = nrow(fg), fgsea_hits = length(a), limma_gsva_treated_only_hits = length(b), shared = length(intersect(a, b)),
                               jaccard = if (length(union(a, b))) length(intersect(a, b)) / length(union(a, b)) else NA_real_)
      })
      fg_tab <- data.table::rbindlist(res); W(fg_tab, "extras_fgsea"); E$fgsea <- fg_tab
      p <- ggplot2::ggplot(fg_tab, ggplot2::aes(limma_gsva_treated_only_hits + 1, fgsea_hits + 1, label = group)) + ggplot2::geom_abline(colour = "#9a9a94") + ggplot2::geom_point(colour = "#2166ac") +
        ggplot2::geom_text(vjust = -0.7, size = 3) + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() + ggplot2::facet_wrap(~lane) +
        ggplot2::labs(x = "GSVA + limma hits (treated-only gradient), +1", y = "fgsea hits, +1", title = "Sensitivity: fgsea against the GSVA + limma hit counts") + drg_theme()
      drg_save_plot(p, file.path(fdir, "fgsea_vs_limma"), "fgsea permutes gene labels and ignores correlation between genes, so it tends to find more hits than the GSVA + limma test. Use it as a direction check, not as a second confirmation.", 8, 5)
    } else notes$fgsea <- "fgsea not installed: skipped"
  }

  # global test
  if (isTRUE(ex$globaltest$enabled)) {
    if (drg_have("globaltest")) {
      gl <- if (is.null(ex$globaltest$lanes)) ref_lane else ex$globaltest$lanes; gl <- intersect(gl, pooled)
      jobs <- expand.grid(lane = gl, group = groups, stringsAsFactors = FALSE)
      res <- mapply_par(seq_len(nrow(jobs)), function(i) {
        ln <- jobs$lane[i]; g <- jobs$group[i]; qt <- drg_group_frame(dat, g, treated_only = TRUE)
        r <- drg_globaltest_group(lanes[[ln]]$expr, qt, dat$sets, cfg$gsva$minSize, cfg$gsva$maxSize)
        data.table::data.table(lane = ln, group = g, globaltest_p_all_genes = r$all_genes_p, sets_tested = nrow(r$sets), sets_fdr_below_cut = sum(r$sets$fdr < fdr, na.rm = TRUE))
      })
      gt_tab <- data.table::rbindlist(res)
      if (!is.null(R$global)) gt_tab <- merge(gt_tab, R$global[, .(lane = as.character(lane), group, project_global_stat_p = p)], by = c("lane", "group"), all.x = TRUE)
      W(gt_tab, "extras_globaltest"); E$globaltest <- gt_tab
      if ("project_global_stat_p" %in% names(gt_tab)) {
        p <- ggplot2::ggplot(gt_tab[lane == gl[1]], ggplot2::aes(-log10(project_global_stat_p), -log10(globaltest_p_all_genes), label = group)) + ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "#9a9a94") +
          ggplot2::geom_vline(xintercept = -log10(0.05), linetype = 2, colour = "#9a9a94") + ggplot2::geom_point(colour = "#2166ac") + ggplot2::geom_text(vjust = -0.7, size = 3) +
          ggplot2::labs(x = "-log10 p, project global statistic (shuffle null)", y = "-log10 p, Goeman global test (all genes)", title = paste0("Two global tests of a dose gradient (lane ", gl[1], ")")) + drg_theme()
        drg_save_plot(p, file.path(fdir, "globaltest_vs_project"), "Each point is a group. The Goeman global test uses all genes and adjusts for plate. The project statistic is tested against the within-plate shuffle null. Dashed lines: p = 0.05.", 7, 5)
      }
    } else notes$globaltest <- "globaltest not installed: skipped"
  }

  # sva
  if (isTRUE(ex$sva$enabled)) {
    if (drg_have("sva")) {
      ln <- if (is.null(ex$sva$lane)) ref_lane else ex$sva$lane
      if (!is.null(lanes[[ln]]$expr)) {
        res <- mapply_par(seq_along(groups), function(i) { q <- drg_group_frame(dat, groups[i]); cbind(lane = ln, group = groups[i], drg_sva_group(lanes[[ln]]$expr, q)) })
        sv <- data.table::rbindlist(res); W(sv, "extras_sva"); E$sva <- sv
      }
    } else notes$sva <- "sva not installed: skipped"
  }

  # simulation-based calibration
  sim <- ex$simulation
  if (isTRUE(sim$enabled)) {
    drg_log("calibration by simulation: ", sim$n_null, " null and ", sim$n_alt, " planted simulations per effect size")
    sim$cores <- cores
    cal <- drg_calibration(dat, cfg, sim); W(cal, "extras_calibration_runs"); E$calibration <- cal
    cs <- drg_calibration_summary(cal); W(cs, "extras_calibration_summary"); E$calibration_summary <- cs
    d <- data.table::melt(cs, id.vars = c("beta", "sims", "median_hits"), measure.vars = c("pass", "borderline", "fails"), variable.name = "status", value.name = "proportion")
    p <- ggplot2::ggplot(d, ggplot2::aes(factor(beta), proportion, fill = status)) + ggplot2::geom_col() + ggplot2::scale_fill_manual(values = drg_status_colors[c("pass", "borderline", "fails")]) +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(proportion > 0.04, sprintf("%.0f%%", 100 * proportion), "")), position = ggplot2::position_stack(vjust = 0.5), colour = "white", size = 3.2) +
      ggplot2::labs(x = "planted effect (log fold change per log10 dose step; 0 = none)", y = "share of simulations", title = "Calibration of the status rule on simulated data", fill = NULL) + drg_theme()
    drg_save_plot(p, file.path(fdir, "calibration"), "Simulated groups with the dataset's own gene means and dispersions. At effect 0 the share called 'pass' is the false-positive rate of the rule; at larger effects it is the power. polyester is not available for this R version, so a built-in negative binomial simulator is used.", 8, 4.5)
  }
  E$notes <- notes; R$extras <- E
  R
}
