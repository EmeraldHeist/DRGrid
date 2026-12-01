# drgrid: the run driver ----------------------------------------------------

#' Run the pipeline from a configuration file
#' @param config_path path to the YAML configuration
#' @param stage "checks" (audits only), "grid" (audits plus lanes, detection and nulls), "all" (grid plus the report) or "report" (render the report for an existing run)
#' @param root the drgrid folder (used to find the report template)
drg_run <- function(config_path, stage = "all", root = getwd()) {
  t_start <- proc.time()[["elapsed"]]
  cfg <- drg_load_config(config_path)
  run_date <- if (!is.null(cfg$project$run_date)) as.character(cfg$project$run_date) else format(Sys.Date(), "%Y%m%d")
  run_dir <- drg_dir(cfg$project$output_dir, paste0(cfg$project$name, "_", run_date))
  if (stage == "report") { drg_render_report(run_dir, root, cfg); return(invisible(run_dir)) }
  tdir <- drg_dir(run_dir, "tables"); fdir <- drg_dir(run_dir, "figures"); cdir <- drg_dir(run_dir, "cache"); ndir <- drg_dir(run_dir, "nulls")
  options(drgrid.logfile = file.path(run_dir, "run_log.txt"))
  drg_log("drgrid run: ", cfg$project$name, " (stage ", stage, ")")
  drg_write_config_copy(cfg, run_dir)
  dat <- drg_read_inputs(cfg)
  jsonlite::write_json(dat$validation, file.path(run_dir, "input_validation.json"), auto_unbox = TRUE, pretty = TRUE)
  W <- function(x, name) data.table::fwrite(x, file.path(tdir, paste0(name, ".tsv")), sep = "\t")
  R <- list(cfg = cfg[setdiff(names(cfg), c(".config_path", ".base"))], validation = dat$validation, run_dir = run_dir)

  # ---- audits -------------------------------------------------------------
  drg_log("audits: missingness, counts, design, variation")
  miss <- drg_audit_missingness(dat, cfg); cnt <- drg_audit_counts(dat, cfg); des <- drg_audit_design(dat, cfg)
  expr0 <- if (cfg$input$value_type == "counts") log2(edgeR::cpm(edgeR::DGEList(dat$counts), normalized.lib.sizes = FALSE) + 1) else dat$counts
  vr <- drg_audit_variation(dat, cfg, expr0)
  for (nm in names(miss$tables)) if (data.table::is.data.table(miss$tables[[nm]])) W(miss$tables[[nm]], paste0("missingness_", nm))
  for (nm in names(cnt$tables)) W(cnt$tables[[nm]], paste0("count_audit_", nm))
  for (nm in names(des$tables)) W(des$tables[[nm]], paste0("design_", nm))
  for (nm in names(vr$tables)) W(vr$tables[[nm]], paste0("variation_", nm))
  flags <- drg_bind_flags(miss$flags, cnt$flags, des$flags, vr$flags)
  W(flags, "flags"); R$flags <- flags; R$miss <- miss; R$cnt <- cnt; R$des <- des; R$var <- vr
  drg_save_plot(drg_plot_design(miss$tables$design_cells), file.path(fdir, "design_coverage"), "Each tile is one dose level of one group on one plate; the plates are stacked from top to bottom. Green: one library. Red: empty. Amber: two or more.", 8, 12)
  drg_save_plot(drg_plot_missing(miss$tables$metadata_missing, miss$tables$library_zero_fraction), file.path(fdir, "missingness"), "Top: how much of each metadata field is missing. Bottom: how many genes have zero counts in each library.", 8, 7)
  if (!is.null(cnt$tables$libraries)) drg_save_plot(drg_plot_counts(cnt$tables$libraries), file.path(fdir, "count_audit"), "Depth by group; assigned counts against raw reads (red line: equal); matrix total against the reference counts.", 14, 4.5)
  drg_save_plot(drg_plot_pca(vr$tables$pc_scores, vr$tables$pc_r2), file.path(fdir, "variation_pca"), "PCA of all libraries coloured by plate, and the share of each of the first components explained by plate, group, vehicle and control status.", 11, 4.5)
  drg_log("flags: ", sum(flags$status == "OK"), " OK, ", sum(flags$status == "REVIEW"), " REVIEW, ", sum(flags$status == "STOP"), " STOP")
  if (stage == "checks") { saveRDS(R, file.path(run_dir, "results.rds")); return(invisible(R)) }

  # ---- lanes and real-label detection -----------------------------------------
  lanes <- setNames(lapply(cfg$lanes, drg_build_lane, dat = dat, cfg = cfg, cache_dir = cdir), vapply(cfg$lanes, `[[`, "", "name"))
  groups <- names(dat$groups); ref_lane <- names(lanes)[1]
  nul_groups <- if (identical(cfg$nulls$groups, "all")) groups else intersect(groups, cfg$nulls$groups)
  fits <- list(); fits_t <- list(); real_tab <- list()
  for (ln in names(lanes)) for (g in groups) {
    q <- drg_group_frame(dat, g); sc <- drg_lane_scores(lanes[[ln]], g, q$library)
    f <- drg_fit_group(sc, q); fits[[ln]][[g]] <- f
    qt <- drg_group_frame(dat, g, treated_only = TRUE); ft <- drg_fit_group(sc, qt); fits_t[[ln]][[g]] <- ft
    real_tab[[length(real_tab) + 1]] <- data.table::data.table(lane = ln, group = g, sets_scored = nrow(f),
      l1_hits = sum(f$l1_q < cfg$design$fdr), l2_hits = sum(f$l2_q < cfg$design$fdr), either_hits = sum(f$either_q < cfg$design$fdr),
      treated_only_l1_hits = sum(ft$l1_q < cfg$design$fdr))
  }
  real_tab <- data.table::rbindlist(real_tab); W(real_tab, "real_label_hits"); R$real <- real_tab
  lane_info <- data.table::rbindlist(lapply(lanes, function(l) data.table::data.table(lane = l$name, scope = l$scope, genes_kept = paste(unique(l$genes_kept), collapse = "; "), note = l$note, seconds = round(l$seconds, 1))))
  W(lane_info, "lanes"); R$lane_info <- lane_info
  if (stage == "lanes") { saveRDS(R, file.path(run_dir, "results.rds")); return(invisible(R)) }

  # ---- shuffle nulls (either-hit count) -------------------------------------------
  drg_log("nulls: ", length(lanes), " lanes x ", length(nul_groups), " groups, engine ", cfg$nulls$engine, ", adaptive ", cfg$nulls$adaptive)
  jobs <- expand.grid(lane = names(lanes), group = nul_groups, stringsAsFactors = FALSE)
  one <- function(i) {
    ln <- jobs$lane[i]; g <- jobs$group[i]
    q <- drg_group_frame(dat, g); sc <- drg_lane_scores(lanes[[ln]], g, q$library)
    r <- drg_null_either(sc, q, cfg); r$lane <- ln; r$group <- g; r
  }
  nl <- if (cfg$run$cores > 1L) parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cfg$run$cores, mc.preschedule = FALSE) else lapply(seq_len(nrow(jobs)), one)
  names(nl) <- paste(jobs$lane, jobs$group, sep = "|")
  bad <- vapply(nl, inherits, TRUE, what = "try-error"); if (any(bad)) stop("null job failed: ", paste(names(nl)[bad], collapse = ", "))
  null_tab <- data.table::rbindlist(lapply(nl, function(r) data.table::data.table(lane = r$lane, group = r$group, real = r$real,
    null_median = stats::median(r$null), null_p95 = r$p95, null_max = max(r$null), n_shuffles = r$n, exceed = r$exceed,
    p = r$p, p_lo = r$p_lo, p_hi = r$p_hi, zone = r$zone, status = r$status, stop_reason = r$reason, engine = r$engine, seconds = round(r$seconds, 1))))
  null_tab[, lane := factor(lane, levels = names(lanes))]; data.table::setorder(null_tab, group, lane)
  W(null_tab, "lane_nulls"); R$nulls <- null_tab
  for (k in names(nl)) data.table::fwrite(data.table::data.table(shuffle = seq_along(nl[[k]]$null), either_hits = nl[[k]]$null), file.path(ndir, paste0(gsub("[^A-Za-z0-9_.-]", "_", k), ".tsv")), sep = "\t")
  R$null_lists <- lapply(nl, function(r) list(lane = r$lane, group = r$group, null = r$null, real = r$real, trace = r$trace))
  R$k_of_n <- drg_k_of_n(null_tab); W(R$k_of_n, "lanes_passed_per_group")

  # ---- treated-only shuffle null (controls excluded) -------------------------------------
  if (isTRUE(cfg$nulls$treated_only)) {
    drg_log("treated-only nulls: same lanes, groups and shuffled labels, controls excluded")
    one_t <- function(i) {
      ln <- jobs$lane[i]; g <- jobs$group[i]
      qt <- drg_group_frame(dat, g, treated_only = TRUE); sc <- drg_lane_scores(lanes[[ln]], g, qt$library)
      r <- drg_null_either(sc, qt, cfg); r$lane <- ln; r$group <- g; r
    }
    nlt <- if (cfg$run$cores > 1L) parallel::mclapply(seq_len(nrow(jobs)), one_t, mc.cores = cfg$run$cores, mc.preschedule = FALSE) else lapply(seq_len(nrow(jobs)), one_t)
    names(nlt) <- paste(jobs$lane, jobs$group, sep = "|")
    null_tab_t <- data.table::rbindlist(lapply(nlt, function(r) data.table::data.table(lane = r$lane, group = r$group, real = r$real,
      null_median = stats::median(r$null), null_p95 = r$p95, null_max = max(r$null), n_shuffles = r$n, exceed = r$exceed,
      p = r$p, p_lo = r$p_lo, p_hi = r$p_hi, zone = r$zone, status = r$status, stop_reason = r$reason, engine = r$engine, seconds = round(r$seconds, 1))))
    null_tab_t[, lane := factor(lane, levels = names(lanes))]; data.table::setorder(null_tab_t, group, lane)
    W(null_tab_t, "lane_nulls_treated_only"); R$nulls_t <- null_tab_t
    for (k in names(nlt)) data.table::fwrite(data.table::data.table(shuffle = seq_along(nlt[[k]]$null), either_hits = nlt[[k]]$null), file.path(ndir, paste0("treated_only_", gsub("[^A-Za-z0-9_.-]", "_", k), ".tsv")), sep = "\t")
    R$k_of_n_t <- drg_k_of_n(null_tab_t); W(R$k_of_n_t, "lanes_passed_per_group_treated_only")
    drg_save_plot(drg_plot_grid(null_tab_t, "Treated-only gradient: does each group beat its own shuffle null in each lane?"), file.path(fdir, "robustness_grid_treated_only"), "As the robustness grid, but the model uses treated libraries only (controls excluded).", 8, 6)
  }
  ov <- drg_overlap_table(fits, ref_lane, cfg$design$fdr); W(ov, "hit_set_overlap"); R$overlap <- ov
  hit_groups <- null_tab[real > 0, unique(group)]
  drg_save_plot(drg_plot_grid(null_tab), file.path(fdir, "robustness_grid"), "Rows are groups and columns are processing lanes. Colour is the status against that lane's own shuffle null by the configured cuts (pass, borderline, fails); the number is the real count of gene sets with a dose effect.", 8, 6)
  gp <- drg_plot_nulls(R$null_lists, hit_groups[seq_len(min(6, length(hit_groups)))]); if (!is.null(gp)) drg_save_plot(gp, file.path(fdir, "null_histograms"), "Each panel is one group in one lane. Grey: counts from shuffled doses. Red line: the real count.", 12, 9)
  tp <- drg_plot_trace(R$null_lists, hit_groups[seq_len(min(9, length(hit_groups)))]); if (!is.null(tp)) drg_save_plot(tp, file.path(fdir, "adaptive_trace"), "How the empirical p and its interval tighten as shuffles accumulate. Shuffling stops when the interval sits wholly inside one zone.", 12, 7)
  po <- drg_plot_overlap(ov); if (!is.null(po)) drg_save_plot(po, file.path(fdir, "hit_overlap"), "How much each lane's list of responding gene sets overlaps the reference lane's list.", 8, 6)

  # ---- global gradient statistic ---------------------------------------------------
  if (isTRUE(cfg$tests$global_stat)) {
    drg_log("global gradient statistic")
    gj <- expand.grid(lane = names(lanes), group = groups, stringsAsFactors = FALSE)
    one_g <- function(i) {
      ln <- gj$lane[i]; g <- gj$group[i]; qt <- drg_group_frame(dat, g, treated_only = TRUE)
      sc <- drg_lane_scores(lanes[[ln]], g, qt$library); r <- drg_null_global(sc, qt, cfg)
      data.table::data.table(lane = ln, group = g, real_T = r$real, null_p95 = r$p95, p = r$p, p_lo = r$p_lo, p_hi = r$p_hi, n_shuffles = r$n, stop_reason = r$reason, engine = r$engine)
    }
    gl <- data.table::rbindlist(if (cfg$run$cores > 1L) parallel::mclapply(seq_len(nrow(gj)), one_g, mc.cores = cfg$run$cores, mc.preschedule = FALSE) else lapply(seq_len(nrow(gj)), one_g))
    gl[, lane := factor(lane, levels = names(lanes))]; data.table::setorder(gl, group, lane)
    W(gl, "global_statistic"); R$global <- gl
    drg_save_plot(drg_plot_global(gl), file.path(fdir, "global_statistic"), "Empirical p of the mean squared moderated slope statistic (treated libraries only) against its own within-plate shuffle null.", 8, 6)
  }

  # ---- step check across groups that share controls ------------------------------
  if (isTRUE(cfg$tests$step_check)) {
    drg_log("step check")
    blocks <- vapply(dat$groups, function(g) g$block, ""); sc_out <- list(); pairs_all <- list()
    for (ln in names(lanes)[vapply(lanes, function(l) l$scope == "pooled", TRUE)]) {
      s_low <- drg_step_vectors(lanes[[ln]]$score, dat, "lowest"); s_lgm <- drg_step_vectors(lanes[[ln]]$score, dat, "lowest_group_min"); s_all <- drg_step_vectors(lanes[[ln]]$score, dat, "all_treated")
      slopes <- do.call(cbind, lapply(groups, function(g) setNames(fits_t[[ln]][[g]]$l1_slope, fits_t[[ln]][[g]]$set_id)[rownames(s_low)]))
      colnames(slopes) <- groups
      if (ln == names(lanes)[1]) R$step_vecs <- list(step_lowest = s_low, step_lowest_group_min = s_lgm, step_all_treated = s_all, gradient_treated_only = slopes)
      for (nm in c("step_lowest", "step_lowest_group_min", "step_all_treated", "gradient_treated_only")) {
        v <- switch(nm, step_lowest = s_low, step_lowest_group_min = s_lgm, step_all_treated = s_all, gradient_treated_only = slopes)
        v <- v[stats::complete.cases(v), , drop = FALSE]
        pc <- drg_partner_check(v, blocks[colnames(v)])
        sc_out[[length(sc_out) + 1]] <- data.table::data.table(lane = ln, vector = nm, n_sets = nrow(v), n_partner_pairs = pc$n_partner, mean_rho_partner = pc$mean_partner,
          median_rho_other = pc$median_other, perm_p = pc$perm_p)
        pairs_all[[paste(ln, nm)]] <- cbind(lane = ln, vector = nm, pc$pairs)
      }
    }
    st <- data.table::rbindlist(sc_out); W(st, "step_check"); R$step <- st
    pa <- data.table::rbindlist(pairs_all); W(pa, "step_check_pairs"); R$step_pairs <- pa
    pp <- ggplot2::ggplot(pa[lane == names(lanes)[1]], ggplot2::aes(partner, rho, colour = partner)) + ggplot2::geom_jitter(width = 0.15, height = 0, alpha = 0.7) +
      ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.5, colour = "black") + ggplot2::facet_wrap(~vector) +
      ggplot2::scale_colour_manual(values = c(`FALSE` = "#6b6b66", `TRUE` = "#b3261e"), guide = "none") +
      ggplot2::scale_x_discrete(labels = c(`FALSE` = "other pairs", `TRUE` = "share controls")) +
      ggplot2::labs(x = NULL, y = "Spearman correlation across gene sets", title = paste0("Step check (lane ", names(lanes)[1], "): do groups that share controls look alike?")) + drg_theme()
    drg_save_plot(pp, file.path(fdir, "step_check"), "Each dot is a pair of groups. Red: pairs that share control libraries. If red dots sit higher for the step vectors but not for the gradient, the step comes from the shared controls.", 11, 4.5)
  }

  # ---- rotation tests (optional cross-check) -------------------------------------
  if (isTRUE(cfg$tests$rotation)) {
    drg_log("rotation cross-check (limma fry)")
    ex <- lanes[[ref_lane]]$expr
    if (!is.null(ex)) {
      rt <- data.table::rbindlist(lapply(groups, function(g) {
        q <- drg_group_frame(dat, g); r <- drg_rotation_check(ex[, q$library, drop = FALSE], q, dat$sets, cfg$gsva$minSize, cfg$gsva$maxSize)
        data.table::data.table(group = g, sets_tested = nrow(r), fry_fdr_below_cut = sum(r$fdr < cfg$design$fdr))
      }))
      W(rt, "rotation_fry"); R$rotation <- rt
    }
  }

  # ---- stability (optional) ----------------------------------------------------------
  if (isTRUE(cfg$stability$enabled)) {
    drg_log("stability")
    sg <- if (is.null(cfg$stability$groups)) real_tab[lane == ref_lane & either_hits > 0, group] else cfg$stability$groups
    sl <- if (is.null(cfg$stability$lanes)) ref_lane else cfg$stability$lanes
    sj <- expand.grid(lane = sl, group = sg, stringsAsFactors = FALSE)
    st_to <- isTRUE(cfg$stability$treated_only)
    one_s <- function(i) {
      q <- drg_group_frame(dat, sj$group[i], treated_only = st_to); sc <- drg_lane_scores(lanes[[sj$lane[i]]], sj$group[i], q$library)
      cbind(lane = sj$lane[i], group = sj$group[i], drg_stability_group(sc, q, cfg))
    }
    stb <- data.table::rbindlist(if (cfg$run$cores > 1L) parallel::mclapply(seq_len(nrow(sj)), one_s, mc.cores = cfg$run$cores, mc.preschedule = FALSE) else lapply(seq_len(nrow(sj)), one_s))
    W(stb, "stability"); R$stability <- stb
    ps <- drg_plate_stable(stb); ps[, model := if (st_to) "treated-only" else "with controls"]; W(ps, "stability_plate_stable"); R$plate_stable <- ps
  }

  # ---- optional modules (extra packages) --------------------------------------------------
  R <- drg_run_extras(dat, cfg, lanes, fits_t, ref_lane, W, fdir, R)

  # ---- provenance --------------------------------------------------------------------
  pk <- c("limma", "edgeR", "DESeq2", "GSVA", "data.table", "ggplot2", "yaml", if (isTRUE(cfg$extras$enabled)) c("ComplexHeatmap", "variancePartition", "lme4", "fgsea", "globaltest", "sva", "svglite")); pk <- pk[vapply(pk, drg_have, TRUE)]
  R$provenance <- list(r_version = R.version.string, platform = R.version$platform,
    packages = setNames(vapply(pk, function(p) as.character(utils::packageVersion(p)), ""), pk),
    seed_base = cfg$nulls$seed_base, started = format(Sys.time()), total_seconds = round(proc.time()[["elapsed"]] - t_start, 1),
    config_hash = drg_hash(R$cfg))
  jsonlite::write_json(R$provenance, file.path(run_dir, "provenance.json"), auto_unbox = TRUE, pretty = TRUE)
  saveRDS(R, file.path(run_dir, "results.rds"))
  drg_log("grid finished in ", R$provenance$total_seconds, " s")
  if (stage == "all" && isTRUE(cfg$report$render)) drg_render_report(run_dir, root, cfg)
  invisible(R)
}

#' Render the HTML report for a finished run
#' @param run_dir run folder containing results.rds
#' @param root drgrid folder (holds inst/report/report.Rmd)
#' @param cfg optional configuration; its report$example_notes file (worked readings) is used when given
drg_render_report <- function(run_dir, root = getwd(), cfg = NULL) {
  if (!drg_find_pandoc()) { drg_log("pandoc not found: the HTML report was not written (tables and figures are in the run folder). Install pandoc and run the 'report' stage."); return(invisible(NULL)) }
  tpl <- file.path(root, "inst", "report", "report.Rmd")
  ex <- if (!is.null(cfg) && !is.null(cfg$report$example_notes)) cfg$report$example_notes else tryCatch(readRDS(file.path(run_dir, "results.rds"))$cfg$report$example_notes, error = function(e) NULL); ex <- if (is.null(ex)) "" else as.character(ex)
  out <- rmarkdown::render(tpl, output_file = "report.html", output_dir = run_dir, intermediates_dir = tempdir(),
                           params = list(run_dir = normalizePath(run_dir), guide = file.path(root, "inst", "report", "figures.yml"), examples = ex, confounders = file.path(root, "inst", "report", "confounders.yml")), envir = new.env(), quiet = TRUE)
  drg_log("report written: ", out); invisible(out)
}


#' Write docs/FIGURE_GUIDE.md from the figure explanations used in the report
drg_write_figure_guide <- function(root = getwd()) {
  g <- yaml::read_yaml(file.path(root, "inst", "report", "figures.yml"))
  out <- c("# Figure guide", "", "Every figure in the report has a box with the same explanation. This file collects them in one place.", "")
  for (nm in names(g)) { x <- g[[nm]]
    out <- c(out, paste0("## ", x$title, " (`", nm, "`)"), "", paste0("**What it shows.** ", x$shows), "", paste0("**Axes and colours.** ", x$axes), "", paste0("**How to read it.** ", x$read), "",
             paste0("**What to look for.** ", x$look_for), "", paste0("**What not to conclude.** ", x$not_conclude), "", paste0("**If you see this.** ", x$if_you_see), "", if (!is.null(x$confounders)) c(paste0("**Effects and confounders this figure can reveal.** ", x$confounders), "") else NULL) }
  writeLines(out, file.path(root, "docs", "FIGURE_GUIDE.md")); invisible(file.path(root, "docs", "FIGURE_GUIDE.md"))
}
