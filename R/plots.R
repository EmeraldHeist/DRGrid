# drgrid: figures ------------------------------------------------------------
# All figures use ggplot2 and are saved as PNG with a plain-wording caption file.

drg_plot_design <- function(cells) {
  cells <- data.table::copy(cells)
  cells[, dose_rank := match(dose, sort(unique(dose))), by = group]
  ggplot2::ggplot(cells, ggplot2::aes(factor(dose_rank), group, fill = factor(pmin(N, 2L)))) +
    ggplot2::geom_tile(colour = "white") + ggplot2::facet_wrap(~plate, ncol = 1) +
    ggplot2::scale_fill_manual(values = c(`0` = "#b3261e", `1` = "#cfe3d6", `2` = "#c98a00"), labels = c("empty", "1 library", "2 or more"), name = "libraries") +
    ggplot2::labs(x = "dose level (low to high)", y = NULL, title = "Design coverage: one library per dose per plate expected") + drg_theme()
}

drg_plot_missing <- function(miss, lib) {
  p1 <- ggplot2::ggplot(miss, ggplot2::aes(field, fraction)) + ggplot2::geom_col(fill = "#6b6b66") +
    ggplot2::coord_flip() + ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = NULL, y = "fraction of libraries missing", title = "Missing metadata") + drg_theme()
  p2 <- ggplot2::ggplot(lib, ggplot2::aes(plate, zero_fraction, colour = is_control)) + ggplot2::geom_jitter(width = 0.15, height = 0, alpha = 0.7) +
    ggplot2::labs(x = "plate", y = "fraction of genes with zero count", title = "Zero fraction per library", colour = "control") + drg_theme()
  patchwork::wrap_plots(p1, p2, ncol = 1)
}

drg_plot_counts <- function(lib) {
  p1 <- ggplot2::ggplot(lib, ggplot2::aes(group, assigned, colour = plate)) + ggplot2::geom_jitter(width = 0.2, height = 0, alpha = 0.7) +
    ggplot2::scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    ggplot2::labs(x = NULL, y = "assigned counts per library", title = "Depth by group") + drg_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
  out <- list(p1)
  if ("assigned_over_raw" %in% names(lib)) {
    p2 <- ggplot2::ggplot(lib, ggplot2::aes(raw_reads, assigned)) + ggplot2::geom_point(alpha = 0.6) +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#b3261e") +
      ggplot2::scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) + ggplot2::scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
      ggplot2::labs(x = "raw read pairs", y = "assigned counts", title = "Assigned counts versus raw reads (red: equal)") + drg_theme()
    out[[2]] <- p2
  }
  if ("scale_ratio" %in% names(lib) && any(!is.na(lib$scale_ratio))) {
    out[[length(out) + 1]] <- ggplot2::ggplot(lib[!is.na(scale_ratio)], ggplot2::aes(scale_ratio)) + ggplot2::geom_histogram(bins = 25, fill = "#6b6b66") +
      ggplot2::geom_vline(xintercept = 1, colour = "#b3261e") + ggplot2::labs(x = "matrix total / reference count", y = "libraries", title = "Scale against reference counts (red: 1)") + drg_theme()
  }
  patchwork::wrap_plots(out, nrow = 1)
}

drg_plot_pca <- function(scores, r2) {
  p1 <- ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, colour = plate)) + ggplot2::geom_point(alpha = 0.8) + ggplot2::labs(title = "PCA coloured by plate") + drg_theme()
  r <- data.table::melt(r2[, !"variance_explained"], id.vars = "PC", variable.name = "factor", value.name = "R2")
  p2 <- ggplot2::ggplot(r, ggplot2::aes(PC, R2, fill = factor)) + ggplot2::geom_col(position = "dodge") +
    ggplot2::scale_fill_brewer(palette = "Set2") + ggplot2::labs(y = "share of the component explained", x = NULL, title = "What drives each component") + drg_theme()
  patchwork::wrap_plots(p1, p2, nrow = 1)
}

drg_plot_grid <- function(nulls, title = "Robustness grid: does each group beat its own shuffle null in each lane?") {
  d <- data.table::copy(nulls); d[, label := ifelse(is.na(real), "", as.character(real))]
  ggplot2::ggplot(d, ggplot2::aes(lane, group, fill = status)) + ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 3) +
    ggplot2::scale_fill_manual(values = drg_status_colors, na.value = "#d9d8d2", drop = FALSE) +
    ggplot2::labs(x = "lane", y = NULL, title = title,
                  subtitle = "tile label = real either-hit count; colour = status by the configured cuts", fill = NULL) + drg_theme()
}

drg_plot_nulls <- function(null_list, groups) {
  d <- data.table::rbindlist(lapply(names(null_list), function(k) {
    x <- null_list[[k]]; if (!x$group %in% groups) return(NULL)
    data.table::data.table(lane = x$lane, group = x$group, null = x$null, real = x$real)
  }))
  if (!nrow(d)) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(null)) + ggplot2::geom_histogram(bins = 30, fill = "#9a9a94") +
    ggplot2::geom_vline(ggplot2::aes(xintercept = real), colour = "#b3261e", linewidth = 0.8) +
    ggplot2::facet_grid(group ~ lane, scales = "free") +
    ggplot2::labs(x = "either-hit count under shuffled doses (red line = real)", y = "shuffles", title = "Real count against its own null") + drg_theme()
}

drg_plot_trace <- function(traces, groups) {
  d <- data.table::rbindlist(lapply(traces, function(x) if (x$group %in% groups) cbind(group = x$group, lane = x$lane, x$trace)))
  if (!nrow(d)) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(n, p, colour = lane)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 0.05, fill = "#2e7d4f", alpha = 0.10) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.05, ymax = 0.10, fill = "#c98a00", alpha = 0.12) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi, fill = lane), alpha = 0.12, colour = NA) + ggplot2::geom_line() + ggplot2::geom_point(size = 1) +
    ggplot2::facet_wrap(~group, scales = "free_y") + ggplot2::coord_cartesian(ylim = c(0, 0.5)) +
    ggplot2::labs(x = "shuffles run", y = "empirical p with its interval",
                  title = "Adaptive shuffling: p and its interval as shuffles accumulate", subtitle = "green band: pass zone; amber band: borderline zone") + drg_theme()
}

drg_plot_global <- function(gl) {
  ggplot2::ggplot(gl, ggplot2::aes(lane, group, fill = pmin(-log10(p), 3))) + ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = signif(p, 2)), size = 2.8) +
    ggplot2::scale_fill_gradient(low = "#f4f4f1", high = "#2e7d4f", name = "-log10 p (capped at 3)") +
    ggplot2::labs(x = "lane", y = NULL, title = "Global gradient statistic: empirical p per group and lane") + drg_theme()
}

#' Step check figure: correlation between groups' vectors, pairs that share controls against pairs that do not.
#' Panels use plain wording; the three steps come first and the treated-only gradient (no controls used) last.
drg_plot_step_check <- function(pairs, lane) {
  lev <- c("step_lowest", "step_lowest_group_min", "step_all_treated", "gradient_treated_only")
  lab <- c(step_lowest = "Step: treated at each plate's lowest dose\nminus control",
           step_lowest_group_min = "Step: treated at the group's overall lowest dose\nminus control",
           step_all_treated = "Step: all treated libraries\nminus control",
           gradient_treated_only = "Gradient: slope across treated doses\n(controls not used)")
  d <- data.table::copy(pairs); d <- d[vector %in% lev]; d[, vector := factor(vector, levels = lev, labels = lab[lev])]
  d[, partner := factor(as.character(partner), levels = c("FALSE", "TRUE"))]
  ggplot2::ggplot(d, ggplot2::aes(partner, rho, colour = partner)) + ggplot2::geom_jitter(width = 0.15, height = 0, alpha = 0.7) +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.5, colour = "black") + ggplot2::facet_wrap(~vector, nrow = 2) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#6b6b66", `TRUE` = "#b3261e"), guide = "none") +
    ggplot2::scale_x_discrete(labels = c(`FALSE` = "do not share controls", `TRUE` = "share controls")) +
    ggplot2::labs(x = NULL, y = "Spearman correlation across gene sets", title = paste0("Step check (lane ", lane, "): do groups that share controls look alike?")) + drg_theme()
}

drg_plot_step <- function(pairs, title) {
  ggplot2::ggplot(pairs, ggplot2::aes(partner, rho, colour = partner)) + ggplot2::geom_jitter(width = 0.15, height = 0, alpha = 0.7) +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.5, colour = "black") +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#6b6b66", `TRUE` = "#b3261e"), guide = "none") +
    ggplot2::scale_x_discrete(labels = c(`FALSE` = "do not share controls", `TRUE` = "share controls")) +
    ggplot2::labs(x = NULL, y = "Spearman correlation across gene sets", title = title) + drg_theme()
}

drg_plot_overlap <- function(ov) {
  d <- ov[hits_ref > 0 | hits_lane > 0]
  if (!nrow(d)) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(lane, group, fill = jaccard)) + ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = paste0(shared, "/", hits_lane)), size = 2.8) +
    ggplot2::scale_fill_gradient(low = "#f4f4f1", high = "#2e7d4f", limits = c(0, 1), na.value = "#d9d8d2") +
    ggplot2::labs(x = "lane", y = NULL, title = "Hit-set overlap with the reference lane (Jaccard)", subtitle = "label = shared hits / hits in this lane") + drg_theme()
}
