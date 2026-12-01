# drgrid: audits (missingness, counts, design, variation) -------------------
# Every audit returns list(tables = ..., flags = ..., plots = ...). Flags are prompts, not gates.

# ---- M1 missingness ------------------------------------------------------
#' Missingness audit: metadata gaps, empty design cells, zero-inflated libraries
#' @param dat object from drg_read_inputs
#' @param cfg configuration
drg_audit_missingness <- function(dat, cfg) {
  m <- dat$meta; fl <- list(); tb <- list()
  # metadata fields
  fields <- c("dose", "plate", "block", "vehicle", "well", "raw_reads", "reference_total")
  miss <- data.table::rbindlist(lapply(fields, function(f) data.table::data.table(
    field = f, n_missing = sum(is.na(m[[f]])), n_libraries = nrow(m), fraction = mean(is.na(m[[f]])))))
  tb$metadata_missing <- miss
  req <- c("dose", "plate", "block")
  for (f in req) {
    k <- miss[field == f]
    fl[[length(fl) + 1]] <- drg_flag(paste0("missing metadata: ", f),
      if (k$n_missing == 0) "OK" else "STOP", paste0("any missing '", f, "' is a STOP; the models need it"),
      paste0(k$n_missing, " of ", k$n_libraries, " libraries missing"))
  }
  for (f in c("vehicle", "well", "raw_reads", "reference_total")) {
    k <- miss[field == f]
    partial_ok <- f == "reference_total" && k$n_missing < k$n_libraries   # reference counts are often available for a subset only
    fl[[length(fl) + 1]] <- drg_flag(paste0("optional metadata: ", f),
      if (k$n_missing == 0 || partial_ok) "OK" else "REVIEW",
      paste0("optional field; checks that use '", f, "' are skipped when it is missing"),
      paste0(k$n_missing, " of ", k$n_libraries, " libraries missing"))
  }
  # design cells: group x plate x dose level (treated libraries only)
  trt <- m[is_control == FALSE]
  doses <- trt[, .(dose_levels = list(sort(unique(dose)))), by = group]
  plates <- sort(unique(m$plate))
  cells <- data.table::rbindlist(lapply(seq_len(nrow(doses)), function(i) {
    g <- doses$group[i]; dl <- doses$dose_levels[[i]]
    grid <- data.table::CJ(group = g, plate = plates, dose = dl)
    obs <- trt[group == g, .N, by = .(group, plate, dose)]
    z <- merge(grid, obs, by = c("group", "plate", "dose"), all.x = TRUE)
    z[is.na(N), N := 0L]; z
  }))
  tb$design_cells <- cells
  cs <- cells[, .(cells = .N, empty_cells = sum(N == 0), duplicated_cells = sum(N > 1),
                  dose_levels = data.table::uniqueN(dose)), by = group]
  cs[, fully_balanced := empty_cells == 0 & duplicated_cells == 0]
  tb$design_cell_summary <- cs
  nb <- sum(!cs$fully_balanced)
  fl[[length(fl) + 1]] <- drg_flag("design cells (group x plate x dose)",
    if (nb == 0) "OK" else "REVIEW",
    paste0("a cell with fewer than ", cfg$flags$min_libs_per_cell_review, " library is empty; each group should have one library per dose per plate"),
    paste0(sum(cs$fully_balanced), " of ", nrow(cs), " groups fully balanced; ", sum(cs$empty_cells), " empty cell(s) in ", sum(cs$empty_cells > 0), " group(s)"))
  # library-level zero fraction
  zf <- colMeans(dat$counts == 0)
  lib <- data.table::data.table(library = colnames(dat$counts), zero_fraction = zf,
                                detected = colSums(dat$counts > 0))
  lib <- merge(lib, m[, .(library, group, plate, dose, is_control)], by = "library")
  tb$library_zero_fraction <- lib
  bad <- sum(lib$zero_fraction > cfg$flags$zero_fraction_review)
  fl[[length(fl) + 1]] <- drg_flag("library zero fraction",
    if (bad == 0) "OK" else "REVIEW",
    paste0("a library with more than ", drg_pct(cfg$flags$zero_fraction_review, 0), " zero entries is flagged"),
    paste0(bad, " library(ies) flagged; median zero fraction ", drg_pct(stats::median(zf))))
  # does missingness line up with plate or dose?
  kt <- tryCatch(stats::kruskal.test(zero_fraction ~ factor(plate), data = lib)$p.value, error = function(e) NA_real_)
  tb$zero_vs_plate_p <- kt
  fl[[length(fl) + 1]] <- drg_flag("zero fraction by plate", if (is.na(kt) || kt > 0.05) "OK" else "REVIEW",
    "Kruskal-Wallis p below 0.05 means zero-inflation differs between plates (descriptive)",
    paste0("p = ", signif(kt, 3)))
  # gene-level
  gz <- rowMeans(dat$counts == 0)
  tb$gene_zero_summary <- data.table::data.table(
    genes = nrow(dat$counts), zero_in_all_libraries = sum(gz == 1), zero_in_over_half = sum(gz > 0.5))
  list(tables = tb, flags = drg_bind_flags(fl))
}

# ---- M2 count and read audit ---------------------------------------------
#' Count and read audit
#' @return tables per library (size, detected genes, assigned/raw, ratio to reference) and flags
drg_audit_counts <- function(dat, cfg) {
  fl <- list(); tb <- list()
  if (cfg$input$value_type != "counts") {
    return(list(tables = tb, flags = drg_flag("count audit", "OK", "input is log-scale; count checks skipped", "skipped")))
  }
  cn <- dat$counts; m <- dat$meta
  lib <- data.table::data.table(library = colnames(cn), assigned = colSums(cn),
                                detected_ge1 = colSums(cn > 0), detected_ge10 = colSums(cn >= 10))
  sf <- DESeq2::estimateSizeFactorsForMatrix(round(cn))
  lib[, size_factor := sf / exp(mean(log(sf)))]
  lib <- merge(lib, m, by = "library", sort = FALSE)
  ls <- log10(lib$assigned); z <- (ls - stats::median(ls)) / (1.4826 * stats::mad(ls, constant = 1))
  lib[, depth_robust_z := z]
  nout <- sum(abs(z) > cfg$flags$depth_mad_z)
  fl[[1]] <- drg_flag("library depth outliers", if (nout == 0) "OK" else "REVIEW",
    paste0("robust z of log10 depth beyond +/-", cfg$flags$depth_mad_z),
    paste0(nout, " library(ies) flagged; depth ranges ", format(min(lib$assigned), big.mark = ","), " to ", format(max(lib$assigned), big.mark = ",")))
  sfr <- max(lib$size_factor) / min(lib$size_factor)
  fl[[2]] <- drg_flag("size-factor spread", if (sfr <= cfg$flags$size_factor_ratio_review) "OK" else "REVIEW",
    paste0("largest/smallest DESeq2 size factor above ", cfg$flags$size_factor_ratio_review, " is flagged"),
    paste0("ratio ", round(sfr, 1)))
  if (any(!is.na(lib$raw_reads))) {
    lib[, assigned_over_raw := assigned / raw_reads]
    exceed <- mean(lib$assigned_over_raw > cfg$flags$assigned_over_raw_review, na.rm = TRUE)
    st <- if (exceed == 0) "OK" else if (exceed > cfg$flags$assigned_over_raw_stop_fraction) "STOP" else "REVIEW"
    fl[[3]] <- drg_flag("assigned counts versus raw reads", st,
      paste0("assigned counts above raw read pairs cannot happen if one count is one pair; REVIEW if any, STOP if over ",
             drg_pct(cfg$flags$assigned_over_raw_stop_fraction, 0), " of libraries"),
      paste0(drg_pct(exceed, 0), " of libraries exceed 1; median assigned/raw = ", round(stats::median(lib$assigned_over_raw, na.rm = TRUE), 2),
             if (exceed > 0) ". Counting may have counted each read of a pair separately" else ""))
  } else fl[[3]] <- drg_flag("assigned counts versus raw reads", "REVIEW", "needs a raw_reads column", "skipped: no raw read numbers")
  if (any(!is.na(lib$reference_total))) {
    lib[, scale_ratio := assigned / reference_total]
    r <- lib$scale_ratio[!is.na(lib$scale_ratio)]; rg <- cfg$flags$scale_ratio_review
    md <- stats::median(r); cv <- stats::sd(r) / mean(r)
    fl[[4]] <- drg_flag("scale versus reference counts", if (md >= rg[1] && md <= rg[2]) "OK" else "REVIEW",
      paste0("median ratio to the reference counts outside ", rg[1], " to ", rg[2], " is flagged"),
      paste0("n = ", length(r), " libraries; median ratio ", round(md, 3), " (range ", round(min(r), 3), " to ", round(max(r), 3), "; CV ", round(cv, 3), ")",
             if (cv < 0.05 && abs(md - 1) > 0.1) ". The ratio is nearly constant, so this looks like a uniform scale difference" else ""))
  } else fl[[4]] <- drg_flag("scale versus reference counts", "REVIEW", "needs a reference_total column", "skipped: no reference counts")
  tb$libraries <- lib
  list(tables = tb, flags = drg_bind_flags(fl))
}

# ---- M3 design audit -----------------------------------------------------
#' Minimum detectable slope for one group (80% power, alpha 0.05 by default), in residual SDs per unit of x
drg_min_detectable_slope <- function(q, cfg, treated_only = FALSE) {
  d <- if (treated_only) q[treated == TRUE] else q
  Z <- stats::model.matrix(~plate_f, d)
  x <- d$x
  xr <- x - Z %*% solve(crossprod(Z), crossprod(Z, x))
  sxx <- sum(xr^2); df <- nrow(d) - ncol(Z) - 1L
  if (df < 1 || sxx <= 0) return(NA_real_)
  (stats::qt(1 - cfg$design$alpha / 2, df) + stats::qt(cfg$design$power, df)) / sqrt(sxx)
}

#' Design audit: control structure, carrier table, control position, minimum detectable slope
drg_audit_design <- function(dat, cfg) {
  m <- dat$meta; fl <- list(); tb <- list()
  # control blocks
  blk <- data.table::rbindlist(lapply(dat$groups, function(g) data.table::data.table(
    group = g$group, block = g$block, treated = length(g$treated), controls = length(g$controls))))
  blk[, groups_in_block := .N, by = block]
  blk[, partner := vapply(seq_len(.N), function(i) paste(setdiff(group[block == block[i]], group[i]), collapse = ", "), "")]
  vh <- m[, .(vehicle = paste(sort(unique(stats::na.omit(vehicle))), collapse = "/")), by = .(group, block)]
  tb$blocks <- merge(blk, vh, by = c("group", "block"), all.x = TRUE)
  cv <- m[is_control == TRUE, .(control_vehicle = paste(sort(unique(stats::na.omit(vehicle))), collapse = "/")), by = block]
  carrier <- merge(tb$blocks, cv, by = "block", all.x = TRUE)
  carrier[, vehicle_matches_control := vehicle == control_vehicle]
  tb$carrier <- carrier
  if (any(!is.na(m$vehicle))) {
    nv <- data.table::uniqueN(stats::na.omit(m$vehicle))
    single <- carrier[, .(g = .N), by = vehicle][g == min(g)]
    mism <- sum(!carrier$vehicle_matches_control, na.rm = TRUE)
    fl[[1]] <- drg_flag("carrier matches control", if (mism == 0) "OK" else "STOP",
      "treated libraries and their controls should share a vehicle",
      paste0(mism, " group(s) with a mismatch; ", nv, " vehicle(s) in the data"))
    minority <- carrier[, .N, by = vehicle][order(N)][1]
    if (nv > 1) fl[[2]] <- drg_flag("carrier confounded with a control block", "REVIEW",
      "carrier cannot be separated from the group when it is constant within a block",
      paste0("vehicles: ", paste(unique(carrier$vehicle), collapse = ", "), "; groups using '", minority$vehicle, "': ",
             paste(carrier[vehicle == minority$vehicle, group], collapse = ", ")))
  } else fl[[1]] <- drg_flag("carrier", "REVIEW", "needs a vehicle column", "skipped")
  # shared controls
  sh <- sum(blk$groups_in_block > 1)
  fl[[length(fl) + 1]] <- drg_flag("shared controls", if (sh == 0) "OK" else "REVIEW",
    "groups that share control libraries have correlated errors; results are not independent",
    paste0(sh, " of ", nrow(blk), " groups share controls with another group"))
  # control position
  if (any(!is.na(m$well))) {
    wr <- function(w) substr(w, 1, 1)
    cw <- unique(wr(m$well[m$is_control])); tw <- unique(wr(m$well[!m$is_control]))
    conf <- length(intersect(cw, tw)) == 0
    tb$well_rows <- data.table::data.table(role = c("control", "treated"), well_rows = c(paste(sort(cw), collapse = ","), paste(sort(tw), collapse = ",")))
    fl[[length(fl) + 1]] <- drg_flag("control position", if (conf && isTRUE(cfg$flags$control_well_confound_review)) "REVIEW" else "OK",
      "if controls and treated libraries occupy different well rows, the control-versus-treated step is confounded with position",
      paste0("control well rows: ", paste(sort(cw), collapse = ","), "; treated well rows: ", paste(sort(tw), collapse = ",")))
  }
  # minimum detectable slope
  mds <- data.table::rbindlist(lapply(names(dat$groups), function(g) {
    q <- drg_group_frame(dat, g)
    data.table::data.table(group = g, libraries = nrow(q), treated = sum(q$treated),
      mds_controls_included = drg_min_detectable_slope(q, cfg, FALSE),
      mds_treated_only = drg_min_detectable_slope(q, cfg, TRUE))
  }))
  tb$min_detectable_slope <- mds
  list(tables = tb, flags = drg_bind_flags(fl))
}

# ---- M4 variation audit --------------------------------------------------
#' Share of variance in the top principal components explained by plate, group, vehicle and control status
#' @param expr log-scale matrix (genes x libraries)
drg_audit_variation <- function(dat, cfg, expr) {
  m <- dat$meta[match(colnames(expr), library)]
  keep <- apply(expr, 1, stats::var) > 0
  pc <- stats::prcomp(t(expr[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  ve <- pc$sdev^2 / sum(pc$sdev^2)
  r2 <- function(y, f) { f <- factor(f); if (nlevels(f) < 2) return(NA_real_); summary(stats::lm(y ~ f))$r.squared }
  facs <- list(plate = m$plate, group = m$group, vehicle = m$vehicle, control_status = m$is_control)
  npc <- min(5L, ncol(pc$x))
  r2tab <- data.table::rbindlist(lapply(seq_len(npc), function(k) {
    data.table::data.table(PC = paste0("PC", k), variance_explained = ve[k],
      data.table::as.data.table(lapply(facs, function(f) r2(pc$x[, k], f))))
  }))
  scores <- data.table::data.table(library = m$library, PC1 = pc$x[, 1], PC2 = pc$x[, 2], plate = m$plate, group = m$group,
                                   is_control = m$is_control, vehicle = m$vehicle)
  # within each treated group: share of its PC1 explained by plate versus dose
  within <- data.table::rbindlist(lapply(names(dat$groups), function(g) {
    q <- drg_group_frame(dat, g)
    ids <- q$library; e <- expr[, ids, drop = FALSE]; kk <- apply(e, 1, stats::var) > 0
    if (sum(kk) < 10) return(NULL)
    p1 <- stats::prcomp(t(e[kk, ]), center = TRUE)$x[, 1]
    data.table::data.table(group = g, r2_plate = r2(p1, q$plate), r2_dose = suppressWarnings(summary(stats::lm(p1 ~ q$x))$r.squared))
  }))
  fl <- drg_flag("plate versus dose in the top components",
    if (any(r2tab$plate[1:2] > 0.3, na.rm = TRUE)) "REVIEW" else "OK",
    "plate explaining over 30% of PC1 or PC2 is flagged (descriptive; plate stays a fixed effect in every model)",
    paste0("plate R2 on PC1 = ", round(r2tab$plate[1], 2), ", PC2 = ", round(r2tab$plate[2], 2)))
  list(tables = list(pc_r2 = r2tab, pc_scores = scores, within_group = within), flags = fl)
}
