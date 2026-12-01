# drgrid: step check, stability and evidence summary -----------------------

# ---- step check across groups that share controls -------------------------
#' Step vector per group: lowest treated dose minus the same-plate control, averaged over plates (or all treated minus control)
#' @param score sets x libraries matrix for the lane (pooled lanes)
#' @param dat inputs
#' @param definition "lowest" (lowest treated dose present on each plate), "lowest_group_min" (the group's overall lowest
#'   treated dose, using only plates where that dose exists; the definition used in the original analysis) or "all_treated"
#'   (mean of all treated libraries on that plate)
drg_step_vectors <- function(score, dat, definition = c("lowest", "lowest_group_min", "all_treated")) {
  definition <- match.arg(definition)
  out <- list()
  for (g in names(dat$groups)) {
    q <- drg_group_frame(dat, g); low_g <- min(q$dose[q$treated])
    steps <- list()
    for (pl in unique(q$plate)) {
      ctl <- q[treated == FALSE & plate == pl]; trt <- q[treated == TRUE & plate == pl]
      if (!nrow(ctl) || !nrow(trt)) next
      cs <- rowMeans(score[, ctl$library, drop = FALSE])
      if (definition == "lowest") {
        low <- trt[dose == min(dose)]; ts <- rowMeans(score[, low$library, drop = FALSE])
      } else if (definition == "lowest_group_min") {
        low <- trt[dose == low_g]; if (!nrow(low)) next; ts <- rowMeans(score[, low$library, drop = FALSE])
      } else ts <- rowMeans(score[, trt$library, drop = FALSE])
      steps[[pl]] <- ts - cs
    }
    if (length(steps)) out[[g]] <- Reduce(`+`, steps) / length(steps)
  }
  do.call(cbind, out)
}

#' Compare correlation of step vectors between groups that share controls with groups that do not
#' @param vecs sets x groups matrix of vectors (step vectors or gradient slopes)
#' @param blocks named character vector group -> block
#' @param nperm permutations for the check that picks the same number of pairs at random
drg_partner_check <- function(vecs, blocks, nperm = 10000L, seed = 1L) {
  gs <- colnames(vecs); R <- stats::cor(vecs, method = "spearman")
  pr <- t(utils::combn(gs, 2))
  d <- data.table::data.table(a = pr[, 1], b = pr[, 2])
  d[, rho := R[cbind(a, b)]]
  d[, partner := blocks[a] == blocks[b]]
  d[, rank_among_all := rank(-rho)]
  np <- sum(d$partner)
  set.seed(seed)
  mp <- if (np > 0) mean(d$rho[d$partner]) else NA_real_
  perm <- if (np > 0) replicate(nperm, mean(sample(d$rho, np))) else NA
  list(pairs = d, mean_partner = mp, median_other = stats::median(d$rho[!d$partner]),
       perm_p = if (np > 0) (1 + sum(perm >= mp)) / (nperm + 1) else NA_real_, n_partner = np, n_other = sum(!d$partner))
}

# ---- stability ------------------------------------------------------------
#' Leave one plate out with a same-size null, and a plate-label shuffle
#' @param score sets x libraries matrix
#' @param q group frame
#' @param cfg configuration
drg_stability_group <- function(score, q, cfg) {
  fdr <- cfg$design$fdr; res <- list()
  real_full <- drg_count_limma(score, q, fdr)
  fit_full <- drg_fit_group(score, q); hits_full <- fit_full[either_q < fdr, set_id]
  if (isTRUE(cfg$stability$plates)) {
    sub_cfg <- cfg; sub_cfg$nulls$B_max <- cfg$stability$B_max
    for (pl in unique(q$plate)) {
      qp <- data.table::copy(q[plate != pl]); qp[, plate_f := factor(plate)]
      pos <- qp$dose[qp$treated & qp$dose > 0]
      if (sum(qp$treated) < 5 || !length(pos) || data.table::uniqueN(qp$plate) < 2) next
      attr(qp, "min_dose") <- min(pos); qp[, x := log10(1 + dose / min(pos))]
      r <- drg_null_either(score, qp, sub_cfg, engine = cfg$nulls$engine)
      fp <- drg_fit_group(score, qp); hp <- fp[either_q < fdr, set_id]; sh <- intersect(hits_full, hp)
      flips <- if (length(sh)) sum(sign(fit_full[match(sh, set_id), l1_slope]) != sign(fp[match(sh, set_id), l1_slope])) else 0L
      res[[length(res) + 1]] <- data.table::data.table(kind = "leave_one_plate_out", detail = paste0("drop ", pl),
        real_full = real_full, real = r$real, null_p95 = r$p95, p = r$p, status = r$status, n_shuffles = r$n,
        shared_hits = length(sh), direction_flips = flips)
    }
  }
  if (isTRUE(cfg$stability$plate_label_shuffle)) {
    B <- cfg$stability$B_max; set.seed(as.integer(cfg$nulls$seed_base) + 7000L)
    cnt <- vapply(seq_len(B), function(k) {
      qq <- data.table::copy(q); qq[, plate_f := factor(sample(plate))]
      drg_count_limma(score, qq, fdr)
    }, numeric(1))
    res[[length(res) + 1]] <- data.table::data.table(kind = "plate_label_shuffle", detail = paste0("B=", B),
      real_full = real_full, real = real_full, null_p95 = stats::quantile(cnt, 0.95, names = FALSE),
      p = (1 + sum(cnt >= real_full)) / (B + 1), status = NA_character_, n_shuffles = B, shared_hits = NA_integer_, direction_flips = NA_integer_)
  }
  data.table::rbindlist(res, fill = TRUE)
}

#' Summarise leave-one-plate-out results with the 2-of-3 rule
#' plate-stable = at least 2 of the re-runs beat their own same-size null (status pass) and no direction flip among retained hits
drg_plate_stable <- function(stab) {
  x <- stab[kind == "leave_one_plate_out"]
  x[, .(reruns = .N, reruns_pass = sum(status == "pass"), reruns_borderline = sum(status == "borderline"),
        direction_flips = sum(direction_flips, na.rm = TRUE), hits_full = real_full[1],
        plate_stable = sum(status == "pass") >= 2 & sum(direction_flips, na.rm = TRUE) == 0), by = .(lane, group)]
}

# ---- evidence summary -------------------------------------------------------
#' Overlap of hit sets between lanes and direction agreement
#' @param fits named list lane -> group -> fit table (from drg_fit_group)
drg_overlap_table <- function(fits, ref_lane, fdr = 0.05) {
  out <- list()
  for (g in names(fits[[ref_lane]])) {
    ref <- fits[[ref_lane]][[g]]; rh <- ref[either_q < fdr, set_id]
    for (ln in names(fits)) {
      x <- fits[[ln]][[g]]; if (is.null(x)) next
      h <- x[either_q < fdr, set_id]; sh <- intersect(rh, h)
      flips <- if (length(sh)) sum(sign(ref[match(sh, set_id), l1_slope]) != sign(x[match(sh, set_id), l1_slope])) else 0L
      out[[length(out) + 1]] <- data.table::data.table(group = g, lane = ln, reference = ref_lane, hits_ref = length(rh), hits_lane = length(h),
        shared = length(sh), jaccard = if (length(union(rh, h))) length(sh) / length(union(rh, h)) else NA_real_, direction_flips_shared = flips)
    }
  }
  data.table::rbindlist(out)
}

#' Count of lanes where each group passes its own null
drg_k_of_n <- function(null_table) {
  null_table[, .(lanes_run = .N, lanes_pass = sum(status == "pass"), lanes_borderline = sum(status == "borderline"),
                 lanes_fail = sum(status == "fails")), by = group]
}
