suppressPackageStartupMessages({library(data.table); library(limma); library(edgeR); library(DESeq2); library(GSVA)})
tmp <- tempfile(); dir.create(tmp)
cfgp <- write_synth(tmp)
cfg <- drg_load_config(cfgp); dat <- drg_read_inputs(cfg)

test_that("config and inputs load", {
  expect_equal(length(cfg$lanes), 1L)
  expect_equal(length(dat$groups), 3L)
  expect_equal(length(dat$groups$G1$controls), 3L)
  expect_equal(dat$groups$G1$block, "B1")
})

test_that("missingness audit finds an empty design cell", {
  d2 <- dat; d2$meta <- d2$meta[library != "G2_P2_3"]; d2$counts <- d2$counts[, d2$meta$library]
  d2$groups$G2$treated <- setdiff(d2$groups$G2$treated, "G2_P2_3")
  r <- drg_audit_missingness(d2, cfg)
  expect_true(any(r$tables$design_cell_summary$empty_cells > 0))
  expect_equal(r$flags[check == "design cells (group x plate x dose)", status], "REVIEW")
})

test_that("count audit flags a doubled matrix against reference totals and raw reads", {
  d2 <- dat; d2$meta[, reference_total := colSums(dat$counts)]; d2$meta[, raw_reads := colSums(dat$counts) * 0.8]
  d2$counts <- dat$counts * 2
  r <- drg_audit_counts(d2, cfg)
  expect_equal(r$flags[check == "scale versus reference counts", status], "REVIEW")
  expect_equal(r$flags[check == "assigned counts versus raw reads", status], "STOP")
})

test_that("design audit flags a carrier confounded with one block", {
  r <- drg_audit_design(dat, cfg)
  expect_equal(r$flags[check == "carrier confounded with a control block", status], "REVIEW")
  expect_equal(r$flags[check == "control position", status], "REVIEW")
})

lane <- drg_build_lane(cfg$lanes[[1]], dat, cfg, tempfile())
q1 <- drg_group_frame(dat, "G1"); s1 <- drg_lane_scores(lane, "G1", q1$library)

test_that("planted responder is detected, flat groups are not", {
  expect_gt(drg_count_limma(s1, q1), 0)
  q2 <- drg_group_frame(dat, "G2"); s2 <- drg_lane_scores(lane, "G2", q2$library)
  expect_lte(drg_count_limma(s2, q2), 1)
})

test_that("fast engine matches the exact limma engine shuffle by shuffle", {
  ctx <- drg_fast_prepare(s1, q1)
  ex <- vapply(1:15, function(k) drg_count_limma(s1, drg_shuffle_group(q1, 100L + k)), 1)
  fa <- vapply(1:15, function(k) drg_count_fast(ctx, drg_shuffle_group(q1, 100L + k)), 1)
  expect_equal(fa, ex)
})

test_that("adaptive null stops early when the answer is clear and is a prefix of the full run", {
  cfg2 <- cfg; cfg2$nulls$engine <- "fast"
  r <- drg_null_either(s1, q1, cfg2)
  expect_equal(r$status, "pass")
  expect_lte(r$n, cfg2$nulls$B_max)
  cfg3 <- cfg2; cfg3$nulls$adaptive <- FALSE; cfg3$nulls$B_max <- 400L
  full <- drg_null_either(s1, q1, cfg3)
  expect_equal(r$null, full$null[seq_len(r$n)])
})

test_that("interval and zone helpers behave", {
  iv <- drg_p_interval(0, 1000, 0.99); expect_lt(iv[["hi"]], 0.01)
  expect_equal(drg_zone(0.2, 0.3, 0.05, 0.10), "fails")
  expect_true(is.na(drg_zone(0.03, 0.2, 0.05, 0.10)))
})

test_that("step check recovers shared-control pairs", {
  v <- drg_step_vectors(lane$score, dat, "lowest")
  pc <- drg_partner_check(v, c(G1 = "B1", G2 = "B1", G3 = "B2"), nperm = 200)
  expect_equal(pc$n_partner, 1L)
})

# ---- optional modules ----------------------------------------------------------------------
qt1 <- drg_group_frame(dat, "G1", treated_only = TRUE); qt2 <- drg_group_frame(dat, "G2", treated_only = TRUE)

test_that("global test separates the planted responder from a flat group", {
  skip_if_not_installed("globaltest")
  g1 <- drg_globaltest_group(lane$expr, qt1, dat$sets, 5L, 500L); g2 <- drg_globaltest_group(lane$expr, qt2, dat$sets, 5L, 500L)
  expect_lt(g1$all_genes_p, 0.01); expect_gt(g2$all_genes_p, 0.01)
  expect_gt(sum(g1$sets$fdr < 0.05, na.rm = TRUE), 0)
})

test_that("fgsea returns a table with adjusted p-values", {
  skip_if_not_installed("fgsea")
  r <- drg_fgsea_group(lane$expr, qt1, dat$sets, 5L, 500L)
  expect_true(all(c("set_id", "padj") %in% names(r))); expect_gt(sum(r$padj < 0.05, na.rm = TRUE), 0)
})

test_that("variance partition (lme4 fallback or variancePartition) gives fractions that sum to about one", {
  skip_if_not_installed("lme4")
  vp <- drg_varpart(lane$expr, dat$meta, n_genes = 20L, seed = 1L)
  tot <- rowSums(vp$per_gene[, .(group, plate, vehicle, control_status, Residuals)], na.rm = TRUE)
  expect_true(all(abs(tot - 1) < 1e-6))
})

test_that("sva returns a number of surrogate variables", {
  skip_if_not_installed("sva")
  s <- drg_sva_group(lane$expr, q1); expect_true(is.numeric(s$n_sv))
})

test_that("simulator plants an effect in the chosen sets and none at beta = 0", {
  base <- drg_sim_base(dat$counts)
  sets <- dat$sets["S1"]; names(sets) <- "S1"
  a <- drg_sim_dataset(base, sets, 0.5, "S1", seed = 3); b <- drg_sim_dataset(base, sets, 0, "S1", seed = 3)
  expect_equal(dim(a$counts), c(nrow(dat$counts), 24L))
  x <- log10(a$meta$dose + 1e-9); g <- sets$S1; tr <- !a$meta$is_control
  slope <- function(m) mean(apply(log1p(m$counts[g, tr]), 1, function(y) stats::cor(y, x[tr], method = "spearman")))
  expect_gt(abs(slope(a)), abs(slope(b)))
})

test_that("the near-cut guard keeps shuffling when p sits near a cut", {
  cfg2 <- cfg; cfg2$nulls$engine <- "fast"; cfg2$nulls$cut_guard_margin <- 0.5; cfg2$nulls$B_max <- 300L
  r <- drg_null_either(s1, q1, cfg2); expect_equal(r$n, 300L)
})

test_that("treated-only null runs on a treated-only frame and detects the planted gradient", {
  cfg2 <- cfg; cfg2$nulls$engine <- "fast"
  r <- drg_null_either(s1[, qt1$library, drop = FALSE], qt1, cfg2)
  expect_equal(r$status, "pass"); expect_gt(r$real, 0)
})

test_that("leave-one-plate-out stability returns flips and the 2-of-3 summary", {
  cfg2 <- cfg; cfg2$nulls$engine <- "fast"; cfg2$stability <- list(enabled = TRUE, plates = TRUE, plate_label_shuffle = FALSE, B_max = 200L, treated_only = TRUE)
  st <- drg_stability_group(s1[, qt1$library, drop = FALSE], qt1, cfg2)
  expect_equal(nrow(st), 3L); expect_true("direction_flips" %in% names(st))
  ps <- drg_plate_stable(cbind(lane = "A", group = "G1", st)); expect_true(ps$plate_stable)
})
