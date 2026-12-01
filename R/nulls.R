# drgrid: shuffle nulls (exact and fast engines, adaptive stopping) ----------
# Null: treated doses shuffled within plate, controls kept at dose 0, plate fixed in the model.
# Shuffle k uses set.seed(seed_base + k), so the first n shuffles are the same however many are run.

#' Shuffle treated doses within plate and recompute the dose coordinate
#' @param q group frame
#' @param seed integer seed
drg_shuffle_group <- function(q, seed) {
  q <- data.table::copy(q)
  set.seed(seed)
  md <- attr(q, "min_dose")
  for (pl in unique(q$plate[q$treated])) {
    ix <- which(q$treated & q$plate == pl)
    if (length(ix) > 1L) q$dose[ix] <- q$dose[ix][sample.int(length(ix))]
  }
  q[, x := log10(1 + dose / md)]
  q
}

#' Prepare the fast engine: residualize the scores on the fixed covariates once (Frisch-Waugh-Lovell)
#' @param score sets x libraries matrix
#' @param q group frame
drg_fast_prepare <- function(score, q) {
  y <- score[, q$library, drop = FALSE]
  Z <- if (data.table::uniqueN(q$plate_f) > 1L) stats::model.matrix(~plate_f, q) else matrix(1, nrow(q), 1)
  M <- diag(nrow(Z)) - Z %*% solve(crossprod(Z), t(Z))
  Yr <- y %*% M
  list(Yr = Yr, SSy = rowSums(Yr^2), M = M, n = nrow(Z), pz = ncol(Z), nsets = nrow(y))
}

# moderated statistics for one design column set
.fast_mod <- function(ctx, Xr, m) {
  G <- crossprod(Xr)
  B <- solve(G, t(ctx$Yr %*% Xr))              # m x sets
  ssr <- colSums(B * (G %*% B))
  rss <- pmax(ctx$SSy - ssr, 0)
  df <- ctx$n - ctx$pz - m
  s2 <- rss / df
  sq <- limma::squeezeVar(s2, rep(df, length(s2)))
  dft <- pmin(df + sq$df.prior, df * length(s2))
  list(B = B, G = G, ssr = ssr, vpost = sq$var.post, dft = dft)
}

#' Either-hit count with the fast engine for a (shuffled) group frame
drg_count_fast <- function(ctx, q, fdr = 0.05) {
  x <- q$x
  Xr <- ctx$M %*% cbind(x, x^2)
  r1 <- .fast_mod(ctx, Xr[, 1, drop = FALSE], 1L)
  t1 <- r1$B[1, ] / sqrt(r1$vpost / r1$G[1, 1])
  p1 <- 2 * stats::pt(-abs(t1), r1$dft)
  r2 <- .fast_mod(ctx, Xr, 2L)
  Fv <- (r2$ssr / 2) / r2$vpost
  p2 <- stats::pf(Fv, 2, r2$dft, lower.tail = FALSE)
  sum(drg_bh(p1) < fdr | drg_bh(p2) < fdr)
}

#' Global statistic with the fast engine (mean squared moderated t of the slope, treated-only frame)
drg_global_fast <- function(ctx, q) {
  Xr <- ctx$M %*% cbind(q$x)
  r1 <- .fast_mod(ctx, Xr, 1L)
  t1 <- r1$B[1, ] / sqrt(r1$vpost / r1$G[1, 1])
  mean(t1^2)
}

#' Exact binomial interval for the empirical p after k exceedances in n shuffles
drg_p_interval <- function(k, n, level = 0.99) {
  a <- (1 - level) / 2
  lo <- if (k == 0) 0 else stats::qbeta(a, k, n - k + 1)
  hi <- if (k == n) 1 else stats::qbeta(1 - a, k + 1, n - k)
  c(p = (1 + k) / (n + 1), lo = (1 + n * lo) / (n + 1), hi = (1 + n * hi) / (n + 1))
}

#' Which zone an interval sits in: pass (p <= cut_pass), borderline (up to cut_borderline), fails (above), or NA if it straddles
drg_zone <- function(lo, hi, cut_pass, cut_border) {
  if (hi <= cut_pass) "pass" else if (lo > cut_pass && hi <= cut_border) "borderline" else if (lo > cut_border) "fails" else NA_character_
}

#' Status by the configured cuts on the full null: pass = real above the 95th percentile and p <= cut_pass
drg_status <- function(real, null, cfg) {
  n <- length(null); k <- sum(null >= real)
  p <- (1 + k) / (n + 1)
  p95 <- stats::quantile(null, 0.95, names = FALSE)
  if (real > p95 && p <= cfg$nulls$cut_pass) "pass"
  else if (p > cfg$nulls$cut_pass && p <= cfg$nulls$cut_borderline) "borderline"
  else "fails"
}

#' Run a shuffle null with optional adaptive stopping
#' @param stat_fun function(q_shuffled) -> number (the statistic recomputed on a shuffled frame)
#' @param q0 unshuffled group frame
#' @param real the statistic on the real labels
#' @param cfg configuration
#' @return list with the null vector, p with interval, zone, status, shuffles used and stopping reason
drg_run_null <- function(stat_fun, q0, real, cfg) {
  nl <- cfg$nulls; null <- numeric(0); reason <- "B_max reached"
  seed0 <- as.integer(nl$seed_base); trace <- list(); streak <- 0L; last_zone <- NA_character_; confirm <- max(1L, as.integer(if (is.null(nl$confirm_blocks)) 1L else nl$confirm_blocks))
  repeat {
    n0 <- length(null)
    blk <- if (isTRUE(nl$adaptive) && nl$stopping != "none") nl$block_size else nl$B_max
    todo <- seq(n0 + 1L, min(n0 + blk, nl$B_max))
    null <- c(null, vapply(todo, function(k) stat_fun(drg_shuffle_group(q0, seed0 + k)), numeric(1)))
    n <- length(null); k <- sum(null >= real)
    iv0 <- drg_p_interval(k, n, nl$ci_level)
    trace[[length(trace) + 1L]] <- data.frame(n = n, exceed = k, p = iv0[["p"]], lo = iv0[["lo"]], hi = iv0[["hi"]])
    if (n >= nl$B_max) break
    if (isTRUE(nl$adaptive) && n >= nl$B_min) {
      if (nl$stopping == "zone") {
        iv <- drg_p_interval(k, n, nl$ci_level)
        z <- drg_zone(iv[["lo"]], iv[["hi"]], nl$cut_pass, nl$cut_borderline)
        gm <- if (is.null(nl$cut_guard_margin)) 0 else nl$cut_guard_margin
        if (gm > 0 && any(abs(iv[["p"]] - c(nl$cut_pass, nl$cut_borderline)) <= gm)) z <- NA_character_   # guard: keep shuffling when p sits near a cut
        streak <- if (!is.na(z) && identical(z, last_zone)) streak + 1L else if (!is.na(z)) 1L else 0L
        last_zone <- z
        if (!is.na(z) && streak >= confirm) { reason <- paste0("interval inside the '", z, "' zone", if (confirm > 1L) paste0(" for ", confirm, " blocks") else ""); break }
      } else if (nl$stopping == "besag_clifford" && k >= nl$h) {
        reason <- paste0(nl$h, " shuffles at least as extreme"); break
      }
    }
  }
  n <- length(null); k <- sum(null >= real); iv <- drg_p_interval(k, n, nl$ci_level)
  list(null = null, n = n, exceed = k, p = iv[["p"]], p_lo = iv[["lo"]], p_hi = iv[["hi"]],
       zone = drg_zone(iv[["lo"]], iv[["hi"]], nl$cut_pass, nl$cut_borderline), reason = reason,
       p95 = stats::quantile(null, 0.95, names = FALSE), status = drg_status(real, null, cfg),
       trace = data.table::rbindlist(trace))
}

#' Null for the either-hit count of one group in one lane
#' @param engine "limma" (exact) or "fast"
drg_null_either <- function(score, q0, cfg, engine = cfg$nulls$engine) {
  fdr <- cfg$design$fdr
  real <- drg_count_limma(score, q0, fdr)
  if (engine == "fast") {
    ctx <- drg_fast_prepare(score, q0)
    f <- function(q) drg_count_fast(ctx, q, fdr)
  } else f <- function(q) drg_count_limma(score, q, fdr)
  t0 <- proc.time()[["elapsed"]]
  r <- drg_run_null(f, q0, real, cfg)
  r$real <- real; r$engine <- engine; r$seconds <- proc.time()[["elapsed"]] - t0
  r
}

#' Null for the global statistic of one group (treated libraries only)
drg_null_global <- function(score, q_treated, cfg, engine = cfg$nulls$engine) {
  real <- drg_global_stat(score, q_treated)
  if (engine == "fast") {
    ctx <- drg_fast_prepare(score, q_treated)
    f <- function(q) drg_global_fast(ctx, q)
  } else f <- function(q) drg_global_stat(score, q)
  t0 <- proc.time()[["elapsed"]]
  r <- drg_run_null(f, q_treated, real, cfg)
  r$real <- real; r$engine <- engine; r$seconds <- proc.time()[["elapsed"]] - t0
  r
}
