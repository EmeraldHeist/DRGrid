# Synthetic dataset: 3 groups, 3 plates, 7 doses, one library per dose per plate, shared controls.
# G1 is a planted responder (sets S1 to S6 rise with dose); G2 and G3 are flat. G1 and G2 share a control block.
make_synth <- function(seed = 1, n_genes = 1500, scale = 1) {
  set.seed(seed)
  genes <- paste0("g", seq_len(n_genes))
  sets <- setNames(lapply(1:12, function(i) genes[((i - 1) * 25 + 1):(i * 25)]), paste0("S", 1:12))
  doses <- c(0.1, 0.3, 1, 3, 10, 30, 100); plates <- c("P1", "P2", "P3")
  rows <- list()
  for (g in c("G1", "G2", "G3")) for (pl in plates) for (d in doses) rows[[length(rows) + 1]] <- data.frame(library = paste(g, pl, d, sep = "_"), group = g, dose = d, plate = pl, is_control = FALSE, block = if (g == "G3") "B2" else "B1", vehicle = if (g == "G3") "MeOH" else "DMSO", well = "C", raw_reads = NA)
  for (b in c("B1", "B2")) for (pl in plates) rows[[length(rows) + 1]] <- data.frame(library = paste("CTRL", b, pl, sep = "_"), group = "CONTROL", dose = 0, plate = pl, is_control = TRUE, block = b, vehicle = if (b == "B2") "MeOH" else "DMSO", well = "A", raw_reads = NA)
  meta <- do.call(rbind, rows)
  base <- rexp(n_genes, 1 / 80) + 5; names(base) <- genes
  depth <- exp(rnorm(nrow(meta), 0, 0.2))
  plate_eff <- matrix(exp(rnorm(n_genes * 3, 0, 0.1)), n_genes, 3, dimnames = list(NULL, plates))
  mu <- matrix(0, n_genes, nrow(meta))
  for (j in seq_len(nrow(meta))) {
    m <- base * plate_eff[, meta$plate[j]] * depth[j]
    if (meta$group[j] == "G1" && !meta$is_control[j]) { x <- log10(meta$dose[j] / 0.1); m[unlist(sets[paste0("S", 1:6)])] <- m[unlist(sets[paste0("S", 1:6)])] * exp(0.3 * x) }
    mu[, j] <- unname(m)
  }
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 20), n_genes, nrow(meta), dimnames = list(genes, meta$library))
  counts <- round(counts * scale)
  list(counts = counts, meta = meta, sets = sets)
}

write_synth <- function(dir, ...) {
  s <- make_synth(...)
  saveRDS(s$counts, file.path(dir, "counts.rds")); data.table::fwrite(s$meta, file.path(dir, "meta.tsv"), sep = "\t"); saveRDS(s$sets, file.path(dir, "sets.rds"))
  cfg <- list(project = list(name = "synth", output_dir = file.path(dir, "runs"), seed_base = 100),
              input = list(counts = file.path(dir, "counts.rds"), counts_format = "rds", metadata = file.path(dir, "meta.tsv"), gene_sets = file.path(dir, "sets.rds")),
              lanes = list(list(name = "A", norm = "deseq2_vst", filter_min_libs = 5)),
              nulls = list(B_min = 100, B_max = 400, block_size = 100))
  yaml::write_yaml(cfg, file.path(dir, "config.yml")); file.path(dir, "config.yml")
}
