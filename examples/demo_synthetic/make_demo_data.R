# Makes a small, fully synthetic dose-response experiment with known answers, so you can try DRGrid in a few minutes.
# Run from the DRGrid folder:  Rscript examples/demo_synthetic/make_demo_data.R
# The experiment: six compounds (compound_A to compound_F) tested at 7 doses on 3 plates, one library per dose per plate.
# Compounds share control libraries in pairs (A+B, C+D, E+F); controls are all in well row A.
# What was planted (so you can check the report finds it):
#   compound_A  a strong dose gradient in 6 gene sets                      -> should pass in every lane
#   compound_B  a weak gradient in 3 gene sets                             -> near the detection limit
#   compound_C  NO gradient, but treated libraries differ from controls    -> a "step" (could be carrier or well position, not dose)
#   compound_D, compound_E, compound_F  nothing                            -> should fail (not detected)
#   E and F use a different solvent (methanol) from all others (DMSO), and one library of compound_D on plate P2 is missing.
set.seed(2026)
out <- "examples/demo_synthetic/data"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
n_genes <- 2500; genes <- sprintf("gene%04d", seq_len(n_genes))
sets <- setNames(lapply(1:40, function(i) genes[((i - 1) * 50 + 1):((i - 1) * 50 + sample(25:50, 1))]), sprintf("set%02d", 1:40))
doses <- c(0.1, 0.3, 1, 3, 10, 30, 100); plates <- c("P1", "P2", "P3")
cmp <- paste0("compound_", LETTERS[1:6]); block_of <- c(A = "B1", B = "B1", C = "B2", D = "B2", E = "B3", F = "B3")
rows <- list()
for (k in seq_along(cmp)) for (pl in plates) for (di in seq_along(doses))
  rows[[length(rows) + 1]] <- data.frame(library = paste(cmp[k], pl, di, sep = "_"), group = cmp[k], dose = doses[di], plate = pl, is_control = FALSE,
    block = block_of[[LETTERS[k]]], vehicle = if (k >= 5) "methanol" else "DMSO", well = paste0(sample(LETTERS[2:8], 1), sample(1:12, 1)))
for (b in c("B1", "B2", "B3")) for (pl in plates) rows[[length(rows) + 1]] <- data.frame(library = paste("CONTROL", b, pl, sep = "_"), group = "CONTROL", dose = 0, plate = pl,
    is_control = TRUE, block = b, vehicle = if (b == "B3") "methanol" else "DMSO", well = paste0("A", sample(1:12, 1)))
meta <- do.call(rbind, rows); meta <- meta[meta$library != "compound_D_P2_4", ]       # one library missing
base <- rexp(n_genes, 1 / 80) + 5; depth <- exp(rnorm(nrow(meta), 0, 0.25))
plate_eff <- matrix(exp(rnorm(n_genes * 3, 0, 0.12)), n_genes, 3, dimnames = list(NULL, plates))
mu <- matrix(0, n_genes, nrow(meta))
for (j in seq_len(nrow(meta))) {
  m <- base * plate_eff[, meta$plate[j]] * depth[j]; g <- meta$group[j]; x <- log10(meta$dose[j] / 0.1)
  if (g == "compound_A") { ix <- unlist(sets[paste0("set", sprintf("%02d", 1:6))]); m[match(ix, genes)] <- m[match(ix, genes)] * exp(0.30 * x) }
  if (g == "compound_B") { ix <- unlist(sets[paste0("set", sprintf("%02d", 7:9))]);  m[match(ix, genes)] <- m[match(ix, genes)] * exp(0.10 * x) }
  if (g == "compound_C") { ix <- unlist(sets[paste0("set", sprintf("%02d", 10:12))]); m[match(ix, genes)] <- m[match(ix, genes)] * 1.35 }   # a constant shift in treated libraries only
  mu[, j] <- m }
counts <- matrix(rnbinom(length(mu), mu = mu, size = 20), n_genes, nrow(meta), dimnames = list(genes, meta$library))
meta$raw_reads <- round(colSums(counts) * runif(nrow(meta), 1.15, 1.3)); meta$reference_total <- colSums(counts)
write.table(data.frame(gene = rownames(counts), counts, check.names = FALSE), file.path(out, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(meta, file.path(out, "metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(vapply(names(sets), function(n) paste(c(n, "demo", sets[[n]]), collapse = "\t"), ""), file.path(out, "gene_sets.gmt"))
cat("wrote", file.path(out, c("counts.tsv", "metadata.tsv", "gene_sets.gmt")), "\n")
