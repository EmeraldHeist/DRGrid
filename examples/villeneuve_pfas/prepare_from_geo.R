# Download the authors' normalised tables for the example experiment from GEO and set up one DRGrid project per chemical.
# NOTHING from the dataset is stored in this repository; the files are fetched from the public GEO series GSE245268 by this script.
#
# Usage (from the DRGrid folder):
#   Rscript examples/villeneuve_pfas/prepare_from_geo.R              # all 14 chemicals used in the worked example
#   Rscript examples/villeneuve_pfas/prepare_from_geo.R PFTP PFOA    # only the chemicals named
# Then put YOUR gene sets in examples/villeneuve_pfas/data/gene_sets.gmt (not provided; see README) and run, for each chemical:
#   Rscript run_drgrid.R examples/villeneuve_pfas/geo_runs/PFTP/config.yml all
#
# What these files are: per chemical, the authors' normalised expression table (log scale; first row = dose; first 3 columns = the control libraries),
# normalised separately for each chemical. They are NOT the same input as the worked example's pooled count matrix, so each chemical is analysed on its own
# (value_type: log, one lane, no count-scale lanes) and results will differ from the gallery. See the README.
suppressPackageStartupMessages(library(data.table))
chem14 <- c("4-2FTS", "6-2FTS", "8-2FTS", "FC10diol", "FC8DoD", "FC8diol", "FHxSA", "PF4OPeA", "PFHxS", "PFNA", "PFOA", "PFOS", "PFTDoDA", "PFTP")
args <- commandArgs(trailingOnly = TRUE); want <- if (length(args)) gsub(":", "-", args) else chem14
stopifnot(all(want %in% chem14))
base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245268/suppl/"
here <- if (dir.exists("examples/villeneuve_pfas")) "examples/villeneuve_pfas" else stop("run this from the DRGrid folder")
raw <- file.path(here, "data", "geo_raw"); dir.create(raw, recursive = TRUE, showWarnings = FALSE)
manifest <- list()
for (ch in want) {
  fn <- sprintf("GSE245268_DM_%s_counts.filtered.+1.normFinal.txt.gz", ch); dest <- file.path(raw, fn)
  if (!file.exists(dest) || file.size(dest) == 0) { cat("downloading", fn, "\n"); utils::download.file(paste0(base, fn), dest, mode = "wb", quiet = TRUE, method = "libcurl") }
  stopifnot(file.size(dest) > 0)
  x <- fread(cmd = paste("gzip -dc", shQuote(dest)), header = TRUE, data.table = FALSE, check.names = FALSE)
  rownames(x) <- x[[1]]; x <- x[, -1, drop = FALSE]
  dose <- as.numeric(unlist(x["Dose", ])); expr <- as.matrix(x[rownames(x) != "Dose", , drop = FALSE]); storage.mode(expr) <- "double"
  lib <- colnames(expr); parts <- do.call(rbind, strsplit(lib, "_"))              # DM_<chemical>_P<plate>_<well row>
  meta <- data.table(library = lib, group = ifelse(dose == 0, "CONTROL", sub("-", ":", ch)), dose = dose, plate = parts[, 3], is_control = dose == 0, block = "B1", well = parts[, 4])
  dir <- file.path(here, "geo_runs", ch); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(data.table(gene = rownames(expr), expr), file.path(dir, "counts.tsv"), sep = "\t"); fwrite(meta, file.path(dir, "metadata.tsv"), sep = "\t")
  writeLines(c(sprintf("# DRGrid project for %s from the authors' normalised table (GEO GSE245268). Gene sets: put your own file at ../../data/gene_sets.gmt", ch),
    sprintf("project: {name: geo_%s, output_dir: runs, seed_base: 20301130, notes: \"Authors' normalised log-scale table for one chemical; analysed on its own.\"}", ch),
    "input:", "  counts: counts.tsv", "  counts_format: tsv", "  value_type: log", "  metadata: metadata.tsv", "  gene_sets: ../../data/gene_sets.gmt", "  gene_sets_format: gmt", "  control_label: CONTROL",
    "lanes:", "  - {name: authors_normalised, scope: pooled, count_scale: 1, filter: none, norm: none}",
    "nulls: {engine: fast, adaptive: true, B_min: 100, B_max: 1000, block_size: 100, treated_only: true}", "tests: {global_stat: true, step_check: false}",
    sprintf("report: {title: \"DRGrid on the authors' normalised table: %s (GEO GSE245268)\", render: true}", ch), "run: {cores: 2}"), file.path(dir, "config.yml"))
  manifest[[ch]] <- data.table(file = fn, bytes = file.size(dest), sha256 = system2("shasum", c("-a", "256", shQuote(dest)), stdout = TRUE) |> sub(pattern = " .*", replacement = ""), libraries = ncol(expr), genes = nrow(expr), treated = sum(dose > 0), controls = sum(dose == 0))
  cat(sprintf("%-9s %3d libraries (%d treated, %d control), %d genes -> %s\n", ch, ncol(expr), sum(dose > 0), sum(dose == 0), nrow(expr), dir))
}
fwrite(rbindlist(manifest), file.path(raw, "download_manifest.tsv"), sep = "\t")
cat("\nChecksums of what was downloaded are in", file.path(raw, "download_manifest.tsv"), "\n")
