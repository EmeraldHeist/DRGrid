# drgrid: setup helpers (package check, new-project scaffold) ------------------

#' Make sure pandoc (needed for the HTML report) can be found; looks in common install places when it is not on the PATH
drg_find_pandoc <- function() {
  if (rmarkdown::pandoc_available()) return(TRUE)
  cand <- c("/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64", "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/x86_64",
            "/Applications/RStudio.app/Contents/MacOS/pandoc", "/usr/lib/rstudio/resources/app/bin/quarto/bin/tools", "/usr/local/bin", "/opt/homebrew/bin", "/usr/bin")
  for (d in cand) if (file.exists(file.path(d, "pandoc"))) { Sys.setenv(RSTUDIO_PANDOC = d); break }
  rmarkdown::pandoc_available()
}

drg_required_packages <- function() c("limma", "edgeR", "DESeq2", "GSVA", "data.table", "yaml", "ggplot2", "patchwork", "rmarkdown", "knitr", "jsonlite")
drg_optional_packages <- function() c("testthat", "ComplexHeatmap", "variancePartition", "fgsea", "globaltest", "sva", "lme4")

#' Check that R and the packages drgrid needs are installed. Installs nothing.
#' @param quiet if TRUE, print nothing
#' @return invisible list(ok, missing_required, missing_optional)
drg_check_setup <- function(quiet = FALSE) {
  have <- function(p) requireNamespace(p, quietly = TRUE)
  req <- drg_required_packages(); opt <- drg_optional_packages()
  mr <- req[!vapply(req, have, TRUE)]; mo <- opt[!vapply(opt, have, TRUE)]
  if (!quiet) {
    cat("R:", R.version.string, "\n\nRequired packages\n")
    for (p in req) cat(sprintf("  %-16s %s\n", p, if (have(p)) as.character(utils::packageVersion(p)) else "MISSING"))
    cat("\nOptional packages (extra checks; each is skipped with a note if absent)\n")
    for (p in opt) cat(sprintf("  %-18s %s\n", p, if (have(p)) as.character(utils::packageVersion(p)) else "not installed"))
    cat("\npandoc (needed to write the HTML report):", if (drg_find_pandoc()) "found" else "NOT FOUND (install pandoc, https://pandoc.org, or RStudio; analyses still run, only the HTML report is skipped)", "\n")
    if (length(mr)) {
      bioc <- intersect(mr, c("limma", "edgeR", "DESeq2", "GSVA")); cran <- setdiff(mr, bioc)
      cat("\nTo install what is missing, run in R (drgrid installs nothing itself):\n")
      if (length(bioc)) cat("  if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager'); BiocManager::install(c(", paste0("'", bioc, "'", collapse = ", "), "))\n", sep = "")
      if (length(cran)) cat("  install.packages(c(", paste0("'", cran, "'", collapse = ", "), "))\n", sep = "")
    } else cat("\nAll required packages are installed.\n")
  }
  invisible(list(ok = length(mr) == 0, missing_required = mr, missing_optional = mo))
}

#' Start a new analysis project: creates <dir>/config.yml and <dir>/data/ with a note on the three input files
#' @param dir folder to create
drg_init_project <- function(dir, template = NULL) {
  if (dir.exists(dir) && length(list.files(dir))) stop("folder exists and is not empty: ", dir)
  dir.create(file.path(dir, "data"), recursive = TRUE, showWarnings = FALSE)
  if (is.null(template)) template <- file.path(if (exists(".drgrid_root")) .drgrid_root else getwd(), "config", "config_template.yml")
  stopifnot(file.exists(template))
  file.copy(template, file.path(dir, "config.yml"))
  writeLines(c("Put your three input files here (names are set in ../config.yml):",
               "  counts.tsv     genes x libraries, first column = gene id, integer counts (or log-scale values: set input.value_type: log)",
               "  metadata.tsv   one row per library: library, group, dose, plate, is_control, block (optional: vehicle, well, raw_reads, reference_total)",
               "  gene_sets.gmt  gene sets (or an .rds named list of gene ids)",
               "", "See docs/INPUT_FORMAT.md for the exact layout, with a worked example."), file.path(dir, "data", "README.txt"))
  cat("Created ", normalizePath(dir), "\n  1. put your files in ", file.path(dir, "data"), "\n  2. edit ", file.path(dir, "config.yml"), " (paths and column names)\n  3. run: Rscript run_drgrid.R ", file.path(dir, "config.yml"), " checks   (fast audits first)\n     then: Rscript run_drgrid.R ", file.path(dir, "config.yml"), " all\n", sep = "")
  invisible(normalizePath(dir))
}
