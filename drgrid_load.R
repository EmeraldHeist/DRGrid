# Use DRGrid from an R session instead of the command line:
#   source("drgrid_load.R")        # from the DRGrid folder
#   drgrid_run("my_project/config.yml", stage = "checks")
#   drgrid_run("my_project/config.yml")             # full run and report
# Individual steps (drg_load_config, drg_read_inputs, drg_audit_design, ...) are available too; see docs/WORKFLOW.md.
.drgrid_root <- normalizePath(if (file.exists("R/run.R")) "." else dirname(sys.frame(1)$ofile %||% "."))
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in sort(list.files(file.path(.drgrid_root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
chk <- drg_check_setup(quiet = TRUE); if (!chk$ok) stop("Missing required packages: ", paste(chk$missing_required, collapse = ", "), ". Run drg_check_setup() for install commands.")
suppressPackageStartupMessages({library(data.table); library(limma); library(edgeR); library(DESeq2); library(GSVA); library(ggplot2); library(yaml)})
drgrid_run <- function(config, stage = "all") drg_run(config, stage = stage, root = .drgrid_root)
invisible(.drgrid_root)
