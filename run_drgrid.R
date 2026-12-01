#!/usr/bin/env Rscript
# DRGrid command line.
#   Rscript run_drgrid.R <config.yml> [checks|grid|all|report]   run an analysis (default stage: all)
#   Rscript run_drgrid.R init <folder>                           create a new project folder with a config to edit
#   Rscript run_drgrid.R setup                                   check that R and the needed packages are installed
#   Rscript run_drgrid.R --help
args <- commandArgs(trailingOnly = TRUE)
this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- if (is.na(this)) getwd() else dirname(normalizePath(this))
usage <- function() cat(paste(readLines(this, n = 6)[2:6], collapse = "\n") |> sub(pattern = "^# ?", replacement = ""), "\n", sep = "")
if (!length(args) || args[1] %in% c("-h", "--help", "help")) { usage(); quit(status = 0) }
.drgrid_root <- root
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
if (args[1] == "setup") { drg_check_setup(); quit(status = 0) }
if (args[1] == "init") { if (length(args) < 2) stop("usage: Rscript run_drgrid.R init <new folder>"); drg_init_project(args[2]); quit(status = 0) }
chk <- drg_check_setup(quiet = TRUE)
if (!chk$ok) { cat("Missing required packages:", paste(chk$missing_required, collapse = ", "), "\nRun: Rscript run_drgrid.R setup   (it prints the install commands)\n"); quit(status = 1) }
suppressPackageStartupMessages({library(data.table); library(limma); library(edgeR); library(DESeq2); library(GSVA); library(ggplot2); library(yaml)})
drg_run(args[1], stage = if (length(args) > 1) args[2] else "all", root = root)
